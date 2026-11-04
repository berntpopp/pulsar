//! Inline zero-overhead Gene & Transcript Read Counting, `TPM`/`CPM`, and `H1`/`H2` `ASE` engine.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{AlignBatchSummary, FragmentLocus};
use crate::phasing_indel::{estimate_beta_binomial_rho, exact_binomial_two_sided_p};
pub use crate::phasing_indel::{exact_beta_binomial_two_sided_p, ln_gamma};
use crate::quant_diff::accumulate_combined_ase;
pub use crate::quant_diff::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    benjamini_hochberg_fdr,
};

const BIN_SHIFT: u32 = 10;
const SPLICED_SPAN_THRESHOLD: u32 = 400;
const ENDPOINT_PROBE_BP: u32 = 75;
const PAR_LOCI_CHUNK: usize = 8_192;
const MIN_ASE_DEPTH: u32 = 5;

type GeneGroupVal = (String, SpliceStrand, Vec<(u32, u32)>, u64, u32);
type GeneExonGroup = BTreeMap<(u8, String), GeneGroupVal>;

/// Annotated transcript model with `0`-based half-open exon intervals for gene quantification.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct QuantTranscript {
    pub transcript_id: String,
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub exons: Vec<(u32, u32)>,
}

/// Collapsed union-exon gene model on a single chromosome.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GeneEntry {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub start: u32,
    pub end: u32,
    pub exonic_length: u32,
    pub union_exons: Vec<(u32, u32)>,
}

/// Per-chromosome 1 KiB CSR bin index over union-exon [`GeneEntry`] models.
#[derive(Debug, Clone)]
pub struct GeneQuantIndex {
    pub genes: Vec<GeneEntry>,
    chrom_bin_offsets: Vec<Vec<u32>>,
    chrom_bin_genes: Vec<Vec<u32>>,
}

/// Per-gene fragment counts, `CPM`/`TPM` expression, and phased `H1`/`H2` `ASE` statistics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeneQuantRecord {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub exonic_length: u32,
    pub raw_fragments: u32,
    pub spliced_fragments: u32,
    pub cpm: f64,
    pub tpm: f64,
    pub h1_alt_count: u32,
    pub h2_ref_count: u32,
    pub ase_alt_fraction: f64,
    pub ase_p_value: f64,
    pub ase_padj_fdr: f64,
}

impl GeneQuantIndex {
    /// Build a deterministic [`GeneQuantIndex`] from annotated transcripts across `num_chroms`.
    #[must_use]
    pub fn build(num_chroms: usize, transcripts: &[QuantTranscript]) -> Self {
        let mut grouped = GeneExonGroup::new();
        for tx in transcripts {
            if usize::from(tx.chrom_id) < num_chroms && !tx.exons.is_empty() {
                let tx_len: u32 = tx
                    .exons
                    .iter()
                    .copied()
                    .filter(|&(s, e)| e > s)
                    .map(|(s, e)| e - s)
                    .sum();
                if tx_len == 0 {
                    continue;
                }
                let key = (tx.chrom_id, tx.gene_id.clone());
                let entry = grouped
                    .entry(key)
                    .or_insert_with(|| (tx.gene_name.clone(), tx.strand, Vec::new(), 0, 0));
                entry
                    .2
                    .extend(tx.exons.iter().copied().filter(|&(s, e)| e > s));
                entry.3 += u64::from(tx_len);
                entry.4 += 1;
            }
        }
        let mut genes: Vec<GeneEntry> = grouped.into_iter().filter_map(build_gene_entry).collect();
        genes.sort_by(|a, b| {
            (a.chrom_id, a.start, a.end, &a.gene_id).cmp(&(b.chrom_id, b.start, b.end, &b.gene_id))
        });
        let (chrom_bin_offsets, chrom_bin_genes) = build_csr_bins(num_chroms, &genes);
        Self {
            genes,
            chrom_bin_offsets,
            chrom_bin_genes,
        }
    }

    /// Assign a mapped fragment `[loc.start, loc.end)` to the highest-overlap [`GeneEntry`].
    #[must_use]
    pub fn lookup_fragment_gene(&self, loc: &FragmentLocus) -> Option<u32> {
        if loc.end <= loc.start {
            return None;
        }
        let span = loc.end - loc.start;
        let last = loc.end - 1;
        let probes = [
            loc.start >> BIN_SHIFT,
            loc.start.saturating_add(ENDPOINT_PROBE_BP).min(last) >> BIN_SHIFT,
            loc.end.saturating_sub(ENDPOINT_PROBE_BP).max(loc.start) >> BIN_SHIFT,
            last >> BIN_SHIFT,
        ];
        let mut best: Option<((u32, u32), u32)> = None;
        for (i, &bin) in probes.iter().enumerate() {
            if probes[..i].contains(&bin) {
                continue;
            }
            for &g_idx in self.bin_candidates(loc.chrom_id, bin) {
                let ex = &self.genes[g_idx as usize].union_exons;
                let ov = if (loc.is_spliced || span > SPLICED_SPAN_THRESHOLD)
                    && span > 2 * ENDPOINT_PROBE_BP
                {
                    let ov5 = exon_overlap(ex, loc.start, loc.start + ENDPOINT_PROBE_BP);
                    let ov3 = exon_overlap(ex, loc.end.saturating_sub(ENDPOINT_PROBE_BP), loc.end);
                    ov5 + ov3
                } else {
                    exon_overlap(ex, loc.start, loc.end)
                };
                let key = (ov, u32::from(ex.len() > 1));
                if ov > 0 && best.is_none_or(|(b_key, _)| key > b_key) {
                    best = Some((key, g_idx));
                }
            }
        }
        best.map(|(_, idx)| idx)
    }

    /// Map a `0`-based genomic coordinate `(chrom_id, pos_0b)` to its containing [`GeneEntry`].
    #[must_use]
    pub fn lookup_pos(&self, chrom_id: u8, pos_0b: u32) -> Option<u32> {
        let q_end = pos_0b.saturating_add(1);
        let mut best: Option<((u32, u32, u32), u32)> = None;
        let bins =
            (pos_0b.saturating_sub(50) >> BIN_SHIFT)..=(pos_0b.saturating_add(50) >> BIN_SHIFT);
        for bin in bins {
            for &g_idx in self.bin_candidates(chrom_id, bin) {
                let g = &self.genes[g_idx as usize];
                let ex = exon_overlap(&g.union_exons, pos_0b, q_end);
                let near = exon_overlap(
                    &g.union_exons,
                    pos_0b.saturating_sub(50),
                    pos_0b.saturating_add(51),
                );
                if ex > 0 || near > 0 || (pos_0b >= g.start && pos_0b < g.end) {
                    let key = (ex, near, u32::from(g.union_exons.len() > 1));
                    if best.is_none_or(|(b_k, _)| key > b_k) {
                        best = Some((key, g_idx));
                    }
                }
            }
        }
        best.map(|(_, idx)| idx).or_else(|| {
            let lo = self.genes.partition_point(|g| g.chrom_id < chrom_id);
            self.genes[lo..]
                .iter()
                .take_while(|g| g.chrom_id == chrom_id && g.start <= pos_0b)
                .enumerate()
                .find(|(_, g)| pos_0b < g.end)
                .and_then(|(i, _)| u32::try_from(lo + i).ok())
        })
    }

    /// Quantify batch fragment counts, `CPM`, `TPM`, and phased `H1`/`H2` `ASE` across all genes.
    #[must_use]
    #[expect(clippy::cast_precision_loss, reason = "fragment counts fit in f64")]
    pub fn quantify_batch(&self, summary: &AlignBatchSummary) -> Vec<GeneQuantRecord> {
        if self.genes.is_empty() {
            return Vec::new();
        }
        let (raw_counts, spliced_counts) = self.count_fragments_parallel(&summary.loci);
        let ase_counts =
            accumulate_combined_ase(self, &summary.jaccard_rows, &summary.variant_calls);
        let mean_fld = estimate_mean_fld(&summary.loci);
        let tot = raw_counts.iter().map(|&c| u64::from(c)).sum::<u64>() as f64;
        let sum_rpk: f64 = self
            .genes
            .iter()
            .zip(&raw_counts)
            .map(|(g, &c)| f64::from(c) / effective_gene_len(g.exonic_length, mean_fld))
            .sum();

        let mut records: Vec<GeneQuantRecord> = self
            .genes
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let (raw, (h1, h2)) = (raw_counts[i], ase_counts[i]);
                let (ase_alt_fraction, ase_p_value) = compute_ase_binomial(h1, h2);
                let rpk = f64::from(raw) / effective_gene_len(g.exonic_length, mean_fld);
                let cpm = if tot > 0.0 {
                    f64::from(raw) / tot * 1e6
                } else {
                    0.0
                };
                let tpm = if sum_rpk > 0.0 {
                    rpk / sum_rpk * 1e6
                } else {
                    0.0
                };
                GeneQuantRecord {
                    gene_id: g.gene_id.clone(),
                    gene_name: g.gene_name.clone(),
                    chrom_id: g.chrom_id,
                    strand: g.strand,
                    exonic_length: g.exonic_length,
                    raw_fragments: raw,
                    spliced_fragments: spliced_counts[i],
                    cpm,
                    tpm,
                    h1_alt_count: h1,
                    h2_ref_count: h2,
                    ase_alt_fraction,
                    ase_p_value,
                    ase_padj_fdr: 1.0,
                }
            })
            .collect();
        apply_ase_bh_fdr(&mut records);
        records
    }

    #[inline]
    fn bin_candidates(&self, chrom_id: u8, bin: u32) -> &[u32] {
        let (cid, b) = (usize::from(chrom_id), bin as usize);
        let Some(offsets) = self.chrom_bin_offsets.get(cid) else {
            return &[];
        };
        if b + 1 >= offsets.len() {
            return &[];
        }
        &self.chrom_bin_genes[cid][offsets[b] as usize..offsets[b + 1] as usize]
    }

    fn count_fragments_parallel(&self, loci: &[Option<FragmentLocus>]) -> (Vec<u32>, Vec<u32>) {
        let n = self.genes.len();
        loci.par_chunks(PAR_LOCI_CHUNK)
            .map(|chunk| {
                let (mut raw, mut spl) = (vec![0u32; n], vec![0u32; n]);
                for loc in chunk.iter().flatten() {
                    if let Some(g_idx) = self.lookup_fragment_gene(loc) {
                        raw[g_idx as usize] += 1;
                        spl[g_idx as usize] += u32::from(loc.is_spliced);
                    }
                }
                (raw, spl)
            })
            .reduce(
                || (vec![0u32; n], vec![0u32; n]),
                |(mut r_a, mut s_a), (r_b, s_b)| {
                    for (a, b) in r_a.iter_mut().zip(r_b) {
                        *a += b;
                    }
                    for (a, b) in s_a.iter_mut().zip(s_b) {
                        *a += b;
                    }
                    (r_a, s_a)
                },
            )
    }

    pub(crate) fn lookup_junc(&self, chrom_id: u8, d: u32, a: u32) -> Option<u32> {
        let mut best: Option<(u32, u32)> = None;
        let d_bins = (d.saturating_sub(50) >> BIN_SHIFT)..=(d.saturating_add(50) >> BIN_SHIFT);
        let a_bins = (a.saturating_sub(50) >> BIN_SHIFT)..=(a.saturating_add(50) >> BIN_SHIFT);
        for bin in d_bins.chain(a_bins) {
            for &g_idx in self.bin_candidates(chrom_id, bin) {
                let g = &self.genes[g_idx as usize];
                let ov = exon_overlap(&g.union_exons, d.saturating_sub(50), d)
                    + exon_overlap(&g.union_exons, a, a.saturating_add(50));
                let sc = if ov > 0 {
                    ov + 1
                } else {
                    u32::from(d >= g.start && a <= g.end)
                };
                if sc > 0 && best.is_none_or(|(b_sc, _)| sc > b_sc) {
                    best = Some((sc, g_idx));
                }
            }
        }
        best.map(|(_, idx)| idx)
    }
}

fn build_gene_entry(
    ((chrom_id, gene_id), (gene_name, strand, raw_exons, tx_len_sum, tx_cnt)): (
        (u8, String),
        GeneGroupVal,
    ),
) -> Option<GeneEntry> {
    let union_exons = merge_intervals(raw_exons);
    let (start, end) = (union_exons.first()?.0, union_exons.last()?.1);
    let mean_tx = tx_len_sum.checked_div(u64::from(tx_cnt)).unwrap_or(1);
    let exonic_length = u32::try_from(mean_tx).unwrap_or(u32::MAX).max(1);
    Some(GeneEntry {
        gene_id,
        gene_name,
        chrom_id,
        strand,
        start,
        end,
        exonic_length,
        union_exons,
    })
}

fn merge_intervals(mut ivs: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    if ivs.is_empty() {
        return Vec::new();
    }
    ivs.sort_unstable();
    let mut out = Vec::with_capacity(ivs.len());
    let (mut cur_s, mut cur_e) = ivs[0];
    for &(s, e) in &ivs[1..] {
        if s <= cur_e {
            cur_e = cur_e.max(e);
        } else {
            out.push((cur_s, cur_e));
            (cur_s, cur_e) = (s, e);
        }
    }
    out.push((cur_s, cur_e));
    out
}

#[inline]
#[expect(clippy::cast_precision_loss, reason = "fragment spans fit in f64")]
fn estimate_mean_fld(loci: &[Option<FragmentLocus>]) -> f64 {
    let (mut sum, mut cnt) = (0u64, 0u64);
    for loc in loci.iter().flatten() {
        let sp = loc.end.saturating_sub(loc.start);
        if !loc.is_spliced && (50..=800).contains(&sp) {
            sum += u64::from(sp);
            cnt += 1;
        }
    }
    if cnt >= 100 {
        (sum as f64) / (cnt as f64)
    } else {
        1.0
    }
}

#[inline]
fn effective_gene_len(exonic_length: u32, mean_fld: f64) -> f64 {
    let raw = f64::from(exonic_length.max(1));
    if mean_fld <= 1.0 {
        raw
    } else {
        (raw - mean_fld + 1.0).max(200.0).min(raw)
    }
}

fn for_each_exon_bin(exons: &[(u32, u32)], mut f: impl FnMut(usize)) {
    let mut prev = u32::MAX;
    for &(s, e) in exons {
        for b in (s >> BIN_SHIFT)..=((e.saturating_sub(1)) >> BIN_SHIFT) {
            if b != prev {
                f(b as usize);
                prev = b;
            }
        }
    }
}

fn build_csr_bins(num_chroms: usize, genes: &[GeneEntry]) -> (Vec<Vec<u32>>, Vec<Vec<u32>>) {
    let mut offsets_by_chr = vec![vec![0u32]; num_chroms];
    let mut genes_by_chr = vec![Vec::new(); num_chroms];
    for cid in 0..num_chroms {
        let n_bins = genes
            .iter()
            .filter(|g| usize::from(g.chrom_id) == cid && g.end > g.start)
            .map(|g| ((g.end - 1) >> BIN_SHIFT) as usize + 1)
            .max()
            .unwrap_or(0);
        if n_bins == 0 {
            continue;
        }
        let mut offsets = vec![0u32; n_bins + 1];
        for g in genes.iter().filter(|g| usize::from(g.chrom_id) == cid) {
            for_each_exon_bin(&g.union_exons, |b| offsets[b + 1] += 1);
        }
        for b in 0..n_bins {
            offsets[b + 1] += offsets[b];
        }
        let mut flat = vec![0u32; offsets[n_bins] as usize];
        let mut cur = offsets[..n_bins].to_vec();
        for (g_idx, g) in genes.iter().enumerate() {
            if usize::from(g.chrom_id) == cid
                && let Ok(idx_u32) = u32::try_from(g_idx)
            {
                for_each_exon_bin(&g.union_exons, |b| {
                    flat[cur[b] as usize] = idx_u32;
                    cur[b] += 1;
                });
            }
        }
        offsets_by_chr[cid] = offsets;
        genes_by_chr[cid] = flat;
    }
    (offsets_by_chr, genes_by_chr)
}

#[inline]
pub(crate) fn exon_overlap(exons: &[(u32, u32)], q_start: u32, q_end: u32) -> u32 {
    if q_end <= q_start {
        return 0;
    }
    let mut total = 0u32;
    for &(s, e) in &exons[exons.partition_point(|&(_, e)| e <= q_start)..] {
        if s >= q_end {
            break;
        }
        total += e.min(q_end).saturating_sub(s.max(q_start));
    }
    total
}

#[inline]
fn compute_ase_binomial(h1: u32, h2: u32) -> (f64, f64) {
    let n = h1 + h2;
    if n == 0 {
        return (0.5, 1.0);
    }
    let frac = f64::from(h1) / f64::from(n);
    if n < MIN_ASE_DEPTH {
        return (frac, 1.0);
    }
    (frac, exact_binomial_two_sided_p(h1, n))
}

fn apply_ase_bh_fdr(records: &mut [GeneQuantRecord]) {
    let tested: Vec<usize> = records
        .iter()
        .enumerate()
        .filter_map(|(i, r)| (r.h1_alt_count + r.h2_ref_count >= MIN_ASE_DEPTH).then_some(i))
        .collect();
    let p_vals: Vec<f64> = tested.iter().map(|&i| records[i].ase_p_value).collect();
    for (&idx, q) in tested.iter().zip(benjamini_hochberg_fdr(&p_vals)) {
        records[idx].ase_padj_fdr = q;
    }
}

/// Format gene quantification records as a tab-separated table (`.tsv`).
#[must_use]
pub fn format_gene_quant_tsv(records: &[GeneQuantRecord], chrom_names: &[String]) -> String {
    let any_exp = records.iter().any(|r| r.raw_fragments > 0);
    let mut out = String::from(
        "gene_id\tgene_name\tchrom\tstrand\texonic_length\traw_fragments\tspliced_fragments\tcpm\ttpm\th1_alt_count\th2_ref_count\tase_alt_fraction\tase_p_value\tase_padj_fdr\n",
    );
    for r in records.iter().filter(|r| !any_exp || r.raw_fragments > 0) {
        let chr = chrom_names
            .get(usize::from(r.chrom_id))
            .map_or("*", String::as_str);
        let st = match r.strand {
            SpliceStrand::Forward => "+",
            SpliceStrand::Reverse => "-",
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => ".",
        };
        let (id, nm, el, rf) = (&r.gene_id, &r.gene_name, r.exonic_length, r.raw_fragments);
        let (sf, cpm, tpm) = (r.spliced_fragments, r.cpm, r.tpm);
        let (h1, h2, af, pv, qv) = (
            r.h1_alt_count,
            r.h2_ref_count,
            r.ase_alt_fraction,
            r.ase_p_value,
            r.ase_padj_fdr,
        );
        let _ = writeln!(
            out,
            "{id}\t{nm}\t{chr}\t{st}\t{el}\t{rf}\t{sf}\t{cpm:.4}\t{tpm:.4}\t{h1}\t{h2}\t{af:.4}\t{pv:.6e}\t{qv:.6e}"
        );
    }
    out
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
pub(crate) fn evaluate_junction_cohort_loo(
    obs: &[(Fraser2JaccardRow, u32)],
    cfg: &Fraser2OutlierConfig,
    tested: &mut Vec<Fraser2CohortOutlier>,
) {
    let valid_cnt = obs.iter().filter(|&&(_, d)| d >= cfg.min_coverage).count();
    if valid_cnt < 3 {
        return;
    }
    let mut bg = Vec::with_capacity(valid_cnt);
    for (sample_idx, &(row, denom)) in obs.iter().enumerate() {
        if denom < cfg.min_coverage {
            continue;
        }
        bg.clear();
        for (s_idx, &(r_s, d_s)) in obs.iter().enumerate() {
            if s_idx != sample_idx && d_s >= cfg.min_coverage {
                bg.push((r_s.split_count.min(d_s), d_s, r_s.jaccard));
            }
        }
        if bg.len() < 2 {
            continue;
        }
        let mu = bg.iter().map(|&(_, _, j)| j).sum::<f64>() / (bg.len() as f64);
        let rho = estimate_beta_binomial_rho(&bg, cfg.rho_dispersion);
        let p_hat = mu.clamp(1e-4, 1.0 - 1e-4);
        let n_f = f64::from(denom);
        let delta = row.jaccard - mu;
        let var_bb = p_hat * (1.0 - p_hat) * (1.0 + (n_f - 1.0) * rho) / n_f;
        let z = delta / var_bb.sqrt().max(1e-9);
        let p_value = exact_beta_binomial_two_sided_p(row.split_count.min(denom), denom, mu, rho);
        tested.push(Fraser2CohortOutlier {
            sample_idx,
            row,
            total_denom: denom,
            cohort_mean_jaccard: mu,
            delta_jaccard: delta,
            z_score: z,
            p_value,
            padj_fdr: 1.0,
        });
    }
}

#[expect(clippy::cast_precision_loss, reason = "counts <= 2^32 exact in f64")]
pub(crate) fn eval_sample_rows_at_key(
    rows: &[Fraser2JaccardRow],
    acc_map: &FxHashMap<(u8, u32), (u32, u32)>,
    key: PackedJunctionKey,
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    debug_assert!(rows.is_sorted_by_key(|r| r.key));
    if let Ok(i) = rows.binary_search_by_key(&key, |r| r.key) {
        let r = rows[i];
        let denom_raw = u64::from(r.donor_split_sum) + u64::from(r.acceptor_split_sum)
            - u64::from(r.split_count)
            + u64::from(r.unsplit_donor)
            + u64::from(r.unsplit_acceptor);
        return (r, u32::try_from(denom_raw).unwrap_or(u32::MAX));
    }
    let (cid, d, a) = (key.chrom_id(), key.donor_pos(), key.acceptor_pos());
    let d_idx = rows.partition_point(|r| (r.key.chrom_id(), r.key.donor_pos()) < (cid, d));
    let (d_sum, u_d) = rows
        .get(d_idx)
        .filter(|r| (r.key.chrom_id(), r.key.donor_pos()) == (cid, d))
        .map_or((0, 0), |r| (r.donor_split_sum, r.unsplit_donor));
    let (a_sum, u_a) = acc_map.get(&(cid, a)).copied().unwrap_or((0, 0));
    let denom_raw = u64::from(d_sum) + u64::from(a_sum) + u64::from(u_d) + u64::from(u_a);
    let denom = (denom_raw as f64) + 2.0 * pseudocount;
    let jaccard = if denom > 0.0 && denom_raw > 0 {
        pseudocount / denom
    } else {
        0.0
    };
    let total_denom = u32::try_from(denom_raw).unwrap_or(u32::MAX);
    (
        Fraser2JaccardRow {
            key,
            split_count: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: d_sum,
            acceptor_split_sum: a_sum,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        },
        total_denom,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::{OutriggerEventSummary, PackedJunctionKey};

    fn fixture_index() -> GeneQuantIndex {
        let t1 = QuantTranscript {
            transcript_id: "T1".into(),
            gene_id: "ENSG1".into(),
            gene_name: "G1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(1_000, 1_200), (100_000, 100_300)],
        };
        let t2 = QuantTranscript {
            transcript_id: "T2".into(),
            gene_id: "ENSG_I".into(),
            gene_name: "GI".into(),
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: vec![(3_000, 4_500)],
        };
        GeneQuantIndex::build(1, &[t1, t2])
    }

    #[test]
    fn tpm_cpm_spliced_endpoint_and_ase_fdr_are_exact() {
        let qidx = fixture_index();
        let spl = FragmentLocus {
            chrom_id: 0,
            start: 1_100,
            end: 100_100,
            edit_distance: 0,
            is_spliced: true,
        };
        let nst = FragmentLocus {
            chrom_id: 0,
            start: 3_200,
            end: 3_450,
            edit_distance: 0,
            is_spliced: false,
        };
        assert_eq!(qidx.lookup_fragment_gene(&spl), Some(0));
        assert_eq!(qidx.lookup_fragment_gene(&nst), Some(1));
        let key = PackedJunctionKey::new(0, 1_200, 100_000, SpliceStrand::Forward)
            .unwrap_or(PackedJunctionKey(0));
        let jrow = Fraser2JaccardRow {
            key,
            split_count: 20,
            h1_alt_count: 18,
            h2_ref_count: 2,
            donor_split_sum: 20,
            acceptor_split_sum: 20,
            unsplit_donor: 0,
            unsplit_acceptor: 0,
            jaccard: 1.0,
        };
        let acc_snp = CalledVariant {
            pos_0b: 100_100,
            ref_count: 2,
            alt_count: 18,
            genotype: "1|0".into(),
            phase_set_1b: Some(1),
            ..CalledVariant::default()
        };
        let sum = AlignBatchSummary {
            total_fragments: 4,
            mapped_fragments: 4,
            spliced_fragments: 3,
            tier0_verifications: 4,
            vcf_alt_phased_fragments: 3,
            loci: vec![Some(spl), Some(spl), Some(spl), Some(nst)],
            jaccard_rows: vec![jrow],
            outrigger_events: OutriggerEventSummary::default(),
            variant_calls: vec![acc_snp],
        };
        let recs = qidx.quantify_batch(&sum);
        let cpm_s: f64 = recs.iter().map(|r| r.cpm).sum();
        let tpm_s: f64 = recs.iter().map(|r| r.tpm).sum();
        assert!((cpm_s - 1_000_000.0).abs() < 1e-6 && (tpm_s - 1_000_000.0).abs() < 1e-6);
        assert_eq!((recs[0].raw_fragments, recs[0].h1_alt_count), (3, 18));
        assert!((recs[0].ase_alt_fraction - 0.90).abs() < 1e-9 && recs[0].ase_padj_fdr < 1e-3);
        let tsv = format_gene_quant_tsv(&recs, &["chrX".into()]);
        assert!(tsv.contains("ENSG1\tG1\tchrX\t+\t500\t3\t3"));
        assert!((exact_binomial_two_sided_p(1_000, 2_000) - 1.0).abs() < 1e-12);
        assert!((exact_beta_binomial_two_sided_p(1_000, 2_000, 0.5, 0.05) - 1.0).abs() < 1e-12);
    }
}
