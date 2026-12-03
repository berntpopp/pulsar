//! Inline zero-overhead Gene & Transcript Read Counting, `TPM`/`CPM`, and `H1`/`H2` `ASE` engine.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::aligner::AlignBatchSummary;
use crate::fmath;
pub use crate::quant_diff::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use crate::quant_diff::{MIN_NON_OVERLAP_DIST_BP, accumulate_combined_ase_with_spacing};
use crate::splicing::SpliceStrand;
use crate::stats::{benjamini_hochberg_fdr, exact_beta_binomial_two_sided_p, ln_gamma};

/// Default overdispersion parameter (`\rho = 0.005`) for `tMAE` Beta-Binomial `ASE` testing.
pub const DEFAULT_ASE_RHO: f64 = 0.005;
/// Upper cap for sample-level Beta-Binomial `ASE` overdispersion MLE.
pub const MAX_ASE_RHO: f64 = 0.25;

pub(crate) const BIN_SHIFT: u32 = 10;
const MIN_ASE_DEPTH: u32 = 5;
const MIN_RHO_EST_DEPTH: u32 = 20;
const MIN_RHO_EST_SITES: usize = 5;
const RHO_GOLDEN_STEPS: usize = 32;

type GeneGroupVal = (
    String,
    SpliceStrand,
    Vec<(u32, u32)>,
    Vec<(u32, u32)>,
    u64,
    u32,
);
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
    pub annotated_junctions: Vec<(u32, u32)>,
    pub annotated_donors: Vec<u32>,
    pub annotated_acceptors: Vec<u32>,
}

/// Per-chromosome 1 KiB CSR bin index over union-exon [`GeneEntry`] models.
#[derive(Debug, Clone)]
pub struct GeneQuantIndex {
    pub genes: Vec<GeneEntry>,
    chrom_bin_offsets: Vec<Vec<u32>>,
    chrom_bin_genes: Vec<Vec<u32>>,
    /// `align.ase_overlap_all` (`#370`): credit a het site to every gene with an exon over it.
    pub(crate) ase_overlap_all: bool,
    /// `--count-ambiguous drop` (`#368`): gene lookup leaves a fragment on
    /// exons of two or more genes unassigned instead of giving it to the max-overlap gene.
    pub drop_ambiguous: bool,
    /// Long-read mode: keep one highest-depth site per `(gene, phase_set)` block to avoid
    /// double-counting molecules that span multiple phased SNPs.
    pub long_read: bool,
}

/// Exact per-gene fragment tallies, folded per recorded chunk under `--out-counts`.
#[derive(Debug, Clone, Default)]
pub struct GeneFragmentCounts {
    raw: Vec<u32>,
    spliced: Vec<u32>,
    /// `(sum, count)` of unspliced `50..=800` bp spans for the mean fragment length.
    fld: (u64, u64),
    /// Loci folded so far (mapped or not): the run's `total_fragments`.
    pub(crate) fragments: usize,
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

impl GeneQuantRecord {
    /// Determine whether this gene exhibits statistically significant Total Monoallelic Expression (`tMAE`).
    #[must_use]
    pub fn is_mae(&self) -> bool {
        self.h1_alt_count + self.h2_ref_count >= 10
            && self.ase_padj_fdr <= 0.05
            && (self.ase_alt_fraction - 0.5).abs() >= 0.30
    }

    /// Compute the two-sided `ANEVA-DOT` dosage outlier p-value given population genetic variance `vg` ($V^G$).
    #[must_use]
    pub fn aneva_dot_p(&self, vg: f64) -> f64 {
        let n = self.h1_alt_count + self.h2_ref_count;
        if n < 10 || !vg.is_finite() || vg < 0.0 {
            return 1.0;
        }
        let rho_eff = (DEFAULT_ASE_RHO + (1.0 - DEFAULT_ASE_RHO) * (vg / (1.0 + vg)))
            .clamp(DEFAULT_ASE_RHO, 0.30);
        exact_beta_binomial_two_sided_p(self.h1_alt_count, n, 0.5, rho_eff)
    }
}

impl GeneQuantIndex {
    /// Build a deterministic [`GeneQuantIndex`] from annotated transcripts across `num_chroms`.
    #[must_use]
    pub fn build(num_chroms: usize, transcripts: &[QuantTranscript]) -> Self {
        let mut grouped = GeneExonGroup::new();
        for tx in transcripts {
            if usize::from(tx.chrom_id) < num_chroms && !tx.exons.is_empty() {
                let mut tx_ex: Vec<(u32, u32)> =
                    tx.exons.iter().copied().filter(|&(s, e)| e > s).collect();
                let tx_len: u32 = tx_ex.iter().map(|&(s, e)| e - s).sum();
                if tx_len == 0 {
                    continue;
                }
                tx_ex.sort_unstable();
                let key = (tx.chrom_id, tx.gene_id.clone());
                let entry = grouped.entry(key).or_insert_with(|| {
                    (
                        tx.gene_name.clone(),
                        tx.strand,
                        Vec::new(),
                        Vec::new(),
                        0,
                        0,
                    )
                });
                for w in tx_ex.windows(2) {
                    if w[0].1 < w[1].0 {
                        entry.3.push((w[0].1, w[1].0));
                    }
                }
                entry.2.extend(tx_ex);
                entry.4 += u64::from(tx_len);
                entry.5 += 1;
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
            ase_overlap_all: false,
            drop_ambiguous: false,
            long_read: false,
        }
    }

    /// Map a `0`-based genomic coordinate `(chrom_id, pos_0b)` to its containing [`GeneEntry`].
    #[must_use]
    pub fn lookup_pos(&self, chrom_id: u8, pos_0b: u32) -> Option<u32> {
        let q_end = pos_0b.saturating_add(1);
        let (mut seen, mut n_seen) = ([u32::MAX; 16], 0usize);
        let mut best: Option<((u32, u32, u32), u32)> = None;
        let bins =
            (pos_0b.saturating_sub(50) >> BIN_SHIFT)..=(pos_0b.saturating_add(50) >> BIN_SHIFT);
        for bin in bins {
            for &g_idx in self.bin_candidates(chrom_id, bin) {
                if !mark_seen(&mut seen, &mut n_seen, g_idx) {
                    continue;
                }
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

    /// Fragment counts, `CPM`, `TPM`, and phased `H1`/`H2` `ASE` across all genes from pre-folded
    /// `counts` (`summary.loci` is not read).
    #[must_use]
    #[expect(clippy::cast_precision_loss, reason = "fragment counts fit in f64")]
    pub fn quantify_counts(
        &self,
        mut counts: GeneFragmentCounts,
        summary: &AlignBatchSummary,
    ) -> Vec<GeneQuantRecord> {
        if self.genes.is_empty() {
            return Vec::new();
        }
        counts.raw.resize(self.genes.len(), 0); // no chunk folded yet: all-zero counts
        counts.spliced.resize(self.genes.len(), 0);
        let (raw_counts, spliced_counts) = (counts.raw, counts.spliced);
        let min_dist = if self.long_read || is_long_read_summary(summary) {
            u32::MAX
        } else {
            MIN_NON_OVERLAP_DIST_BP
        };
        let (jrows, vcalls) = (&summary.jaccard_rows, &summary.variant_calls);
        let ase_counts = accumulate_combined_ase_with_spacing(self, jrows, vcalls, min_dist);
        let ase_rho = estimate_sample_ase_rho(&ase_counts);
        let mean_fld = estimate_mean_fld(counts.fld);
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
                let (ase_alt_fraction, ase_p_value) = compute_ase_binomial(h1, h2, ase_rho);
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
    pub(crate) fn bin_candidates(&self, chrom_id: u8, bin: u32) -> &[u32] {
        let (cid, b) = (usize::from(chrom_id), bin as usize);
        let Some(offsets) = self.chrom_bin_offsets.get(cid) else {
            return &[];
        };
        if b + 1 >= offsets.len() {
            return &[];
        }
        &self.chrom_bin_genes[cid][offsets[b] as usize..offsets[b + 1] as usize]
    }

    pub(crate) fn lookup_junc(&self, chrom_id: u8, d: u32, a: u32) -> Option<u32> {
        self.lookup_junc_stranded(chrom_id, d, a, SpliceStrand::Unknown)
    }

    pub(crate) fn lookup_junc_stranded(
        &self,
        chrom_id: u8,
        d: u32,
        a: u32,
        strand: SpliceStrand,
    ) -> Option<u32> {
        let (mut seen, mut n_seen) = ([u32::MAX; 16], 0usize);
        let mut best: Option<((u32, u32), u32)> = None;
        let has_st = matches!(strand, SpliceStrand::Forward | SpliceStrand::Reverse);
        let d_bins = (d.saturating_sub(50) >> BIN_SHIFT)..=(d.saturating_add(50) >> BIN_SHIFT);
        let a_bins = (a.saturating_sub(50) >> BIN_SHIFT)..=(a.saturating_add(50) >> BIN_SHIFT);
        for bin in d_bins.chain(a_bins) {
            for &g_idx in self.bin_candidates(chrom_id, bin) {
                if !mark_seen(&mut seen, &mut n_seen, g_idx) {
                    continue;
                }
                let g = &self.genes[g_idx as usize];
                let ov = exon_overlap(&g.union_exons, d.saturating_sub(50), d)
                    + exon_overlap(&g.union_exons, a, a.saturating_add(50));
                let sc = if ov > 0 {
                    ov + 1
                } else {
                    u32::from(d >= g.start && a <= g.end)
                };
                let st_ok = u32::from(!has_st || g.strand == strand);
                if sc > 0 && best.is_none_or(|(b_sc, _)| (st_ok, sc) > b_sc) {
                    best = Some(((st_ok, sc), g_idx));
                }
            }
        }
        // Both sites deep in an intron (no exon bin hit): smallest gene spanning `[d, a]`.
        best.map(|(_, idx)| idx).or_else(|| {
            let lo = self.genes.partition_point(|g| g.chrom_id < chrom_id);
            (lo..self.genes.len())
                .take_while(|&i| self.genes[i].chrom_id == chrom_id && self.genes[i].start <= d)
                .filter(|&i| a <= self.genes[i].end)
                .min_by_key(|&i| {
                    let g = &self.genes[i];
                    (has_st && g.strand != strand, g.end - g.start, i)
                })
                .and_then(|i| u32::try_from(i).ok())
        })
    }
}

fn build_gene_entry(
    (
        (chrom_id, gene_id),
        (gene_name, strand, raw_exons, mut annotated_junctions, tx_len_sum, tx_cnt),
    ): ((u8, String), GeneGroupVal),
) -> Option<GeneEntry> {
    let union_exons = merge_intervals(raw_exons);
    let (start, end) = (union_exons.first()?.0, union_exons.last()?.1);
    let mean_tx = tx_len_sum.checked_div(u64::from(tx_cnt)).unwrap_or(1);
    let exonic_length = u32::try_from(mean_tx).unwrap_or(u32::MAX).max(1);
    annotated_junctions.sort_unstable();
    annotated_junctions.dedup();
    let mut annotated_donors: Vec<u32> = annotated_junctions.iter().map(|&(d, _)| d).collect();
    annotated_donors.sort_unstable();
    annotated_donors.dedup();
    let mut annotated_acceptors: Vec<u32> = annotated_junctions.iter().map(|&(_, a)| a).collect();
    annotated_acceptors.sort_unstable();
    annotated_acceptors.dedup();
    Some(GeneEntry {
        gene_id,
        gene_name,
        chrom_id,
        strand,
        start,
        end,
        exonic_length,
        union_exons,
        annotated_junctions,
        annotated_donors,
        annotated_acceptors,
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
fn estimate_mean_fld((sum, cnt): (u64, u64)) -> f64 {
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

fn is_long_read_summary(summary: &AlignBatchSummary) -> bool {
    let (mut long_n, mut short_n) = (0usize, 0usize);
    for loc in summary.loci.iter().flatten().filter(|l| !l.is_spliced) {
        if loc.end.saturating_sub(loc.start) > 800 {
            long_n += 1;
        } else {
            short_n += 1;
        }
    }
    long_n > short_n
}

/// Estimate sample-level Beta-Binomial overdispersion `\rho` by 1D golden-section MLE over
/// expressed heterozygous sites (`h1 + h2 >= 20`), floored at [`DEFAULT_ASE_RHO`] and capped at
/// [`MAX_ASE_RHO`]. Falls back to [`DEFAULT_ASE_RHO`] when fewer than 5 expressed sites exist.
#[must_use]
pub fn estimate_sample_ase_rho(sites: &[(u32, u32)]) -> f64 {
    let expressed: Vec<(f64, f64)> = sites
        .iter()
        .filter_map(|&(h1, h2)| {
            let n = h1.saturating_add(h2);
            (n >= MIN_RHO_EST_DEPTH).then(|| (f64::from(h1), f64::from(n)))
        })
        .collect();
    if expressed.len() < MIN_RHO_EST_SITES {
        return DEFAULT_ASE_RHO;
    }
    let nll = |ln_rho: f64| -> f64 {
        let rho = fmath::exp(ln_rho);
        let theta = (1.0 - rho) / rho;
        let a = 0.5 * theta;
        let c = ln_gamma(theta) - 2.0 * ln_gamma(a);
        -expressed
            .iter()
            .map(|&(k, n)| ln_gamma(k + a) + ln_gamma(n - k + a) + c - ln_gamma(n + theta))
            .sum::<f64>()
    };
    let (lo, hi) = (fmath::ln(DEFAULT_ASE_RHO), fmath::ln(MAX_ASE_RHO));
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut left, mut right) = (lo, hi);
    let mut inner = (
        right - ratio * (right - left),
        left + ratio * (right - left),
    );
    let mut vals = (nll(inner.0), nll(inner.1));
    for _ in 0..RHO_GOLDEN_STEPS {
        if vals.0 < vals.1 {
            right = inner.1;
            inner = (right - ratio * (right - left), inner.0);
            vals = (nll(inner.0), vals.0);
        } else {
            left = inner.0;
            inner = (inner.1, left + ratio * (right - left));
            vals = (vals.1, nll(inner.1));
        }
    }
    let mid = f64::midpoint(left, right);
    let best = [(mid, nll(mid)), (lo, nll(lo)), (hi, nll(hi))]
        .into_iter()
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(lo, |(x, _)| x);
    fmath::exp(best).clamp(DEFAULT_ASE_RHO, MAX_ASE_RHO)
}

#[inline]
fn compute_ase_binomial(h1: u32, h2: u32, rho: f64) -> (f64, f64) {
    let n = h1 + h2;
    if n == 0 {
        return (0.5, 1.0);
    }
    let frac = f64::from(h1) / f64::from(n);
    if n < MIN_ASE_DEPTH {
        return (frac, 1.0);
    }
    (frac, exact_beta_binomial_two_sided_p(h1, n, 0.5, rho))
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

#[inline]
fn mark_seen(seen: &mut [u32; 16], n: &mut usize, g_idx: u32) -> bool {
    if seen[..*n].contains(&g_idx) {
        return false;
    }
    if *n < seen.len() {
        seen[*n] = g_idx;
        *n += 1;
    }
    true
}

mod blocks;
pub(crate) use blocks::AssignedLocus;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod ase_rho_tests {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    use super::*;

    fn polya_draw(rng: &mut ChaCha8Rng, n: u32, rho: f64) -> (u32, u32) {
        let a = 0.5 * (1.0 - rho) / rho;
        let (mut w, mut tot, mut h1) = (a, 2.0 * a, 0u32);
        for _ in 0..n {
            if rng.r#gen::<f64>() * tot < w {
                w += 1.0;
                h1 += 1;
            }
            tot += 1.0;
        }
        (h1, n - h1)
    }

    #[test]
    fn sample_ase_rho_mle_recovers_overdispersion_and_falls_back_for_small_samples() {
        // Fewer than 5 expressed het sites (depth >= 20) falls back to DEFAULT_ASE_RHO.
        let small = [(90, 10), (10, 90), (85, 15), (15, 85), (10, 9)];
        assert!((estimate_sample_ase_rho(&small) - DEFAULT_ASE_RHO).abs() < 1e-12);
        // Perfectly balanced sites hit the DEFAULT_ASE_RHO floor.
        let bal = vec![(50, 50); 20];
        assert!((estimate_sample_ase_rho(&bal) - DEFAULT_ASE_RHO).abs() < 1e-12);
        // Extreme overdispersion hits the 0.25 cap.
        let extreme: Vec<(u32, u32)> = (0..20)
            .map(|i| if i % 2 == 0 { (100, 0) } else { (0, 100) })
            .collect();
        assert!((estimate_sample_ase_rho(&extreme) - MAX_ASE_RHO).abs() < 1e-12);
        // High overdispersion (true rho = 0.08) is recovered accurately.
        let mut rng = ChaCha8Rng::seed_from_u64(390);
        let sites: Vec<(u32, u32)> = (0..250).map(|_| polya_draw(&mut rng, 100, 0.08)).collect();
        let rho_hat = estimate_sample_ase_rho(&sites);
        assert!((0.05..=0.12).contains(&rho_hat), "rho_hat={rho_hat}");
    }
}
