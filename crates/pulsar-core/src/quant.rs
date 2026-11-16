//! Inline zero-overhead Gene & Transcript Read Counting, `TPM`/`CPM`, and `H1`/`H2` `ASE` engine.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::{AlignBatchSummary, FragmentLocus};
use crate::quant_diff::accumulate_combined_ase;
pub use crate::quant_diff::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use crate::splicing::SpliceStrand;
use crate::stats::{benjamini_hochberg_fdr, exact_beta_binomial_two_sided_p};

/// Default overdispersion parameter (`\rho = 0.005`) for `tMAE` Beta-Binomial `ASE` testing.
pub const DEFAULT_ASE_RHO: f64 = 0.005;

pub(crate) const BIN_SHIFT: u32 = 10;
const SPLICED_SPAN_THRESHOLD: u32 = 400;
const ENDPOINT_PROBE_BP: u32 = 75;
const PAR_LOCI_CHUNK: usize = 8_192;
const MIN_ASE_DEPTH: u32 = 5;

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
    /// `--count-ambiguous drop` (`#368`): [`Self::lookup_fragment_gene`] leaves a fragment on
    /// exons of two or more genes unassigned instead of giving it to the max-overlap gene.
    pub drop_ambiguous: bool,
}

/// Exact per-gene fragment tallies folded chunk by chunk via [`GeneQuantIndex::fold_loci`].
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
        }
    }

    /// Assign a mapped fragment `[loc.start, loc.end)` to the highest-overlap [`GeneEntry`] on the
    /// fragment's strand (any strand when `loc.strand` is `Unknown`); `None` for an ambiguous
    /// fragment under [`Self::drop_ambiguous`].
    #[must_use]
    pub fn lookup_fragment_gene(&self, loc: &FragmentLocus) -> Option<u32> {
        if loc.end <= loc.start {
            return None;
        }
        let last = loc.end - 1;
        let probes = [
            loc.start >> BIN_SHIFT,
            loc.start.saturating_add(ENDPOINT_PROBE_BP).min(last) >> BIN_SHIFT,
            loc.end.saturating_sub(ENDPOINT_PROBE_BP).max(loc.start) >> BIN_SHIFT,
            last >> BIN_SHIFT,
        ];
        let (mut seen, mut n_seen) = ([u32::MAX; 16], 0usize);
        let mut best: Option<((u32, u32, u32), u32)> = None;
        // first overlapping gene and "a different gene overlaps too" per `has_end` level, for
        // `drop_ambiguous` (a gene revisited past the full `seen` buffer is still one gene)
        let (mut first, mut amb) = ([None::<u32>; 2], [false; 2]);
        for (i, &bin) in probes.iter().enumerate() {
            if probes[..i].contains(&bin) {
                continue;
            }
            for &g_idx in self.bin_candidates(loc.chrom_id, bin) {
                let gene = &self.genes[g_idx as usize];
                // `--library-strand` (#368): a stranded fragment never counts for an antisense gene.
                if !mark_seen(&mut seen, &mut n_seen, g_idx)
                    || (loc.strand != SpliceStrand::Unknown
                        && gene.strand != SpliceStrand::Unknown
                        && gene.strand != loc.strand)
                {
                    continue;
                }
                let ex = &gene.union_exons;
                let (has_end, ov) = fragment_exon_overlap(ex, loc);
                if ov == 0 {
                    continue;
                }
                let l = has_end as usize;
                amb[l] |= *first[l].get_or_insert(g_idx) != g_idx;
                let key = (has_end, ov, u32::from(ex.len() > 1));
                if best.is_none_or(|(b_key, _)| key > b_key) {
                    best = Some((key, g_idx));
                }
            }
        }
        // Ambiguous = another gene's exons overlap at the winner's level (endpoint vs span only).
        best.filter(|&((has_end, ..), _)| !self.drop_ambiguous || !amb[has_end as usize])
            .map(|(_, idx)| idx)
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

    /// Quantify batch fragment counts, `CPM`, `TPM`, and phased `H1`/`H2` `ASE` across all genes.
    #[must_use]
    pub fn quantify_batch(&self, summary: &AlignBatchSummary) -> Vec<GeneQuantRecord> {
        let mut counts = GeneFragmentCounts::default();
        self.fold_loci(&mut counts, &summary.loci);
        self.quantify_counts(counts, summary)
    }

    /// Fold one chunk of `loci` into `acc`: integer sums, so any chunking gives identical totals.
    pub fn fold_loci(&self, acc: &mut GeneFragmentCounts, loci: &[Option<FragmentLocus>]) {
        acc.fragments += loci.len();
        if self.genes.is_empty() {
            return;
        }
        let (raw, spl) = self.count_fragments_parallel(loci);
        acc.raw.resize(raw.len(), 0);
        acc.spliced.resize(spl.len(), 0);
        acc.raw.iter_mut().zip(raw).for_each(|(a, b)| *a += b);
        acc.spliced.iter_mut().zip(spl).for_each(|(a, b)| *a += b);
        let (sum, cnt) = fld_sums(loci);
        acc.fld = (acc.fld.0 + sum, acc.fld.1 + cnt);
    }

    /// [`Self::quantify_batch`] from pre-folded `counts` (`summary.loci` is not read).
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
        let ase_counts =
            accumulate_combined_ase(self, &summary.jaccard_rows, &summary.variant_calls);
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

    fn count_fragments_parallel(&self, loci: &[Option<FragmentLocus>]) -> (Vec<u32>, Vec<u32>) {
        let n = self.genes.len();
        loci.par_chunks(PAR_LOCI_CHUNK)
            .fold(
                || (vec![0u32; n], vec![0u32; n]),
                |(mut raw, mut spl), chunk| {
                    for loc in chunk.iter().flatten() {
                        if let Some(g_idx) = self.lookup_fragment_gene(loc) {
                            raw[g_idx as usize] += 1;
                            spl[g_idx as usize] += u32::from(loc.is_spliced);
                        }
                    }
                    (raw, spl)
                },
            )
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

/// `(sum, count)` of unspliced `50..=800` bp fragment spans.
fn fld_sums(loci: &[Option<FragmentLocus>]) -> (u64, u64) {
    let (mut sum, mut cnt) = (0u64, 0u64);
    for loc in loci.iter().flatten() {
        let sp = loc.end.saturating_sub(loc.start);
        if !loc.is_spliced && (50..=800).contains(&sp) {
            sum += u64::from(sp);
            cnt += 1;
        }
    }
    (sum, cnt)
}

/// `(has_end, overlap)` of a fragment with union exons `ex`: a spliced or long fragment scores its
/// two `ENDPOINT_PROBE_BP` ends (`has_end = 1`) and falls back to its whole span (`has_end = 0`).
fn fragment_exon_overlap(ex: &[(u32, u32)], loc: &FragmentLocus) -> (u32, u32) {
    let span = loc.end - loc.start;
    if (loc.is_spliced || span > SPLICED_SPAN_THRESHOLD) && span > 2 * ENDPOINT_PROBE_BP {
        let end_ov = exon_overlap(ex, loc.start, loc.start + ENDPOINT_PROBE_BP)
            + exon_overlap(ex, loc.end.saturating_sub(ENDPOINT_PROBE_BP), loc.end);
        if end_ov > 0 {
            return (1, end_ov);
        }
        return (0, exon_overlap(ex, loc.start, loc.end));
    }
    (1, exon_overlap(ex, loc.start, loc.end))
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
    (
        frac,
        exact_beta_binomial_two_sided_p(h1, n, 0.5, DEFAULT_ASE_RHO),
    )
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

#[cfg(test)]
mod tests;
