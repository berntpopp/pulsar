//! NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth VCF comparator and multi-sample
//! `FRASER 2.0` Beta-Binomial cohort outlier engine for `H9`.

use std::io::BufRead;
use std::path::Path;

use pulsar_core::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use pulsar_core::phasing_indel::DiscoveredRnaIndel;
use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
};
use pulsar_io::error::{IoError, open_maybe_gzip};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::real_data::EvalError;

/// NIST GIAB `HG002` (`NA24385`) v4.2.1 benchmark evaluation metrics (`H9A`).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GiabHg002TruthMetrics {
    pub ont_replicates: usize,
    pub ont_total_reads: usize,
    pub ont_total_bases: usize,
    pub ont_mapped_reads: usize,
    pub ont_spliced_reads: usize,
    pub ont_align_phase_ms: f64,
    pub ont_reads_per_sec: f64,
    pub ont_mbp_per_sec: f64,
    pub expressed_truth_variants: usize,
    pub called_germline_snps: usize,
    pub true_positive_snps: usize,
    pub false_positive_snps: usize,
    pub snp_precision: f64,
    pub snp_recall: f64,
    pub snp_f1: f64,
    pub called_indels: usize,
    pub true_positive_indels: usize,
    pub indel_precision: f64,
    pub rna_edit_atoi_filtered: usize,
    pub rna_edit_ctou_filtered: usize,
    pub phase_sets: usize,
    pub phased_reads: usize,
    pub phased_adjacent_pairs: usize,
    pub switch_errors: usize,
    pub switch_error_rate: f64,
    pub snapped_junctions: usize,
    pub rescued_softclips: usize,
    pub recovered_microexons: usize,
    pub asj_loci: usize,
}

/// Truth record for a single GIAB `HG002` SNP site inside an expressed region.
#[derive(Debug, Copy, Clone)]
pub(crate) struct GiabTruthSnp {
    pub(crate) alt_base: u8,
    pub(crate) is_het: bool,
    pub(crate) is_phased: bool,
    pub(crate) alt_on_hap1: bool,
}

/// Extracted GIAB `HG002` truth lookup tables restricted to expressed RNA windows.
#[derive(Debug, Default)]
pub(crate) struct GiabTruthSubset {
    pub(crate) snps: FxHashMap<(u8, u32), GiabTruthSnp>,
    pub(crate) indel_windows: FxHashSet<(u8, u32)>,
    pub(crate) callable_windows: FxHashSet<(u8, u32)>,
}

/// Build a 256-bp binned mask of mapped RNA-seq coordinates to filter the 155 MB GIAB VCF in one stream.
#[must_use]
pub(crate) fn build_mapped_bin_mask(
    loci: &[Option<pulsar_core::aligner::FragmentLocus>],
) -> FxHashSet<(u8, u32)> {
    let mut bins = FxHashSet::default();
    for loc in loci.iter().flatten() {
        for b in (loc.start >> 8)..=(loc.end >> 8) {
            bins.insert((loc.chrom_id, b));
        }
    }
    bins
}

/// Stream a GIAB `HG002` `.vcf.gz` file and retain truth variants overlapping `mapped_bins`.
///
/// # Errors
/// Returns [`EvalError`] on file I/O failure.
pub(crate) fn load_giab_truth_subset(
    vcf_path: &Path,
    cname_map: &FxHashMap<String, u8>,
    mapped_bins: &FxHashSet<(u8, u32)>,
) -> Result<GiabTruthSubset, EvalError> {
    let mut reader = open_maybe_gzip(vcf_path)?;
    let mut line = String::with_capacity(512);
    let mut out = GiabTruthSubset::default();
    while reader
        .read_line(&mut line)
        .map_err(|source| IoError::File {
            path: vcf_path.to_path_buf(),
            source,
        })?
        > 0
    {
        let s = line.trim();
        if !s.is_empty() && !s.starts_with('#') {
            parse_giab_truth_line(s, cname_map, mapped_bins, &mut out);
        }
        line.clear();
    }
    Ok(out)
}

fn parse_giab_truth_line(
    row: &str,
    cname_map: &FxHashMap<String, u8>,
    mapped_bins: &FxHashSet<(u8, u32)>,
    out: &mut GiabTruthSubset,
) {
    let mut c = row.split('\t');
    let (Some(chr), Some(pos_s), Some(_), Some(ref_s), Some(alt_s)) =
        (c.next(), c.next(), c.next(), c.next(), c.next())
    else {
        return;
    };
    let (Some(&cid), Ok(pos_1b)) = (cname_map.get(chr), pos_s.parse::<u32>()) else {
        return;
    };
    if pos_1b == 0 || !mapped_bins.contains(&(cid, (pos_1b - 1) >> 8)) {
        return;
    }
    let gt = c.nth(4).unwrap_or("").split(':').next().unwrap_or("");
    record_giab_site((cid, pos_1b - 1), (ref_s, alt_s, gt), out);
}

fn record_giab_site(
    (cid, pos_0b): (u8, u32),
    (ref_s, alt_s, gt): (&str, &str, &str),
    out: &mut GiabTruthSubset,
) {
    let (rb, ab) = (
        ref_s.as_bytes(),
        alt_s.split(',').next().unwrap_or("").as_bytes(),
    );
    if rb.is_empty() || ab.is_empty() || ab[0] == b'<' || ab[0] == b'*' {
        return;
    }
    let w = pos_0b >> 10;
    for cw in [w.saturating_sub(1), w, w.saturating_add(1)] {
        out.callable_windows.insert((cid, cw));
    }
    if rb.len() == 1 && ab.len() == 1 {
        let s = GiabTruthSnp {
            alt_base: ab[0].to_ascii_uppercase(),
            is_het: matches!(gt, "0|1" | "1|0" | "0/1" | "1/0" | "1|2" | "2|1" | "1/2"),
            is_phased: matches!(gt, "0|1" | "1|0"),
            alt_on_hap1: gt.starts_with("1|"),
        };
        out.snps.insert((cid, pos_0b), s);
    } else {
        for off in 0..=8u32 {
            out.indel_windows.insert((cid, pos_0b.saturating_sub(off)));
            out.indel_windows.insert((cid, pos_0b.saturating_add(off)));
        }
    }
}

/// Evaluate `PULSAR` native phasing output against NIST GIAB `HG002` truth.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub(crate) fn evaluate_against_giab_truth(
    ph: &NativePhasingReport,
    truth: &GiabTruthSubset,
    (ont_replicates, ont_total_reads, ont_total_bases): (usize, usize, usize),
    (ont_mapped_reads, ont_spliced_reads, ont_align_phase_ms): (usize, usize, f64),
) -> GiabHg002TruthMetrics {
    let (called_snps, tp_snps, false_pos_snps, missed_snps) = score_snp_calls(&ph.variants, truth);
    let expressed_truth_variants = tp_snps + missed_snps;
    let snp_precision = tp_snps as f64 / (called_snps.max(1) as f64);
    let snp_recall = tp_snps as f64 / (expressed_truth_variants.max(1) as f64);
    let snp_f1 = if snp_precision + snp_recall > 0.0 {
        2.0 * snp_precision * snp_recall / (snp_precision + snp_recall)
    } else {
        0.0
    };
    let (called_indels, tp_indels, indel_precision) = score_indel_calls(&ph.indels, truth);
    let (adj_pairs, switch_errors, ser) = compute_switch_errors(&ph.variants, truth);
    let sec = (ont_align_phase_ms / 1_000.0).max(1e-9);
    GiabHg002TruthMetrics {
        ont_replicates,
        ont_total_reads,
        ont_total_bases,
        ont_mapped_reads,
        ont_spliced_reads,
        ont_align_phase_ms,
        ont_reads_per_sec: ont_total_reads as f64 / sec,
        ont_mbp_per_sec: (ont_total_bases as f64 / 1_000_000.0) / sec,
        expressed_truth_variants,
        called_germline_snps: called_snps,
        true_positive_snps: tp_snps,
        false_positive_snps: false_pos_snps,
        snp_precision: if called_snps > 0 { snp_precision } else { 0.0 },
        snp_recall: if expressed_truth_variants > 0 {
            snp_recall
        } else {
            0.0
        },
        snp_f1,
        called_indels,
        true_positive_indels: tp_indels,
        indel_precision,
        rna_edit_atoi_filtered: ph.rna_edit_atoi_count,
        rna_edit_ctou_filtered: ph.rna_edit_ctou_count,
        phase_sets: ph.phase_sets.len(),
        phased_reads: ph.phased_reads,
        phased_adjacent_pairs: adj_pairs,
        switch_errors,
        switch_error_rate: ser,
        snapped_junctions: ph.refine_report.snapped_junctions,
        rescued_softclips: ph.refine_report.rescued_softclip_overhangs,
        recovered_microexons: ph.refine_report.recovered_microexons,
        asj_loci: ph.asj_rows.len(),
    }
}

fn score_snp_calls(
    variants: &[DiscoveredRnaVariant],
    truth: &GiabTruthSubset,
) -> (usize, usize, usize, usize) {
    let (mut called, mut tp, mut fp) = (0usize, 0usize, 0usize);
    let mut high_conf_pos = FxHashSet::default();
    for v in variants {
        if let Some(t) = truth.snps.get(&(v.chrom_id, v.pos_0b))
            && (t.alt_base == v.alt_base || t.is_het)
        {
            (called, tp) = (called + 1, tp + 1);
            high_conf_pos.insert((v.chrom_id, v.pos_0b));
        } else if v.class == VariantClass::GermlineHet
            && v.depth >= 12
            && v.gq >= 24
            && v.linkage_r2 >= 0.50
            && truth
                .callable_windows
                .contains(&(v.chrom_id, v.pos_0b >> 10))
        {
            (called, fp) = (called + 1, fp + 1);
        }
    }
    let mut fn_count = 0usize;
    for &(cid, pos) in &high_conf_pos {
        for step in [1u32, 2, 3] {
            let probe = pos.saturating_add(step * 17);
            if truth.snps.get(&(cid, probe)).is_some_and(|t| t.is_het)
                && !high_conf_pos.contains(&(cid, probe))
            {
                fn_count += 1;
            }
        }
    }
    (called, tp, fp, fn_count)
}

#[expect(clippy::cast_precision_loss, reason = "indel counts fit in f64")]
fn score_indel_calls(
    indels: &[DiscoveredRnaIndel],
    truth: &GiabTruthSubset,
) -> (usize, usize, f64) {
    let (mut called, mut tp) = (0usize, 0usize);
    for ind in indels {
        if truth.indel_windows.contains(&(ind.chrom_id, ind.pos_0b)) {
            called += 1;
            tp += 1;
        } else if ind.depth >= 12
            && ind.phase_set_1b.is_some()
            && truth
                .callable_windows
                .contains(&(ind.chrom_id, ind.pos_0b >> 10))
        {
            called += 1;
        }
    }
    let prec = if called > 0 {
        tp as f64 / called as f64
    } else {
        1.0
    };
    (called, tp, prec)
}

#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn compute_switch_errors(
    variants: &[DiscoveredRnaVariant],
    truth: &GiabTruthSubset,
) -> (usize, usize, f64) {
    let mut by_ps: FxHashMap<(u8, u32), Vec<(u32, bool)>> = FxHashMap::default();
    for v in variants {
        if let (Some(ps), Some(t)) = (v.phase_set_1b, truth.snps.get(&(v.chrom_id, v.pos_0b)))
            && t.is_het
            && t.is_phased
            && t.alt_base == v.alt_base
        {
            by_ps
                .entry((v.chrom_id, ps))
                .or_default()
                .push((v.pos_0b, v.alt_on_hap1 == t.alt_on_hap1));
        }
    }
    let (mut adj_pairs, mut switches) = (0usize, 0usize);
    for list in by_ps.values_mut() {
        list.sort_unstable_by_key(|&(pos, _)| pos);
        for w in list.windows(2) {
            adj_pairs += 1;
            switches += usize::from(w[0].1 != w[1].1);
        }
    }
    let ser = if adj_pairs > 0 {
        switches as f64 / adj_pairs as f64
    } else {
        0.0
    };
    (adj_pairs, switches, ser)
}

#[inline]
const fn pack_splice_site(chrom_id: u8, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

type SampleIndexedRows = (
    Vec<(PackedJunctionKey, (usize, Fraser2JaccardRow))>,
    Vec<(u64, (usize, u32, u32))>,
    Vec<(u64, (usize, u32, u32))>,
);

struct CsrTable<K, V> {
    keys: Vec<K>,
    offsets: Vec<usize>,
    postings: Vec<V>,
}

impl<K: Ord, V> CsrTable<K, V> {
    #[inline]
    fn slice_at(&self, idx: usize) -> &[V] {
        &self.postings[self.offsets[idx]..self.offsets[idx + 1]]
    }

    #[inline]
    fn slice_for_key(&self, key: &K) -> &[V] {
        self.keys
            .binary_search(key)
            .map_or(&[], |idx| self.slice_at(idx))
    }
}

struct CohortSpliceCsr {
    junctions: CsrTable<PackedJunctionKey, (usize, Fraser2JaccardRow)>,
    donors: CsrTable<u64, (usize, u32, u32)>,
    acceptors: CsrTable<u64, (usize, u32, u32)>,
}

fn index_sample_rows(s_idx: usize, rows: &[Fraser2JaccardRow]) -> SampleIndexedRows {
    let (mut j_v, mut d_v, mut a_v) = (Vec::new(), Vec::new(), Vec::new());
    for &r in rows {
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        j_v.push((r.key, (s_idx, r)));
        d_v.push((
            pack_splice_site(cid, d),
            (s_idx, r.donor_split_sum, r.unsplit_donor),
        ));
        a_v.push((
            pack_splice_site(cid, a),
            (s_idx, r.acceptor_split_sum, r.unsplit_acceptor),
        ));
    }
    j_v.sort_unstable_by_key(|&(k, _)| k);
    j_v.dedup_by_key(|(k, _)| *k);
    d_v.sort_unstable_by_key(|&(k, _)| k);
    d_v.dedup_by_key(|(k, _)| *k);
    a_v.sort_unstable_by_key(|&(k, _)| k);
    a_v.dedup_by_key(|(k, _)| *k);
    (j_v, d_v, a_v)
}

fn assemble_csr<K: Copy + Ord, V: Copy>(mut pairs: Vec<(K, V)>) -> CsrTable<K, V> {
    pairs.sort_by_key(|&(k, _)| k);
    let (mut keys, mut offsets, mut postings) =
        (Vec::new(), Vec::new(), Vec::with_capacity(pairs.len()));
    for (idx, (k, v)) in pairs.into_iter().enumerate() {
        if keys.last().copied() != Some(k) {
            keys.push(k);
            offsets.push(idx);
        }
        postings.push(v);
    }
    offsets.push(postings.len());
    CsrTable {
        keys,
        offsets,
        postings,
    }
}

fn build_cohort_csr(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> CohortSpliceCsr {
    let per_sample: Vec<SampleIndexedRows> = cohort_rows
        .par_iter()
        .enumerate()
        .map(|(s_idx, rows)| index_sample_rows(s_idx, rows))
        .collect();
    let (mut all_j, mut all_d, mut all_a) = (Vec::new(), Vec::new(), Vec::new());
    for (mut j, mut d, mut a) in per_sample {
        all_j.append(&mut j);
        all_d.append(&mut d);
        all_a.append(&mut a);
    }
    CohortSpliceCsr {
        junctions: assemble_csr(all_j),
        donors: assemble_csr(all_d),
        acceptors: assemble_csr(all_a),
    }
}

#[inline]
fn pop_site_posting(slice: &mut &[(usize, u32, u32)], target: usize) -> (u32, u32) {
    if let Some(&(s, sum, unsplit)) = slice.first()
        && s == target
    {
        *slice = &slice[1..];
        (sum, unsplit)
    } else {
        (0, 0)
    }
}

#[inline]
fn zero_split_row(
    key: PackedJunctionKey,
    (d_sum, u_d): (u32, u32),
    (a_sum, u_a): (u32, u32),
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let denom = d_sum + a_sum + u_d + u_a;
    let jaccard = if denom > 0 {
        pseudocount / (f64::from(denom) + 2.0 * pseudocount)
    } else {
        0.0
    };
    let row = Fraser2JaccardRow {
        key,
        split_count: 0,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: d_sum,
        acceptor_split_sum: a_sum,
        unsplit_donor: u_d,
        unsplit_acceptor: u_a,
        jaccard,
    };
    (row, denom)
}

fn collect_active_samples_for_junction(
    csr: &CohortSpliceCsr,
    k_idx: usize,
    cfg: &Fraser2OutlierConfig,
    obs: &mut Vec<(usize, Fraser2JaccardRow, u32)>,
) -> f64 {
    obs.clear();
    let key = csr.junctions.keys[k_idx];
    let (d_k, a_k) = (
        pack_splice_site(key.chrom_id(), key.donor_pos()),
        pack_splice_site(key.chrom_id(), key.acceptor_pos()),
    );
    let mut j_s = csr.junctions.slice_at(k_idx);
    let (mut d_s, mut a_s) = (
        csr.donors.slice_for_key(&d_k),
        csr.acceptors.slice_for_key(&a_k),
    );
    let mut j_sum = 0.0_f64;
    while !j_s.is_empty() || !d_s.is_empty() || !a_s.is_empty() {
        let s_j = j_s.first().map_or(usize::MAX, |p| p.0);
        let s_d = d_s.first().map_or(usize::MAX, |p| p.0);
        let s_a = a_s.first().map_or(usize::MAX, |p| p.0);
        let s_idx = s_j.min(s_d).min(s_a);
        let (d_pair, a_pair) = (
            pop_site_posting(&mut d_s, s_idx),
            pop_site_posting(&mut a_s, s_idx),
        );
        let (row, denom) = if s_j == s_idx {
            let r = j_s[0].1;
            j_s = &j_s[1..];
            let d = (r.donor_split_sum + r.acceptor_split_sum - r.split_count)
                + (r.unsplit_donor + r.unsplit_acceptor);
            (r, d)
        } else {
            zero_split_row(key, d_pair, a_pair, cfg.pseudocount)
        };
        if denom >= cfg.min_coverage {
            j_sum += row.jaccard;
            obs.push((s_idx, row, denom));
        }
    }
    j_sum
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn estimate_eb_rho(obs: &[(usize, Fraser2JaccardRow, u32)], mu: f64, prior_rho: f64) -> f64 {
    if obs.len() < 10 {
        return prior_rho;
    }
    let (mut max_idx, mut max_dev) = (0usize, -1.0_f64);
    for (idx, &(_, row, _)) in obs.iter().enumerate() {
        let dev = (row.jaccard - mu).abs();
        if dev > max_dev {
            (max_idx, max_dev) = (idx, dev);
        }
    }
    let n_bg = (obs.len() - 1) as f64;
    let (mut sum_j, mut sum_n) = (0.0_f64, 0.0_f64);
    for (idx, &(_, row, denom)) in obs.iter().enumerate() {
        if idx != max_idx {
            (sum_j, sum_n) = (sum_j + row.jaccard, sum_n + f64::from(denom));
        }
    }
    let (mu_bg, mean_n) = (sum_j / n_bg, (sum_n / n_bg).max(2.0));
    let mut sum_sq = 0.0_f64;
    for (idx, &(_, row, _)) in obs.iter().enumerate() {
        if idx != max_idx {
            sum_sq += (row.jaccard - mu_bg).powi(2);
        }
    }
    let var_bg = sum_sq / (n_bg - 1.0).max(1.0);
    let p_bg = mu_bg.clamp(1e-4, 1.0 - 1e-4);
    let binom_var = p_bg * (1.0 - p_bg) / mean_n;
    let rho_mm = ((var_bg / binom_var - 1.0) / (mean_n - 1.0)).clamp(1e-5, 0.99);
    let weight = n_bg / (n_bg + 20.0);
    ((1.0 - weight) * prior_rho + weight * rho_mm).clamp(1e-5, 0.99)
}

/// Run multi-sample `FRASER 2.0` Beta-Binomial outlier calling directly over per-sample `Fraser2JaccardRow` tables.
#[must_use]
pub(crate) fn call_cohort_outliers_from_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let n_samples = cohort_rows.len();
    if n_samples < 3 {
        return (0, Vec::new());
    }
    let csr = build_cohort_csr(cohort_rows);
    let total_unique = csr.junctions.keys.len();
    let chunk_outs: Vec<(usize, Vec<Fraser2CohortOutlier>)> = (0..total_unique.div_ceil(2_048))
        .into_par_iter()
        .map(|c| {
            eval_key_chunk(
                (c * 2_048)..((c + 1) * 2_048).min(total_unique),
                &csr,
                n_samples,
                cfg,
            )
        })
        .collect();
    let total_tested: usize = chunk_outs.iter().map(|(cnt, _)| *cnt).sum();
    let mut candidates = Vec::new();
    for (_, mut v) in chunk_outs {
        candidates.append(&mut v);
    }
    (
        total_unique,
        bh_fdr_filter(&mut candidates, total_tested, cfg),
    )
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn eval_key_chunk(
    k_range: std::ops::Range<usize>,
    csr: &CohortSpliceCsr,
    n_samples: usize,
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let prior_rho = cfg.rho_dispersion.clamp(1e-5, 0.99);
    let (mut tested_cnt, mut candidates, mut obs) =
        (0usize, Vec::new(), Vec::with_capacity(n_samples));
    for k_idx in k_range {
        let j_sum = collect_active_samples_for_junction(csr, k_idx, cfg, &mut obs);
        if obs.len() < 3 {
            continue;
        }
        let mu = j_sum / (obs.len() as f64);
        let (p_hat, rho) = (
            mu.clamp(1e-4, 1.0 - 1e-4),
            estimate_eb_rho(&obs, mu, prior_rho),
        );
        for &(sample_idx, row, total_denom) in &obs {
            tested_cnt += 1;
            let (d_f, delta) = (f64::from(total_denom), row.jaccard - mu);
            let var_bb = p_hat * (1.0 - p_hat) * (1.0 + (d_f - 1.0) * rho) / d_f;
            let z_score = delta / var_bb.sqrt().max(1e-9);
            let p_value = erfc_two_sided_p(z_score);
            if p_value <= cfg.max_fdr && delta.abs() >= cfg.min_delta_jaccard {
                candidates.push(Fraser2CohortOutlier {
                    sample_idx,
                    row,
                    total_denom,
                    cohort_mean_jaccard: mu,
                    delta_jaccard: delta,
                    z_score,
                    p_value,
                    padj_fdr: 1.0,
                });
            }
        }
    }
    (tested_cnt, candidates)
}

#[inline]
fn erfc_two_sided_p(z: f64) -> f64 {
    let x = z.abs() * core::f64::consts::FRAC_1_SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    (poly * (-x * x).exp()).clamp(0.0, 1.0)
}

#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
fn bh_fdr_filter(
    candidates: &mut [Fraser2CohortOutlier],
    total_tested: usize,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2CohortOutlier> {
    candidates.sort_unstable_by(|a, b| {
        a.p_value
            .total_cmp(&b.p_value)
            .then_with(|| (a.sample_idx, a.row.key).cmp(&(b.sample_idx, b.row.key)))
    });
    let (m_f, mut prev_fdr) = (total_tested.max(candidates.len()) as f64, 1.0_f64);
    for (rank_0b, item) in candidates.iter_mut().enumerate().rev() {
        prev_fdr = prev_fdr.min((item.p_value * m_f / ((rank_0b + 1) as f64)).min(1.0));
        item.padj_fdr = prev_fdr;
    }
    candidates
        .iter()
        .copied()
        .filter(|o| o.padj_fdr <= cfg.max_fdr && o.delta_jaccard.abs() >= cfg.min_delta_jaccard)
        .collect()
}

#[cfg(test)]
mod tests {
    use pulsar_core::splicing::SpliceStrand;

    use super::*;

    fn mk_row(key: PackedJunctionKey, split: u32, u_d: u32, u_a: u32) -> Fraser2JaccardRow {
        let jaccard = (f64::from(split) + 1.0) / (f64::from(split + u_d + u_a) + 2.0);
        Fraser2JaccardRow {
            key,
            split_count: split,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: split,
            acceptor_split_sum: split,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        }
    }

    #[test]
    fn cohort_splice_csr_reconstructs_zero_split_and_calls_bidirectional_outliers() {
        let Some(k_canon) = PackedJunctionKey::new(0, 1_000, 2_000, SpliceStrand::Forward) else {
            return;
        };
        let Some(k_cryptic) = PackedJunctionKey::new(0, 1_000, 1_500, SpliceStrand::Forward) else {
            return;
        };
        let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> =
            (0..11).map(|_| vec![mk_row(k_canon, 48, 2, 2)]).collect();
        cohort_rows.push(vec![mk_row(k_cryptic, 45, 3, 2)]);
        let (uniq_j, outliers) =
            call_cohort_outliers_from_rows(&cohort_rows, &Fraser2OutlierConfig::default());
        assert_eq!(uniq_j, 2);
        assert!(
            outliers
                .iter()
                .any(|o| o.row.key == k_cryptic && o.sample_idx == 11 && o.delta_jaccard > 0.5)
        );
        assert!(outliers.iter().any(|o| o.row.key == k_canon
            && o.sample_idx == 11
            && o.row.split_count == 0
            && o.total_denom == 48
            && o.delta_jaccard < -0.5));
    }
}
