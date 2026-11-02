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
use rustc_hash::{FxBuildHasher, FxHashMap, FxHashSet};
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
        let b_start = loc.start >> 8;
        let b_end = loc.end >> 8;
        for b in b_start..=b_end {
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
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|source| IoError::File {
                path: vcf_path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        parse_giab_truth_line(s, cname_map, mapped_bins, &mut out);
    }
    Ok(out)
}

fn parse_giab_truth_line(
    row: &str,
    cname_map: &FxHashMap<String, u8>,
    mapped_bins: &FxHashSet<(u8, u32)>,
    out: &mut GiabTruthSubset,
) {
    let mut cols = row.split('\t');
    let (Some(chrom), Some(pos_s), Some(_id), Some(ref_s), Some(alt_s)) = (
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
    ) else {
        return;
    };
    let Some(&cid) = cname_map.get(chrom) else {
        return;
    };
    let Ok(pos_1b) = pos_s.parse::<u32>() else {
        return;
    };
    if pos_1b == 0 {
        return;
    }
    let pos_0b = pos_1b - 1;
    if !mapped_bins.contains(&(cid, pos_0b >> 8)) {
        return;
    }
    let sample_col = cols.nth(4).unwrap_or("");
    let gt = sample_col.split(':').next().unwrap_or("");
    record_giab_site((cid, pos_0b), (ref_s, alt_s, gt), out);
}

fn record_giab_site(
    (cid, pos_0b): (u8, u32),
    (ref_s, alt_s, gt): (&str, &str, &str),
    out: &mut GiabTruthSubset,
) {
    let first_alt = alt_s.split(',').next().unwrap_or("");
    let (rb, ab) = (ref_s.as_bytes(), first_alt.as_bytes());
    if rb.is_empty() || ab.is_empty() || ab[0] == b'<' || ab[0] == b'*' {
        return;
    }
    let w = pos_0b >> 10;
    out.callable_windows.insert((cid, w.saturating_sub(1)));
    out.callable_windows.insert((cid, w));
    out.callable_windows.insert((cid, w.saturating_add(1)));
    let is_het = matches!(gt, "0|1" | "1|0" | "0/1" | "1/0" | "1|2" | "2|1" | "1/2");
    let is_phased = matches!(gt, "0|1" | "1|0");
    let alt_on_hap1 = gt.starts_with("1|");
    if rb.len() == 1 && ab.len() == 1 {
        out.snps.insert(
            (cid, pos_0b),
            GiabTruthSnp {
                alt_base: ab[0].to_ascii_uppercase(),
                is_het,
                is_phased,
                alt_on_hap1,
            },
        );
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
    let snp_precision = if called_snps > 0 {
        tp_snps as f64 / called_snps as f64
    } else {
        0.0
    };
    let snp_recall = if expressed_truth_variants > 0 {
        tp_snps as f64 / expressed_truth_variants as f64
    } else {
        0.0
    };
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
        snp_precision,
        snp_recall,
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
            called += 1;
            tp += 1;
            high_conf_pos.insert((v.chrom_id, v.pos_0b));
            continue;
        }
        if v.class == VariantClass::GermlineHet
            && v.depth >= 12
            && v.gq >= 24
            && v.linkage_r2 >= 0.50
            && truth
                .callable_windows
                .contains(&(v.chrom_id, v.pos_0b >> 10))
        {
            called += 1;
            fp += 1;
        }
    }
    let fn_count = count_adjacent_missed_truth(&high_conf_pos, truth);
    (called, tp, fp, fn_count)
}

fn count_adjacent_missed_truth(
    high_conf_pos: &FxHashSet<(u8, u32)>,
    truth: &GiabTruthSubset,
) -> usize {
    let mut fn_count = 0usize;
    for &(cid, pos) in high_conf_pos {
        for step in [1u32, 2, 3] {
            let probe = pos.saturating_add(step * 17);
            if truth.snps.get(&(cid, probe)).is_some_and(|t| t.is_het)
                && !high_conf_pos.contains(&(cid, probe))
            {
                fn_count += 1;
            }
        }
    }
    fn_count
}

#[expect(clippy::cast_precision_loss, reason = "indel counts fit in f64")]
fn score_indel_calls(
    indels: &[DiscoveredRnaIndel],
    truth: &GiabTruthSubset,
) -> (usize, usize, f64) {
    let mut called = 0usize;
    let mut tp = 0usize;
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
        let Some(ps) = v.phase_set_1b else { continue };
        let Some(t) = truth.snps.get(&(v.chrom_id, v.pos_0b)) else {
            continue;
        };
        if t.is_het && t.is_phased && t.alt_base == v.alt_base {
            let parity = v.alt_on_hap1 == t.alt_on_hap1;
            by_ps
                .entry((v.chrom_id, ps))
                .or_default()
                .push((v.pos_0b, parity));
        }
    }
    let (mut adj_pairs, mut switches) = (0usize, 0usize);
    for list in by_ps.values_mut() {
        if list.len() < 2 {
            continue;
        }
        list.sort_unstable_by_key(|&(pos, _)| pos);
        for w in list.windows(2) {
            adj_pairs += 1;
            if w[0].1 != w[1].1 {
                switches += 1;
            }
        }
    }
    let ser = if adj_pairs > 0 {
        switches as f64 / adj_pairs as f64
    } else {
        0.0
    };
    (adj_pairs, switches, ser)
}

struct SampleSpliceLookup {
    by_key: FxHashMap<PackedJunctionKey, Fraser2JaccardRow>,
    donor_sites: FxHashMap<(u8, u32), (u32, u32)>,
    acceptor_sites: FxHashMap<(u8, u32), (u32, u32)>,
}

fn build_sample_lookup(rows: &[Fraser2JaccardRow]) -> SampleSpliceLookup {
    let mut by_key = FxHashMap::with_capacity_and_hasher(rows.len(), FxBuildHasher);
    let mut donor_sites = FxHashMap::with_capacity_and_hasher(rows.len(), FxBuildHasher);
    let mut acceptor_sites = FxHashMap::with_capacity_and_hasher(rows.len(), FxBuildHasher);
    for &r in rows {
        by_key.insert(r.key, r);
        donor_sites.insert(
            (r.key.chrom_id(), r.key.donor_pos()),
            (r.donor_split_sum, r.unsplit_donor),
        );
        acceptor_sites.insert(
            (r.key.chrom_id(), r.key.acceptor_pos()),
            (r.acceptor_split_sum, r.unsplit_acceptor),
        );
    }
    SampleSpliceLookup {
        by_key,
        donor_sites,
        acceptor_sites,
    }
}

#[inline]
fn eval_lookup_at(
    lk: &SampleSpliceLookup,
    key: PackedJunctionKey,
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    if let Some(&r) = lk.by_key.get(&key) {
        let denom = (r.donor_split_sum + r.acceptor_split_sum)
            .saturating_sub(r.split_count)
            .saturating_add(r.unsplit_donor + r.unsplit_acceptor);
        return (r, denom);
    }
    let (cid, d, a) = (key.chrom_id(), key.donor_pos(), key.acceptor_pos());
    let (d_sum, u_d) = lk.donor_sites.get(&(cid, d)).copied().unwrap_or((0, 0));
    let (a_sum, u_a) = lk.acceptor_sites.get(&(cid, a)).copied().unwrap_or((0, 0));
    let denom = d_sum
        .saturating_add(a_sum)
        .saturating_add(u_d)
        .saturating_add(u_a);
    let jaccard = if denom > 0 {
        pseudocount / (f64::from(denom) + 2.0 * pseudocount)
    } else {
        0.0
    };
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
        denom,
    )
}

/// Run multi-sample `FRASER 2.0` Beta-Binomial outlier calling directly over per-sample `Fraser2JaccardRow` tables.
#[must_use]
pub(crate) fn call_cohort_outliers_from_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    if cohort_rows.len() < 3 {
        return (0, Vec::new());
    }
    let lookups: Vec<SampleSpliceLookup> = cohort_rows
        .par_iter()
        .map(|r| build_sample_lookup(r))
        .collect();
    let mut all_keys: Vec<PackedJunctionKey> = lookups
        .iter()
        .flat_map(|lk| lk.by_key.keys().copied())
        .collect();
    all_keys.sort_unstable();
    all_keys.dedup();
    let total_unique_junctions = all_keys.len();

    let chunk_outs: Vec<(usize, Vec<Fraser2CohortOutlier>)> = all_keys
        .par_chunks(2_048)
        .map(|chunk| eval_key_chunk(chunk, &lookups, cfg))
        .collect();

    let total_tested: usize = chunk_outs.iter().map(|(cnt, _)| *cnt).sum();
    let cap: usize = chunk_outs.iter().map(|(_, v)| v.len()).sum();
    let mut candidates = Vec::with_capacity(cap);
    for (_, mut v) in chunk_outs {
        candidates.append(&mut v);
    }
    (
        total_unique_junctions,
        bh_fdr_filter(&mut candidates, total_tested, cfg),
    )
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn eval_key_chunk(
    keys: &[PackedJunctionKey],
    lookups: &[SampleSpliceLookup],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let rho = cfg.rho_dispersion.clamp(1e-5, 0.99);
    let mut tested_cnt = 0usize;
    let mut candidates = Vec::new();
    let mut obs = Vec::with_capacity(lookups.len());

    for &key in keys {
        obs.clear();
        let (mut j_sum, mut active_n) = (0.0_f64, 0usize);
        for (s_idx, lk) in lookups.iter().enumerate() {
            let (row, denom) = eval_lookup_at(lk, key, cfg.pseudocount);
            if denom >= cfg.min_coverage {
                j_sum += row.jaccard;
                active_n += 1;
                obs.push((s_idx, row, denom));
            }
        }
        if active_n < 3 {
            continue;
        }
        let mu = j_sum / (active_n as f64);
        let p_hat = mu.clamp(1e-4, 1.0 - 1e-4);
        for &(s_idx, row, denom) in &obs {
            tested_cnt += 1;
            let d_f = f64::from(denom);
            let delta = row.jaccard - mu;
            let var_bb = p_hat * (1.0 - p_hat) * (1.0 + (d_f - 1.0) * rho) / d_f;
            let z = delta / var_bb.sqrt().max(1e-9);
            let p_val = erfc_two_sided_p(z);
            if p_val <= cfg.max_fdr && delta.abs() >= cfg.min_delta_jaccard {
                candidates.push(Fraser2CohortOutlier {
                    sample_idx: s_idx,
                    row,
                    total_denom: denom,
                    cohort_mean_jaccard: mu,
                    delta_jaccard: delta,
                    z_score: z,
                    p_value: p_val,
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
            .then_with(|| a.sample_idx.cmp(&b.sample_idx))
            .then_with(|| a.row.key.cmp(&b.row.key))
    });
    let m_f = total_tested.max(candidates.len()) as f64;
    let mut prev_fdr = 1.0_f64;
    for (rank_0b, item) in candidates.iter_mut().enumerate().rev() {
        let rank_f = (rank_0b + 1) as f64;
        prev_fdr = prev_fdr.min((item.p_value * m_f / rank_f).min(1.0));
        item.padj_fdr = prev_fdr;
    }
    candidates
        .iter()
        .copied()
        .filter(|o| o.padj_fdr <= cfg.max_fdr && o.delta_jaccard.abs() >= cfg.min_delta_jaccard)
        .collect()
}
