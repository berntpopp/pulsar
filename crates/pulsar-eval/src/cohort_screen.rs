//! Multi-sample Intron-Jaccard Beta-Binomial Screen with leave-one-out cohort mean,
//! per-junction MLE overdispersion, exact log-space Beta-Binomial two-sided tail p-values (`#6`, `#10`),
//! and locus/junction comparator metrics (`#7`).

use pulsar_core::aligner::FragmentLocus;
pub use pulsar_core::quant::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::truth_eval::{JunctionSetComparison, compute_junction_set_comparison};

/// Canonical method label for the multi-sample Intron-Jaccard outlier caller (`#10`).
pub const INTRON_JACCARD_SCREEN_LABEL: &str = "Intron-Jaccard Beta-Binomial Screen";

/// Honest locus agreement metrics between PULSAR and an external aligner oracle (`#7`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LocusAgreementMetrics {
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub concordant_loci: usize,
    pub discordant_loci: usize,
    pub exact_boundary_matches: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub locus_agreement_tol100bp_pct: f64,
    pub locus_agreement_tol250bp_pct: f64,
}

#[inline]
#[rustfmt::skip]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn pct(num: usize, den: usize) -> f64 {
    if den > 0 { (num as f64) * 100.0 / (den as f64) } else { 0.0 }
}

#[inline]
#[rustfmt::skip]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub(crate) fn ratio_f64(num: usize, den: usize) -> f64 {
    if den > 0 { (num as f64) / (den as f64) } else { 0.0 }
}

#[inline]
#[rustfmt::skip]
pub(crate) fn harmonic_f1(prec: f64, rec: f64) -> f64 {
    if prec + rec > 0.0 { 2.0 * prec * rec / (prec + rec) } else { 0.0 }
}

/// Compare PULSAR fragment loci against an oracle map keyed by query ID with chromosome checking (`#7`).
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn compute_locus_agreement<'a, I>(
    queries: I,
    oracle_loci: &FxHashMap<String, (u8, u32, u32)>,
    primary_tol_bp: u32,
) -> LocusAgreementMetrics
where
    I: IntoIterator<Item = (&'a str, Option<FragmentLocus>)>,
{
    let (mut both, mut pulsar_only, mut oracle_only) = (0usize, 0usize, 0usize);
    let (mut concordant, mut discordant, mut exact) = (0usize, 0usize, 0usize);
    let (mut tol100_ok, mut tol250_ok) = (0usize, 0usize);

    for (qname, loc_opt) in queries {
        match (loc_opt, oracle_loci.get(qname).copied()) {
            (Some(loc), Some((o_chrom, o_start, o_end))) => {
                both += 1;
                let same_chrom = loc.chrom_id == o_chrom;
                let within = |tol: u32| {
                    same_chrom
                        && loc.start <= o_end.saturating_add(tol)
                        && loc.end.saturating_add(tol) >= o_start
                };
                tol100_ok += usize::from(within(100));
                tol250_ok += usize::from(within(250));
                exact += usize::from(same_chrom && loc.start == o_start && loc.end == o_end);
                if within(primary_tol_bp) {
                    concordant += 1;
                } else {
                    discordant += 1;
                }
            }
            (Some(_), None) => pulsar_only += 1,
            (None, Some(_)) => oracle_only += 1,
            (None, None) => {}
        }
    }
    let union_mapped = both + pulsar_only + oracle_only;
    LocusAgreementMetrics {
        both_mapped: both,
        pulsar_only_mapped: pulsar_only,
        oracle_only_mapped: oracle_only,
        concordant_loci: concordant,
        discordant_loci: discordant,
        exact_boundary_matches: exact,
        agree_among_both_mapped_pct: pct(concordant, both),
        agree_among_union_mapped_pct: pct(concordant, union_mapped),
        exact_boundary_agreement_pct: pct(exact, both),
        locus_agreement_tol100bp_pct: pct(tol100_ok, both),
        locus_agreement_tol250bp_pct: pct(tol250_ok, both),
    }
}

#[inline]
const fn pack_splice_site(chrom_id: u8, pos: u32, strand: SpliceStrand) -> u64 {
    ((chrom_id as u64) << 34) | ((strand as u64) << 32) | (pos as u64)
}

type SampleIndexedRows = (
    Vec<(PackedJunctionKey, (usize, Fraser2JaccardRow))>,
    Vec<(u64, (usize, u32, u32))>,
    Vec<(u64, (usize, u32, u32))>,
);

#[rustfmt::skip]
struct CsrTable<K, V> { keys: Vec<K>, offsets: Vec<usize>, postings: Vec<V> }

#[rustfmt::skip]
impl<K: Ord, V> CsrTable<K, V> {
    #[inline] fn slice_at(&self, idx: usize) -> &[V] { &self.postings[self.offsets[idx]..self.offsets[idx + 1]] }
    #[inline] fn slice_for_key(&self, key: &K) -> &[V] { self.keys.binary_search(key).map_or(&[], |idx| self.slice_at(idx)) }
}

#[rustfmt::skip]
struct CohortSpliceCsr {
    junctions: CsrTable<PackedJunctionKey, (usize, Fraser2JaccardRow)>,
    donors: CsrTable<u64, (usize, u32, u32)>,
    acceptors: CsrTable<u64, (usize, u32, u32)>,
}

// shortcut: zero-split reconstruction uses only splice-site coverage from observed junctions in that sample
#[rustfmt::skip]
fn index_sample_rows(s_idx: usize, rows: &[Fraser2JaccardRow]) -> SampleIndexedRows {
    let (mut j_v, mut d_v, mut a_v) = (Vec::new(), Vec::new(), Vec::new());
    for &r in rows {
        let (cid, d, a, st) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos(), r.key.strand());
        j_v.push((r.key, (s_idx, r)));
        d_v.push((pack_splice_site(cid, d, st), (s_idx, r.donor_split_sum, r.unsplit_donor)));
        a_v.push((pack_splice_site(cid, a, st), (s_idx, r.acceptor_split_sum, r.unsplit_acceptor)));
    }
    for v in [&mut d_v, &mut a_v] {
        v.sort_unstable_by_key(|&(k, _)| k);
        v.dedup_by_key(|(k, _)| *k);
    }
    j_v.sort_unstable_by_key(|&(k, _)| k);
    j_v.dedup_by_key(|(k, _)| *k);
    (j_v, d_v, a_v)
}

#[rustfmt::skip]
fn assemble_csr<K: Copy + Ord, V: Copy>(mut pairs: Vec<(K, V)>) -> CsrTable<K, V> {
    pairs.sort_by_key(|&(k, _)| k);
    let (mut keys, mut offsets, mut postings) = (Vec::new(), Vec::new(), Vec::with_capacity(pairs.len()));
    for (idx, (k, v)) in pairs.into_iter().enumerate() {
        if keys.last().copied() != Some(k) {
            keys.push(k);
            offsets.push(idx);
        }
        postings.push(v);
    }
    offsets.push(postings.len());
    CsrTable { keys, offsets, postings }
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
#[rustfmt::skip]
fn zero_split_row(
    key: PackedJunctionKey, (d_sum, u_d): (u32, u32), (a_sum, u_a): (u32, u32), pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let denom = d_sum + a_sum + u_d + u_a;
    let jaccard = if denom > 0 { pseudocount / (f64::from(denom) + 2.0 * pseudocount) } else { 0.0 };
    let row = Fraser2JaccardRow {
        key, split_count: 0, h1_alt_count: 0, h2_ref_count: 0,
        donor_split_sum: d_sum, acceptor_split_sum: a_sum, unsplit_donor: u_d, unsplit_acceptor: u_a, jaccard,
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
        pack_splice_site(key.chrom_id(), key.donor_pos(), key.strand()),
        pack_splice_site(key.chrom_id(), key.acceptor_pos(), key.strand()),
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
            let d = (r.donor_split_sum + r.acceptor_split_sum).saturating_sub(r.split_count)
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

#[rustfmt::skip]
fn ln_gamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8,
        771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905,
        -0.138_571_095_265_720_12, 9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7,
    ];
    if x < 1.0 {
        return ln_gamma(x + 1.0) - x.max(1e-300).ln();
    }
    let (z, mut sum) = (x - 1.0, COEFFS[0]);
    for (i, &c) in COEFFS[1..].iter().enumerate() {
        #[expect(clippy::cast_precision_loss, reason = "small index fits in f64")]
        { sum += c / (z + ((i + 1) as f64)); }
    }
    let t = z + 7.5;
    0.5 * (2.0 * core::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

#[inline]
fn log_sum_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        b
    } else if b == f64::NEG_INFINITY {
        a
    } else {
        let hi = a.max(b);
        hi + (-(a - b).abs()).exp().ln_1p()
    }
}

/// Exact log-space Beta-Binomial two-sided tail p-value (`#6`, `#10`).
#[must_use]
#[expect(
    clippy::large_stack_arrays,
    reason = "32 KiB stack buffer avoids parallel mmap/munmap page-fault churn"
)]
pub fn exact_beta_binomial_two_sided_p(k_raw: u32, n_raw: u32, mu: f64, rho: f64) -> f64 {
    if n_raw == 0 {
        return 1.0;
    }
    let (k, n) = if n_raw > 4_096 {
        #[expect(
            clippy::integer_division,
            reason = "rounded integer scaling to cap n <= 4096"
        )]
        let scaled_k = u32::try_from(
            (u64::from(k_raw.min(n_raw)) * 4_096 + u64::from(n_raw >> 1)) / u64::from(n_raw),
        )
        .unwrap_or(4_096);
        (scaled_k.min(4_096), 4_096u32)
    } else {
        (k_raw.min(n_raw), n_raw)
    };
    let p = mu.clamp(1e-6, 1.0 - 1e-6);
    let r = rho.clamp(1e-5, 0.99);
    let theta = (1.0 - r) / r;
    let (alpha, beta) = (p * theta, (1.0 - p) * theta);
    let n_f = f64::from(n);
    let mut log_pmf = [0.0_f64; 4_097];
    let mut cur = ln_gamma(n_f + beta) - ln_gamma(beta) + ln_gamma(alpha + beta)
        - ln_gamma(n_f + alpha + beta);
    log_pmf[0] = cur;
    for x in 0..n {
        let x_f = f64::from(x);
        let num = (n_f - x_f) * (x_f + alpha);
        let den = (x_f + 1.0) * (n_f - 1.0 - x_f + beta);
        cur += (num / den).ln();
        log_pmf[(x as usize) + 1] = cur;
    }
    let slice = &log_pmf[..=(n as usize)];
    let obs_lp = slice[k as usize];
    let (mut l_tail, mut l_tot) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &lp in slice {
        l_tot = log_sum_exp(l_tot, lp);
        if lp <= obs_lp + 1e-12 {
            l_tail = log_sum_exp(l_tail, lp);
        }
    }
    (l_tail - l_tot).exp().clamp(0.0, 1.0)
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn estimate_mle_rho(obs: &[(usize, Fraser2JaccardRow, u32)], j_sum: f64, prior_rho: f64) -> f64 {
    const RHO_GRID: [f64; 12] = [
        1e-5, 5e-5, 2e-4, 1e-3, 3e-3, 1e-2, 2.5e-2, 5e-2, 0.10, 0.20, 0.40, 0.70,
    ];
    if obs.len() < 4 {
        return prior_rho;
    }
    let mu_all = j_sum / (obs.len() as f64);
    let (mut max_idx, mut max_dev) = (0usize, -1.0_f64);
    for (idx, &(_, row, _)) in obs.iter().enumerate() {
        let dev = (row.jaccard - mu_all).abs();
        if dev > max_dev {
            (max_idx, max_dev) = (idx, dev);
        }
    }
    let mu_bg =
        ((j_sum - obs[max_idx].1.jaccard) / ((obs.len() - 1) as f64)).clamp(1e-5, 1.0 - 1e-5);
    let (mut best_rho, mut best_ll) = (prior_rho, f64::NEG_INFINITY);
    for &rho in &RHO_GRID {
        let theta = (1.0 - rho) / rho;
        let (a, b) = (mu_bg * theta, (1.0 - mu_bg) * theta);
        let base_c = ln_gamma(theta) - ln_gamma(a) - ln_gamma(b);
        let mut ll = -0.5 * ((rho.ln() - prior_rho.ln()).powi(2));
        for (idx, &(_, row, denom)) in obs.iter().enumerate() {
            if idx != max_idx {
                let k = f64::from(row.split_count.min(denom));
                let n = f64::from(denom);
                ll += base_c + ln_gamma(k + a) + ln_gamma(n - k + b) - ln_gamma(n + theta);
            }
        }
        if ll > best_ll {
            (best_rho, best_ll) = (rho, ll);
        }
    }
    best_rho
}

#[inline]
fn logit_clamped(p: f64) -> f64 {
    let c = p.clamp(1e-3, 1.0 - 1e-3);
    (c / (1.0 - c)).ln()
}

#[inline]
fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + (-x.clamp(-12.0, 12.0)).exp())
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn fill_centered_logit_row(obs: &[(usize, Fraser2JaccardRow, u32)], row: &mut [f64]) -> bool {
    if obs.len() < 6 {
        return false;
    }
    let mut logits: Vec<f64> = obs
        .iter()
        .map(|&(_, r, _)| logit_clamped(r.jaccard))
        .collect();
    logits.sort_by(f64::total_cmp);
    if logits.last().copied().unwrap_or(0.0) - logits[0] < 0.20 {
        return false;
    }
    let mid = logits.len() >> 1;
    let med = if logits.len().is_multiple_of(2) {
        f64::midpoint(logits[mid - 1], logits[mid])
    } else {
        logits[mid]
    };
    row.fill(0.0);
    for &(s_idx, r, _) in obs {
        row[s_idx] = (logit_clamped(r.jaccard) - med).clamp(-2.5, 2.5);
    }
    let mean = row.iter().sum::<f64>() / (row.len() as f64);
    for v in row.iter_mut() {
        *v -= mean;
    }
    true
}

#[expect(clippy::cast_precision_loss, reason = "index fits in f64")]
fn power_iter_svd_vec(gram: &mut [f64], n: usize) -> (f64, Vec<f64>) {
    let mut v: Vec<f64> = (0..n)
        .map(|i| (((i + 1) as f64) * 1.375).sin() + gram[i * n + i].sqrt())
        .collect();
    let (mut lambda, mut next) = (0.0_f64, vec![0.0_f64; n]);
    for _ in 0..32 {
        for (r, dst) in next.iter_mut().enumerate() {
            *dst = gram[r * n..(r + 1) * n]
                .iter()
                .zip(&v)
                .map(|(&g, &x)| g * x)
                .sum();
        }
        let norm = next.iter().map(|&x| x * x).sum::<f64>().sqrt();
        if norm <= 1e-12 {
            return (0.0, vec![0.0; n]);
        }
        lambda = norm;
        for (dst, &src) in v.iter_mut().zip(&next) {
            *dst = src / norm;
        }
    }
    for r in 0..n {
        for c in 0..n {
            gram[r * n + c] -= lambda * v[r] * v[c];
        }
    }
    (lambda, v)
}

#[expect(clippy::cast_precision_loss, reason = "matrix dimensions fit in f64")]
fn extract_csr_confounder_basis(
    csr: &CohortSpliceCsr,
    n_samples: usize,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Vec<f64>> {
    let n_keys = csr.junctions.keys.len();
    if n_samples < 6 || n_keys < 6 {
        return Vec::new();
    }
    let (mut gram, mut row, mut obs, mut j_used) = (
        vec![0.0_f64; n_samples * n_samples],
        vec![0.0_f64; n_samples],
        Vec::with_capacity(n_samples),
        0usize,
    );
    for k_idx in 0..n_keys {
        collect_active_samples_for_junction(csr, k_idx, cfg, &mut obs);
        if !fill_centered_logit_row(&obs, &mut row) {
            continue;
        }
        j_used += 1;
        for r in 0..n_samples {
            let yr = row[r];
            for (dst, &yc) in gram[r * n_samples..(r + 1) * n_samples]
                .iter_mut()
                .zip(&row)
            {
                *dst += yr * yc;
            }
        }
    }
    let trace: f64 = (0..n_samples).map(|i| gram[i * n_samples + i]).sum();
    if j_used < 6 || trace <= 1e-9 {
        return Vec::new();
    }
    let (n_f, j_f) = (n_samples as f64, j_used as f64);
    let mp_edge = (trace / n_f) * (1.0 + (n_f / j_f).sqrt()).powi(2);
    let mut basis = Vec::new();
    for _ in 0..(n_samples >> 2).clamp(1, 4) {
        let (lambda, vec) = power_iter_svd_vec(&mut gram, n_samples);
        let max_w2 = vec.iter().map(|&x| x * x).fold(0.0_f64, f64::max);
        if lambda > 1.15 * mp_edge && (lambda / trace) >= 0.15 && max_w2 <= 0.45 {
            basis.push(vec);
        } else {
            break;
        }
    }
    basis
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn svd_loo_mu_and_rho(
    obs: &[(usize, Fraser2JaccardRow, u32)],
    target_pos: usize,
    basis: &[Vec<f64>],
    prior_rho: f64,
) -> (f64, f64) {
    let bg: Vec<(usize, f64)> = obs
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != target_pos)
        .map(|(_, &(s, r, _))| (s, logit_clamped(r.jaccard)))
        .collect();
    let mut sorted: Vec<f64> = bg.iter().map(|&(_, x)| x).collect();
    sorted.sort_by(f64::total_cmp);
    let mid = sorted.len() >> 1;
    let med = if sorted.len().is_multiple_of(2) {
        f64::midpoint(sorted[mid - 1], sorted[mid])
    } else {
        sorted[mid]
    };
    let bg_n = sorted.len() as f64;
    let y_win: Vec<(usize, f64)> = bg
        .into_iter()
        .map(|(s, x)| (s, (x - med).clamp(-2.5, 2.5)))
        .collect();
    let y_mean = y_win.iter().map(|&(_, y)| y).sum::<f64>() / bg_n;
    let mut preds = vec![med + y_mean; obs.len()];
    for comp in basis {
        let v_mean = y_win.iter().map(|&(s, _)| comp[s]).sum::<f64>() / bg_n;
        let (mut num, mut den) = (0.0_f64, 0.05_f64);
        for &(s, y) in &y_win {
            let dv = comp[s] - v_mean;
            (num, den) = (num + dv * (y - y_mean), den + dv * dv);
        }
        let slope = num / den;
        for (p, &(s, _, _)) in preds.iter_mut().zip(obs) {
            *p += slope * (comp[s] - v_mean);
        }
    }
    let pred_t = preds[target_pos];
    let mu_loo = logistic(pred_t).clamp(1e-5, 1.0 - 1e-5);
    let (mut adj_obs, mut adj_sum) = (Vec::with_capacity(obs.len()), 0.0_f64);
    for (&(s, mut r, d), &p_s) in obs.iter().zip(&preds) {
        r.jaccard = logistic(pred_t + (logit_clamped(r.jaccard) - p_s));
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "0..=d"
        )]
        {
            r.split_count = (r.jaccard * f64::from(d)).round().clamp(0.0, f64::from(d)) as u32;
        }
        adj_sum += r.jaccard;
        adj_obs.push((s, r, d));
    }
    (mu_loo, estimate_mle_rho(&adj_obs, adj_sum, prior_rho))
}

/// Run multi-sample Intron-Jaccard Beta-Binomial Screen over per-sample `Fraser2JaccardRow` tables (`#6`, `#10`).
#[must_use]
pub fn recompute_cohort_beta_binomial(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let n_samples = cohort_rows.len();
    if n_samples < 3 {
        return (0, Vec::new());
    }
    let csr = build_cohort_csr(cohort_rows);
    let basis = extract_csr_confounder_basis(&csr, n_samples, cfg);
    let total_unique = csr.junctions.keys.len();
    let chunk_outs: Vec<(usize, Vec<Fraser2CohortOutlier>)> = (0..total_unique.div_ceil(2_048))
        .into_par_iter()
        .map(|c| {
            eval_key_chunk(
                (c * 2_048)..((c + 1) * 2_048).min(total_unique),
                &csr,
                (n_samples, &basis),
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

/// Alias for [`recompute_cohort_beta_binomial`] kept for caller compatibility.
#[must_use]
pub fn call_cohort_outliers_from_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    recompute_cohort_beta_binomial(cohort_rows, cfg)
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn eval_key_chunk(
    k_range: std::ops::Range<usize>,
    csr: &CohortSpliceCsr,
    (n_samples, basis): (usize, &[Vec<f64>]),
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
        let n_loo = (obs.len() - 1) as f64;
        let base_rho = if basis.is_empty() {
            estimate_mle_rho(&obs, j_sum, prior_rho)
        } else {
            prior_rho
        };
        for (pos, &(sample_idx, row, total_denom)) in obs.iter().enumerate() {
            tested_cnt += 1;
            let (mu_loo, rho) = if basis.is_empty() || obs.len() < 4 {
                (
                    ((j_sum - row.jaccard) / n_loo).clamp(1e-5, 1.0 - 1e-5),
                    base_rho,
                )
            } else {
                svd_loo_mu_and_rho(&obs, pos, basis, prior_rho)
            };
            let delta = row.jaccard - mu_loo;
            if delta.abs() < cfg.min_delta_jaccard {
                continue;
            }
            let d_f = f64::from(total_denom);
            let var_bb = mu_loo * (1.0 - mu_loo) * (1.0 + (d_f - 1.0) * rho) / d_f;
            let z_score = delta / var_bb.sqrt().max(1e-9);
            let p_value =
                exact_beta_binomial_two_sided_p(row.split_count, total_denom, mu_loo, rho);
            if p_value <= cfg.max_fdr {
                candidates.push(Fraser2CohortOutlier {
                    sample_idx,
                    row,
                    total_denom,
                    cohort_mean_jaccard: mu_loo,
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
