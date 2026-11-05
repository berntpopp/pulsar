//! Multi-sample Intron-Jaccard Beta-Binomial Screen with leave-one-out cohort mean,
//! per-junction MLE overdispersion, exact log-space Beta-Binomial two-sided tail p-values (`#6`, `#10`),
//! and locus/junction comparator metrics (`#7`).

use pulsar_core::phasing_indel::{logistic, logit_clamped, power_iter_svd_vec, solve_ridge_qxq};
pub use pulsar_core::quant::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
};
pub use pulsar_core::stats::exact_beta_binomial_two_sided_p;
use rayon::prelude::*;

pub use crate::phasing_eval::{LocusAgreementMetrics, compute_locus_agreement};
pub use crate::truth_eval::{JunctionSetComparison, compute_junction_set_comparison};
pub(crate) use crate::{harmonic_f1, ln_gamma, ratio_f64};

/// Canonical method label for the multi-sample Intron-Jaccard outlier caller (`#10`).
pub const INTRON_JACCARD_SCREEN_LABEL: &str = "Intron-Jaccard Beta-Binomial Screen";

#[inline]
const fn pack_splice_site(chrom_id: u8, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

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
    junctions: CsrTable<PackedJunctionKey, (u32, u32)>,
    donors: CsrTable<u64, (u32, u32, u32)>,
    acceptors: CsrTable<u64, (u32, u32, u32)>,
}

fn assemble_csr<K: Copy + Ord + Send + Sync, V: Copy + Send + Sync>(
    mut pairs: Vec<(K, V)>,
    sidx: fn(&V) -> u32,
) -> CsrTable<K, V> {
    pairs.par_sort_unstable_by_key(|&(k, ref v)| (k, sidx(v)));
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

#[expect(
    clippy::cast_possible_truncation,
    reason = "sample and row indices fit in u32"
)]
fn build_table_csr<K, V, F>(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    extract: F,
    sidx: fn(&V) -> u32,
) -> CsrTable<K, V>
where
    K: Copy + Ord + Send + Sync,
    V: Copy + Send + Sync,
    F: Fn(u32, u32, &Fraser2JaccardRow) -> (K, V) + Sync,
{
    let per_sample: Vec<Vec<(K, V)>> = cohort_rows
        .par_iter()
        .enumerate()
        .map(|(s_idx, rows)| {
            let s_u32 = s_idx as u32;
            let mut v: Vec<(K, V)> = rows
                .iter()
                .enumerate()
                .map(|(r_idx, r)| extract(s_u32, r_idx as u32, r))
                .collect();
            v.sort_unstable_by_key(|&(k, _)| k);
            v.dedup_by_key(|(k, _)| *k);
            v
        })
        .collect();
    let total_len: usize = per_sample.iter().map(Vec::len).sum();
    let mut all_pairs = Vec::with_capacity(total_len);
    for mut v in per_sample {
        all_pairs.append(&mut v);
    }
    assemble_csr(all_pairs, sidx)
}

// shortcut: zero-split reconstruction uses only splice-site coverage from observed junctions in that sample
fn build_cohort_csr(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> CohortSpliceCsr {
    let junctions = build_table_csr(cohort_rows, |s, r_idx, r| (r.key, (s, r_idx)), |v| v.0);
    let donors = build_table_csr(
        cohort_rows,
        |s, _, r| {
            (
                pack_splice_site(r.key.chrom_id(), r.key.donor_pos()),
                (s, r.donor_split_sum, r.unsplit_donor),
            )
        },
        |v| v.0,
    );
    let acceptors = build_table_csr(
        cohort_rows,
        |s, _, r| {
            (
                pack_splice_site(r.key.chrom_id(), r.key.acceptor_pos()),
                (s, r.acceptor_split_sum, r.unsplit_acceptor),
            )
        },
        |v| v.0,
    );
    CohortSpliceCsr {
        junctions,
        donors,
        acceptors,
    }
}

#[inline]
fn pop_site_posting(slice: &mut &[(u32, u32, u32)], target: u32) -> (u32, u32) {
    if let Some(&(s, sum, unsplit)) = slice.first()
        && s == target
    {
        *slice = &slice[1..];
        (sum, unsplit)
    } else {
        (0, 0)
    }
}

/// Deduplicated Intron-Jaccard denominator `k + (d_sum - k) + (a_sum - k) + u_d + u_a` (`#292`).
#[inline]
#[must_use]
pub const fn intron_jaccard_denom(r: &Fraser2JaccardRow) -> u32 {
    r.split_count
        .saturating_add(r.donor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.acceptor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.unsplit_donor)
        .saturating_add(r.unsplit_acceptor)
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

fn collect_active_samples_for_junction(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    k_idx: usize,
    cfg: &Fraser2OutlierConfig,
    obs: &mut Vec<(usize, Fraser2JaccardRow, u32)>,
) -> f64 {
    obs.clear();
    let key = csr.junctions.keys[k_idx];
    let d_k = pack_splice_site(key.chrom_id(), key.donor_pos());
    let a_k = pack_splice_site(key.chrom_id(), key.acceptor_pos());
    let mut j_s = csr.junctions.slice_at(k_idx);
    let (mut d_s, mut a_s) = (
        csr.donors.slice_for_key(&d_k),
        csr.acceptors.slice_for_key(&a_k),
    );
    let mut j_sum = 0.0_f64;
    while !j_s.is_empty() || !d_s.is_empty() || !a_s.is_empty() {
        let s_j = j_s.first().map_or(u32::MAX, |p| p.0);
        let s_d = d_s.first().map_or(u32::MAX, |p| p.0);
        let s_a = a_s.first().map_or(u32::MAX, |p| p.0);
        let s_u32 = s_j.min(s_d).min(s_a);
        let d_pair = pop_site_posting(&mut d_s, s_u32);
        let a_pair = pop_site_posting(&mut a_s, s_u32);
        let (row, denom) = if s_j == s_u32 {
            let (sample_idx, row_idx) = j_s[0];
            let r = cohort_rows[sample_idx as usize][row_idx as usize];
            j_s = &j_s[1..];
            (r, intron_jaccard_denom(&r))
        } else {
            zero_split_row(key, d_pair, a_pair, cfg.pseudocount)
        };
        if denom >= cfg.min_coverage {
            j_sum += row.jaccard;
            obs.push((s_u32 as usize, row, denom));
        }
    }
    j_sum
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

#[expect(clippy::cast_precision_loss, reason = "matrix dimensions fit in f64")]
fn extract_csr_confounder_basis(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Vec<f64>> {
    let n_samples = cohort_rows.len();
    let n_keys = csr.junctions.keys.len();
    if n_samples < 6 || n_keys < 6 {
        return Vec::new();
    }
    let eligible: Vec<usize> = (0..n_keys)
        .filter(|&k| csr.junctions.offsets[k + 1] - csr.junctions.offsets[k] >= 6)
        .collect();
    if eligible.len() < 6 {
        return Vec::new();
    }
    let step = eligible.len().div_ceil(2_048).max(1);
    let (mut gram, mut row, mut obs, mut j_used) = (
        vec![0.0_f64; n_samples * n_samples],
        vec![0.0_f64; n_samples],
        Vec::with_capacity(n_samples),
        0usize,
    );
    for &k_idx in eligible.iter().step_by(step) {
        collect_active_samples_for_junction(cohort_rows, csr, k_idx, cfg, &mut obs);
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
        let (lambda, vec) = power_iter_svd_vec(&mut gram, n_samples, &basis);
        let max_w2 = vec.iter().map(|&x| x * x).fold(0.0_f64, f64::max);
        if lambda > 1.15 * mp_edge && (lambda / trace) >= 0.15 && max_w2 <= 0.45 {
            basis.push(vec);
        } else {
            break;
        }
    }
    basis
}

struct JunctionSvdStats(
    f64,
    f64,
    Vec<f64>,
    [f64; 4],
    [f64; 4],
    [[f64; 4]; 4],
    Vec<f64>,
);

impl JunctionSvdStats {
    fn build(obs: &[(usize, Fraser2JaccardRow, u32)], basis: &[Vec<f64>]) -> Self {
        let logits: Vec<f64> = obs
            .iter()
            .map(|&(_, r, _)| logit_clamped(r.jaccard))
            .collect();
        let mut sorted = logits.clone();
        sorted.sort_by(f64::total_cmp);
        let mid = sorted.len() >> 1;
        let med = if sorted.len().is_multiple_of(2) {
            f64::midpoint(sorted[mid - 1], sorted[mid])
        } else {
            sorted[mid]
        };
        let y_win: Vec<f64> = logits.iter().map(|&x| (x - med).clamp(-2.5, 2.5)).collect();
        let (sum_y, q) = (y_win.iter().sum(), basis.len().min(4));
        let (mut sv, mut svy, mut svv) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        for (&(s, _, _), &y) in obs.iter().zip(&y_win) {
            for i in 0..q {
                let vi = basis[i][s];
                (sv[i], svy[i]) = (sv[i] + vi, svy[i] + vi * y);
                for j in 0..q {
                    svv[i][j] += vi * basis[j][s];
                }
            }
        }
        Self(med, sum_y, y_win, sv, svy, svv, logits)
    }

    fn loo_med(&self, target_pos: usize) -> f64 {
        if self.6.len() > 64 || self.6.len() <= 2 {
            return self.0;
        }
        let mut bg: Vec<f64> = self
            .6
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| (i != target_pos).then_some(v))
            .collect();
        bg.sort_by(f64::total_cmp);
        let mid = bg.len() >> 1;
        if bg.len().is_multiple_of(2) {
            f64::midpoint(bg[mid - 1], bg[mid])
        } else {
            bg[mid]
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn loo_base_int(&self, target_pos: usize) -> f64 {
        let bg_n = (self.2.len() - 1) as f64;
        if self.6.len() > 64 || self.6.len() <= 2 {
            return self.0 + (self.1 - self.2[target_pos]) / bg_n;
        }
        let med = self.loo_med(target_pos);
        let sum_y: f64 = self
            .6
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != target_pos)
            .map(|(_, &x)| (x - med).clamp(-2.5, 2.5))
            .sum();
        med + sum_y / bg_n
    }

    fn fit_slopes(
        &self,
        bg_n: f64,
        y_mean: f64,
        drop: Option<(usize, f64)>,
        basis: &[Vec<f64>],
    ) -> ([f64; 4], [f64; 4]) {
        let q = basis.len().min(4);
        let (mut v_means, mut rhs, mut mat) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        let y_p = drop.map_or(0.0, |(_, yp)| yp);
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            v_means[i] = (self.3[i] - vp_i) / bg_n;
            rhs[i] = (self.4[i] - vp_i * y_p) - bg_n * v_means[i] * y_mean;
        }
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            for j in 0..q {
                let vp_j = drop.map_or(0.0, |(s, _)| basis[j][s]);
                let cov = (self.5[i][j] - vp_i * vp_j) - bg_n * v_means[i] * v_means[j];
                mat[i][j] = if i == j { (0.05 + cov).max(0.05) } else { cov };
            }
        }
        (solve_ridge_qxq(mat, rhs, q), v_means)
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn eval_loo(&self, s_target: usize, target_pos: usize, basis: &[Vec<f64>]) -> f64 {
        let (bg_n, y_p) = ((self.2.len() - 1) as f64, self.2[target_pos]);
        let y_mean = (self.1 - y_p) / bg_n;
        let mut pred_t = self.loo_base_int(target_pos);
        let (slopes, v_means) = self.fit_slopes(bg_n, y_mean, Some((s_target, y_p)), basis);
        for (i, comp) in basis.iter().enumerate() {
            pred_t += slopes[i] * (comp[s_target] - v_means[i]);
        }
        logistic(pred_t).clamp(1e-5, 1.0 - 1e-5)
    }

    #[expect(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "cohort counts fit in f64 and 0..=d fits in u32"
    )]
    fn adjusted_rho(
        &self,
        obs: &[(usize, Fraser2JaccardRow, u32)],
        drop: Option<(usize, usize)>,
        basis: &[Vec<f64>],
        prior_rho: f64,
    ) -> f64 {
        let (bg_n, y_mean, base_int, drop_arg) = if let Some((s_t, pos)) = drop {
            let n = (obs.len() - 1) as f64;
            let yp = self.2[pos];
            (
                n,
                (self.1 - yp) / n,
                self.loo_base_int(pos),
                Some((s_t, yp)),
            )
        } else {
            let n = obs.len() as f64;
            let ym = self.1 / n;
            (n, ym, self.0 + ym, None)
        };
        let (slopes, v_means) = self.fit_slopes(bg_n, y_mean, drop_arg, basis);
        let (mut adj_obs, mut adj_sum) = (Vec::with_capacity(obs.len()), 0.0_f64);
        for (idx, &(s, mut r, d)) in obs.iter().enumerate() {
            if drop.is_some_and(|(_, pos)| idx == pos) {
                continue;
            }
            let p_s: f64 = base_int
                + basis
                    .iter()
                    .enumerate()
                    .map(|(i, c)| slopes[i] * (c[s] - v_means[i]))
                    .sum::<f64>();
            r.jaccard = logistic(base_int + (logit_clamped(r.jaccard) - p_s));
            r.split_count = (r.jaccard * f64::from(d)).round().clamp(0.0, f64::from(d)) as u32;
            adj_sum += r.jaccard;
            adj_obs.push((s, r, d));
        }
        estimate_mle_rho(&adj_obs, adj_sum, prior_rho)
    }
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
    let basis = extract_csr_confounder_basis(cohort_rows, &csr, cfg);
    let total_unique = csr.junctions.keys.len();
    let chunk_outs: Vec<(usize, Vec<Fraser2CohortOutlier>)> = (0..total_unique.div_ceil(2_048))
        .into_par_iter()
        .map(|c| {
            eval_key_chunk(
                (c * 2_048)..((c + 1) * 2_048).min(total_unique),
                cohort_rows,
                &csr,
                &basis,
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
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    basis: &[Vec<f64>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let prior_rho = cfg.rho_dispersion.clamp(1e-5, 0.99);
    let (mut tested_cnt, mut candidates, mut obs) =
        (0usize, Vec::new(), Vec::with_capacity(cohort_rows.len()));
    for k_idx in k_range {
        let j_sum = collect_active_samples_for_junction(cohort_rows, csr, k_idx, cfg, &mut obs);
        if obs.len() < 3 {
            continue;
        }
        let n_loo = (obs.len() - 1) as f64;
        let svd_stats =
            (!basis.is_empty() && obs.len() >= 4).then(|| JunctionSvdStats::build(&obs, basis));
        let mut cached_base_rho: Option<f64> = None;
        for (pos, &(sample_idx, row, total_denom)) in obs.iter().enumerate() {
            tested_cnt += 1;
            let mu_loo = if let Some(st) = &svd_stats {
                st.eval_loo(sample_idx, pos, basis)
            } else {
                ((j_sum - row.jaccard) / n_loo).clamp(1e-5, 1.0 - 1e-5)
            };
            let delta = row.jaccard - mu_loo;
            let rho = if let Some(st) = &svd_stats {
                st.adjusted_rho(&obs, Some((sample_idx, pos)), basis, prior_rho)
            } else {
                *cached_base_rho.get_or_insert_with(|| estimate_mle_rho(&obs, j_sum, prior_rho))
            };
            let d_f = f64::from(total_denom);
            let var_bb = mu_loo * (1.0 - mu_loo) * (1.0 + (d_f - 1.0) * rho) / d_f;
            let z_score = delta / var_bb.sqrt().max(1e-9);
            if delta.abs() < cfg.min_delta_jaccard && z_score.abs() < 2.0 {
                continue;
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_beta_binomial_handles_n_4096_and_n_20000_without_cap_inflation() {
        // #191: symmetry and mode p == 1.0 at n = 4096.
        let p_mid = exact_beta_binomial_two_sided_p(2_048, 4_096, 0.5, 0.05);
        let p_lo = exact_beta_binomial_two_sided_p(1_800, 4_096, 0.5, 0.05);
        let p_hi = exact_beta_binomial_two_sided_p(2_296, 4_096, 0.5, 0.05);
        assert!((p_mid - 1.0).abs() < 1e-12 && (p_lo - p_hi).abs() < 1e-6);

        // #220: at n = 20_000 and rho = 1e-5, k = 9_600 is > 5 sigma away (p < 1e-5),
        // whereas downscaling n to 4_096 without adjusting rho inflated p to > 0.01.
        let p_20k = exact_beta_binomial_two_sided_p(9_600, 20_000, 0.5, 1e-5);
        assert!(p_20k < 1e-5, "p_20k={p_20k}");
    }
}
