//! Multi-sample Intron-Jaccard Beta-Binomial Screen with leave-one-out cohort mean,
//! per-junction MLE overdispersion, exact log-space Beta-Binomial two-sided tail p-values (`#6`, `#10`),
//! and locus/junction comparator metrics (`#7`).

pub use pulsar_core::quant::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
};
use rayon::prelude::*;

pub use crate::phasing_eval::{LocusAgreementMetrics, compute_locus_agreement};
pub use crate::truth_eval::{JunctionSetComparison, compute_junction_set_comparison};
pub(crate) use crate::{harmonic_f1, ln_gamma, log_sum_exp, ratio_f64};

/// Canonical method label for the multi-sample Intron-Jaccard outlier caller (`#10`).
pub const INTRON_JACCARD_SCREEN_LABEL: &str = "Intron-Jaccard Beta-Binomial Screen";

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

// shortcut: zero-split reconstruction uses only splice-site coverage from observed junctions in that sample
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
    for v in [&mut d_v, &mut a_v] {
        v.sort_unstable_by_key(|&(k, _)| k);
        v.dedup_by_key(|(k, _)| *k);
    }
    j_v.sort_unstable_by_key(|&(k, _)| k);
    j_v.dedup_by_key(|(k, _)| *k);
    (j_v, d_v, a_v)
}

fn assemble_csr<K: Copy + Ord + Send + Sync, V: Copy + Send + Sync>(
    mut pairs: Vec<(K, V)>,
    sidx: fn(&V) -> usize,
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

fn build_cohort_csr(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> CohortSpliceCsr {
    let per_sample: Vec<SampleIndexedRows> = cohort_rows
        .par_iter()
        .enumerate()
        .map(|(s_idx, rows)| index_sample_rows(s_idx, rows))
        .collect();
    let (nj, nd, na) = per_sample.iter().fold((0, 0, 0), |(j, d, a), t| {
        (j + t.0.len(), d + t.1.len(), a + t.2.len())
    });
    let (mut all_j, mut all_d, mut all_a) = (
        Vec::with_capacity(nj),
        Vec::with_capacity(nd),
        Vec::with_capacity(na),
    );
    for (mut j, mut d, mut a) in per_sample {
        all_j.append(&mut j);
        all_d.append(&mut d);
        all_a.append(&mut a);
    }
    CohortSpliceCsr {
        junctions: assemble_csr(all_j, |v| v.0),
        donors: assemble_csr(all_d, |v| v.0),
        acceptors: assemble_csr(all_a, |v| v.0),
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
        let s_j = j_s.first().map_or(usize::MAX, |p| p.0);
        let s_d = d_s.first().map_or(usize::MAX, |p| p.0);
        let s_a = a_s.first().map_or(usize::MAX, |p| p.0);
        let s_idx = s_j.min(s_d).min(s_a);
        let d_pair = pop_site_posting(&mut d_s, s_idx);
        let a_pair = pop_site_posting(&mut a_s, s_idx);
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
    let tol = 1e-12 + obs_lp.abs() * 1e-9;
    let (mut l_tail, mut l_tot) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    for (idx, &lp) in slice.iter().enumerate() {
        l_tot = log_sum_exp(l_tot, lp);
        if idx == k as usize || lp <= obs_lp + tol {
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
fn power_iter_svd_vec(gram: &mut [f64], n: usize, prev_vecs: &[Vec<f64>]) -> (f64, Vec<f64>) {
    let mut v: Vec<f64> = (0..n)
        .map(|i| (((i + 1) as f64) * 1.375).sin() + gram[i * n + i].max(0.0).sqrt())
        .collect();
    let mut next = vec![0.0_f64; n];
    for _ in 0..32 {
        for (r, dst) in next.iter_mut().enumerate() {
            *dst = gram[r * n..(r + 1) * n]
                .iter()
                .zip(&v)
                .map(|(&g, &x)| g * x)
                .sum();
        }
        for pv in prev_vecs {
            let dot: f64 = next.iter().zip(pv).map(|(&a, &b)| a * b).sum();
            for (dst, &p) in next.iter_mut().zip(pv) {
                *dst -= dot * p;
            }
        }
        let norm = next.iter().map(|&x| x * x).sum::<f64>().sqrt();
        if norm <= 1e-12 {
            return (0.0, vec![0.0; n]);
        }
        for (dst, &src) in v.iter_mut().zip(&next) {
            *dst = src / norm;
        }
    }
    let lambda: f64 = (0..n)
        .map(|r| {
            let gv_r: f64 = gram[r * n..(r + 1) * n]
                .iter()
                .zip(&v)
                .map(|(&g, &x)| g * x)
                .sum();
            v[r] * gv_r
        })
        .sum();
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

fn solve_ridge_4x4(dim: usize, mut mat: [[f64; 4]; 4], mut rhs: [f64; 4]) -> [f64; 4] {
    for row in 0..dim {
        let pivot = mat[row][row].max(1e-9);
        let row_vals = mat[row];
        for sub in (row + 1)..dim {
            let fac = mat[sub][row] / pivot;
            rhs[sub] -= fac * rhs[row];
            for (dst, &rv) in mat[sub][row..dim].iter_mut().zip(&row_vals[row..dim]) {
                *dst -= fac * rv;
            }
        }
    }
    let mut sol = [0.0_f64; 4];
    for row in (0..dim).rev() {
        let dot: f64 = mat[row][(row + 1)..dim]
            .iter()
            .zip(&sol[(row + 1)..dim])
            .map(|(&m_v, &x_v)| m_v * x_v)
            .sum();
        sol[row] = (rhs[row] - dot) / mat[row][row].max(1e-9);
    }
    sol
}

struct JunctionSvdStats(f64, f64, Vec<f64>, [f64; 4], [f64; 4], [[f64; 4]; 4]);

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
        Self(med, sum_y, y_win, sv, svy, svv)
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
        (solve_ridge_4x4(q, mat, rhs), v_means)
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn eval_loo(&self, s_target: usize, target_pos: usize, basis: &[Vec<f64>]) -> f64 {
        let (bg_n, y_p) = ((self.2.len() - 1) as f64, self.2[target_pos]);
        let y_mean = (self.1 - y_p) / bg_n;
        let mut pred_t = self.0 + y_mean;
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
        basis: &[Vec<f64>],
        prior_rho: f64,
    ) -> f64 {
        let (n_f, y_mean) = (obs.len() as f64, self.1 / (obs.len() as f64));
        let base_int = self.0 + y_mean;
        let (slopes, v_means) = self.fit_slopes(n_f, y_mean, None, basis);
        let (mut adj_obs, mut adj_sum) = (Vec::with_capacity(obs.len()), 0.0_f64);
        for &(s, mut r, d) in obs {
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
            if delta.abs() < cfg.min_delta_jaccard {
                continue;
            }
            let rho = *cached_base_rho.get_or_insert_with(|| {
                if let Some(st) = &svd_stats {
                    st.adjusted_rho(&obs, basis, prior_rho)
                } else {
                    estimate_mle_rho(&obs, j_sum, prior_rho)
                }
            });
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
