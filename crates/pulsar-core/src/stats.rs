//! Shared statistical distributions, exact tail tests, multiple-testing correction (`BH-FDR`),
//! and `FRASER 2.0` leave-one-out (`LOO`) Beta-Binomial cohort helpers.

use rustc_hash::FxHashMap;

use crate::phasing::{AlleleSpecificJunction, AsjClass};
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
};
use crate::splicing_events::{logistic, logit_clamped, solve_ridge_qxq};

/// Compute `ln(Gamma(z))` via the 9-term Lanczos approximation with reflection for `z < 0.5`.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "Lanczos index fits in f64")]
pub fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if z < 0.5 {
        let pi = std::f64::consts::PI;
        return pi.ln() - (pi * z).sin().abs().ln() - ln_gamma(1.0 - z);
    }
    let x = z - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS[1..].iter().enumerate() {
        sum += c / (x + (i as f64) + 1.0);
    }
    let t = x + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Compute `ln(n choose k)` using [`ln_gamma`].
#[inline]
#[must_use]
pub fn ln_choose(n: u32, k: u32) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma(f64::from(n) + 1.0) - ln_gamma(f64::from(k) + 1.0) - ln_gamma(f64::from(n - k) + 1.0)
}

/// Compute the exact two-sided symmetric `Binomial(n, 0.5)` p-value for `k` successes in `n` trials.
#[must_use]
pub fn exact_binomial_two_sided_p(k: u32, n: u32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let k = k.min(n);
    let k_min = k.min(n - k);
    if 2 * k_min == n {
        return 1.0;
    }
    let mut lp = -f64::from(n) * std::f64::consts::LN_2;
    let mut p_tail = lp.exp();
    for x in 0..k_min {
        lp += (f64::from(n - x) / f64::from(x + 1)).ln();
        p_tail += lp.exp();
    }
    (2.0 * p_tail).clamp(0.0, 1.0)
}

/// Compute the log probability mass `ln P(X = k | n, alpha, beta)` under a Beta-Binomial model.
#[inline]
#[must_use]
pub fn beta_binomial_log_pmf(k: u32, n: u32, alpha: f64, beta: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let theta = alpha + beta;
    ln_choose(n, k)
        + ln_gamma(f64::from(k) + alpha)
        + ln_gamma(f64::from(n - k) + beta)
        + ln_gamma(theta)
        - ln_gamma(alpha)
        - ln_gamma(beta)
        - ln_gamma(f64::from(n) + theta)
}

/// Estimate the Beta-Binomial intra-class overdispersion `rho` via grid profile likelihood over inliers.
#[must_use]
pub fn estimate_beta_binomial_rho(bg_obs: &[(u32, u32, f64)], fallback_rho: f64) -> f64 {
    estimate_beta_binomial_rho_from_slice(bg_obs, None, fallback_rho)
}

/// Estimate Beta-Binomial overdispersion `rho` from `(k, n, jaccard)` observations, optionally dropping `drop`.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
pub fn estimate_beta_binomial_rho_from_slice(
    bg_obs: &[(u32, u32, f64)],
    drop: Option<usize>,
    fallback_rho: f64,
) -> f64 {
    let default_rho = fallback_rho.clamp(1e-4, 0.5);
    let mut sorted: Vec<(u32, u32, f64)> = bg_obs
        .iter()
        .enumerate()
        .filter_map(|(i, &x)| (Some(i) != drop).then_some(x))
        .collect();
    if sorted.len() < 3 {
        return default_rho;
    }
    sorted.sort_by(|a, b| a.2.total_cmp(&b.2));
    let inliers = if sorted.len() >= 5 {
        &sorted[1..sorted.len() - 1]
    } else {
        &sorted[..]
    };
    let mu = (inliers.iter().map(|&(_, _, j)| j).sum::<f64>() / (inliers.len() as f64))
        .clamp(1e-4, 1.0 - 1e-4);
    let log_likelihood = |rho: f64| -> f64 {
        let theta = (1.0 - rho) / rho;
        let (alpha, beta) = (mu * theta, (1.0 - mu) * theta);
        let base = ln_gamma(theta) - ln_gamma(alpha) - ln_gamma(beta);
        inliers
            .iter()
            .map(|&(k, n, _)| {
                let kc = k.min(n);
                base + ln_gamma(f64::from(kc) + alpha) + ln_gamma(f64::from(n - kc) + beta)
                    - ln_gamma(f64::from(n) + theta)
            })
            .sum()
    };
    let (ln_lo, ln_hi) = (1e-4_f64.ln(), 0.5_f64.ln());
    let mut best_rho = default_rho;
    let mut best_ll = log_likelihood(best_rho);
    for step in 0..=24u8 {
        let frac = f64::from(step) / 24.0;
        let cand = (ln_lo + frac * (ln_hi - ln_lo)).exp();
        let ll = log_likelihood(cand);
        if ll > best_ll {
            best_ll = ll;
            best_rho = cand;
        }
    }
    best_rho.clamp(1e-4, 0.5)
}

/// Approximate the two-sided standard normal tail probability `erfc(|z| / sqrt(2))`.
#[inline]
#[must_use]
fn normal_two_sided_p(z: f64) -> f64 {
    let x = z.abs() * core::f64::consts::FRAC_1_SQRT_2;
    let t = 1.0 / (1.0 + 0.5 * x);
    let poly = -1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87 + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    (t * (-x * x + poly).exp()).clamp(0.0, 1.0)
}

/// Compute the exact two-sided Beta-Binomial p-value for `k` successes in `n` trials given `(mu, rho)`.
#[must_use]
pub fn exact_beta_binomial_two_sided_p(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let k_obs = k.min(n);
    let r = rho.clamp(1e-5, 0.99);
    let nf = f64::from(n);
    if (mu - 0.5).abs() <= 1e-12 {
        let k_min = k_obs.min(n - k_obs);
        if 2 * k_min == n {
            return 1.0;
        }
        if k_min > 1024 && n > 2048 {
            let var = 0.25 * nf * (1.0 + (nf - 1.0) * r);
            let z = (f64::from(n - 2 * k_min) - 1.0).max(0.0) / (2.0 * var.sqrt());
            return normal_two_sided_p(z);
        }
        let theta = (1.0 - r) / r;
        let alpha = 0.5 * theta;
        let mut lp =
            ln_gamma(theta) - ln_gamma(alpha) + ln_gamma(nf + alpha) - ln_gamma(nf + theta);
        let mut p_half = lp.exp();
        for x in 0..k_min {
            let xf = f64::from(x);
            lp += (((nf - xf) * (xf + alpha)) / ((xf + 1.0) * (nf - 1.0 - xf + alpha))).ln();
            p_half += lp.exp();
        }
        return (2.0 * p_half).clamp(0.0, 1.0);
    }
    let p = mu.clamp(1e-6, 1.0 - 1e-6);
    let theta = (1.0 - r) / r;
    let (alpha, beta) = (p * theta, (1.0 - p) * theta);
    let ln_obs = beta_binomial_log_pmf(k_obs, n, alpha, beta);
    let tol = 1e-12 + ln_obs.abs() * 1e-9;
    let mut lp = ln_gamma(theta) - ln_gamma(beta) + ln_gamma(nf + beta) - ln_gamma(nf + theta);
    let mut p_sum = 0.0_f64;
    for x in 0..=n {
        if x == k_obs || lp <= ln_obs + tol {
            p_sum += lp.exp();
        }
        if x < n {
            let xf = f64::from(x);
            lp += (((nf - xf) * (xf + alpha)) / ((xf + 1.0) * (nf - 1.0 - xf + beta))).ln();
        }
    }
    p_sum.clamp(0.0, 1.0)
}

#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
fn step_up_fdr(p_vals: &[f64], factor: f64) -> Vec<f64> {
    let m = p_vals.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| p_vals[a].total_cmp(&p_vals[b]));
    let (scale, mut prev_q, mut q_vals) = ((m as f64) * factor, 1.0_f64, vec![1.0_f64; m]);
    for (rank_0b, &idx) in order.iter().enumerate().rev() {
        prev_q = prev_q.min((p_vals[idx] * scale / ((rank_0b + 1) as f64)).min(1.0));
        q_vals[idx] = prev_q;
    }
    q_vals
}

/// Compute Benjamini-Hochberg step-up FDR-adjusted q-values for a slice of raw p-values.
#[must_use]
pub fn benjamini_hochberg_fdr(p_vals: &[f64]) -> Vec<f64> {
    step_up_fdr(p_vals, 1.0)
}

/// Compute Benjamini-Yekutieli step-up FDR-adjusted q-values under arbitrary dependence (`c(M) = sum_{i=1}^M 1/i`).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
pub fn benjamini_yekutieli_fdr(p_vals: &[f64]) -> Vec<f64> {
    let c_m: f64 = (1..=p_vals.len()).map(|i| 1.0 / (i as f64)).sum();
    step_up_fdr(p_vals, c_m.max(1.0))
}

/// Compute Holm-Bonferroni step-down FWER-adjusted p-values for a slice of raw p-values.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
pub fn holm_bonferroni_fwer(p_vals: &[f64]) -> Vec<f64> {
    let m = p_vals.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| p_vals[a].total_cmp(&p_vals[b]));
    let (mut prev_p, mut adj) = (0.0_f64, vec![1.0_f64; m]);
    for (rank_0b, &idx) in order.iter().enumerate() {
        prev_p = prev_p.max((p_vals[idx] * ((m - rank_0b) as f64)).min(1.0));
        adj[idx] = prev_p;
    }
    adj
}

/// Compute the `FRASER 2.0` within-gene Holm-Bonferroni minimum adjusted p-value across `k_tested` junctions.
#[inline]
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "junction count fits in f64")]
pub fn gene_holm_min_p(min_p: f64, k_tested: usize) -> f64 {
    (min_p * (k_tested.max(1) as f64)).clamp(0.0, 1.0)
}

/// Compute the two-sided Student's t-distribution p-value via 128-point midpoint quadrature.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "quadrature index fits in f64")]
pub fn student_t_two_sided_p(t_stat: f64, df: f64) -> f64 {
    let (t_abs, half_pi) = (t_stat.abs(), core::f64::consts::FRAC_PI_2);
    let theta_0 = (t_abs / df.sqrt()).atan();
    if t_abs <= 1e-12 || theta_0 >= half_pi {
        return f64::from(t_abs <= 1e-12);
    }
    let hi = (theta_0 + 30.0 / df.sqrt().max((df - 1.0) * theta_0.tan())).min(half_pi);
    let h = (hi - theta_0) / 128.0;
    let ln_pref = std::f64::consts::LN_2 + ln_gamma(f64::midpoint(df, 1.0))
        - 0.5 * core::f64::consts::PI.ln()
        - ln_gamma(0.5 * df);
    let integral: f64 = (0..128usize)
        .map(|i| {
            let cos_m = (theta_0 + ((i as f64) + 0.5) * h).cos().max(1e-300);
            (ln_pref + (df - 1.0) * cos_m.ln()).exp()
        })
        .sum();
    (integral * h).clamp(0.0, 1.0)
}

/// Compute the two-sided Fisher's exact test p-value for a `2x2` contingency table.
#[must_use]
pub fn fisher_exact_two_sided_2x2(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    let (row1, row2, col1) = (h1_inc + h1_exc, h2_inc + h2_exc, h1_inc + h2_inc);
    if row1 == 0 || row2 == 0 || col1 == 0 || col1 == row1 + row2 {
        return 1.0;
    }
    let (tot, x_min, x_max) = (row1 + row2, col1.saturating_sub(row2), row1.min(col1));
    let ln_denom = ln_choose(tot, col1);
    let ln_p = |x: u32| ln_choose(row1, x) + ln_choose(row2, col1 - x) - ln_denom;
    let ln_obs = ln_p(h1_inc) + 1e-12;
    (x_min..=x_max)
        .map(&ln_p)
        .filter(|&lp| lp <= ln_obs)
        .map(f64::exp)
        .sum::<f64>()
        .clamp(0.0, 1.0)
}

/// Compute the two-sided Fisher's exact test p-value for a `2x2` contingency table, falling back to
/// [`exact_binomial_two_sided_p`] when the second column is zero.
#[must_use]
pub(crate) fn fisher_or_binomial_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    if h1_exc + h2_exc == 0 {
        return exact_binomial_two_sided_p(h1_inc, h1_inc + h2_inc);
    }
    fisher_exact_two_sided_2x2(h1_inc, h1_exc, h2_inc, h2_exc)
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
pub(crate) fn compute_het_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (r, k) = (f64::from(ref_cnt), f64::from(alt_cnt));
    let (f_hat, eps) = ((k / (r + k).max(1.0)).clamp(0.20, 0.80), 0.015_f64);
    let ll_het = k * f_hat.ln() + r * (1.0 - f_hat).ln();
    let ll_hom_ref = k * eps.ln() + r * (1.0 - eps).ln();
    let ll_hom_alt = k * (1.0 - eps).ln() + r * eps.ln();
    let llr = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    (llr * 4.342_944_8).round().min(99.0) as u8
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
pub(crate) fn compute_hom_alt_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (r, k, eps) = (f64::from(ref_cnt), f64::from(alt_cnt), 0.015_f64);
    let ll_hom_alt = k * (1.0 - eps).ln() + r * eps.ln();
    let ll_het = (k + r) * 0.5_f64.ln();
    let ll_hom_ref = k * eps.ln() + r * (1.0 - eps).ln();
    (((ll_hom_alt - ll_het.max(ll_hom_ref)).max(0.0) * 4.342_944_8)
        .round()
        .min(99.0)) as u8
}

pub(crate) fn apply_bh_and_classify(rows: &mut [AlleleSpecificJunction]) {
    let mut cis_p = vec![1.0; rows.len()];
    let mut cis_q = vec![1.0; rows.len()];
    let comp_idx: Vec<usize> = rows
        .iter()
        .enumerate()
        .filter_map(|(i, r)| (r.h1_exc + r.h2_exc > 0).then_some(i))
        .collect();
    let comp_p: Vec<f64> = comp_idx
        .iter()
        .map(|&i| {
            let r = &rows[i];
            fisher_exact_two_sided_2x2(r.h1_inc, r.h1_exc, r.h2_inc, r.h2_exc)
        })
        .collect();
    for ((&i, &p), q) in comp_idx
        .iter()
        .zip(&comp_p)
        .zip(benjamini_hochberg_fdr(&comp_p))
    {
        (cis_p[i], cis_q[i]) = (p, q);
    }
    let binom_p: Vec<f64> = rows
        .iter()
        .map(|r| {
            let (n1, n2) = (r.h1_inc + r.h1_exc, r.h2_inc + r.h2_exc);
            exact_binomial_two_sided_p(n1, n1 + n2)
        })
        .collect();
    let binom_q = benjamini_hochberg_fdr(&binom_p);
    for (i, r) in rows.iter_mut().enumerate() {
        let (n1, n2) = (r.h1_inc + r.h1_exc, r.h2_inc + r.h2_exc);
        let h1_frac = f64::from(n1) / f64::from((n1 + n2).max(1));
        let has_comp = r.h1_exc + r.h2_exc >= 1;
        let cis = has_comp && cis_q[i] <= 0.05 && r.delta_psi.abs() >= 0.20 && n1.min(n2) >= 3;
        let ase = !cis && binom_q[i] <= 0.05 && (h1_frac - 0.50).abs() >= 0.20 && n1 + n2 >= 3;
        if cis {
            (r.p_value, r.padj_fdr, r.classification) =
                (cis_p[i], cis_q[i], AsjClass::CisAlleleSpecific);
        } else if ase {
            (r.p_value, r.padj_fdr, r.classification) =
                (binom_p[i], binom_q[i], AsjClass::AseDriven);
        } else {
            let (p, q) = if has_comp {
                (cis_p[i], cis_q[i])
            } else {
                (binom_p[i], binom_q[i])
            };
            (r.p_value, r.padj_fdr, r.classification) = (p, q, AsjClass::BiAllelic);
        }
    }
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
pub(crate) fn evaluate_junction_cohort_loo(
    obs: &[(Fraser2JaccardRow, u32)],
    cfg: &Fraser2OutlierConfig,
    tested: &mut Vec<Fraser2CohortOutlier>,
) {
    let active: Vec<(usize, Fraser2JaccardRow, u32)> = obs
        .iter()
        .enumerate()
        .filter_map(|(s, &(r, d))| (d >= cfg.min_coverage).then_some((s, r, d)))
        .collect();
    if active.len() < 3 {
        return;
    }
    let kdj: Vec<(u32, u32, f64)> = active
        .iter()
        .map(|&(_, r, d)| (r.split_count.min(d), d, r.jaccard))
        .collect();
    let j_sum: f64 = kdj.iter().map(|&(_, _, j)| j).sum();
    let bg_n = (active.len() - 1) as f64;
    for (pos, &(sample_idx, row, denom)) in active.iter().enumerate() {
        let mu = (j_sum - row.jaccard) / bg_n;
        let rho = estimate_beta_binomial_rho_from_slice(&kdj, Some(pos), cfg.rho_dispersion);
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

type SiteCovMap = FxHashMap<(u8, u32), (u32, u32)>;

pub(crate) struct CohortRowCursor<'a> {
    rows: &'a [Vec<Fraser2JaccardRow>],
    donor_maps: Vec<SiteCovMap>,
    acc_maps: Vec<SiteCovMap>,
    cursors: Vec<usize>,
    prev_key: Option<PackedJunctionKey>,
}

impl<'a> CohortRowCursor<'a> {
    pub(crate) fn new(rows: &'a [Vec<Fraser2JaccardRow>]) -> Self {
        let mut donor_maps = Vec::with_capacity(rows.len());
        let mut acc_maps = Vec::with_capacity(rows.len());
        for s_rows in rows {
            let mut d_map = SiteCovMap::default();
            let mut a_map = SiteCovMap::default();
            for r in s_rows {
                let cid = r.key.chrom_id();
                d_map
                    .entry((cid, r.key.donor_pos()))
                    .or_insert((r.donor_split_sum, r.unsplit_donor));
                a_map
                    .entry((cid, r.key.acceptor_pos()))
                    .or_insert((r.acceptor_split_sum, r.unsplit_acceptor));
            }
            donor_maps.push(d_map);
            acc_maps.push(a_map);
        }
        Self {
            rows,
            donor_maps,
            acc_maps,
            cursors: vec![0; rows.len()],
            prev_key: None,
        }
    }

    pub(crate) fn fill_at_key(
        &mut self,
        key: PackedJunctionKey,
        pseudocount: f64,
        buf: &mut Vec<(Fraser2JaccardRow, u32)>,
    ) {
        if self.prev_key.is_some_and(|pk| key <= pk) {
            self.cursors.fill(0);
        }
        self.prev_key = Some(key);
        for (s, s_rows) in self.rows.iter().enumerate() {
            let cur = &mut self.cursors[s];
            while *cur < s_rows.len() && s_rows[*cur].key < key {
                *cur += 1;
            }
            if let Some(&r) = s_rows.get(*cur).filter(|r| r.key == key) {
                let denom_raw = u64::from(r.donor_split_sum) + u64::from(r.acceptor_split_sum)
                    - u64::from(r.split_count)
                    + u64::from(r.unsplit_donor)
                    + u64::from(r.unsplit_acceptor);
                buf.push((r, u32::try_from(denom_raw).unwrap_or(u32::MAX)));
            } else {
                buf.push(zero_split_row_from_maps(
                    &self.donor_maps[s],
                    &self.acc_maps[s],
                    key,
                    pseudocount,
                ));
            }
        }
    }
}

#[expect(clippy::cast_precision_loss, reason = "counts <= 2^32 exact in f64")]
fn zero_split_row_from_maps(
    d_map: &SiteCovMap,
    a_map: &SiteCovMap,
    key: PackedJunctionKey,
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let (cid, d, a) = (key.chrom_id(), key.donor_pos(), key.acceptor_pos());
    let (d_sum, u_d) = d_map.get(&(cid, d)).copied().unwrap_or((0, 0));
    let (a_sum, u_a) = a_map.get(&(cid, a)).copied().unwrap_or((0, 0));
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

pub(crate) struct JunctionSvdStats {
    med: f64,
    logits: Vec<f64>,
    sorted: Vec<f64>,
    y_win: Vec<f64>,
    sum_y: f64,
    sv: [f64; 5],
    svy: [f64; 5],
    svv: [[f64; 5]; 5],
}

impl JunctionSvdStats {
    pub(crate) fn build(active: &[(usize, Fraser2JaccardRow, u32)], basis: &[Vec<f64>]) -> Self {
        let logits: Vec<f64> = active
            .iter()
            .map(|&(_, r, _)| logit_clamped(r.jaccard))
            .collect();
        let mut sorted = logits.clone();
        sorted.sort_by(f64::total_cmp);
        let mid = sorted.len() >> 1;
        let med = f64::midpoint(
            sorted[mid - usize::from(sorted.len().is_multiple_of(2))],
            sorted[mid],
        );
        let y_win: Vec<f64> = logits.iter().map(|&x| (x - med).clamp(-2.5, 2.5)).collect();
        let (sum_y, q) = (y_win.iter().sum(), basis.len().min(5));
        let (mut sv, mut svy, mut svv) = ([0.0_f64; 5], [0.0_f64; 5], [[0.0_f64; 5]; 5]);
        for (&(s, _, _), &y) in active.iter().zip(&y_win) {
            for i in 0..q {
                let vi = basis[i][s];
                (sv[i], svy[i]) = (sv[i] + vi, svy[i] + vi * y);
                for j in 0..q {
                    svv[i][j] += vi * basis[j][s];
                }
            }
        }
        Self {
            med,
            logits,
            sorted,
            y_win,
            sum_y,
            sv,
            svy,
            svv,
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
    pub(crate) fn fit_loo_model(
        &self,
        active: &[(usize, Fraser2JaccardRow, u32)],
        pos: usize,
        basis: &[Vec<f64>],
    ) -> (f64, [f64; 5], [f64; 5]) {
        let s_target = active[pos].0;
        let rm = self.sorted.partition_point(|&v| v < self.logits[pos]);
        let at = |i: usize| self.sorted[i + usize::from(i >= rm)];
        let m = self.sorted.len() - 1;
        let mid = m >> 1;
        let med_loo = f64::midpoint(at(mid - usize::from(m.is_multiple_of(2))), at(mid));
        let (q, bg_n, y_p) = (basis.len().min(5), m as f64, self.y_win[pos]);
        let (mut sum_y_bg, mut svy_bg) = (self.sum_y - y_p, self.svy);
        for i in 0..q {
            svy_bg[i] -= basis[i][s_target] * y_p;
        }
        if (med_loo - self.med).abs() > 1e-12 {
            for (idx, &(s, _, _)) in active.iter().enumerate() {
                if idx != pos {
                    let dy = (self.logits[idx] - med_loo).clamp(-2.5, 2.5) - self.y_win[idx];
                    sum_y_bg += dy;
                    for i in 0..q {
                        svy_bg[i] += basis[i][s] * dy;
                    }
                }
            }
        }
        let y_mean = sum_y_bg / bg_n;
        let (mut v_means, mut rhs, mut mat) = ([0.0_f64; 5], [0.0_f64; 5], [[0.0_f64; 5]; 5]);
        for i in 0..q {
            let vp_i = basis[i][s_target];
            v_means[i] = (self.sv[i] - vp_i) / bg_n;
            rhs[i] = svy_bg[i] - bg_n * v_means[i] * y_mean;
            for j in 0..q {
                let cov =
                    (self.svv[i][j] - vp_i * basis[j][s_target]) - bg_n * v_means[i] * v_means[j];
                mat[i][j] = if i == j { 0.05 + cov } else { cov };
            }
        }
        (med_loo + y_mean, solve_ridge_qxq(mat, rhs, q), v_means)
    }

    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped in 0..=d_s"
    )]
    pub(crate) fn adjusted_rho(
        &self,
        active: &[(usize, Fraser2JaccardRow, u32)],
        drop: Option<usize>,
        (base_int, slopes, v_means): (f64, [f64; 5], [f64; 5]),
        (basis, pred_i, fallback_rho): (&[Vec<f64>], f64, f64),
    ) -> f64 {
        let q = basis.len().min(5);
        let mut bg_adj = Vec::with_capacity(active.len());
        for (idx, &(s_idx, _, d_s)) in active.iter().enumerate() {
            if Some(idx) != drop {
                let pred_s = base_int
                    + (0..q)
                        .map(|k| slopes[k] * (basis[k][s_idx] - v_means[k]))
                        .sum::<f64>();
                let adj_j = logistic(pred_i + (self.logits[idx] - pred_s));
                let adj_k = (adj_j * f64::from(d_s)).round().clamp(0.0, f64::from(d_s)) as u32;
                bg_adj.push((adj_k, d_s, adj_j));
            }
        }
        estimate_beta_binomial_rho_from_slice(&bg_adj, None, fallback_rho)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_beta_binomial_fast_paths_and_fdr_fwer_procedures() {
        assert!(
            (exact_beta_binomial_two_sided_p(250_000, 500_000, 0.5, 0.005) - 1.0).abs() < 1e-12
        );
        let p_deep = exact_beta_binomial_two_sided_p(500, 500_000, 0.5, 0.005);
        assert!((0.0..1e-20).contains(&p_deep));
        let p_norm = exact_beta_binomial_two_sided_p(1_200, 4_000, 0.5, 0.005);
        assert!((1e-12..1e-6).contains(&p_norm));
        let raw = [0.001, 0.02, 0.04, 0.50];
        let bh = benjamini_hochberg_fdr(&raw);
        let by = benjamini_yekutieli_fdr(&raw);
        let holm = holm_bonferroni_fwer(&raw);
        assert!((bh[0] - 0.004).abs() < 1e-12);
        assert!((by[0] - 0.004 * (25.0 / 12.0)).abs() < 1e-12);
        assert!((holm[0] - 0.004).abs() < 1e-12 && (holm[1] - 0.06).abs() < 1e-12);
        assert!((gene_holm_min_p(0.002, 10) - 0.02).abs() < 1e-12);
    }
}
