//! Shared statistical distributions, exact tail tests, multiple-testing correction (`BH-FDR`),
//! and `FRASER 2.0` leave-one-out (`LOO`) Beta-Binomial cohort helpers.

use rustc_hash::FxHashMap;

use crate::phasing::{AlleleSpecificJunction, AsjClass};
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
};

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

pub use exact_binomial_two_sided_p as binomial_two_sided_pvalue;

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
#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
pub fn estimate_beta_binomial_rho(bg_obs: &[(u32, u32, f64)], fallback_rho: f64) -> f64 {
    let default_rho = fallback_rho.clamp(1e-4, 0.5);
    if bg_obs.len() < 3 {
        return default_rho;
    }
    let mut sorted = bg_obs.to_vec();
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

/// Compute the exact two-sided Beta-Binomial p-value for `k` successes in `n` trials given `(mu, rho)`.
#[must_use]
pub fn exact_beta_binomial_two_sided_p(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let k_obs = k.min(n);
    let p = mu.clamp(1e-6, 1.0 - 1e-6);
    let r = rho.clamp(1e-5, 0.99);
    let theta = (1.0 - r) / r;
    let (alpha, beta, nf) = (p * theta, (1.0 - p) * theta, f64::from(n));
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

pub use exact_beta_binomial_two_sided_p as beta_binomial_two_sided_pvalue;

/// Compute Benjamini-Hochberg step-up FDR-adjusted q-values for a slice of raw p-values.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
pub fn benjamini_hochberg_fdr(p_vals: &[f64]) -> Vec<f64> {
    let m = p_vals.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| p_vals[a].total_cmp(&p_vals[b]));
    let (m_f, mut prev_q, mut q_vals) = (m as f64, 1.0_f64, vec![1.0_f64; m]);
    for (rank_0b, &idx) in order.iter().enumerate().rev() {
        prev_q = prev_q.min((p_vals[idx] * m_f / ((rank_0b + 1) as f64)).min(1.0));
        q_vals[idx] = prev_q;
    }
    q_vals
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

/// Compute the two-sided Fisher's exact test p-value for a `2x2` contingency table, falling back to
/// [`exact_binomial_two_sided_p`] when the second column is zero.
#[must_use]
pub(crate) fn fisher_or_binomial_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    if h1_exc + h2_exc == 0 {
        return exact_binomial_two_sided_p(h1_inc, h1_inc + h2_inc);
    }
    let (row1, row2, col1) = (h1_inc + h1_exc, h2_inc + h2_exc, h1_inc + h2_inc);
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
    let p_vals: Vec<f64> = rows.iter().map(|r| r.p_value).collect();
    for (r, q) in rows.iter_mut().zip(benjamini_hochberg_fdr(&p_vals)) {
        r.padj_fdr = q;
        let (n1, n2) = (r.h1_inc + r.h1_exc, r.h2_inc + r.h2_exc);
        let h1_frac = f64::from(n1) / f64::from((n1 + n2).max(1));
        let cis =
            q <= 0.05 && r.delta_psi.abs() >= 0.20 && r.h1_exc + r.h2_exc >= 1 && n1.min(n2) >= 3;
        let ase = q <= 0.05 && (h1_frac - 0.50).abs() >= 0.20 && n1 + n2 >= 3;
        r.classification = [
            AsjClass::BiAllelic,
            AsjClass::AseDriven,
            AsjClass::CisAlleleSpecific,
        ][if cis { 2 } else { usize::from(ase) }];
    }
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
