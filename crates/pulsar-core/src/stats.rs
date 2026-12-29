//! Shared statistical distributions, exact tail tests and multiple-testing correction (`BH-FDR`).

use crate::fmath;
use crate::ln_gamma_lanes::ln_gamma_quad;
use crate::phasing::{AlleleSpecificJunction, AsjClass};

/// Lanczos `g = 7`, 9-term coefficients of [`ln_gamma`].
pub(crate) const LANCZOS: [f64; 9] = [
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

/// Compute `ln(Gamma(z))` via the 9-term Lanczos approximation with reflection for `z < 0.5`.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "Lanczos index fits in f64")]
pub fn ln_gamma(z: f64) -> f64 {
    if z < 0.5 {
        let pi = std::f64::consts::PI;
        return fmath::ln(pi) - fmath::ln(fmath::sin(pi * z).abs()) - ln_gamma(1.0 - z);
    }
    let x = z - 1.0;
    let mut sum = LANCZOS[0];
    for (i, &c) in LANCZOS[1..].iter().enumerate() {
        sum += c / (x + (i as f64) + 1.0);
    }
    let t = x + 7.5;
    0.5 * fmath::ln(2.0 * std::f64::consts::PI) + (x + 0.5) * fmath::ln(t) - t + fmath::ln(sum)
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
    let mut p_tail = fmath::exp(lp);
    for x in 0..k_min {
        lp += fmath::ln(f64::from(n - x) / f64::from(x + 1));
        p_tail += fmath::exp(lp);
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
    if alpha > 0.0 && beta > 0.0 && theta.is_finite() {
        let g1 = ln_gamma_quad([
            f64::from(n) + 1.0,
            f64::from(k) + 1.0,
            f64::from(n - k) + 1.0,
            f64::from(k) + alpha,
        ]);
        let g2 = ln_gamma_quad([f64::from(n - k) + beta, theta, alpha, beta]);
        return (g1[0] - g1[1] - g1[2]) + g1[3] + g2[0] + g2[1]
            - g2[2]
            - g2[3]
            - ln_gamma(f64::from(n) + theta);
    }
    ln_choose(n, k)
        + ln_gamma(f64::from(k) + alpha)
        + ln_gamma(f64::from(n - k) + beta)
        + ln_gamma(theta)
        - ln_gamma(alpha)
        - ln_gamma(beta)
        - ln_gamma(f64::from(n) + theta)
}

/// Symmetric `mu = 0.5, rho < 1/3` beta-binomial half-tail `P(X <= k_min)`, stopping early once
/// `2.0 * p_half > stop_two_sided`.
fn sym_bb_half_tail(k_min: u32, n: u32, r: f64, stop_two_sided: f64) -> f64 {
    let (nf, alpha) = (f64::from(n), 0.5 * (1.0 - r) / r);
    let mut term = fmath::exp(beta_binomial_log_pmf(k_min, n, alpha, alpha));
    let mut p_half = term;
    for x in (1..=k_min).rev() {
        if 2.0 * p_half > stop_two_sided {
            break;
        }
        let xf = f64::from(x);
        term *= (xf * (nf - xf + alpha)) / ((nf - xf + 1.0) * (xf - 1.0 + alpha));
        p_half += term;
        if term <= p_half * 1e-16 {
            break;
        }
    }
    p_half
}

/// Bit-exact `exact_beta_binomial_two_sided_p(k, n, mu, rho) <= cut` with zero-RAM early exit once
/// the monotone tail sum exceeds `cut`.
#[inline]
#[must_use]
pub(crate) fn bb_p_at_most(k: u32, n: u32, mu: f64, rho: f64, cut: f64) -> bool {
    cut >= 1.0 || (cut >= 0.0 && bb_two_sided_p_capped(k, n, mu, rho, cut) <= cut)
}

/// Compute the exact two-sided Beta-Binomial p-value for `k` successes in `n` trials given `(mu, rho)`.
#[must_use]
pub fn exact_beta_binomial_two_sided_p(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    bb_two_sided_p_capped(k, n, mu, rho, f64::INFINITY)
}

fn bb_two_sided_p_capped(k: u32, n: u32, mu: f64, rho: f64, stop: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let (k_obs, r, nf) = (k.min(n), rho.clamp(1e-5, 0.99), f64::from(n));
    if (mu - 0.5).abs() <= 1e-12 && r < 1.0 / 3.0 {
        let k_min = k_obs.min(n - k_obs);
        if 2 * k_min == n {
            return 1.0;
        }
        return (2.0 * sym_bb_half_tail(k_min, n, r, stop)).clamp(0.0, 1.0);
    }
    let (p, theta) = (mu.clamp(1e-6, 1.0 - 1e-6), (1.0 - r) / r);
    let (alpha, beta) = (p * theta, (1.0 - p) * theta);
    let start = fmath::exp(beta_binomial_log_pmf(k_obs, n, alpha, beta));
    if 2.0 * start > stop {
        return (2.0 * start).clamp(0.0, 1.0);
    }
    if start <= 0.0 {
        return 0.0;
    }
    let kf = f64::from(k_obs);
    let (lo, up) = (((kf, nf), (alpha, beta)), ((nf - kf, nf), (beta, alpha)));
    let (first, second) = if kf <= nf * p { (lo, up) } else { (up, lo) };
    let t1 = pmf_tail_sum(start, first.0, first.1, stop);
    let tail = if stop.is_finite() {
        if 2.0 * t1 <= stop {
            t1
        } else {
            pmf_tail_sum(start, second.0, second.1, stop)
        }
    } else if t1 < 0.5 {
        t1
    } else {
        t1.min(pmf_tail_sum(start, second.0, second.1, stop))
    };
    (2.0 * tail).clamp(0.0, 1.0)
}

/// `P(X <= from)` for `X ~ BetaBin(nf, sa, sb)` by the term ratio
/// `P(x - 1) / P(x) = x (nf - x + sb) / ((nf - x + 1) (x - 1 + sa))`, starting at `start = P(from)`.
/// Stops early once `2.0 * sum > stop_two_sided` (pass `f64::INFINITY` for the full tail).
fn pmf_tail_sum(
    start: f64,
    (from, nf): (f64, f64),
    (sa, sb): (f64, f64),
    stop_two_sided: f64,
) -> f64 {
    let (mut term, mut sum, mut x) = (start, start, from);
    while x >= 1.0 && 2.0 * sum <= stop_two_sided {
        term *= (x * (nf - x + sb)) / ((nf - x + 1.0) * (x - 1.0 + sa));
        sum += term;
        x -= 1.0;
        if sa >= 1.0 && term <= sum * 1e-17 {
            break;
        }
    }
    sum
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

/// BH-FDR adjusted value as a function of `p`, from the sorted `p` values alone (`8` bytes per test
/// plus a block suffix minimum): the streamed `splice-screen --all` writer looks each cell up after
/// pass 1 instead of holding every cell. Equal `p` share one adjusted value, as in the full sort.
#[derive(Debug)]
pub struct BhPadj {
    sorted: Vec<f64>,
    block_min: Vec<f64>,
    m: f64,
}

const BH_SHIFT: u32 = 6;
const BH_BLOCK: usize = 1 << BH_SHIFT;

impl BhPadj {
    /// `p_vals` are the tested cells' `p`; `m >= p_vals.len()` is the BH family size.
    #[must_use]
    #[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
    pub fn new(mut p_vals: Vec<f64>, m: usize) -> Self {
        use rayon::slice::ParallelSliceMut as _;
        p_vals.par_sort_unstable_by(f64::total_cmp);
        let mut me = Self {
            sorted: p_vals,
            block_min: Vec::new(),
            m: m.max(1) as f64,
        };
        let mut acc = 1.0_f64;
        me.block_min = vec![1.0; me.sorted.len().div_ceil(BH_BLOCK) + 1];
        for r in (0..me.sorted.len()).rev() {
            acc = acc.min(me.q(r));
            if r.is_multiple_of(BH_BLOCK) {
                me.block_min[r >> BH_SHIFT] = acc;
            }
        }
        me
    }

    #[expect(clippy::cast_precision_loss, reason = "rank fits in f64")]
    fn q(&self, r: usize) -> f64 {
        (self.sorted[r] * self.m / ((r + 1) as f64)).min(1.0)
    }

    /// Adjusted value of a tested `p` (`1.0` for a `p` below every stored value).
    #[must_use]
    pub fn padj(&self, p: f64) -> f64 {
        let last = self.sorted.partition_point(|x| x.total_cmp(&p).is_le());
        let Some(i) = last.checked_sub(1) else {
            return 1.0;
        };
        let next_block = (i >> BH_SHIFT) + 1;
        let end = (next_block * BH_BLOCK).min(self.sorted.len());
        (i..end).fold(self.block_min[next_block], |acc, r| acc.min(self.q(r)))
    }
}

/// Compute Benjamini-Yekutieli step-up FDR-adjusted q-values under arbitrary dependence (`c(M) = sum_{i=1}^M 1/i`).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
pub fn benjamini_yekutieli_fdr(p_vals: &[f64]) -> Vec<f64> {
    let c_m: f64 = (1..=p_vals.len()).map(|i| 1.0 / (i as f64)).sum();
    step_up_fdr(p_vals, c_m.max(1.0))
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
pub fn student_t_two_sided_p(t_stat: f64, df: f64) -> f64 {
    StudentT::new(df).tail(t_stat, f64::INFINITY)
}

/// [`student_t_two_sided_p`] at one `df` with the `df`-only terms hoisted (repeated tails).
#[derive(Debug, Clone, Copy)]
pub struct StudentT {
    df: f64,
    ln_pref: f64,
}

impl StudentT {
    /// Precompute the `df`-only normalising constant.
    #[must_use]
    pub fn new(df: f64) -> Self {
        let ln_pref = std::f64::consts::LN_2 + ln_gamma(f64::midpoint(df, 1.0))
            - 0.5 * fmath::ln(core::f64::consts::PI)
            - ln_gamma(0.5 * df);
        Self { df, ln_pref }
    }

    /// Two-sided tail of `t_stat`, bit-equal to [`student_t_two_sided_p`] unless it exceeds `stop`:
    /// the nonnegative partial sums only grow, so once one exceeds `stop` that partial is returned.
    #[must_use]
    #[expect(clippy::cast_precision_loss, reason = "quadrature index fits in f64")]
    pub fn tail(&self, t_stat: f64, stop: f64) -> f64 {
        let (df, t_abs, half_pi) = (self.df, t_stat.abs(), core::f64::consts::FRAC_PI_2);
        let theta_0 = fmath::atan(t_abs / df.sqrt());
        if t_abs <= 1e-12 || theta_0 >= half_pi {
            return f64::from(t_abs <= 1e-12);
        }
        let hi = (theta_0 + 30.0 / df.sqrt().max((df - 1.0) * fmath::tan(theta_0))).min(half_pi);
        let h = (hi - theta_0) / 128.0;
        let mut integral = 0.0_f64;
        for i in 0..128usize {
            let cos_m = fmath::cos(theta_0 + ((i as f64) + 0.5) * h).max(1e-300);
            integral += fmath::exp(self.ln_pref + (df - 1.0) * fmath::ln(cos_m));
            if (integral * h).clamp(0.0, 1.0) > stop {
                break;
            }
        }
        (integral * h).clamp(0.0, 1.0)
    }
}

/// Regularized incomplete beta `I_x(a, b)` (DLMF 8.17.22 continued fraction, modified Lentz),
/// evaluated on the side where the fraction converges fast so small tails keep full precision.
fn reg_inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let ln_front =
        a * fmath::ln(x) + b * fmath::ln_1p(-x) - (ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b));
    if x < (a + 1.0) / (a + b + 2.0) {
        (fmath::exp(ln_front) * beta_cf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - fmath::exp(ln_front) * beta_cf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

/// Continued fraction of [`reg_inc_beta`]: `1 / (1 + d1 / (1 + d2 / ...))`, DLMF 8.17.22.
fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    let guard = |val: f64| if val.abs() < 1e-300 { 1e-300 } else { val };
    let (mut num, mut den) = (1.0, 1.0 / guard(1.0 - (a + b) * x / (a + 1.0)));
    let mut frac = den;
    for step in 1..=10_000_u32 {
        let mf = f64::from(step);
        let even = mf * (b - mf) * x / ((a + 2.0 * mf - 1.0) * (a + 2.0 * mf));
        let odd = -(a + mf) * (a + b + mf) * x / ((a + 2.0 * mf) * (a + 2.0 * mf + 1.0));
        for coef in [even, odd] {
            den = 1.0 / guard(1.0 + coef * den);
            num = guard(1.0 + coef / num);
            frac *= num * den;
        }
        if (num * den - 1.0).abs() < 1e-15 {
            break;
        }
    }
    frac
}

/// Two-sided negative-binomial tail `min(1, 2 min(P(X <= k), P(X >= k)))` of count `k` under
/// mean `mu` and dispersion `alpha` (`Var = mu + alpha mu^2`), via `P(X <= k) = I_p(1/alpha, k + 1)`
/// and `P(X >= k) = I_{1-p}(k, 1/alpha)` with `p = 1 / (1 + alpha mu)`.
#[must_use]
pub fn negative_binomial_two_sided_p(k: f64, mu: f64, alpha: f64) -> f64 {
    let r = 1.0 / alpha;
    let lower = || reg_inc_beta(r, k + 1.0, r / (r + mu));
    let upper = || {
        if k <= 0.0 {
            1.0
        } else {
            reg_inc_beta(k, r, mu / (r + mu))
        }
    };
    // lower + upper = 1 + P(X = k) >= 1: a tail below 0.4 is the smaller one (skip the other).
    let (first, second): (&dyn Fn() -> f64, &dyn Fn() -> f64) = if k < mu {
        (&lower, &upper)
    } else {
        (&upper, &lower)
    };
    let small = first();
    let tail = if small < 0.4 {
        small
    } else {
        small.min(second())
    };
    (2.0 * tail).min(1.0)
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
        .map(fmath::exp)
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
    let ll_het = k * fmath::ln(f_hat) + r * fmath::ln(1.0 - f_hat);
    let ll_hom_ref = k * fmath::ln(eps) + r * fmath::ln(1.0 - eps);
    let ll_hom_alt = k * fmath::ln(1.0 - eps) + r * fmath::ln(eps);
    let llr = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    (llr * 4.342_944_8).round().min(99.0) as u8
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_beta_binomial_fast_paths_and_fdr_fwer_procedures() {
        assert!(
            (exact_beta_binomial_two_sided_p(250_000, 500_000, 0.5, 0.005) - 1.0).abs() < 1e-12
        );
        let p_1024 = exact_beta_binomial_two_sided_p(1_024, 500_000, 0.5, 0.005);
        let p_1025 = exact_beta_binomial_two_sided_p(1_025, 500_000, 0.5, 0.005);
        assert!(p_1024 <= p_1025 && p_1025 < 1e-20);
        let p_u_edge = exact_beta_binomial_two_sided_p(0, 20, 0.5, 0.4);
        let p_u_mid = exact_beta_binomial_two_sided_p(10, 20, 0.5, 0.4);
        assert!(p_u_mid >= 0.9 && p_u_edge < 0.25);
        let p_norm = exact_beta_binomial_two_sided_p(1_200, 4_000, 0.5, 0.005);
        assert!((1e-12..1e-6).contains(&p_norm));
        let raw = [0.001, 0.02, 0.04, 0.50];
        let bh = benjamini_hochberg_fdr(&raw);
        let by = benjamini_yekutieli_fdr(&raw);
        assert!((bh[0] - 0.004).abs() < 1e-12);
        assert!((by[0] - 0.004 * (25.0 / 12.0)).abs() < 1e-12);
        assert!((gene_holm_min_p(0.002, 10) - 0.02).abs() < 1e-12);
    }

    #[test]
    fn negative_binomial_tail_matches_closed_forms() {
        let close = |got: f64, want: f64| (got / want - 1.0).abs() < 1e-10;
        // alpha = 1 is geometric: P(X <= k) = 1 - q^(k+1), P(X >= k) = q^k, q = mu / (1 + mu).
        assert!(close(negative_binomial_two_sided_p(3.0, 1.0, 1.0), 0.25));
        assert!(close(negative_binomial_two_sided_p(0.0, 1.0, 1.0), 1.0));
        let far = negative_binomial_two_sided_p(60.0, 1.0, 1.0);
        assert!(close(far, 2.0_f64.powi(-59)), "{far}");
        assert!(close(negative_binomial_two_sided_p(0.0, 999.0, 1.0), 2e-3));
        // r = 2, p = 1/2: P(X = j) = (j + 1) / 2^(j + 2), so P(X >= 5) = 7/64.
        assert!(close(
            negative_binomial_two_sided_p(5.0, 2.0, 0.5),
            14.0 / 64.0
        ));
        // alpha -> 0 is Poisson: P(X >= 30 | 10) = 2.509951201527908e-7, P(X <= 1 | 10) = 11 e^-10.
        let up = negative_binomial_two_sided_p(30.0, 10.0, 1e-7);
        assert!((up / 5.019_902_403_055_816e-7 - 1.0).abs() < 1e-4, "{up}");
        let lo = negative_binomial_two_sided_p(1.0, 10.0, 1e-7);
        assert!(
            (lo / (22.0 * fmath::exp(-10.0_f64)) - 1.0).abs() < 1e-4,
            "{lo}"
        );
    }

    #[test]
    fn bh_padj_lookup_equals_full_bh_on_every_p() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(366);
        for len in [0usize, 1, 63, 64, 65, 1_000] {
            // coarse values force ties; some exact 1.0 and 0.0
            let p: Vec<f64> = (0..len)
                .map(|_| f64::from(rng.gen_range(0..=200u32)) / 200.0 * rng.r#gen::<f64>().max(0.5))
                .collect();
            let full = benjamini_hochberg_fdr(&p);
            let table = BhPadj::new(p.clone(), len);
            for (x, want) in p.iter().zip(&full) {
                assert_eq!(table.padj(*x).to_bits(), want.to_bits(), "len {len} p {x}");
            }
        }
        let wider = BhPadj::new(vec![0.01, 0.02], 10);
        assert!((wider.padj(0.01) - 0.1).abs() < 1e-15 && (wider.padj(0.02) - 0.1).abs() < 1e-15);
    }

    #[test]
    fn beta_binomial_doubled_tail_handles_u_and_j_shapes() {
        let ref_p = |k: u32, n: u32, mu: f64, rho: f64| {
            let theta = (1.0 - rho) / rho;
            let (a, b) = (mu * theta, (1.0 - mu) * theta);
            let lo: f64 = (0..=k)
                .map(|x| fmath::exp(beta_binomial_log_pmf(x, n, a, b)))
                .sum();
            let hi: f64 = (k..=n)
                .map(|x| fmath::exp(beta_binomial_log_pmf(x, n, a, b)))
                .sum();
            (2.0 * lo.min(hi)).clamp(0.0, 1.0)
        };
        // U-shaped (alpha = beta = 0.75 < 1): center k=10 gets p >= 0.9, extreme k=0 gets small p.
        let p_mid = exact_beta_binomial_two_sided_p(10, 20, 0.5, 0.4);
        let p_zero = exact_beta_binomial_two_sided_p(0, 20, 0.5, 0.4);
        let p_twenty = exact_beta_binomial_two_sided_p(20, 20, 0.5, 0.4);
        assert!((p_mid - 1.0).abs() < 1e-12 && p_zero < 0.2);
        assert!((p_zero - ref_p(0, 20, 0.5, 0.4)).abs() < 1e-11);
        assert!((p_zero - p_twenty).abs() < 1e-11);
        // J-shaped (alpha = 0.2 < 1, beta = 3.8 > 1): doubled upper tail, no 2x FPR collapse.
        for k in [0u32, 1, 5, 10, 20] {
            let got = exact_beta_binomial_two_sided_p(k, 20, 0.05, 0.2);
            let want = ref_p(k, 20, 0.05, 0.2);
            assert!(
                (got - want).abs() <= 1e-11 * want.max(1.0),
                "k={k}: {got} vs {want}"
            );
        }
        let upper_10: f64 = (10..=20)
            .map(|x| fmath::exp(beta_binomial_log_pmf(x, 20, 0.2, 3.8)))
            .sum();
        assert!(
            (exact_beta_binomial_two_sided_p(10, 20, 0.05, 0.2) - 2.0 * upper_10).abs() < 1e-11
        );
    }

    /// The former O(n) `exp` / `ln` sum over every count (oracle of the outward walk).
    #[expect(
        clippy::many_single_char_names,
        reason = "names of the published formula"
    )]
    fn bb_two_sided_full_sum(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
        let (k_obs, r) = (k.min(n), rho.clamp(1e-5, 0.99));
        let p = mu.clamp(1e-6, 1.0 - 1e-6);
        let theta = (1.0 - r) / r;
        let (a, b) = (p * theta, (1.0 - p) * theta);
        let (mut lower, mut upper) = (0.0_f64, 0.0_f64);
        for x in 0..=n {
            let pmf = fmath::exp(beta_binomial_log_pmf(x, n, a, b));
            lower += if x <= k_obs { pmf } else { 0.0 };
            upper += if x >= k_obs { pmf } else { 0.0 };
        }
        (2.0 * lower.min(upper)).clamp(0.0, 1.0)
    }

    #[test]
    fn beta_binomial_outward_walk_equals_the_full_sum() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(113);
        for i in 0..20_000 {
            let n: u32 = rng.gen_range(0..=600);
            let mu = match i % 4 {
                0 => rng.r#gen::<f64>(),
                1 => rng.r#gen::<f64>() * 1e-3,
                2 => 1.0 - rng.r#gen::<f64>() * 1e-3,
                _ => [0.0, 1e-6, 0.5, 1.0][rng.gen_range(0..4usize)],
            };
            let rho = match i % 3 {
                0 => fmath::exp(rng.r#gen::<f64>() * -11.5),
                1 => 0.99,
                _ => 1e-5,
            };
            let k = match i % 5 {
                0 => 0,
                1 => n,
                _ => rng.gen_range(0..=n),
            };
            let got = exact_beta_binomial_two_sided_p(k, n, mu, rho);
            let want = if n == 0 {
                1.0
            } else {
                bb_two_sided_full_sum(k, n, mu, rho)
            };
            assert!(
                (got - want).abs() <= 1e-9 * want + 1e-290,
                "k={k} n={n} mu={mu} rho={rho}: {got:e} vs {want:e}"
            );
            for cut in [
                0.0,
                0.01,
                0.03,
                0.5,
                1.0,
                got,
                got.next_down(),
                got.next_up(),
            ] {
                assert_eq!(
                    bb_p_at_most(k, n, mu, rho, cut),
                    got <= cut,
                    "bb_p_at_most k={k} n={n} mu={mu} rho={rho} cut={cut:e} got={got:e}"
                );
            }
        }
        assert!(!bb_p_at_most(0, 10, 0.5, 0.1, f64::NAN));
        assert!(!bb_p_at_most(0, 10, 0.5, 0.1, -1e-9));
        assert!(bb_p_at_most(0, 10, 0.5, 0.1, 1.5));
    }

    /// Reference values from exact rational arithmetic (python `fractions.Fraction`, all terms).
    const BB_EXACT: [(u32, u32, f64, f64, f64); 14] = [
        (93, 100, 0.000_15, 0.02, 1.720_582_755_569_558_3e-35),
        (20, 100, 0.000_2, 0.02, 4.858_498_575_720_8e-07),
        (0, 80, 0.97, 0.02, 4.098_006_550_775_452e-35),
        (80, 80, 0.03, 0.01, 6.471_473_163_354_59e-49),
        (0, 150, 0.6, 1e-05, 4.816_164_627_893_309e-60),
        (150, 150, 0.4, 0.0, 4.816_164_627_893_309e-60),
        (30, 60, 0.01, 0.6, 0.016_858_798_015_022_512),
        (5, 120, 0.9, 0.99, 0.194_561_728_621_393_26),
        (0, 40, 0.02, 0.99, 1.0e+00),
        (40, 40, 1.0, 0.3, 1.0e+00),
        (1, 200, 0.999, 0.001, 1.429_502_925_675_742_6e-230),
        (100, 200, 0.0, 0.05, 1.897_385_347_533_765_4e-11),
        (7, 9, 0.3, 0.4, 0.284_500_844_051_087_5),
        (150, 200, 0.2, 0.003, 8.067_210_290_856_305e-37),
    ];

    #[test]
    fn beta_binomial_p_matches_exact_rational_references() {
        for (k, n, mu, rho, want) in BB_EXACT {
            let got = exact_beta_binomial_two_sided_p(k, n, mu, rho);
            assert!(
                (got / want - 1.0).abs() < 1e-9,
                "k={k} n={n} mu={mu} rho={rho}: {got:e} vs {want:e}"
            );
        }
    }
}
