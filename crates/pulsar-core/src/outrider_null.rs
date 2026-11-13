//! Null model of the cohort expression-outlier caller: empirical-Bayes variance moderation with an
//! expression trend (Smyth 2004 *SAGMB* `10.2202/1544-6115.1027`, method of moments on `log s^2`) and
//! one cohort-wide Student-`t` (scale, `df`) fitted to all statistics, so heavy-tailed log-scale
//! residuals (hypervariable genes, low counts) do not inflate the tails.

use crate::stats::ln_gamma;

/// Expression bins of the variance prior trend.
const TREND_BINS: usize = 20;
/// Candidate `df` of the pooled null (`1e6` ~ normal).
const NU_GRID: [f64; 15] = [
    2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0, 1e6,
];
/// Statistics used for the pooled fit (deterministic stride).
const FIT_MAX: usize = 500_000;

fn shift_up(mut x: f64, f: impl Fn(f64) -> f64) -> (f64, f64) {
    let mut acc = 0.0;
    while x < 10.0 {
        acc += f(x);
        x += 1.0;
    }
    (x, acc)
}

/// Digamma function (recurrence to `x >= 10`, then the asymptotic series).
#[must_use]
pub fn digamma(x: f64) -> f64 {
    let (y, acc) = shift_up(x, |v| -1.0 / v);
    let y2 = 1.0 / (y * y);
    acc + y.ln() - 0.5 / y - y2 * (1.0 / 12.0 - y2 * (1.0 / 120.0 - y2 / 252.0))
}

/// Trigamma function (recurrence to `x >= 10`, then the asymptotic series).
#[must_use]
pub fn trigamma(x: f64) -> f64 {
    let (y, acc) = shift_up(x, |v| 1.0 / (v * v));
    let y2 = 1.0 / (y * y);
    acc + 1.0 / y + 0.5 * y2 + y2 / y * (1.0 / 6.0 - y2 * (1.0 / 30.0 - y2 / 42.0))
}

/// Inverse of the (decreasing) trigamma function by bisection on `log x`.
fn trigamma_inverse(v: f64) -> f64 {
    let (mut lo, mut hi) = ((1e-8_f64).ln(), (1e8_f64).ln());
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        if trigamma(mid.exp()) > v {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi).exp()
}

/// Posterior gene variances `(s^2_post, d + d0)` from residual variances `s2` with `df` each and an
/// expression-binned prior (`level` = gene mean); `d0 = inf` when no extra spread is left.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "gene counts fit in f64")]
pub fn moderate_variances(s2: &[f64], df: f64, level: &[f64]) -> (Vec<f64>, f64) {
    let g = s2.len();
    if g <= TREND_BINS || df <= 0.0 {
        return (s2.to_vec(), df);
    }
    let shift = digamma(df / 2.0) - (df / 2.0).ln();
    let e: Vec<f64> = s2.iter().map(|&v| v.max(1e-12).ln() - shift).collect();
    let mut order: Vec<usize> = (0..g).collect();
    order.sort_by(|&a, &b| level[a].total_cmp(&level[b]));
    let mut bin = vec![0usize; g];
    for (rank, &i) in order.iter().enumerate() {
        bin[i] = (rank * TREND_BINS).div_euclid(g);
    }
    let (mut sum, mut cnt) = ([0.0_f64; TREND_BINS], [0.0_f64; TREND_BINS]);
    for (&b, &x) in bin.iter().zip(&e) {
        sum[b] += x;
        cnt[b] += 1.0;
    }
    let prior: Vec<f64> = bin.iter().map(|&b| sum[b] / cnt[b].max(1.0)).collect();
    let ss: f64 = e.iter().zip(&prior).map(|(x, p)| (x - p).powi(2)).sum();
    let v = ss / (g - TREND_BINS) as f64 - trigamma(df / 2.0);
    if v <= 0.0 {
        return (prior.iter().map(|p| p.exp()).collect(), f64::INFINITY);
    }
    let d0 = 2.0 * trigamma_inverse(v);
    let post = s2
        .iter()
        .zip(&prior)
        .map(|(&s, &p)| (d0 * p.exp() + df * s) / (d0 + df))
        .collect();
    (post, df + d0)
}

fn t_log_density(x: f64, nu: f64) -> f64 {
    ln_gamma(f64::midpoint(nu, 1.0))
        - ln_gamma(nu / 2.0)
        - 0.5 * (nu * core::f64::consts::PI).ln()
        - f64::midpoint(nu, 1.0) * (x * x / nu).ln_1p()
}

/// Maximum-likelihood `(scale, df)` of a centred Student-`t` over `stats` (`df` on a grid, scale by EM).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "sample sizes fit in f64")]
pub fn fit_pooled_t(stats: &[f64]) -> (f64, f64) {
    let step = stats.len().div_euclid(FIT_MAX).max(1);
    let x: Vec<f64> = stats
        .iter()
        .step_by(step)
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    if x.len() < 10 {
        return (1.0, 1e6);
    }
    let n = x.len() as f64;
    let mut best = (f64::NEG_INFINITY, 1.0, 1e6);
    for &nu in &NU_GRID {
        let mut s2 = x.iter().map(|v| v * v).sum::<f64>() / n;
        for _ in 0..100 {
            let next = x
                .iter()
                .map(|v| v * v * (nu + 1.0) / (nu + v * v / s2))
                .sum::<f64>()
                / n;
            let done = (next / s2 - 1.0).abs() < 1e-9;
            s2 = next.max(1e-12);
            if done {
                break;
            }
        }
        let sc = s2.sqrt();
        let ll = x.iter().map(|v| t_log_density(v / sc, nu)).sum::<f64>() - n * sc.ln();
        if ll > best.0 {
            best = (ll, sc, nu);
        }
    }
    (best.1, best.2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn special_functions_match_known_values() {
        assert!((digamma(1.0) + core::f64::consts::EULER_GAMMA).abs() < 1e-10);
        assert!((trigamma(1.0) - core::f64::consts::PI.powi(2) / 6.0).abs() < 1e-10);
        assert!((trigamma(0.5) - core::f64::consts::PI.powi(2) / 2.0).abs() < 1e-9);
        assert!((trigamma_inverse(trigamma(3.7)) - 3.7).abs() < 1e-8);
    }
}
