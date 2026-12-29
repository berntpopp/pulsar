//! Null model of the cohort expression-outlier caller: empirical-Bayes variance moderation with an
//! expression trend (Smyth 2004 *SAGMB* `10.2202/1544-6115.1027`, method of moments on `log s^2`) and
//! Student-`t` (scale, `df`) fitted per stratum and sign to all statistics, so skewed, heavy-tailed
//! log-scale residuals (log-Gamma noise, hypervariable genes, low counts) do not inflate the tails.

use crate::fmath;
use crate::stats::{StudentT, ln_gamma, student_t_two_sided_p};

/// Expression bins of the variance prior trend.
const TREND_BINS: usize = 20;
/// Candidate `df` of the pooled null (`1e6` ~ normal).
const NU_GRID: [f64; 15] = [
    2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0, 1e6,
];
/// Statistics used for the pooled fit (deterministic stride).
const FIT_MAX: usize = 500_000;

fn shift_up(mut x: f64, f: impl Fn(f64) -> f64) -> (f64, f64) {
    if !x.is_finite() || x <= 0.0 {
        return (f64::NAN, f64::NAN);
    }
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
    acc + fmath::ln(y) - 0.5 / y - y2 * (1.0 / 12.0 - y2 * (1.0 / 120.0 - y2 / 252.0))
}

/// Trigamma function (recurrence to `x >= 10`, then the asymptotic series).
#[must_use]
pub fn trigamma(x: f64) -> f64 {
    let (y, acc) = shift_up(x, |v| 1.0 / (v * v));
    let y2 = 1.0 / (y * y);
    acc + 1.0 / y + 0.5 * y2 + y2 / y * (1.0 / 6.0 - y2 * (1.0 / 30.0 - y2 / 42.0))
}

/// Inverse of the (decreasing) trigamma function by bisection on `log x`.
pub(crate) fn trigamma_inverse(v: f64) -> f64 {
    let (mut lo, mut hi) = (fmath::ln(1e-8_f64), fmath::ln(1e8_f64));
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        if trigamma(fmath::exp(mid)) > v {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    fmath::exp(f64::midpoint(lo, hi))
}

/// Bin of each gene by rank of `level` (`0..bins`).
#[must_use]
pub fn rank_bins(level: &[f64], bins: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..level.len()).collect();
    order.sort_by(|&a, &b| level[a].total_cmp(&level[b]));
    let mut out = vec![0usize; level.len()];
    for (rank, &i) in order.iter().enumerate() {
        out[i] = (rank * bins).div_euclid(level.len().max(1)).min(bins - 1);
    }
    out
}

/// Per-bin mean of `e` over unflagged genes.
fn bin_prior(e: &[f64], bin: &[usize], flag: &[bool]) -> Vec<f64> {
    let (mut sum, mut cnt) = ([0.0_f64; TREND_BINS], [0.0_f64; TREND_BINS]);
    for ((&b, &x), &f) in bin.iter().zip(e).zip(flag) {
        if !f {
            sum[b] += x;
            cnt[b] += 1.0;
        }
    }
    bin.iter().map(|&b| sum[b] / cnt[b].max(1.0)).collect()
}

/// Posterior gene variances `(s^2_post, d + d0, unshrunk)` from residual variances `s2` with `df`
/// each and an expression-binned prior (`level` = gene mean). Robust: genes more than 3 SD above the
/// prior (hypervariable) keep their own `s^2` and are flagged, and the prior is re-estimated without
/// them; `d0 = inf` when no extra spread is left.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "gene counts fit in f64")]
pub fn moderate_variances(s2: &[f64], df: f64, level: &[f64]) -> (Vec<f64>, f64, Vec<bool>) {
    let g = s2.len();
    if g <= TREND_BINS || df <= 0.0 {
        return (s2.to_vec(), df, vec![false; g]);
    }
    let shift = digamma(df / 2.0) - fmath::ln(df / 2.0);
    let e: Vec<f64> = s2
        .iter()
        .map(|&v| fmath::ln(v.max(1e-12)) - shift)
        .collect();
    let bin = rank_bins(level, TREND_BINS);
    let (mut flag, mut prior, mut v) = (vec![false; g], Vec::new(), 0.0);
    for _ in 0..2 {
        prior = bin_prior(&e, &bin, &flag);
        let kept = flag.iter().filter(|f| !**f).count();
        let ss: f64 = e
            .iter()
            .zip(&prior)
            .zip(&flag)
            .filter(|(_, f)| !**f)
            .map(|((x, p), _)| (x - p).powi(2))
            .sum();
        v = ss / (kept.saturating_sub(TREND_BINS).max(1)) as f64 - trigamma(df / 2.0);
        let cut = 3.0 * (trigamma(df / 2.0) + v.max(0.0)).sqrt();
        flag = e.iter().zip(&prior).map(|(x, p)| x - p > cut).collect();
    }
    let keep_own = |i: usize, shrunk: f64| if flag[i] { s2[i] } else { shrunk };
    if v <= 0.0 {
        let post = (0..g).map(|i| keep_own(i, fmath::exp(prior[i]))).collect();
        return (post, f64::INFINITY, flag);
    }
    let d0 = 2.0 * trigamma_inverse(v);
    // limma fitFDist: s0^2 = exp(mean e + digamma(d0/2) - ln(d0/2)), e = df-corrected log s^2 (Smyth 2004).
    let bias = digamma(d0 / 2.0) - fmath::ln(d0 / 2.0);
    let post = (0..g)
        .map(|i| {
            keep_own(
                i,
                (d0 * fmath::exp(prior[i] + bias) + df * s2[i]) / (d0 + df),
            )
        })
        .collect();
    (post, df + d0, flag)
}

/// `t'` with the same two-sided tail under `t(df_to)` as `t` under `t(df_from)` (sign kept).
#[must_use]
pub fn map_t_df(t: f64, df_from: f64, df_to: f64) -> f64 {
    let target = student_t_two_sided_p(t, df_from);
    if target >= 1.0 {
        return 0.0;
    }
    let to = StudentT::new(df_to.min(1e6));
    let (mut lo, mut hi) = (0.0_f64, 1e3_f64);
    for _ in 0..100 {
        let mid = f64::midpoint(lo, hi);
        let next = if to.tail(mid, target) > target {
            (mid, hi)
        } else {
            (lo, mid)
        };
        // A step that leaves the state unchanged repeats forever: the remaining steps are no-ops.
        if next.0.to_bits() == lo.to_bits() && next.1.to_bits() == hi.to_bits() {
            break;
        }
        (lo, hi) = next;
    }
    f64::midpoint(lo, hi).copysign(t)
}

fn t_log_density(x: f64, nu: f64) -> f64 {
    ln_gamma(f64::midpoint(nu, 1.0))
        - ln_gamma(nu / 2.0)
        - 0.5 * fmath::ln(nu * core::f64::consts::PI)
        - f64::midpoint(nu, 1.0) * fmath::ln_1p(x * x / nu)
}

/// Profile log-likelihood of `df = nu` (scale by EM) and the scale.
#[expect(clippy::cast_precision_loss, reason = "sample sizes fit in f64")]
fn profile(x: &[f64], nu: f64) -> (f64, f64) {
    let n = x.len() as f64;
    let mut s2 = x.iter().map(|v| v * v).sum::<f64>() / n;
    if s2 <= 1e-12 {
        s2 = 1e-12;
    } else {
        for _ in 0..200 {
            let next = x
                .iter()
                .map(|v| v * v * (nu + 1.0) / (nu + v * v / s2))
                .sum::<f64>()
                / n;
            let done = (next / s2 - 1.0).abs() < 1e-12;
            s2 = next.max(1e-12);
            if done {
                break;
            }
        }
    }
    let sc = s2.sqrt();
    (
        x.iter().map(|v| t_log_density(v / sc, nu)).sum::<f64>() - n * fmath::ln(sc),
        sc,
    )
}

/// Maximum-likelihood `(scale, df)` of a centred Student-`t` over `stats`: scale by EM, `df` by a
/// grid (incl. ~normal) refined by golden-section search on `log df`.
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
    if x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64 <= 1e-12 {
        return (1e-6, 1e6);
    }
    let ll = |lnu: f64| profile(&x, fmath::exp(lnu)).0;
    let grid: Vec<f64> = NU_GRID.iter().copied().map(fmath::ln).collect();
    let best = grid
        .iter()
        .enumerate()
        .map(|(i, &g)| (i, ll(g)))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(0, |(i, _)| i);
    let (mut lo, mut hi) = (
        grid[best.saturating_sub(1)],
        grid[(best + 1).min(grid.len() - 1)],
    );
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = (hi - phi * (hi - lo), lo + phi * (hi - lo));
    let (mut fc, mut fd) = (ll(c), ll(d));
    for _ in 0..60 {
        if fc > fd {
            (hi, d, fd) = (d, c, fc);
            c = hi - phi * (hi - lo);
            fc = ll(c);
        } else {
            (lo, c, fc) = (c, d, fd);
            d = lo + phi * (hi - lo);
            fd = ll(d);
        }
    }
    let nu = fmath::exp(f64::midpoint(lo, hi));
    (profile(&x, nu).1, nu)
}

/// Negative-binomial log-likelihood of counts `k` under means `mu` and size `theta`
/// (`Var = mu + mu^2 / theta`), dropping the `-ln k!` term that does not depend on `theta`.
#[cfg(test)]
pub(crate) fn nb_log_likelihood(k: &[f64], mu: &[f64], theta: f64) -> f64 {
    let lg = ln_gamma(theta);
    k.iter()
        .zip(mu)
        .map(|(&k, &m)| {
            ln_gamma(k + theta) - lg - theta * fmath::ln_1p(m / theta)
                + k * fmath::ln(m / (theta + m))
        })
        .sum()
}

/// `theta` bounds of [`fit_nb_theta`] and its stop on the `ln theta` step.
const LN_THETA: (f64, f64) = (-4.605_170_185_988_091, 6.907_755_278_982_137);
const THETA_TOL: f64 = 1e-11;

/// Score and curvature in `t = ln theta` of the NB log-likelihood without its `-ln k!` term,
/// `sum ln Gamma(k + theta) - ln Gamma(theta) - theta ln(1 + mu / theta) + k ln(mu / (theta + mu))`.
pub(crate) fn nb_theta_score(k: &[f64], mu: &[f64], t: f64) -> (f64, f64) {
    let th = fmath::exp(t);
    let (psi0, psi1) = (digamma(th), trigamma(th));
    let (mut s, mut ds) = (0.0, 0.0);
    for (&k, &m) in k.iter().zip(mu) {
        let inv = 1.0 / (th + m);
        s += digamma(k + th) - psi0 - fmath::ln_1p(m / th) + (m - k) * inv;
        ds += trigamma(k + th) - psi1 + 1.0 / th + (k - th - 2.0 * m) * inv * inv;
    }
    (th * s, th * s + th * th * ds)
}

/// Maximum-likelihood NB size `theta` of counts `k` given per-sample means `mu` (OUTRIDER's
/// per-gene dispersion, Brechtmann 2018), bounded to `[1e-2, 1e3]`: the root of the score in
/// `ln theta` by Newton steps from the moment estimate, safeguarded by bisection of the bracket.
#[must_use]
pub fn fit_nb_theta(k: &[f64], mu: &[f64]) -> f64 {
    let (mut lo, mut hi) = LN_THETA;
    // Bracket ends become `true` once the score there is known (bisection only between known ends).
    let mut known = (false, false);
    let (var, mean2) = k.iter().zip(mu).fold((0.0, 0.0), |(v, q), (&k, &m)| {
        (v + (k - m) * (k - m) - k, q + m * m)
    });
    let mut t = fmath::ln(mean2 / var.max(1e-300)).clamp(lo, hi);
    for _ in 0..200 {
        let (g, h) = nb_theta_score(k, mu, t);
        if g > 0.0 {
            (lo, known.0) = (t, true);
        } else {
            (hi, known.1) = (t, true);
        }
        let newton = t - g / h;
        let next = if h < 0.0 && newton > lo && newton < hi {
            newton
        } else if !known.1 && g > 0.0 {
            hi
        } else if !known.0 && g <= 0.0 {
            lo
        } else {
            f64::midpoint(lo, hi)
        };
        if (next - t).abs() <= THETA_TOL || (hi - lo) <= THETA_TOL {
            return fmath::exp(next.clamp(LN_THETA.0, LN_THETA.1));
        }
        t = next;
    }
    fmath::exp(t)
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
        for bad in [0.0, -1e20, f64::NEG_INFINITY, f64::NAN] {
            assert!(digamma(bad).is_nan(), "digamma({bad}) must be NaN");
            assert!(trigamma(bad).is_nan(), "trigamma({bad}) must be NaN");
        }
        assert_eq!(fit_pooled_t(&[0.0; 50]), (1e-6, 1e6));
    }

    /// Pre-optimisation `map_t_df`, the bit-identity reference.
    fn map_t_df_ref(t: f64, df_from: f64, df_to: f64) -> f64 {
        let target = student_t_two_sided_p(t, df_from);
        if target >= 1.0 {
            return 0.0;
        }
        let to = df_to.min(1e6);
        let (mut lo, mut hi) = (0.0_f64, 1e3_f64);
        for _ in 0..100 {
            let mid = f64::midpoint(lo, hi);
            if student_t_two_sided_p(mid, to) > target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        f64::midpoint(lo, hi).copysign(t)
    }

    fn map_grid() -> Vec<(f64, f64, f64)> {
        let ts = (0..=120).map(|i| f64::from(i - 60) / 4.0).chain([
            1e-13,
            1e-9,
            1e-4,
            40.0,
            1e3,
            1e5,
            -0.0,
            f64::NAN,
            f64::INFINITY,
        ]);
        let dfs = [
            0.5, 1.0, 1.5, 2.0, 3.0, 4.5, 7.0, 12.0, 30.0, 97.0, 1e3, 1e7,
        ];
        let mut out = Vec::new();
        for t in ts {
            for a in dfs {
                out.extend(dfs.iter().map(|&b| (t, a, a + b)));
            }
        }
        out
    }

    #[test]
    fn map_t_df_is_bit_identical_to_reference() {
        for (t, a, b) in map_grid() {
            let (got, want) = (map_t_df(t, a, b), map_t_df_ref(t, a, b));
            assert_eq!(got.to_bits(), want.to_bits(), "t={t} df_from={a} df_to={b}");
        }
    }

    /// `cargo test --release -p pulsar-core map_t_df_bench -- --ignored --nocapture`
    #[test]
    #[ignore = "micro-benchmark"]
    fn map_t_df_bench() {
        // Production-like: hypervariable-gene t over ~100 samples, df ~ 80 -> d + d0.
        let grid: Vec<_> = (0..4000)
            .map(|i| {
                (
                    f64::from(i - 2000) / 250.0,
                    80.0,
                    80.0 + f64::from(i % 7) * 20.0,
                )
            })
            .collect();
        let time = |f: fn(f64, f64, f64) -> f64| {
            let start = std::time::Instant::now();
            let acc: f64 = grid.iter().map(|&(t, a, b)| f(t, a, b)).sum();
            (start.elapsed(), acc)
        };
        let (old, a0) = time(map_t_df_ref);
        let (new, a1) = time(map_t_df);
        assert_eq!(a0.to_bits(), a1.to_bits());
        println!(
            "map_t_df {} calls: old {old:?}, new {new:?}, speedup {:.2}x",
            grid.len(),
            old.as_secs_f64() / new.as_secs_f64()
        );
    }
}
