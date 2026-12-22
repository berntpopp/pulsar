//! Second over-dispersion family of the held-out test (`splicing_ae_loo`): normal on the logit scale.
//!
//! A beta-binomial fitted to a background with shares around 0.93 leaves almost no mass below 0.5:
//! its tail falls as a high power of the share. Biological variation of a splicing ratio is often
//! closer to normal on the logit scale, whose tail is much longer, and the background cannot tell the
//! two apart. A held-out cell therefore has to be unusual under both, i.e. gets the larger `p`.
//!
//! `K_s ~ Binomial(n_s, logistic(eta_s + m + Z tau sqrt(1 + h_s)))`, `Z ~ N(0, 1)`, with `eta` the
//! held-out linear predictor and `h_s` the leverage of the cell. Shift `m` and variance `tau^2` come
//! from the other samples' empirical logits `e_i = logit((k + 0.5) / (n + 1)) - eta_i`, whose sampling
//! variances are `v_i = 1 / (k + 0.5) + 1 / (n - k + 0.5)`: the moment equation
//! `sum w_i (e_i - m)^2 = f`, `w_i = 1 / (tau^2 + v_i)`, `f` the residual degrees of freedom (Paule &
//! Mandel 1982 *J Res NBS* 87:377). A share made of several junctions varies more to one side, so the
//! same equation over the samples on one side of `m` gives that side its own `tau` if it is larger
//! (a two-piece normal). Only samples with at least 5 expected reads of either kind count for that:
//! with fewer the empirical logit is skewed by itself, whatever the share does.
//!
//! `tau^2` is an estimate with variance `2 / sum w_i^2`, so the normal tail is replaced by that of
//! Student's `t` at the same quantile, with Satterthwaite's `(tau^2 + v_s)^2 sum w_i^2` degrees of
//! freedom (at most the residual ones; `v_s = 1 / (n_s mu (1 - mu))`): few when the tested sample is
//! much deeper than the ones `tau^2` was learnt from.
//!
//! A background without visible over-dispersion, such as one without any read of the junction, has
//! `tau = 0` and says nothing about this family: only the beta-binomial `p` counts there, and
//! private junctions keep theirs.

use crate::fmath;
use crate::ln_gamma_lanes::BbCell;
use crate::splicing::logistic;
use crate::stats::{ln_gamma, student_t_two_sided_p};

/// Quadrature nodes `Z = sinh(u)`, `|u| <= NODES * STEP` (`|Z| <= 37`).
const NODES: i32 = 86;
const STEP: f64 = 0.05;
const BISECTIONS: usize = 50;
/// Largest `tau^2` considered.
const MAX_TAU2: f64 = 100.0;
/// Expected reads of either kind from which an empirical logit is about normal.
const MIN_EXPECTED: f64 = 5.0;

/// Spread of the background on one side of its centre.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Side {
    tau2: f64,
    /// `sum w_i^2` of the samples it comes from.
    info: f64,
    df: f64,
}

/// Centre of a junction's background on the logit scale (relative to the fitted means) and its spread
/// below and above.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LogitSpread {
    shift: f64,
    below: Side,
    above: Side,
}

fn logit(p: f64) -> f64 {
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    fmath::ln(p / (1.0 - p))
}

/// Mean of the residuals `(e, v)` weighted by `1 / (tau2 + v)`.
fn centre(resid: &[(f64, f64)], tau2: f64) -> f64 {
    let (sum, total) = (resid.iter()).fold((0.0, 0.0), |(s, t), &(e, v)| {
        let w = 1.0 / (tau2 + v);
        (s + w * e, t + w)
    });
    sum / total
}

/// Solution of the moment equation of `resid` around `mid(tau2)`; `tau2 = 0` if the sampling
/// variances explain the deviations.
fn solve(resid: &[(f64, f64)], df: f64, mid: impl Fn(f64) -> f64) -> Side {
    let excess = |tau2: f64| {
        let m = mid(tau2);
        let dev: f64 = (resid.iter())
            .map(|&(e, v)| (e - m).powi(2) / (tau2 + v))
            .sum();
        dev > df
    };
    let (mut lo, mut hi) = (0.0, if excess(0.0) { MAX_TAU2 } else { 0.0 });
    for _ in 0..BISECTIONS {
        let tau2 = f64::midpoint(lo, hi);
        if excess(tau2) {
            lo = tau2;
        } else {
            hi = tau2;
        }
    }
    Side {
        tau2: hi,
        info: resid.iter().map(|(_, v)| (hi + v).powi(-2)).sum(),
        df,
    }
}

impl LogitSpread {
    /// Fit to the background `cells` (`k`, `n`, fitted mean) of a model with `params` coefficients;
    /// `None` without a degree of freedom or without over-dispersion.
    #[expect(clippy::cast_precision_loss, reason = "sample counts fit in f64")]
    pub(crate) fn fit(cells: &[BbCell], params: usize) -> Option<Self> {
        let df = cells.len().checked_sub(params).filter(|&d| d > 0)? as f64;
        let resid: Vec<(f64, f64)> = (cells.iter())
            .map(|&(k, n, mu)| {
                let (a, b) = (k + 0.5, n - k + 0.5);
                (fmath::ln(a / b) - logit(mu), 1.0 / a + 1.0 / b)
            })
            .collect();
        let both = solve(&resid, df, |tau2| centre(&resid, tau2));
        if both.tau2 <= 0.0 {
            return None;
        }
        let shift = centre(&resid, both.tau2);
        let share = df / cells.len() as f64;
        let [below, above] = [true, false].map(|low| {
            let part: Vec<(f64, f64)> = (resid.iter().zip(cells))
                .filter(|((e, _), (_, n, mu))| {
                    (*e < shift) == low && n * mu.min(1.0 - mu) >= MIN_EXPECTED
                })
                .map(|(r, _)| *r)
                .collect();
            let side = solve(&part, share * part.len() as f64, |_| shift);
            if side.tau2 > both.tau2 { side } else { both }
        });
        Some(Self {
            shift,
            below,
            above,
        })
    }

    /// Two-sided (doubled tail) `p` of `k` of `n` reads at the fitted mean `mu` with leverage `lev`.
    pub(crate) fn two_sided_p(&self, (k, n): (f64, f64), mu: f64, lev: f64) -> f64 {
        let eta = logit(mu) + self.shift;
        let sd = |side: Side| (side.tau2 * (1.0 + lev.max(0.0))).sqrt();
        let (sd_below, sd_above) = (sd(self.below), sd(self.above));
        let ln_c = ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0);
        let (mut mass, mut up, mut down) = (0.0, 0.0, 0.0);
        for node in -NODES..=NODES {
            let grow = fmath::exp(f64::from(node) * STEP);
            let (dev, step) = (0.5 * (grow - 1.0 / grow), f64::midpoint(grow, 1.0 / grow));
            let weight = step * fmath::exp(-0.5 * dev * dev);
            let at = eta + dev * if node < 0 { sd_below } else { sd_above };
            mass += weight;
            up += weight * upper_tail(k, n, at, ln_c);
            down += weight * upper_tail(n - k, n, -at, ln_c);
        }
        let side = if down < up { self.below } else { self.above };
        let p = (2.0 * up.min(down) / mass).min(1.0);
        let share = logistic(eta);
        let var = side.tau2 + 1.0 / (n * share * (1.0 - share)).max(1e-12);
        student_t_two_sided_p(normal_quantile(p), (var * var * side.info).min(side.df))
    }
}

/// Two-sided normal tail beyond `z > 0`: Laplace's continued fraction for Mills' ratio (Abramowitz &
/// Stegun 26.2.14), relative error below `1e-6` from `z = 0.4`.
fn normal_two_sided_p(z: f64) -> f64 {
    let fraction = (1..=300).rev().fold(z, |rest, i| z + f64::from(i) / rest);
    (fmath::exp(-0.5 * z * z) * (2.0 / std::f64::consts::PI).sqrt() / fraction).min(1.0)
}

/// `z >= 0` with two-sided normal tail `p`.
fn normal_quantile(p: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 40.0);
    for _ in 0..BISECTIONS {
        let mid = f64::midpoint(lo, hi);
        if normal_two_sided_p(mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi)
}

/// `P(K >= k)` for `K ~ Binomial(n, logistic(eta))`, `ln_c = ln C(n, k)`.
fn upper_tail(k: f64, n: f64, eta: f64, ln_c: f64) -> f64 {
    if k <= 0.0 {
        return 1.0;
    }
    let odds = fmath::exp(eta);
    // ln p and ln (1 - p) without cancellation.
    let (ln_p, ln_q) = (-fmath::ln_1p(1.0 / odds), -fmath::ln_1p(odds));
    let pmf = fmath::exp(ln_c + k * ln_p + (n - k) * ln_q);
    if k > n * logistic(eta) {
        return (pmf + tail_sum(pmf, k, n, odds)).min(1.0);
    }
    (1.0 - tail_sum(pmf, n - k, n, 1.0 / odds)).max(0.0)
}

/// Sum of the binomial terms beyond `k` successes, from the term `pmf` at `k`.
fn tail_sum(pmf: f64, k: f64, n: f64, odds: f64) -> f64 {
    let (mut at, mut term, mut sum) = (k, pmf, 0.0);
    while at < n {
        term *= (n - at) / (at + 1.0) * odds;
        sum += term;
        at += 1.0;
        if term <= 1e-15 * sum || term <= f64::MIN_POSITIVE {
            break;
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    fn background(tau: f64, n: f64) -> Vec<(f64, f64, f64)> {
        // Eight fixed offsets of variance 1: enough for a moment estimator.
        (0..40)
            .map(|i| {
                let z = f64::from(i % 8) - 3.5;
                let p = logistic(2.0 + tau * z / 5.25_f64.sqrt());
                ((n * p).round(), n, logistic(2.0))
            })
            .collect()
    }

    #[test]
    fn binomial_tails_match_direct_sums() {
        for (k, n, eta) in [(0.0, 12.0, -1.0), (7.0, 12.0, 0.4), (12.0, 12.0, 2.0)] {
            let p = logistic(eta);
            let pmf = |j: i32| {
                (0..j).fold(1.0, |a, i| a * (n - f64::from(i)) / f64::from(i + 1))
                    * p.powi(j)
                    * (1.0 - p).powi(12 - j)
            };
            let want: f64 = (0..=12).filter(|&j| f64::from(j) >= k).map(pmf).sum();
            let ln_c = ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0);
            let got = upper_tail(k, n, eta, ln_c);
            assert!((got - want).abs() < 1e-12 * want.max(1e-3), "{got} {want}");
        }
    }

    #[test]
    fn spread_of_the_background_is_recovered_and_zero_without_over_dispersion() {
        let sds = |cells: &[BbCell]| {
            LogitSpread::fit(cells, 1).map(|s| (s.shift, s.below.tau2.sqrt(), s.above.tau2.sqrt()))
        };
        let near = |a: f64, b: f64| (a - b).abs() < 0.03;
        let wide = sds(&background(0.8, 5_000.0));
        assert!(
            wide.is_some_and(|(m, lo, hi)| near(m, 0.0) && near(lo, 0.8) && near(hi, 0.8)),
            "{wide:?}"
        );
        // One long side: every eighth sample 2 logits lower.
        let mut skewed = background(0.1, 5_000.0);
        for c in skewed.iter_mut().step_by(8) {
            c.0 = (5_000.0 * logistic(0.0)).round();
        }
        let got = sds(&skewed);
        assert!(got.is_some_and(|(_, lo, hi)| lo > 2.0 * hi), "{got:?}");
        assert_eq!(LogitSpread::fit(&background(0.0, 200.0), 1), None);
        assert_eq!(LogitSpread::fit(&background(0.8, 200.0), 40), None);
    }

    #[test]
    fn over_dispersion_on_the_logit_scale_softens_the_p() {
        // 95 of 260 reads against a background of 0.88 +- 0.8 logits: z of about 3.2.
        let s = LogitSpread::fit(&background(0.8, 300.0), 1).map(|s| {
            let p = s.two_sided_p((95.0, 260.0), logistic(2.0), 0.0);
            (p, s.two_sided_p((229.0, 260.0), logistic(2.0), 0.0))
        });
        assert!(
            s.is_some_and(|(far, near)| (1e-3..1e-2).contains(&far) && near > 0.8),
            "{s:?}"
        );
    }

    #[test]
    fn a_junction_nobody_else_uses_has_no_second_family() {
        assert_eq!(LogitSpread::fit(&[(0.0, 100.0, 1e-4); 24], 2), None);
    }

    #[test]
    fn normal_quantiles_match_known_values() {
        for (p, z) in [(0.05, 1.959_964), (1e-4, 3.890_592), (1e-10, 6.466_951)] {
            assert!((normal_quantile(p) - z).abs() < 1e-5, "{p}");
        }
    }
}
