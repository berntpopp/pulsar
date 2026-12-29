//! Held-out refit of the `bb-ae` screen: `(mu, rho)` of a cell from all *other* samples.
//!
//! The in-sample fit of [`crate::splicing_ae`] contains the tested cell, so a junction seen in one
//! sample only sets its own mean and `rho`: in simulated cohorts of 25 to 100 samples its `p` stayed
//! at `1e-2` to `1e-1` whatever the read support. Cells that look unusual under that fit are
//! therefore refitted without themselves (deletion residuals), with priors that keep the smaller
//! problem well posed:
//!
//! - loadings `d_i ~ N(0, 1 / ridge)`, the ridge from the spread of the cohort's fitted loadings;
//! - intercept: the Jeffreys (Firth 1993 *Biometrika* 80:27) penalty `0.5 ln(mu (1 - mu))`, i.e. half
//!   a read of each kind, so an all-zero background keeps a finite mean of about half a read over its
//!   effective depth `sum n / (1 + (n - 1) rho)`;
//! - `ln rho_i ~ N(m, s^2)`, `(m, s)` by EM on the marginal likelihood of the cohort's junctions
//!   (empirical Bayes). An all-zero background says nothing about `rho`, so its `rho` is the prior's.
//!
//! The junction's `rho` likelihood carries the Cox-Reid (1987 *JRSS B* 49:1) adjustment
//! `-0.5 ln det(X'WX)` for the fitted mean. The tested `rho` is the posterior mean of `rho` plus
//! `mu (1 - mu) x'(X'WX)^-1 x`: the beta-binomial variance is linear in `rho`, so this matches the
//! predictive variance of the held-out cell, uncertainty of `rho` and of the mean included.
//!
//! The background cannot show which distribution its over-dispersion has, so the tested `p` is the
//! larger one of this beta-binomial and of a normal on the logit scale (`splicing_ae_logit`).

use rayon::prelude::*;

use crate::fmath;
use crate::ln_gamma_lanes::{BbCell, bb_cell_lls};
use crate::outrider_ae::{MAX_Q, RIDGE, dot};
use crate::outrider_null::digamma;
use crate::size_factors::median;
use crate::splicing::logistic;
use crate::splicing_ae::{BbAeFit, JunctionCounts, cell_p};
use crate::splicing_ae_logit::LogitSpread;
use crate::splicing_events::solve_ridge_qxq_mut;
use crate::stats::bb_p_at_most;

const DIM: usize = MAX_Q + 1;
type Mat = [[f64; DIM]; DIM];
type Coef = [f64; DIM];

/// `ln rho` support of the prior and the posterior.
const LN_RHO: (f64, f64) = (-11.512_925_464_970_229, -0.105_360_515_657_826_3);
/// Likelihood nodes of the `ln rho` posterior, `NODE_STEP` prior SDs apart and centred on the prior.
const NODES: usize = 13;
const NODE_STEP: f64 = 0.5;
/// Interpolated points per node interval.
const FINE: usize = 8;
const PRIOR_GRID: usize = 36;
/// Junctions (evenly strided) the prior is estimated on.
const PRIOR_JUNCTIONS: usize = 4_000;
const EM_ROUNDS: usize = 200;
const MIN_PRIOR_SD: f64 = 0.1;
/// Largest change of a linear predictor coefficient per step.
const MAX_STEP: f64 = 4.0;
/// Largest change of a linear predictor in the one-step deletion estimate.
const MAX_SHIFT: f64 = 12.0;
const HALVINGS: usize = 8;
const STEPS: usize = 10;
const ROUNDS: usize = 4;
/// Convergence of the coefficients (logit) and of `ln rho`.
const TOL: f64 = 0.02;

/// Empirical-Bayes priors of the held-out refits.
#[derive(Debug, Clone, PartialEq)]
struct HeldOutPrior {
    /// Mean and SD of `ln rho`.
    ln_rho: (f64, f64),
    /// Ridge of each loading.
    ridge: Vec<f64>,
}

/// One junction of the in-sample fit.
struct JunctionFit<'a> {
    k: &'a [f64],
    n: &'a [f64],
    loadings: &'a [f64],
    bias: f64,
    rho: f64,
}

impl JunctionFit<'_> {
    /// Leverage of each sample on the junction's own regression (0 where it has no reads).
    fn leverages(&self, latent: &[Vec<f64>]) -> Vec<f64> {
        let (q, t) = (self.loadings.len(), (1.0 - self.rho) / self.rho);
        let design = |h: &[f64]| {
            let mut x = [0.0; DIM];
            x[..q].copy_from_slice(h);
            x[q] = 1.0;
            x
        };
        let weights: Vec<f64> = (latent.iter().zip(self.n))
            .map(|(h, &n)| weight(n, logistic(dot(h, self.loadings) + self.bias), t))
            .collect();
        let mut info = [[0.0; DIM]; DIM];
        for (h, w) in latent.iter().zip(&weights) {
            add_outer(&mut info, h, *w);
        }
        for (i, row) in info.iter_mut().enumerate().take(q + 1) {
            row[i] += RIDGE;
        }
        // Rows of the (symmetric) inverse.
        let inverse: Vec<Coef> = (0..=q)
            .map(|c| {
                let mut mat = info;
                let mut unit = [0.0; DIM];
                unit[c] = 1.0;
                solve_ridge_qxq_mut(&mut mat, &mut unit, q + 1)
            })
            .collect();
        (latent.iter().zip(weights))
            .map(|(h, w)| {
                let x = design(h);
                let quad: f64 = (inverse.iter().zip(&x))
                    .map(|(row, xi)| xi * dot(&row[..=q], &x[..=q]))
                    .sum();
                w * quad
            })
            .collect()
    }
}

/// Mean, predictive `rho` and `p` of one cell, fitted without it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HeldOut {
    pub sample: usize,
    pub mu: f64,
    pub rho: f64,
    pub p: f64,
}

fn theta(ln_rho: f64) -> f64 {
    let rho = fmath::exp(ln_rho);
    (1.0 - rho) / rho
}

/// Quasi-likelihood weight of a logit mean `mu` over `n` reads.
fn weight(n: f64, mu: f64, t: f64) -> f64 {
    n * mu * (1.0 - mu) * (1.0 + t) / (n + t)
}

/// Add `w x x^T` for the design row `x = (h, 1)`.
fn add_outer(info: &mut Mat, h: &[f64], w: f64) {
    let q = h.len();
    for (r, row) in info.iter_mut().enumerate().take(q + 1) {
        let wr = w * h.get(r).copied().unwrap_or(1.0);
        for (dst, x) in row.iter_mut().zip(h) {
            *dst += wr * x;
        }
        row[q] += wr;
    }
}

/// Regression of one junction on the latent scores over the samples `rows` (one left out).
struct Refit<'a> {
    latent: &'a [Vec<f64>],
    junction: &'a JunctionFit<'a>,
    prior: &'a HeldOutPrior,
    rows: Vec<usize>,
}

impl Refit<'_> {
    fn q(&self) -> usize {
        self.prior.ridge.len()
    }

    fn mu(&self, beta: &Coef, sample: usize) -> f64 {
        let q = self.q();
        logistic(dot(&self.latent[sample], &beta[..q]) + beta[q])
    }

    fn cells(&self, beta: &Coef) -> Vec<BbCell> {
        (self.rows.iter())
            .map(|&s| (self.junction.k[s], self.junction.n[s], self.mu(beta, s)))
            .collect()
    }

    /// Penalised negative log-likelihood at `t`.
    fn loss(&self, beta: &Coef, t: f64) -> f64 {
        let mut sum = 0.0;
        bb_cell_lls(&self.cells(beta), t, |ll| sum -= ll);
        let q = self.q();
        let pen: f64 = (self.prior.ridge.iter().zip(beta))
            .map(|(r, b)| r * b * b)
            .sum();
        let mu = logistic(beta[q]);
        sum + 0.5 * (pen - fmath::ln(mu * (1.0 - mu)))
    }

    /// Penalised information `X'WX` of `cells` at `t`.
    fn info(&self, beta: &Coef, cells: &[BbCell], t: f64) -> Mat {
        let (mut info, q) = ([[0.0; DIM]; DIM], self.q());
        for (&s, &(_, n, mu)) in self.rows.iter().zip(cells) {
            add_outer(&mut info, &self.latent[s], weight(n, mu, t));
        }
        for (i, r) in self.prior.ridge.iter().enumerate() {
            info[i][i] += r;
        }
        info[q][q] += weight(1.0, logistic(beta[q]), t);
        info
    }

    /// One Fisher-scoring step, halved until the loss falls; returns the largest change.
    fn step(&self, beta: &mut Coef, t: f64) -> f64 {
        let (q, cells) = (self.q(), self.cells(beta));
        let mut info = self.info(beta, &cells, t);
        let mut score = [0.0; DIM];
        for (&s, &(k, n, mu)) in self.rows.iter().zip(&cells) {
            let (a, b) = (mu * t, (1.0 - mu) * t);
            let slope = digamma(k + a) - digamma(a) - digamma(n - k + b) + digamma(b);
            let resid = t * mu * (1.0 - mu) * slope;
            for (dst, x) in score.iter_mut().zip(&self.latent[s]) {
                *dst += resid * x;
            }
            score[q] += resid;
        }
        for ((dst, r), b) in score.iter_mut().zip(&self.prior.ridge).zip(&*beta) {
            *dst -= r * b;
        }
        score[q] += 0.5 - logistic(beta[q]);
        let full = solve_ridge_qxq_mut(&mut info, &mut score, q + 1);
        let (base, mut frac) = (self.loss(beta, t), 1.0);
        for _ in 0..HALVINGS {
            let (mut trial, mut change) = (*beta, 0.0_f64);
            for (b, st) in trial.iter_mut().zip(&full).take(q + 1) {
                let delta = (frac * st).clamp(-MAX_STEP, MAX_STEP);
                *b += delta;
                change = change.max(delta.abs());
            }
            if change < TOL || self.loss(&trial, t) < base {
                *beta = trial;
                return change;
            }
            frac *= 0.5;
        }
        0.0
    }

    /// Cox-Reid adjusted log-likelihood of `t` given the means of `cells`.
    fn adjusted_ll(&self, beta: &Coef, cells: &[BbCell], t: f64) -> f64 {
        let mut sum = 0.0;
        bb_cell_lls(cells, t, |ll| sum += ll);
        sum - 0.5 * ln_det(self.info(beta, cells, t), self.q() + 1)
    }

    /// Posterior mean of `ln rho` and of `rho` given the means at `beta`.
    fn rho_posterior(&self, beta: &Coef) -> (f64, f64) {
        let (cells, (mean, sd)) = (self.cells(beta), self.prior.ln_rho);
        let mut node_ll = [0.0; NODES];
        for (g, out) in node_ll.iter_mut().enumerate() {
            let t = theta((mean + sd * node_z(as_f64(g))).clamp(LN_RHO.0, LN_RHO.1));
            *out = self.adjusted_ll(beta, &cells, t);
        }
        let points: Vec<(f64, f64)> = (0..=(NODES - 1) * FINE)
            .map(|i| {
                let at = as_f64(i) / as_f64(FINE);
                let z = node_z(at);
                (mean + sd * z, interpolate(&node_ll, at) - 0.5 * z * z)
            })
            .collect();
        let top = points.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
        let (mut mass, mut ln_rho, mut rho) = (0.0, 0.0, 0.0);
        for (x, lp) in points {
            let (w, x) = (fmath::exp(lp - top), x.clamp(LN_RHO.0, LN_RHO.1));
            mass += w;
            ln_rho += w * x;
            rho += w * fmath::exp(x);
        }
        (ln_rho / mass, rho / mass)
    }

    /// The in-sample coefficients.
    fn fitted(&self) -> Coef {
        let q = self.q();
        let mut beta = [0.0; DIM];
        beta[..q].copy_from_slice(self.junction.loadings);
        beta[q] = self.junction.bias;
        beta
    }

    /// The in-sample coefficients, or the pooled background mean if that fits the others better.
    fn start(&self) -> Coef {
        let (counts, t) = (self.junction, theta(self.prior.ln_rho.0));
        let fitted = self.fitted();
        let (k, n) =
            (self.rows.iter()).fold((0.5, 1.0), |a, &s| (a.0 + counts.k[s], a.1 + counts.n[s]));
        let mut flat = [0.0; DIM];
        flat[self.q()] = fmath::ln(k / (n - k));
        if self.loss(&flat, t) < self.loss(&fitted, t) {
            flat
        } else {
            fitted
        }
    }
}

#[expect(clippy::cast_precision_loss, reason = "small grid indices")]
fn as_f64(i: usize) -> f64 {
    i as f64
}

/// Prior z-score of node position `at`.
fn node_z(at: f64) -> f64 {
    NODE_STEP * (at - 0.5 * as_f64(NODES - 1))
}

/// Cubic Lagrange interpolation of `y` (unit spacing) at position `at`.
#[expect(
    clippy::many_single_char_names,
    reason = "names of the published formula"
)]
fn interpolate(y: &[f64; NODES], at: f64) -> f64 {
    let lo = (1..NODES - 3).rev().find(|&i| as_f64(i) <= at).unwrap_or(1) - 1;
    let lo = if at >= as_f64(NODES - 3) {
        NODES - 4
    } else {
        lo
    };
    let x = at - as_f64(lo);
    let (a, b, c, d) = (x, x - 1.0, x - 2.0, x - 3.0);
    -y[lo] * b * c * d / 6.0 + y[lo + 1] * a * c * d / 2.0 - y[lo + 2] * a * b * d / 2.0
        + y[lo + 3] * a * b * c / 6.0
}

/// `ln det` of the leading `dim x dim` block of a positive-definite matrix.
fn ln_det(mut a: Mat, dim: usize) -> f64 {
    let mut sum = 0.0;
    for r in 0..dim {
        let (pivot, row) = (a[r][r].max(1e-12), a[r]);
        sum += fmath::ln(pivot);
        for sub in a.iter_mut().take(dim).skip(r + 1) {
            let fac = sub[r] / pivot;
            for (dst, v) in sub.iter_mut().zip(&row).take(dim).skip(r) {
                *dst -= fac * v;
            }
        }
    }
    sum
}

/// Refit `junction` without `sample` (module docs).
fn held_out(
    latent: &[Vec<f64>],
    junction: &JunctionFit<'_>,
    prior: &HeldOutPrior,
    sample: usize,
) -> HeldOut {
    let rows = (0..latent.len())
        .filter(|&s| s != sample && junction.n[s] > 0.0)
        .collect();
    let fit = Refit {
        latent,
        junction,
        prior,
        rows,
    };
    let mut beta = fit.start();
    let (mut ln_rho, mut rho) = fit.rho_posterior(&beta);
    for _ in 0..ROUNDS {
        let mut moved = 0.0_f64;
        for _ in 0..STEPS {
            let change = fit.step(&mut beta, theta(ln_rho));
            moved = moved.max(change);
            if change < TOL {
                break;
            }
        }
        if moved < TOL {
            break;
        }
        let old = ln_rho;
        (ln_rho, rho) = fit.rho_posterior(&beta);
        if (ln_rho - old).abs() < TOL {
            break;
        }
    }
    let (q, mu) = (fit.q(), fit.mu(&beta, sample));
    let mut x = [0.0; DIM];
    x[..q].copy_from_slice(&latent[sample]);
    x[q] = 1.0;
    let (cells, disp) = (fit.cells(&beta), theta(ln_rho));
    let mut info = fit.info(&beta, &cells, disp);
    let mut rhs = x;
    let var = dot(
        &x[..=q],
        &solve_ridge_qxq_mut(&mut info, &mut rhs, q + 1)[..=q],
    );
    let rho = (rho + mu * (1.0 - mu) * var).min(0.99);
    let reads = (junction.k[sample], junction.n[sample]);
    let mut p = cell_p(reads.0, reads.1, mu, rho);
    if p <= SCREEN_P {
        let bg_med_n = median(&cells.iter().map(|c| c.1).collect::<Vec<_>>());
        let leverage = var * weight(reads.1.min(bg_med_n), mu, disp);
        let logit_p = LogitSpread::fit(&cells, q + 1)
            .map_or(0.0, |spread| spread.two_sided_p(reads, mu, leverage));
        p = p.max(logit_p);
    }
    HeldOut { sample, mu, rho, p }
}

/// Likelihood of `ln rho` on the prior grid (maximum 1) at the in-sample means, Cox-Reid adjusted
/// for the fitted coefficients as in the refits. Outlier cells stay in: they widen the prior
/// (conservative), whereas dropping the most extreme cell of every junction biases it to small `rho`.
fn rho_likelihood(latent: &[Vec<f64>], j: &JunctionFit<'_>, prior: &HeldOutPrior) -> Vec<f64> {
    let all = Refit {
        latent,
        junction: j,
        prior,
        rows: (0..latent.len()).filter(|&s| j.n[s] > 0.0).collect(),
    };
    let beta = all.fitted();
    let cells = all.cells(&beta);
    let ll: Vec<f64> = (0..PRIOR_GRID)
        .map(|g| all.adjusted_ll(&beta, &cells, theta(grid_ln_rho(g))))
        .collect();
    let top = ll.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    ll.iter().map(|v| fmath::exp(v - top)).collect()
}

fn grid_ln_rho(g: usize) -> f64 {
    LN_RHO.0 + (LN_RHO.1 - LN_RHO.0) * as_f64(g) / as_f64(PRIOR_GRID - 1)
}

/// `(mean, sd)` of the normal prior of `ln rho` maximising the marginal likelihood (EM).
fn fit_ln_rho_prior(likelihoods: &[Vec<f64>]) -> (f64, f64) {
    let (mut mean, mut var) = (fmath::ln(0.02), 1.0_f64);
    for _ in 0..EM_ROUNDS {
        let (mut total, mut first, mut second) = (0.0, 0.0, 0.0);
        for ll in likelihoods {
            let (mut m0, mut m1, mut m2) = (0.0, 0.0, 0.0);
            for (g, l) in ll.iter().enumerate() {
                let x = grid_ln_rho(g);
                let w = l * fmath::exp(-0.5 * (x - mean).powi(2) / var);
                m0 += w;
                m1 += w * x;
                m2 += w * x * x;
            }
            if m0 > 0.0 {
                total += 1.0;
                first += m1 / m0;
                second += m2 / m0;
            }
        }
        if total <= 0.0 {
            break;
        }
        let old = (mean, var);
        mean = first / total;
        var = (second / total - mean * mean).max(MIN_PRIOR_SD * MIN_PRIOR_SD);
        if (mean - old.0).abs() + (var - old.1).abs() < 1e-6 {
            break;
        }
    }
    (mean, var.sqrt())
}

/// Estimate the priors from the in-sample fit of all junctions.
fn estimate_prior(latent: &[Vec<f64>], junctions: &[JunctionFit<'_>]) -> HeldOutPrior {
    let mut prior = HeldOutPrior {
        ln_rho: (fmath::ln(0.02), 1.0),
        ridge: (0..latent.first().map_or(0, Vec::len))
            .map(|c| loading_ridge(junctions, c))
            .collect(),
    };
    let step = junctions.len().div_ceil(PRIOR_JUNCTIONS).max(1);
    let sub: Vec<&JunctionFit<'_>> = junctions.iter().step_by(step).collect();
    let likelihoods: Vec<Vec<f64>> = (sub.par_iter())
        .map(|j| rho_likelihood(latent, j, &prior))
        .collect();
    prior.ln_rho = fit_ln_rho_prior(&likelihoods);
    prior
}

/// Ridge of loading `c`: one over its mean square, the largest 1 % set to the 99 % quantile.
fn loading_ridge(junctions: &[JunctionFit<'_>], c: usize) -> f64 {
    let mut sq: Vec<f64> = junctions.iter().map(|j| j.loadings[c].powi(2)).collect();
    sq.sort_by(f64::total_cmp);
    let cap = sq.get((sq.len().saturating_sub(1) * 99).div_euclid(100));
    let cap = cap.copied().unwrap_or(1.0);
    let mean = sq.iter().map(|v| v.min(cap)).sum::<f64>() / as_f64(sq.len().max(1));
    1.0 / mean.max(1e-6)
}

/// Screening `p` at or below which a cell is refitted: at least `SCREEN_P`, more in small cohorts,
/// where a cell weighs more in its own fit.
const SCREEN_P: f64 = 0.01;
const SCREEN_P_SAMPLES: f64 = 3.0;
/// Leverage above which a cell mostly predicts itself, so its in-sample `p` says nothing.
const SCREEN_LEVERAGE: f64 = 0.5;

/// Mean of a cell after one deletion step (Pregibon 1981 *Ann. Stat.* 9:705): the linear predictor
/// moves by `h / (1 - h)` times the working residual. A private junction pulls its own mean up so
/// far that its in-sample `p` can look ordinary; this undoes most of the pull without a refit.
fn mu_without(psi: f64, mu: f64, leverage: f64) -> f64 {
    let resid = (psi - mu) / (mu * (1.0 - mu)).max(1e-12);
    let shift = (leverage / (1.0 - leverage) * resid).clamp(-MAX_SHIFT, MAX_SHIFT);
    logistic(fmath::ln(mu / (1.0 - mu)) - shift)
}

/// Bit-exact `cell_p(k, n, mu, rho) <= cut` with early tail-sum exit.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "counts are non-negative integers below u32::MAX"
)]
fn cell_p_at_most(k: f64, n: f64, mu: f64, rho: f64, cut: f64) -> bool {
    let n_u = n.max(0.0) as u32;
    let k_u = (k.clamp(0.0, n.max(0.0)) as u32).min(n_u);
    bb_p_at_most(k_u, n_u, mu, rho, cut)
}

/// The cohort whose unusual cells are refitted.
pub(crate) struct HeldOutCohort<'a> {
    pub counts: &'a JunctionCounts,
    pub fit: &'a BbAeFit,
    pub min_n: f64,
}

impl HeldOutCohort<'_> {
    fn junction(&self, i: usize) -> JunctionFit<'_> {
        JunctionFit {
            k: &self.counts.k[i],
            n: &self.counts.n[i],
            loadings: &self.fit.decoder[i],
            bias: self.fit.bias[i],
            rho: self.fit.rho[i],
        }
    }

    /// Per junction the held-out `(mu, rho)` of the cells of samples `0..n_reported` that look
    /// unusual in sample or that determine their own fitted mean.
    pub(crate) fn refit_unusual_cells(&self, n_reported: usize) -> Vec<Vec<HeldOut>> {
        let latent = &self.fit.latent;
        let junctions: Vec<JunctionFit<'_>> =
            (0..self.fit.rho.len()).map(|i| self.junction(i)).collect();
        let prior = estimate_prior(latent, &junctions);
        let cut = SCREEN_P.max(SCREEN_P_SAMPLES / as_f64(latent.len()));
        // An outlier also raises its junction's in-sample `rho`; cap it at one prior SD above the mean.
        let max_rho = fmath::exp(prior.ln_rho.0 + prior.ln_rho.1);
        (junctions.par_iter().enumerate())
            .map(|(i, j)| {
                let (leverage, rho) = (j.leverages(latent), j.rho.min(max_rho));
                (0..n_reported)
                    .filter(|&s| {
                        let (k, n) = (j.k[s], j.n[s]);
                        n >= self.min_n && {
                            let (mu, lev) = (self.fit.mu(i, s), leverage[s]);
                            lev > SCREEN_LEVERAGE
                                || cell_p_at_most(k, n, mu, rho, cut)
                                || cell_p_at_most(k, n, mu_without(k / n, mu, lev), rho, cut)
                        }
                    })
                    .map(|s| held_out(latent, j, &prior, s))
                    .collect()
            })
            .collect()
    }
}
