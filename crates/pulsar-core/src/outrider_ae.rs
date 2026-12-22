//! Count-scale negative-binomial autoencoder mean of the cohort expression-outlier caller
//! (`--null nb-ae`, #367), implemented from Brechtmann et al. 2018 *AJHG* 103:907
//! (doi:10.1016/j.ajhg.2018.10.025) and its supplementary methods.
//!
//! Model: `x_ij = ln((k_ij + 1) / s_j)` centred per gene, latent `H = X^T E` (samples x `q`),
//! `mu_ij = s_j exp(h_j . d_i + b_i)`, counts `NB(mu_ij, theta_i)`. All samples are fitted (no
//! leave-one-out). Initialisation: `E = D^T` = top-`q` PCA of `X`, `b` = gene mean of `x`. Then a
//! fixed number of alternating rounds on the total NB loss:
//! 1. per gene, a damped Fisher-scoring step of `(d_i, b_i)` given `H` (tiny ridge on `d_i`);
//! 2. the encoder step: `E` enters the loss only through `H = X^T E`, and with genes >> samples
//!    `X^T` has full column rank `n - 1` (centred), so the optimal `E` step is the per-sample
//!    Fisher-scoring step of `h_j` given `D, b` with `H` re-centred (the mean moves into `b`);
//! 3. per gene, the ML `theta` (bounded `[1e-2, 1e3]`, [`fit_nb_theta`]).
//!
//! Stops after [`ROUNDS`] rounds or when the relative change of the total NB negative
//! log-likelihood is below `1e-4`. No cells are excluded or clamped (as in the paper; an outlier
//! pulls its own fitted mean somewhat); only `ln mu` is clamped to `[-20, 25]` for numerical safety. Deterministic: parallel over genes or samples, each
//! reduction in a fixed order.

use rayon::prelude::*;

use crate::fmath;
use crate::outrider_null::fit_nb_theta;
use crate::splicing::{power_iter_svd_vec, solve_ridge_qxq};
use crate::stats::ln_gamma;

/// Largest latent dimension (the Fisher systems are fixed-size `DIM x DIM`).
pub const MAX_Q: usize = 31;
const DIM: usize = MAX_Q + 1;
/// Maximum alternating rounds and the relative loss-change stop.
pub const ROUNDS: usize = 15;
const TOL: f64 = 1e-4;
/// Ridge on the decoder and latent coordinates (numerical stability and scale balance only).
pub(crate) const RIDGE: f64 = 1e-6;
/// Fisher steps of the latent scores of a sample outside the fit.
const PROJECT_STEPS: usize = 25;
const HALVINGS: usize = 8;
const LN_MU: (f64, f64) = (-20.0, 25.0);
/// Genes per block of the deterministic parallel Gram reduction.
const GRAM_BLOCK: usize = 512;

/// Fitted NB autoencoder: means `mu[gene][sample]` (raw-count scale) and gene sizes `theta`.
#[derive(Debug, Clone, PartialEq)]
pub struct NbAeFit {
    pub mu: Vec<Vec<f64>>,
    pub theta: Vec<f64>,
    /// Rounds run (`<= ROUNDS`).
    pub rounds: usize,
}

struct Model {
    /// Latent coordinates `h_j` (samples x `q`).
    h: Vec<Vec<f64>>,
    /// Decoder rows `d_i` (genes x `q`).
    d: Vec<Vec<f64>>,
    b: Vec<f64>,
    theta: Vec<f64>,
    ln_sf: Vec<f64>,
}

impl Model {
    fn ln_mu(&self, g: usize, s: usize) -> f64 {
        (dot(&self.h[s], &self.d[g]) + self.b[g] + self.ln_sf[s]).clamp(LN_MU.0, LN_MU.1)
    }
}

/// One observation of a GLM with linear predictor `eta = x . beta + off` (shared with the
/// splicing beta-binomial autoencoder).
pub(crate) trait GlmObs {
    fn x(&self) -> &[f64];
    fn off(&self) -> f64;
    /// `(Fisher weight, score)` of `eta`.
    fn weight_score(&self, eta: f64) -> (f64, f64);
    /// `eta`-dependent negative log-likelihood.
    fn nll(&self, eta: f64) -> f64;
}

/// One observation of an NB log-link regression.
struct Obs<'a> {
    x: &'a [f64],
    off: f64,
    k: f64,
    theta: f64,
}

impl GlmObs for Obs<'_> {
    fn x(&self) -> &[f64] {
        self.x
    }

    fn off(&self) -> f64 {
        self.off
    }

    fn weight_score(&self, eta: f64) -> (f64, f64) {
        let mu = fmath::exp(eta.clamp(LN_MU.0, LN_MU.1));
        let weight = mu * self.theta / (self.theta + mu);
        (weight, self.theta * (self.k - mu) / (self.theta + mu))
    }

    fn nll(&self, eta: f64) -> f64 {
        nll_mu(self.k, eta.clamp(LN_MU.0, LN_MU.1), self.theta)
    }
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// `mu`-dependent NB negative log-likelihood of one count.
fn nll_mu(k: f64, ln_mu: f64, theta: f64) -> f64 {
    (k + theta) * fmath::ln(theta + fmath::exp(ln_mu)) - k * ln_mu
}

fn penalised<O: GlmObs>(beta: &[f64], (ridge_dims, ridge): (usize, f64), obs: &[O]) -> f64 {
    let pen = 0.5 * ridge * beta[..ridge_dims].iter().map(|v| v * v).sum::<f64>();
    obs.iter()
        .map(|o| o.nll(dot(o.x(), beta) + o.off()))
        .sum::<f64>()
        + pen
}

/// One Fisher-scoring step of `beta` (`ridge = (dims, weight)` on its first `dims` entries), halved
/// until the penalised loss decreases (kept unchanged if it never does).
pub(crate) fn fisher_step<O: GlmObs>(beta: &mut [f64], ridge: (usize, f64), obs: &[O]) {
    let dim = beta.len();
    let (mut info, mut score) = ([[0.0_f64; DIM]; DIM], [0.0_f64; DIM]);
    for o in obs {
        let (weight, resid) = o.weight_score(dot(o.x(), beta) + o.off());
        for (row, (&xr, sc)) in info.iter_mut().zip(o.x().iter().zip(&mut score)) {
            *sc += resid * xr;
            let wxr = weight * xr;
            for (dst, &xc) in row.iter_mut().zip(o.x()) {
                *dst += wxr * xc;
            }
        }
    }
    for (i, (row, sc)) in info.iter_mut().zip(&mut score).take(ridge.0).enumerate() {
        row[i] += ridge.1;
        *sc -= ridge.1 * beta[i];
    }
    let step = solve_ridge_qxq(info, score, dim);
    let base = penalised(beta, ridge, obs);
    let (mut frac, mut trial) = (1.0, [0.0_f64; DIM]);
    for _ in 0..HALVINGS {
        for (dst, (&old, &st)) in trial[..dim].iter_mut().zip(beta.iter().zip(&step)) {
            *dst = old + frac * st;
        }
        if penalised(&trial[..dim], ridge, obs) < base {
            beta.copy_from_slice(&trial[..dim]);
            return;
        }
        frac *= 0.5;
    }
}

/// Centred `x = ln((k + 1) / s)` rows and their gene means.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub(crate) fn centred_log(counts: &[Vec<f64>], ln_sf: &[f64]) -> (Vec<Vec<f64>>, Vec<f64>) {
    counts
        .par_iter()
        .map(|row| {
            let x: Vec<f64> = row
                .iter()
                .zip(ln_sf)
                .map(|(k, l)| fmath::ln(k + 1.0) - l)
                .collect();
            let mean = x.iter().sum::<f64>() / x.len() as f64;
            (x.iter().map(|v| v - mean).collect(), mean)
        })
        .unzip()
}

/// Sample Gram `X^T X` (`n x n`, row-major), summed over fixed gene blocks in block order.
pub(crate) fn gram(x: &[Vec<f64>], n: usize) -> Vec<f64> {
    let parts: Vec<Vec<f64>> = x
        .par_chunks(GRAM_BLOCK)
        .map(|block| {
            let mut out = vec![0.0_f64; n * n];
            for row in block {
                for (r, &xr) in row.iter().enumerate() {
                    for (dst, &xc) in out[r * n..(r + 1) * n].iter_mut().zip(row) {
                        *dst += xr * xc;
                    }
                }
            }
            out
        })
        .collect();
    let mut total = vec![0.0_f64; n * n];
    for p in parts {
        for (t, v) in total.iter_mut().zip(p) {
            *t += v;
        }
    }
    total
}

/// Top-`q` PCA of the centred rows `xc` (`n` columns): latent `h_j = sqrt(sigma_k) v_jk` and
/// decoder `d_ik = (X v_k)_i / sqrt(sigma_k)`.
pub(crate) fn pca_init(xc: &[Vec<f64>], n: usize, q: usize) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let mut gram_x = gram(xc, n);
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(q);
    let mut root_sigma = Vec::with_capacity(q);
    for _ in 0..q {
        let (lambda, vec) = power_iter_svd_vec(&mut gram_x, n, &basis);
        root_sigma.push(lambda.max(1e-12).sqrt().sqrt());
        basis.push(vec);
    }
    let latent = (0..n)
        .map(|s| {
            basis
                .iter()
                .zip(&root_sigma)
                .map(|(vec, root)| vec[s] * root)
                .collect()
        })
        .collect();
    let decoder = xc
        .par_iter()
        .map(|row| {
            basis
                .iter()
                .zip(&root_sigma)
                .map(|(vec, root)| dot(row, vec) / root)
                .collect()
        })
        .collect();
    (latent, decoder)
}

/// PCA initialisation ([`pca_init`]) and `b = mean x`.
fn init_model(counts: &[Vec<f64>], sf: &[f64], q: usize) -> Model {
    let (n, ln_sf): (usize, Vec<f64>) = (sf.len(), sf.iter().copied().map(fmath::ln).collect());
    let (xc, bias) = centred_log(counts, &ln_sf);
    let (h, d) = pca_init(&xc, n, q);
    Model {
        h,
        d,
        b: bias,
        theta: vec![1.0; counts.len()],
        ln_sf,
    }
}

/// Step 1: per gene `(d_i, b_i)` given `H`.
fn update_decoder(m: &mut Model, counts: &[Vec<f64>]) {
    let design: Vec<Vec<f64>> =
        m.h.iter()
            .map(|h| [h.as_slice(), &[1.0]].concat())
            .collect();
    let (ln_sf, theta) = (&m.ln_sf, &m.theta);
    let fitted: Vec<(Vec<f64>, f64)> = (m.d.par_iter().zip(&m.b))
        .zip(counts.par_iter().zip(theta))
        .map_init(
            || Vec::with_capacity(design.len()),
            |obs, ((d, &b), (row, &th))| {
                obs.clear();
                obs.extend(
                    (design.iter().zip(ln_sf).zip(row)).map(|((x, &off), &k)| Obs {
                        x,
                        off,
                        k,
                        theta: th,
                    }),
                );
                let dq = d.len();
                let mut beta = [0.0_f64; DIM];
                beta[..dq].copy_from_slice(d);
                beta[dq] = b;
                fisher_step(&mut beta[..=dq], (dq, RIDGE), obs);
                (beta[..dq].to_vec(), beta[dq])
            },
        )
        .collect();
    (m.d, m.b) = fitted.into_iter().unzip();
}

/// Step 2 (encoder): per sample `h_j` given `D, b, theta`; then re-centre `H` into `b`.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn update_latent(m: &mut Model, counts: &[Vec<f64>]) {
    let q = m.h.first().map_or(0, Vec::len);
    let model = &*m;
    let h: Vec<Vec<f64>> = (0..model.h.len())
        .into_par_iter()
        .map(|s| {
            let obs: Vec<Obs<'_>> = (0..counts.len())
                .map(|g| Obs {
                    x: &model.d[g],
                    off: model.b[g] + model.ln_sf[s],
                    k: counts[g][s],
                    theta: model.theta[g],
                })
                .collect();
            let mut beta = model.h[s].clone();
            fisher_step(&mut beta, (q, RIDGE), &obs);
            beta
        })
        .collect();
    let mean: Vec<f64> = (0..q)
        .map(|c| h.iter().map(|r| r[c]).sum::<f64>() / h.len() as f64)
        .collect();
    m.h = h
        .into_iter()
        .map(|r| r.iter().zip(&mean).map(|(v, c)| v - c).collect())
        .collect();
    for (b, d) in m.b.iter_mut().zip(&m.d) {
        *b += dot(d, &mean);
    }
}

fn gene_mu(m: &Model, g: usize) -> Vec<f64> {
    (0..m.h.len()).map(|s| fmath::exp(m.ln_mu(g, s))).collect()
}

/// Per-gene `theta` estimator `(counts, means) -> theta`.
type ThetaFit = fn(&[f64], &[f64]) -> f64;

/// Step 3: per gene ML `theta` given the means.
fn update_theta(m: &mut Model, counts: &[Vec<f64>], fit: ThetaFit) {
    let model = &*m;
    m.theta = (0..counts.len())
        .into_par_iter()
        .map(|g| fit(&counts[g], &gene_mu(model, g)))
        .collect();
}

/// Total NB negative log-likelihood, summed over genes in gene order.
fn total_loss(m: &Model, counts: &[Vec<f64>]) -> f64 {
    let per: Vec<f64> = (0..counts.len())
        .into_par_iter()
        .map(|g| {
            let th = m.theta[g];
            let lg = ln_gamma(th) - th * fmath::ln(th);
            (0..m.h.len())
                .map(|s| {
                    lg + ln_gamma(counts[g][s] + 1.0) - ln_gamma(counts[g][s] + th)
                        + nll_mu(counts[g][s], m.ln_mu(g, s), th)
                })
                .sum()
        })
        .collect();
    per.iter().sum()
}

/// Fit the NB autoencoder to raw `counts[gene][sample]` with size factors `sf` and latent
/// dimension `q` (clamped to `[1, min(MAX_Q, n - 2)]`).
#[must_use]
pub fn fit_nb_autoencoder(counts: &[Vec<f64>], sf: &[f64], q: usize) -> NbAeFit {
    fit_with(counts, sf, q, fit_nb_theta)
}

/// As [`fit_nb_autoencoder`] on the samples not in `left_out`; the means of the left-out samples
/// come from their own latent scores under the model of the others.
#[must_use]
pub(crate) fn fit_nb_autoencoder_without(
    counts: &[Vec<f64>],
    sf: &[f64],
    q: usize,
    left_out: &[usize],
) -> NbAeFit {
    if left_out.is_empty() {
        return fit_nb_autoencoder(counts, sf, q);
    }
    let keep: Vec<usize> = (0..sf.len()).filter(|s| !left_out.contains(s)).collect();
    let (sub, sub_sf) = (
        columns(counts, &keep),
        keep.iter().map(|&s| sf[s]).collect::<Vec<_>>(),
    );
    let (m, rounds) = fit_model(&sub, &sub_sf, q, fit_nb_theta);
    let projected: Vec<Vec<f64>> = (left_out.par_iter())
        .map(|&s| project_sample(&m, counts, s, fmath::ln(sf[s])))
        .collect();
    let mu = (0..counts.len())
        .map(|g| {
            let mut row = vec![0.0; sf.len()];
            for (&s, v) in keep.iter().zip(gene_mu(&m, g)) {
                row[s] = v;
            }
            for (&s, v) in left_out.iter().zip(&projected) {
                row[s] = v[g];
            }
            row
        })
        .collect();
    NbAeFit {
        mu,
        theta: m.theta,
        rounds,
    }
}

/// The columns (samples) `keep` of `counts[gene][sample]`.
pub(crate) fn columns(counts: &[Vec<f64>], keep: &[usize]) -> Vec<Vec<f64>> {
    let pick = |row: &Vec<f64>| keep.iter().map(|&s| row[s]).collect();
    counts.iter().map(pick).collect()
}

/// Means of sample `s`, not in the fit of `m`: latent scores by Fisher scoring from zero, with the
/// spread of the fitted samples' scores as prior.
fn project_sample(m: &Model, counts: &[Vec<f64>], s: usize, ln_sf: f64) -> Vec<f64> {
    let obs: Vec<Obs<'_>> = (0..counts.len())
        .map(|g| Obs {
            x: &m.d[g],
            off: m.b[g] + ln_sf,
            k: counts[g][s],
            theta: m.theta[g],
        })
        .collect();
    let h = project_scores(&m.h, &obs);
    (obs.iter())
        .map(|o| fmath::exp((o.off + dot(&h, o.x)).clamp(LN_MU.0, LN_MU.1)))
        .collect()
}

/// Latent scores of a sample outside the fit from its observations, with a normal prior of the
/// spread of the fitted samples' `latent` scores.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub(crate) fn project_scores<O: GlmObs>(latent: &[Vec<f64>], obs: &[O]) -> Vec<f64> {
    let q = latent.first().map_or(0, Vec::len);
    let spread = (0..q)
        .map(|c| latent.iter().map(|h| h[c] * h[c]).sum::<f64>() / latent.len() as f64)
        .fold(0.0, f64::max);
    let mut h = vec![0.0; q];
    for _ in 0..PROJECT_STEPS {
        fisher_step(&mut h, (q, 1.0 / spread.max(1e-9)), obs);
    }
    h
}

fn fit_with(counts: &[Vec<f64>], sf: &[f64], q: usize, theta_fit: ThetaFit) -> NbAeFit {
    let (m, rounds) = fit_model(counts, sf, q, theta_fit);
    NbAeFit {
        mu: (0..counts.len()).map(|g| gene_mu(&m, g)).collect(),
        theta: m.theta,
        rounds,
    }
}

fn fit_model(counts: &[Vec<f64>], sf: &[f64], q: usize, theta_fit: ThetaFit) -> (Model, usize) {
    let q = q.min(MAX_Q).min(sf.len().saturating_sub(2)).max(1);
    let mut m = init_model(counts, sf, q);
    update_theta(&mut m, counts, theta_fit);
    let (mut prev, mut rounds) = (total_loss(&m, counts), 0);
    while rounds < ROUNDS {
        rounds += 1;
        update_decoder(&mut m, counts);
        update_latent(&mut m, counts);
        update_theta(&mut m, counts, theta_fit);
        let loss = total_loss(&m, counts);
        let done = (prev - loss).abs() <= TOL * loss.abs().max(1.0);
        prev = loss;
        if done {
            break;
        }
    }
    (m, rounds)
}

#[cfg(test)]
#[path = "outrider_ae_tests.rs"]
mod tests;
