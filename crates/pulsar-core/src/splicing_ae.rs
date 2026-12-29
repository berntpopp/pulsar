//! Cohort beta-binomial denoising autoencoder on Intron-Jaccard split-read ratios
//! (`splice-screen --null bb-ae`, #363), implemented from FRASER (Mertes et al. 2021 *Nat Commun*
//! 12:529, doi:10.1038/s41467-020-20573-7) with the Intron Jaccard index of FRASER 2.0 (Scheller
//! et al. 2023 *AJHG* 110:2056, doi:10.1016/j.ajhg.2023.10.014) and the OUTRIDER autoencoder fit of
//! [`crate::outrider_ae`] (Brechtmann et al. 2018 *AJHG*).
//!
//! Per junction `i` and sample `j`: `k_ij` split reads of the junction and `n_ij` the Intron-Jaccard
//! denominator (split reads sharing its donor or acceptor plus non-split reads at both sites;
//! zero-split cells take the sample's site coverage). Junctions are kept when some sample has
//! `k >= 20` and the 25 % quantile of `n` is `>= 10` (FRASER 2.0 expression filter).
//!
//! Model: `x_ij = logit((k + 1) / (n + 2))` centred per junction (cells with `n = 0` sit at the
//! mean), PCA start of `H` (samples x `q`), `logit mu_ij = h_j . d_i + b_i`,
//! `k_ij ~ BetaBin(n_ij, mu_ij, rho_i)`. Alternating rounds on the total beta-binomial negative
//! log-likelihood: a per-junction Fisher-scoring step of `(d_i, b_i)` (exact score, quasi-likelihood
//! weight `n mu (1 - mu) / (1 + (n - 1) rho)`, step halving on the exact loss), the per-sample step
//! of `h_j` (re-centred into `b`, as in `outrider_ae`), and the per-junction ML `rho_i` (golden
//! section on `ln rho` in `[1e-5, 0.99]`). `q`: Gavish-Donoho rank of the centred logits, then the
//! injected-outlier search of [`crate::outrider_qsel`] over `{GD - 1, GD, GD + 1}` (GD is kept when
//! within `0.005` AUPRC of the best: the search scores are noisy). Rounds stop at `ROUNDS` or when
//! the total loss changes by less than `1e-4` relative (a `1e-5` nats-per-cell rule ran 11 rounds
//! with no AUPRC gain on B7, `results/v0.23_splice_bbae.md`).
//!
//! [`crate::splicing_ae_screen`] tests the cells. Deterministic: parallel over junctions or samples,
//! reductions in a fixed order.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::fmath;
use crate::ln_gamma_lanes::bb_cell_lls;
use crate::outrider_ae::{GlmObs, MAX_Q, ROUNDS, dot, fisher_step, gram};
use crate::outrider_null::digamma;
use crate::outrider_qsel::{
    INJECT_SEED, LatentQChoice, SEARCH_GENES, auprc, gavish_donoho_rank_centred, search_q,
    std_normal,
};
use crate::size_factors::median;
use crate::splicing::{logistic, power_iter_svd_vec};
use crate::stats::{exact_beta_binomial_two_sided_p, ln_gamma};

/// Junction filter: split reads in at least one sample.
pub const MIN_SPLIT_ONE: f64 = 20.0;
/// Junction filter: 25 % quantile of the denominator.
pub const MIN_Q25_DENOM: f64 = 10.0;
const RHO: (f64, f64) = (1e-5, 0.99);
/// Relative total-loss change that stops the rounds.
const TOL: f64 = 1e-4;
/// Injected-outlier AUPRC margin within which the Gavish-Donoho rank is kept (search noise).
const Q_TIE: f64 = 5e-3;
const GOLDEN_STEPS: usize = 24;
const INJECT_FREQ: f64 = 1e-2;

/// Split reads `k` and Intron-Jaccard denominators `n`, both `[junction][sample]`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct JunctionCounts {
    pub k: Vec<Vec<f64>>,
    pub n: Vec<Vec<f64>>,
}

/// Fitted beta-binomial autoencoder: `logit mu_ij = latent_j . decoder_i + bias_i`, junction `rho`,
/// rounds run.
#[derive(Debug, Clone, PartialEq)]
pub struct BbAeFit {
    pub latent: Vec<Vec<f64>>,
    pub decoder: Vec<Vec<f64>>,
    pub bias: Vec<f64>,
    pub rho: Vec<f64>,
    pub rounds: usize,
}

impl BbAeFit {
    /// Fitted mean of junction `i` in sample `s`.
    #[must_use]
    pub fn mu(&self, i: usize, s: usize) -> f64 {
        logistic(dot(&self.latent[s], &self.decoder[i]) + self.bias[i])
    }
}

/// Latent dimension actually fitted for `q` with `samples` samples: `[1, min(MAX_Q, samples - 2)]`.
#[must_use]
pub fn effective_q(q: usize, samples: usize) -> usize {
    q.min(MAX_Q).min(samples.saturating_sub(2)).max(1)
}

pub(crate) struct BbObs<'a> {
    pub x: &'a [f64],
    pub off: f64,
    pub k: f64,
    pub n: f64,
    /// `theta = (1 - rho) / rho`.
    pub t: f64,
}

/// `mu`-dependent beta-binomial log-likelihood `ln G(k + a) - ln G(a) + ln G(n - k + b) - ln G(b)`.
fn bb_mu_ll(k: f64, n: f64, mu: f64, theta: f64) -> f64 {
    let k = k.clamp(0.0, n);
    let (alpha, beta) = (mu * theta, (1.0 - mu) * theta);
    ln_gamma(k + alpha) - ln_gamma(alpha) + ln_gamma(n - k + beta) - ln_gamma(beta)
}

impl GlmObs for BbObs<'_> {
    fn x(&self) -> &[f64] {
        self.x
    }

    fn off(&self) -> f64 {
        self.off
    }

    fn weight_score(&self, eta: f64) -> (f64, f64) {
        let (k, mu) = (self.k.clamp(0.0, self.n), logistic(eta));
        let (a, b, v) = (mu * self.t, (1.0 - mu) * self.t, mu * (1.0 - mu));
        let dl = digamma(k + a) - digamma(a) - digamma(self.n - k + b) + digamma(b);
        let weight = self.n * v * (1.0 + self.t) / (self.n + self.t);
        (weight, self.t * v * dl)
    }

    fn nll(&self, eta: f64) -> f64 {
        -bb_mu_ll(self.k, self.n, logistic(eta), self.t)
    }
}

struct Model {
    h: Vec<Vec<f64>>,
    d: Vec<Vec<f64>>,
    b: Vec<f64>,
    t: Vec<f64>,
}

impl Model {
    fn mu(&self, i: usize, j: usize) -> f64 {
        logistic(dot(&self.h[j], &self.d[i]) + self.b[i])
    }
}

/// Junction-centred `logit((k + 1) / (n + 2))` (`0` where `n = 0`) and the junction means.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub(crate) fn centred_logit(c: &JunctionCounts) -> (Vec<Vec<f64>>, Vec<f64>) {
    (c.k.par_iter().zip(&c.n))
        .map(|(k, n)| {
            let x: Vec<Option<f64>> = (k.iter().zip(n))
                .map(|(&k, &n)| {
                    (n > 0.0).then(|| {
                        let k = k.clamp(0.0, n);
                        fmath::ln((k + 1.0) / (n - k + 1.0))
                    })
                })
                .collect();
            let obs = x.iter().flatten().count().max(1) as f64;
            let mean = x.iter().flatten().sum::<f64>() / obs;
            (
                x.iter().map(|v| v.map_or(0.0, |v| v - mean)).collect(),
                mean,
            )
        })
        .unzip()
}

/// Per junction `(d_i, b_i)` given `H` and `rho`.
fn update_decoder(m: &mut Model, c: &JunctionCounts) {
    let design: Vec<Vec<f64>> =
        m.h.iter()
            .map(|h| [h.as_slice(), &[1.0]].concat())
            .collect();
    let fitted: Vec<(Vec<f64>, f64)> = (m.d.par_iter().zip(&m.b).zip(&m.t))
        .zip(c.k.par_iter().zip(&c.n))
        .map_init(
            || Vec::with_capacity(design.len()),
            |obs, (((d, &b), &t), (k, n))| {
                obs.clear();
                obs.extend(
                    (design.iter().zip(k).zip(n))
                        .filter(|(_, n)| **n > 0.0)
                        .map(|((x, &k), &n)| BbObs {
                            x,
                            off: 0.0,
                            k,
                            n,
                            t,
                        }),
                );
                let dq = d.len();
                let mut beta = [0.0_f64; MAX_Q + 1];
                beta[..dq].copy_from_slice(d);
                beta[dq] = b;
                fisher_step(&mut beta[..=dq], dq, obs);
                (beta[..dq].to_vec(), beta[dq])
            },
        )
        .collect();
    (m.d, m.b) = fitted.into_iter().unzip();
}

/// Minimum samples before 1- or 2-sample localized latent factors are suppressed (`#409`).
const DELOCALIZE_MIN_N: usize = 16;
/// Maximum fraction of a latent factor's squared norm allowed in its top 2 samples (`#409`).
const MAX_TOP2_ENERGY: f64 = 0.50;

/// Cap each junction's fitting depth at `1.5 x` its positive median (`>= MIN_Q25_DENOM`), keeping
/// `k / n` unchanged so a 6–10x deeper sample cannot hijack the autoencoder (`#409`).
fn cap_fitting_depths(c: &JunctionCounts) -> JunctionCounts {
    let (k, n): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (c.k.par_iter().zip(&c.n))
        .map(|(kr, nr)| {
            let pos: Vec<f64> = nr.iter().copied().filter(|&v| v > 0.0).collect();
            let cap = (1.5 * median(&pos)).max(MIN_Q25_DENOM);
            (kr.iter().zip(nr))
                .map(|(&k, &n)| {
                    let n = n.max(0.0);
                    let k = k.clamp(0.0, n);
                    if n > cap {
                        (k * (cap / n), cap)
                    } else {
                        (k, n)
                    }
                })
                .unzip()
        })
        .unzip();
    JunctionCounts { k, n }
}

/// Top-2 squared energy share of `v` (0 when `v` is zero).
fn top2_energy_share(v: &[f64]) -> f64 {
    let (mut top1, mut top2, mut sum) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &x in v {
        let s = x * x;
        sum += s;
        if s >= top1 {
            (top2, top1) = (top1, s);
        } else if s > top2 {
            top2 = s;
        }
    }
    if sum <= 1e-18 {
        0.0
    } else {
        (top1 + top2) / sum
    }
}

/// PCA start that skips 1- or 2-sample localized eigenvectors when `n >= DELOCALIZE_MIN_N`, so a
/// single deep sample or sibling pair cannot claim its own latent factor (`#409`).
fn pca_init_delocalized(xc: &[Vec<f64>], n: usize, q: usize) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let mut gram_x = gram(xc, n);
    let (mut basis, mut root_sigma) = (Vec::with_capacity(q), Vec::with_capacity(q));
    let mut seen: Vec<Vec<f64>> = Vec::with_capacity(q + 4);
    let max_tries = if n >= DELOCALIZE_MIN_N { q + 4 } else { q };
    for _ in 0..max_tries {
        if basis.len() == q {
            break;
        }
        let (lambda, vec) = power_iter_svd_vec(&mut gram_x, n, &seen);
        let localized = n >= DELOCALIZE_MIN_N && top2_energy_share(&vec) > MAX_TOP2_ENERGY;
        seen.push(vec.clone());
        if !localized {
            root_sigma.push(lambda.max(1e-12).sqrt().sqrt());
            basis.push(vec);
        }
    }
    while basis.len() < q {
        root_sigma.push(1e-3);
        basis.push(vec![0.0; n]);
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

/// Clamp any latent column whose top-2 samples hold `> MAX_TOP2_ENERGY` of its squared norm to the
/// 3rd-largest magnitude, then re-centre into `b`.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn centre_and_delocalize(latent: &mut [Vec<f64>], decoder: &[Vec<f64>], bias: &mut [f64]) {
    let (n_samp, n_dim) = (latent.len(), latent.first().map_or(0, Vec::len));
    let mut shift = vec![0.0_f64; n_dim];
    for col_idx in 0..n_dim {
        let mut col: Vec<f64> = latent.iter().map(|row| row[col_idx]).collect();
        let mean = col.iter().sum::<f64>() / n_samp as f64;
        for v in &mut col {
            *v -= mean;
        }
        let mut extra = 0.0;
        if n_samp >= DELOCALIZE_MIN_N && top2_energy_share(&col) > MAX_TOP2_ENERGY {
            let mut mag: Vec<f64> = col.iter().map(|v| v.abs()).collect();
            mag.sort_by(|a, b| b.total_cmp(a));
            let cap = mag[2];
            for v in &mut col {
                *v = v.clamp(-cap, cap);
            }
            extra = col.iter().sum::<f64>() / n_samp as f64;
            for v in &mut col {
                *v -= extra;
            }
        }
        shift[col_idx] = mean + extra;
        for (row, v) in latent.iter_mut().zip(col) {
            row[col_idx] = v;
        }
    }
    for (bi, di) in bias.iter_mut().zip(decoder) {
        *bi += dot(di, &shift);
    }
}

/// Per sample `h_j` given `D, b, rho`; then re-centre `H` into `b`.
fn update_latent(m: &mut Model, c: &JunctionCounts) {
    let q = m.h.first().map_or(0, Vec::len);
    let model = &*m;
    let mut h: Vec<Vec<f64>> = (0..model.h.len())
        .into_par_iter()
        .map(|s| {
            let obs: Vec<BbObs<'_>> = (0..c.k.len())
                .filter(|&i| c.n[i][s] > 0.0)
                .map(|i| BbObs {
                    x: &model.d[i],
                    off: model.b[i],
                    k: c.k[i][s],
                    n: c.n[i][s],
                    t: model.t[i],
                })
                .collect();
            let mut beta = model.h[s].clone();
            fisher_step(&mut beta, q, &obs);
            beta
        })
        .collect();
    centre_and_delocalize(&mut h, &m.d, &mut m.b);
    m.h = h;
}

/// Minimiser of `f` on `[lo, hi]` by golden-section search.
pub(crate) fn golden_min(lo: f64, hi: f64, func: impl Fn(f64) -> f64) -> f64 {
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut left, mut right) = (lo, hi);
    let mut inner = (
        right - ratio * (right - left),
        left + ratio * (right - left),
    );
    let mut vals = (func(inner.0), func(inner.1));
    for _ in 0..GOLDEN_STEPS {
        if vals.0 < vals.1 {
            right = inner.1;
            inner = (right - ratio * (right - left), inner.0);
            vals = (func(inner.0), vals.0);
        } else {
            left = inner.0;
            inner = (inner.1, left + ratio * (right - left));
            vals = (vals.1, func(inner.1));
        }
    }
    f64::midpoint(left, right)
}

/// Beta-binomial negative log-likelihood (no `ln C(n, k)`) of `(k, n, mu)` cells at `ln rho`.
fn bb_nll(cells: &[(f64, f64, f64)], ln_rho: f64) -> f64 {
    let rho = fmath::exp(ln_rho);
    let t = (1.0 - rho) / rho;
    let mut sum = -0.0; // the identity `Iterator::sum` starts from
    bb_cell_lls(cells, t, |ll| sum += ll);
    -sum
}

/// Constant `sum ln C(n, k)` over covered samples of one junction, so total loss is true NLL.
fn junction_ln_choose_sum(k: &[f64], n: &[f64]) -> f64 {
    k.iter()
        .zip(n)
        .filter(|(_, n)| **n > 0.0)
        .map(|(&k, &n)| {
            let k = k.clamp(0.0, n);
            ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma((n - k).max(0.0) + 1.0)
        })
        .sum()
}

/// Per junction ML `rho` given the means; returns the exact total negative log-likelihood.
fn update_rho(m: &mut Model, c: &JunctionCounts, ln_c: &[f64]) -> f64 {
    let model = &*m;
    let (lo, hi) = (fmath::ln(RHO.0), fmath::ln(RHO.1));
    let fits: Vec<(f64, f64)> = (0..c.k.len())
        .into_par_iter()
        .map_init(
            || Vec::with_capacity(model.h.len()),
            |cells, i| {
                cells.clear();
                cells.extend(
                    (0..model.h.len())
                        .filter(|&s| c.n[i][s] > 0.0)
                        .map(|s| (c.k[i][s].clamp(0.0, c.n[i][s]), c.n[i][s], model.mu(i, s))),
                );
                let ln_rho = golden_min(lo, hi, |r| bb_nll(cells, r));
                let rho = fmath::exp(ln_rho);
                ((1.0 - rho) / rho, bb_nll(cells, ln_rho) - ln_c[i])
            },
        )
        .collect();
    m.t = fits.iter().map(|f| f.0).collect();
    fits.iter().map(|f| f.1).sum()
}

/// Fit the beta-binomial autoencoder (module docs) with latent dimension `q` (clamped to
/// `[1, min(MAX_Q, samples - 2)]`).
#[must_use]
pub fn fit_bb_autoencoder(c: &JunctionCounts, q: usize) -> BbAeFit {
    let n = c.n.first().map_or(0, Vec::len);
    let q = effective_q(q, n);
    if n == 0 || c.k.is_empty() {
        return BbAeFit {
            latent: vec![vec![0.0; q]; n],
            decoder: vec![vec![0.0; q]; c.k.len()],
            bias: vec![0.0; c.k.len()],
            rho: vec![RHO.0; c.k.len()],
            rounds: 0,
        };
    }
    let fit_c = cap_fitting_depths(c);
    let (xc, bias) = centred_logit(&fit_c);
    let (latent, decoder) = pca_init_delocalized(&xc, n, q);
    drop(xc);
    let ln_c: Vec<f64> = fit_c
        .k
        .par_iter()
        .zip(&fit_c.n)
        .map(|(k, n)| junction_ln_choose_sum(k, n))
        .collect();
    let mut m = Model {
        h: latent,
        d: decoder,
        b: bias,
        t: vec![99.0; fit_c.k.len()],
    };
    let (mut prev, mut rounds) = (update_rho(&mut m, &fit_c, &ln_c), 0);
    while rounds < ROUNDS {
        rounds += 1;
        update_decoder(&mut m, &fit_c);
        update_latent(&mut m, &fit_c);
        let loss = update_rho(&mut m, &fit_c, &ln_c);
        let done = (prev - loss).abs() <= TOL * loss.abs().max(1.0);
        prev = loss;
        if done {
            break;
        }
    }
    BbAeFit {
        rho: m.t.iter().map(|t| 1.0 / (1.0 + t)).collect(),
        rounds,
        latent: m.h,
        decoder: m.d,
        bias: m.b,
    }
}

/// Copy of `c` with injected outliers on the logit scale (`|z| ~ LogNormal(ln 3, ln 1.6)`, random
/// sign, `k' = round(n logistic(mean + z sd))`, frequency `1e-2` among cells with `n >= min_n`).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub fn inject_splice_outliers(
    c: &JunctionCounts,
    min_n: f64,
    seed: u64,
) -> (JunctionCounts, Vec<Vec<bool>>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let (xc, mean) = centred_logit(c);
    let mut out = c.clone();
    let mut hit = vec![vec![false; c.n.first().map_or(0, Vec::len)]; c.k.len()];
    for (((k_row, n_row), mask), (x, mean)) in
        (out.k.iter_mut().zip(&c.n).zip(&mut hit)).zip(xc.iter().zip(mean))
    {
        let obs = n_row.iter().filter(|&&n| n > 0.0).count() as f64;
        let sd = (x.iter().map(|v| v * v).sum::<f64>() / (obs - 1.0).max(1.0)).sqrt();
        for ((k, &n), m) in k_row.iter_mut().zip(n_row).zip(mask.iter_mut()) {
            if rng.r#gen::<f64>() >= INJECT_FREQ || n < min_n {
                continue;
            }
            let size = fmath::exp(fmath::ln(3.0) + fmath::ln(1.6) * std_normal(&mut rng));
            let z = if rng.r#gen::<bool>() { size } else { -size };
            let new = (n * logistic(z.mul_add(sd, mean))).round().clamp(0.0, n);
            if (new - *k).abs() > 0.5 {
                (*k, *m) = (new, true);
            }
        }
    }
    (out, hit)
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "counts are non-negative integers below u32::MAX"
)]
pub(crate) fn cell_p(k: f64, n: f64, mu: f64, rho: f64) -> f64 {
    let n_u = n.max(0.0) as u32;
    let k_u = (k.clamp(0.0, n.max(0.0)) as u32).min(n_u);
    exact_beta_binomial_two_sided_p(k_u, n_u, mu, rho)
}

fn injected_auprc(inj: &JunctionCounts, hit: &[Vec<bool>], min_n: f64, q: usize) -> f64 {
    let fit = fit_bb_autoencoder(inj, q);
    let (p, y): (Vec<f64>, Vec<bool>) = (0..inj.k.len())
        .into_par_iter()
        .flat_map_iter(|i| {
            let (fit, hit) = (&fit, &hit[i]);
            (0..hit.len())
                .filter(move |&s| inj.n[i][s] >= min_n)
                .map(move |s| {
                    let p = cell_p(inj.k[i][s], inj.n[i][s], fit.mu(i, s), fit.rho[i]);
                    (p, hit[s])
                })
        })
        .unzip();
    auprc(&p, &y)
}

/// Choose `q` (module docs): Gavish-Donoho start, injected-outlier search on at most
/// [`SEARCH_GENES`] evenly strided junctions.
#[must_use]
pub fn select_splice_latent_q(c: &JunctionCounts, min_n: f64) -> LatentQChoice {
    let n = c.n.first().map_or(0, Vec::len);
    let capped = cap_fitting_depths(c);
    let gd_rank = gavish_donoho_rank_centred(&centred_logit(&capped).0, n);
    let hi = MAX_Q.min(n.saturating_sub(2)).max(1);
    let step = c.k.len().div_ceil(SEARCH_GENES).max(1);
    let sub = JunctionCounts {
        k: c.k.iter().step_by(step).cloned().collect(),
        n: c.n.iter().step_by(step).cloned().collect(),
    };
    let (inj, hit) = inject_splice_outliers(&sub, min_n, INJECT_SEED);
    if !hit.iter().flatten().any(|&h| h) {
        return LatentQChoice {
            q: gd_rank.clamp(1, hi),
            gd_rank,
            capped: gd_rank > MAX_Q,
            scores: Vec::new(),
        };
    }
    let mut choice = search_q(gd_rank, hi, |q| injected_auprc(&inj, &hit, min_n, q));
    let score = |q: usize| choice.scores.iter().find(|s| s.0 == q).map(|s| s.1);
    let gd_q = gd_rank.clamp(1, hi);
    if let (Some(gd), Some(best)) = (score(gd_q), score(choice.q))
        && best - gd <= Q_TIE
    {
        choice.q = gd_q;
    }
    choice
}

#[cfg(test)]
#[path = "splicing_ae_tests.rs"]
pub(crate) mod tests;
