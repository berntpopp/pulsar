//! Automatic encoding dimension `q` of the NB autoencoder (`--null nb-ae` without `--latent-q`, #367).
//!
//! 1. Start: the Gavish & Donoho 2014 (*IEEE TIT* 60:5040) optimal hard threshold for unknown noise
//!    on the singular values of the gene-centred `x = ln((k + 1) / s)`: rank = `#{sv > omega(beta) *
//!    median sv}`, `beta = n / genes`, `omega(beta) = 0.56 beta^3 - 0.95 beta^2 + 1.82 beta + 1.43`.
//! 2. Search (after Brechtmann et al. 2018 *AJHG*, `findEncodingDim`): inject artificial outliers
//!    into a copy of the counts (frequency `1e-2`; `|z| ~ LogNormal(ln 3, ln 1.6)`, random sign,
//!    `k' = round(s exp(mean_g + z sd_g) - 1)` on the `x` scale, clipped to `[0, 10 max_g k]`, fixed
//!    `ChaCha8` seed), fit the autoencoder for `q` in `{GD - 1, GD, GD + 1}` and keep the `q` with
//!    the highest AUPRC of the NB `p` values for recovering the injected cells (ties: smaller `q`).
//!    The search runs on an evenly strided subset of at most [`SEARCH_GENES`] genes (runtime).
//!
//! B7 SR (#367, `results/v0.22_outrider_qsel.md`), ten cohorts of 30-100 samples: mean regret 0.0018
//! AUPRC (max 0.0066) against the best `q`; the old `n/5` lost 0.024 (max 0.038), the Gavish-Donoho
//! rank alone 0.0041 (max 0.011).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::fmath;
use crate::outrider_ae::{MAX_Q, centred_log, fit_nb_autoencoder, gram};
use crate::stats::negative_binomial_two_sided_p;

/// Seed of the injected-outlier copy.
pub const INJECT_SEED: u64 = 367;
const INJECT_FREQ: f64 = 1e-2;
/// Genes kept (evenly strided) for the injected-outlier search fits.
pub const SEARCH_GENES: usize = 10_000;

/// The chosen `q`, the Gavish-Donoho start, whether `gd_rank` exceeded [`MAX_Q`], and the
/// injected-outlier AUPRC of each tried `q`.
#[derive(Debug, Clone, PartialEq)]
pub struct LatentQChoice {
    pub q: usize,
    pub gd_rank: usize,
    pub capped: bool,
    pub scores: Vec<(usize, f64)>,
}

impl LatentQChoice {
    /// Human-readable warning when the Gavish-Donoho rank exceeded [`MAX_Q`] and was capped.
    #[must_use]
    pub fn cap_warning(&self) -> Option<String> {
        self.capped.then(|| {
            format!(
                "Gavish-Donoho rank {} exceeded MAX_Q={MAX_Q}; latent dimension capped at {}",
                self.gd_rank, self.q
            )
        })
    }
}

/// Eigenvalues (ascending) of the symmetric `n x n` row-major `a`: Householder reduction to
/// tridiagonal form, `O(n^3)` once, then bisection on the Sturm sequence of each eigenvalue, `O(n)`
/// per step (Golub & Van Loan, *Matrix Computations*, 8.3 and 8.4).
pub(crate) fn sym_eigenvalues(a: Vec<f64>, n: usize) -> Vec<f64> {
    let (diag, off) = tridiagonalise(a, n);
    // Gershgorin bound of the spectrum.
    let radius = |i: usize| {
        let left = if i > 0 { off[i - 1].abs() } else { 0.0 };
        left + off.get(i).map_or(0.0, |v| v.abs())
    };
    let bound = (0..n).fold(0.0_f64, |m, i| m.max(diag[i].abs() + radius(i)));
    let off2: Vec<f64> = off.iter().map(|v| v * v).collect();
    (0..n)
        .into_par_iter()
        .map(|rank| {
            let (mut lo, mut hi) = (-bound, bound);
            loop {
                let mid = f64::midpoint(lo, hi);
                if mid <= lo || mid >= hi || hi - lo <= f64::EPSILON * bound {
                    return mid;
                }
                if eigenvalues_below(&diag, &off2, mid) > rank {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
        })
        .collect()
}

/// Number of eigenvalues below `x` of the tridiagonal matrix (`off2` = squared off-diagonal): the
/// negative pivots of `T - x I = L D L^T` (Sylvester's law of inertia).
fn eigenvalues_below(diag: &[f64], off2: &[f64], x: f64) -> usize {
    let (mut count, mut pivot) = (0, 1.0_f64);
    for (i, d) in diag.iter().enumerate() {
        let coupling = if i > 0 { off2[i - 1] / pivot } else { 0.0 };
        pivot = d - x - coupling;
        if pivot.abs() < 1e-300 {
            pivot = -1e-300;
        }
        count += usize::from(pivot < 0.0);
    }
    count
}

/// Diagonal and off-diagonal of the tridiagonal matrix orthogonally similar to the symmetric `a`:
/// for each column a reflection `I - 2 v v^T` that clears it below the off-diagonal, applied from
/// both sides as `A - v w^T - w v^T` with `p = 2 A v`, `w = p - (v . p) v`.
fn tridiagonalise(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut off = vec![0.0; n.saturating_sub(1)];
    let (mut v, mut w) = (vec![0.0; n], vec![0.0; n]);
    for col in 0..n.saturating_sub(1) {
        let lo = col + 1;
        // Row `col` right of the diagonal (equal to the column below it by symmetry).
        v[lo..].copy_from_slice(&a[col * n + lo..(col + 1) * n]);
        let norm = v[lo..].iter().map(|x| x * x).sum::<f64>().sqrt();
        let alpha = if v[lo] > 0.0 { -norm } else { norm };
        off[col] = alpha;
        v[lo] -= alpha;
        let len = v[lo..].iter().map(|x| x * x).sum::<f64>().sqrt();
        if len <= f64::MIN_POSITIVE {
            continue; // the column is already zero there
        }
        v[lo..].iter_mut().for_each(|x| *x /= len);
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        for r in lo..n {
            w[r] = 2.0 * dot(&a[r * n + lo..(r + 1) * n], &v[lo..]);
        }
        let proj = dot(&v[lo..], &w[lo..]);
        for (wi, vi) in w[lo..].iter_mut().zip(&v[lo..]) {
            *wi -= proj * vi;
        }
        for r in lo..n {
            let (vr, wr) = (v[r], w[r]);
            for ((dst, vc), wc) in a[r * n + lo..(r + 1) * n]
                .iter_mut()
                .zip(&v[lo..])
                .zip(&w[lo..])
            {
                *dst -= vr * wc + wr * vc;
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), off)
}

fn median_sorted(v: &[f64]) -> f64 {
    match v.len() {
        0 => 0.0,
        l if l % 2 == 1 => v[l >> 1],
        l => f64::midpoint(v[(l >> 1) - 1], v[l >> 1]),
    }
}

/// Gavish-Donoho rank of the gene-centred `ln((k + 1) / s)` (`counts[gene][sample]`).
#[must_use]
pub fn gavish_donoho_rank(counts: &[Vec<f64>], sf: &[f64]) -> usize {
    let ln_sf: Vec<f64> = sf.iter().copied().map(fmath::ln).collect();
    gavish_donoho_rank_centred(&centred_log(counts, &ln_sf).0, sf.len())
}

/// Gavish-Donoho rank of row-centred `xc` (rows x `n`); all-zero columns (samples without data) do
/// not count as samples.
pub(crate) fn gavish_donoho_rank_centred(xc: &[Vec<f64>], n: usize) -> usize {
    gavish_donoho_rank_of_gram(gram(xc, n), n, xc.len())
}

/// `omega(beta)` of the module docs: singular values above `omega` times the median one are signal.
#[expect(
    clippy::cast_precision_loss,
    reason = "row and sample counts fit in f64"
)]
pub(crate) fn gavish_donoho_omega(samples: usize, rows: usize) -> f64 {
    let (lo, hi) = (samples.min(rows) as f64, samples.max(rows) as f64);
    let beta = lo / hi.max(1.0);
    0.56 * beta.powi(3) - 0.95 * beta.powi(2) + 1.82 * beta + 1.43
}

/// Gavish-Donoho rank from the Gram matrix `X^T X` (`n x n`) of `rows` centred rows.
fn gavish_donoho_rank_of_gram(gram: Vec<f64>, n: usize, rows: usize) -> usize {
    let samples = (0..n).filter(|&s| gram[s * n + s] > 0.0).count();
    let mut sv: Vec<f64> = sym_eigenvalues(gram, n)
        .into_iter()
        .map(|e| e.max(0.0).sqrt())
        .collect();
    sv.sort_by(|a, b| b.total_cmp(a));
    // Centring removes one dimension; with fewer rows than samples the rank is the row count.
    sv.truncate(samples.saturating_sub(1).min(rows));
    let omega = gavish_donoho_omega(samples, rows);
    let mut asc = sv.clone();
    asc.reverse();
    let tau = omega * median_sorted(&asc);
    sv.iter().filter(|&&v| v > tau).count()
}

pub(crate) fn std_normal(rng: &mut ChaCha8Rng) -> f64 {
    let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.r#gen());
    (-2.0 * fmath::ln(u)).sqrt() * fmath::cos(core::f64::consts::TAU * v)
}

/// Copy of `counts` with injected outliers (module docs) and the injected-cell mask.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub fn inject_outliers(
    counts: &[Vec<f64>],
    sf: &[f64],
    seed: u64,
) -> (Vec<Vec<f64>>, Vec<Vec<bool>>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let n = sf.len() as f64;
    let mut out = counts.to_vec();
    let mut hit = vec![vec![false; sf.len()]; counts.len()];
    for (row, mask) in out.iter_mut().zip(&mut hit) {
        let x: Vec<f64> = row
            .iter()
            .zip(sf)
            .map(|(k, s)| fmath::ln((k + 1.0) / s))
            .collect();
        let mean = x.iter().sum::<f64>() / n;
        let sd = (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
        let cap = 10.0 * row.iter().copied().fold(0.0, f64::max);
        for ((k, s), m) in row.iter_mut().zip(sf).zip(mask.iter_mut()) {
            if rng.r#gen::<f64>() >= INJECT_FREQ {
                continue;
            }
            let size = fmath::exp(fmath::ln(3.0) + fmath::ln(1.6) * std_normal(&mut rng));
            let z = if rng.r#gen::<bool>() { size } else { -size };
            let new = (s * fmath::exp(z.mul_add(sd, mean)) - 1.0)
                .round()
                .clamp(0.0, cap);
            if (new - *k).abs() > 0.5 {
                (*k, *m) = (new, true);
            }
        }
    }
    (out, hit)
}

/// Average precision of ranking cells by ascending `p` against `y` (step-wise over `p` ties).
#[expect(clippy::cast_precision_loss, reason = "cell counts fit in f64")]
pub(crate) fn auprc(p: &[f64], y: &[bool]) -> f64 {
    let npos = y.iter().filter(|&&v| v).count() as f64;
    let mut order: Vec<usize> = (0..p.len()).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let (mut tp, mut fp, mut prev_r, mut area) = (0.0, 0.0, 0.0, 0.0);
    for (i, &c) in order.iter().enumerate() {
        if y[c] {
            tp += 1.0;
        } else {
            fp += 1.0;
        }
        if order
            .get(i + 1)
            .is_none_or(|&nx| p[nx].total_cmp(&p[c]).is_ne())
        {
            area += (tp / npos - prev_r) * tp / (tp + fp);
            prev_r = tp / npos;
        }
    }
    area
}

fn injected_auprc(inj: &[Vec<f64>], hit: &[Vec<bool>], sf: &[f64], q: usize) -> f64 {
    let fit = fit_nb_autoencoder(inj, sf, q);
    let p: Vec<f64> = (inj.par_iter().zip(&fit.mu).zip(&fit.theta))
        .flat_map_iter(|((k, mu), &th)| {
            k.iter()
                .zip(mu)
                .map(move |(&k, &m)| negative_binomial_two_sided_p(k, m, 1.0 / th))
        })
        .collect();
    let y: Vec<bool> = hit.iter().flatten().copied().collect();
    auprc(&p, &y)
}

/// Choose `q` for `counts[gene][sample]` with size factors `sf` (module docs).
#[must_use]
pub fn select_latent_q(counts: &[Vec<f64>], sf: &[f64]) -> LatentQChoice {
    let gd_rank = gavish_donoho_rank(counts, sf);
    let hi = MAX_Q.min(sf.len().saturating_sub(2)).max(1);
    // Search fits on every `step`-th gene: ~4x faster at ~38k genes; picks within +-1 of all genes (B7).
    let step = counts.len().div_ceil(SEARCH_GENES).max(1);
    let sub: Vec<Vec<f64>> = counts.iter().step_by(step).cloned().collect();
    let (inj, hit) = inject_outliers(&sub, sf, INJECT_SEED);
    if !hit.iter().flatten().any(|&h| h) {
        return LatentQChoice {
            q: gd_rank.clamp(1, hi),
            gd_rank,
            capped: gd_rank > MAX_Q,
            scores: Vec::new(),
        };
    }
    search_q(gd_rank, hi, |q| injected_auprc(&inj, &hit, sf, q))
}

/// The `q` in `{gd - 1, gd, gd + 1}` (clamped to `[1, hi]`) with the highest `score` (ties: smaller).
pub(crate) fn search_q(
    gd_rank: usize,
    hi: usize,
    score: impl Fn(usize) -> f64 + Sync,
) -> LatentQChoice {
    let mut cands: Vec<usize> = (gd_rank.saturating_sub(1)..=gd_rank + 1)
        .map(|q| q.clamp(1, hi))
        .collect();
    cands.dedup();
    let scores: Vec<(usize, f64)> = cands.par_iter().map(|&q| (q, score(q))).collect();
    let q = scores
        .iter()
        .fold((cands[0], f64::NEG_INFINITY), |best, &(q, a)| {
            if a > best.1 { (q, a) } else { best }
        })
        .0;
    LatentQChoice {
        q,
        gd_rank,
        capped: gd_rank > MAX_Q,
        scores,
    }
}

#[cfg(test)]
#[path = "outrider_qsel_tests.rs"]
mod tests;

#[cfg(test)]
mod cap_tests {
    use super::*;

    #[test]
    fn gavish_donoho_rank_above_max_q_records_cap_warning() {
        let capped = search_q(MAX_Q + 5, MAX_Q, |_| 0.5);
        assert!(capped.capped);
        assert_eq!((capped.gd_rank, capped.q), (MAX_Q + 5, MAX_Q));
        let msg = capped.cap_warning().expect("cap warning");
        assert!(msg.contains("MAX_Q") && msg.contains(&(MAX_Q + 5).to_string()));

        let uncapped = search_q(4, MAX_Q, |_| 0.5);
        assert!(!uncapped.capped && uncapped.cap_warning().is_none());
    }
}
