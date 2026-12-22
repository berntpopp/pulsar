//! Samples that stand apart from their cohort (`outrider`, `splice-screen --null bb-ae`).
//!
//! Both autoencoders fit every sample. A failed or swapped library differs from all others in many
//! genes at once; a latent factor then describes that sample alone, its expected values equal its
//! observed ones, and it is reported without a call, as if it were clean. Two or three libraries that
//! failed the same way share such a factor. This module names them. It changes nothing in the model
//! and removes no call, because a patient's sample can be unusual without having failed.
//!
//! What matters is whether the *other* samples explain a sample, not how much of the leading factors
//! it carries: with many real factors in a small cohort every normal sample has a high leverage. Each
//! row is centred on its median, scaled by its MAD and clipped, so that a few lost genes cannot make
//! a sample unusual. With the Gram matrix `G` of the samples and `M = (G + lambda I)^-1`, the ridge
//! regression of the sample group `S` on all other samples leaves the residual products
//! `(M_SS)^-1 - lambda I`, with the weights `M_.S (M_SS)^-1` (block inverse). `lambda` is the residual
//! sum of squares of the median sample, i.e. the noise of a sample; residuals are divided by
//! `1 + 2 |w|^2`, the noise the regression adds. A sample stands apart when that ratio exceeds
//! `omega(beta)^2` (Gavish & Donoho 2014): alone, it would hold a factor above the noise threshold.
//! Members of a group must each exceed it when the whole group is predicted from the others.
//!
//! All this takes the median sample for a normal one whose residual is noise. In a cohort of
//! replicates, or of one or two libraries per patient and condition, the median residual is that
//! between two libraries of one person, and every person stands apart. "Apart from the cohort" is a
//! statement about exceptions, so when more than a quarter of the samples stand apart nobody is
//! marked and only their number is reported. Up to a quarter the median sample lies within the lower
//! two thirds of the remaining ones; beyond that, the noise level itself is in doubt.

use rayon::prelude::*;

use crate::outrider_ae::gram;
use crate::outrider_qsel::{gavish_donoho_omega, sym_eigenvalues};
use crate::size_factors::median;

/// Clipping of the standardised rows, in MAD-based SDs.
const CLIP: f64 = 5.0;
/// Smallest cohort examined; also at least two rows per sample.
const MIN_SAMPLES: usize = 8;
/// Closest samples tried as partners of each sample.
const PARTNERS: usize = 4;
const MAX_ROUNDS: usize = 30;
const TOL: f64 = 1e-3;
/// Largest share of the cohort that can stand apart from it.
const MAX_SHARE: f64 = 0.25;
/// Rows standardised at a time.
const BLOCK: usize = 512;

/// Samples whose profile no other sample of the cohort shares.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StandingApart {
    /// Groups of one to three samples, ascending, no sample twice.
    pub groups: Vec<Vec<usize>>,
    /// If more than a quarter of the cohort would be marked: how many. `groups` is empty then,
    /// because this describes the design (replicates, several tissues), not single samples.
    pub unmarked: usize,
}

/// Median-centred, MAD-scaled and clipped copy of a row (zeros if it has no spread).
fn standardise(row: &[f64], keep: &[usize]) -> Vec<f64> {
    let x: Vec<f64> = keep.iter().map(|&s| row[s]).collect();
    let mid = median(&x);
    let dev: Vec<f64> = x.iter().map(|v| (v - mid).abs()).collect();
    let sd = 1.4826 * median(&dev);
    if sd <= 1e-9 {
        return vec![0.0; x.len()];
    }
    x.iter()
        .map(|v| ((v - mid) / sd).clamp(-CLIP, CLIP))
        .collect()
}

/// `X^T X` of the standardised rows over the samples `keep`.
fn standardised_gram(rows: &[Vec<f64>], keep: &[usize]) -> Vec<f64> {
    let mut total = vec![0.0; keep.len() * keep.len()];
    for block in rows.chunks(BLOCK) {
        let z: Vec<Vec<f64>> = block.par_iter().map(|r| standardise(r, keep)).collect();
        for (t, v) in total.iter_mut().zip(gram(&z, keep.len())) {
            *t += v;
        }
    }
    total
}

/// Inverse of the symmetric positive-definite `n x n` matrix `a + ridge I` (Gauss-Jordan; the pivots
/// of such a matrix are positive in any order).
fn inverse(a: &[f64], n: usize, ridge: f64) -> Vec<f64> {
    let mut m = a.to_vec();
    for i in 0..n {
        m[i * n + i] += ridge;
    }
    for p in 0..n {
        let pivot = 1.0 / m[p * n + p];
        m[p * n + p] = 1.0;
        for v in &mut m[p * n..(p + 1) * n] {
            *v *= pivot;
        }
        let row = m[p * n..(p + 1) * n].to_vec();
        m.par_chunks_mut(n)
            .enumerate()
            .filter(|(i, _)| *i != p)
            .for_each(|(_, other)| {
                let fac = std::mem::take(&mut other[p]);
                for (dst, v) in other.iter_mut().zip(&row) {
                    *dst -= fac * v;
                }
            });
    }
    m
}

/// Every sample against the others at one noise level `lambda`.
struct Unshared {
    m: Vec<f64>,
    n: usize,
    lambda: f64,
}

impl Unshared {
    fn at(gram: &[f64], n: usize, lambda: f64) -> Self {
        Self {
            m: inverse(gram, n, lambda),
            n,
            lambda,
        }
    }

    /// Residual sum of squares of each member of `group` given all samples outside it, over the noise
    /// the prediction adds; the smallest one.
    fn residual(&self, group: &[usize]) -> f64 {
        let g = group.len();
        let block: Vec<f64> = (group.iter())
            .flat_map(|&a| group.iter().map(move |&b| self.m[a * self.n + b]))
            .collect();
        let joint = inverse(&block, g, 0.0);
        (0..g)
            .map(|c| {
                // Column `c` of `M_.S (M_SS)^-1` is 1 in row `group[c]`, 0 in the others of the group.
                let norm: f64 = (0..self.n)
                    .map(|i| {
                        (group.iter().enumerate())
                            .map(|(b, &s)| self.m[s * self.n + i] * joint[b * g + c])
                            .sum::<f64>()
                            .powi(2)
                    })
                    .sum();
                (joint[c * g + c] - self.lambda) / 2.0_f64.mul_add(norm, -1.0).max(1.0)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// The samples most predictive of `s`, closest first.
    fn partners(&self, s: usize) -> Vec<usize> {
        let near = |i: &usize| self.m[s * self.n + i].powi(2) / self.m[i * self.n + i];
        let mut others: Vec<usize> = (0..self.n).filter(|&i| i != s).collect();
        others.sort_by(|a, b| near(b).total_cmp(&near(a)).then(a.cmp(b)));
        others.truncate(PARTNERS);
        others
    }

    /// Pairs and triples of `s` with its closest samples.
    fn groups(&self, s: usize) -> Vec<Vec<usize>> {
        let near = self.partners(s);
        let mut out = Vec::new();
        for (i, &a) in near.iter().enumerate() {
            out.push(vec![s, a]);
            out.extend(near[i + 1..].iter().map(|&b| vec![s, a, b]));
        }
        for g in &mut out {
            g.sort_unstable();
        }
        out
    }
}

/// Noise level at which the median sample's residual equals it, and the regressions there.
fn at_noise_level(gram: &[f64], n: usize) -> Option<Unshared> {
    let mut lambda = median(&sym_eigenvalues(gram.to_vec(), n));
    for _ in 0..MAX_ROUNDS {
        if !lambda.is_finite() || lambda <= 0.0 {
            return None;
        }
        let fit = Unshared::at(gram, n, lambda);
        let resid: Vec<f64> = (0..n).map(|s| fit.residual(&[s])).collect();
        let next = median(&resid);
        if (next / lambda - 1.0).abs() <= TOL {
            return Some(fit);
        }
        lambda = next;
    }
    (lambda > 0.0).then(|| Unshared::at(gram, n, lambda))
}

/// The samples whose profile over the log-scale `rows` (rows x `n`) no other sample shares. Samples
/// without data (all-zero columns) are skipped.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "sample counts fit in f64")]
pub(crate) fn samples_standing_apart(rows: &[Vec<f64>], n: usize) -> StandingApart {
    let keep: Vec<usize> = (0..n)
        .filter(|&s| rows.iter().any(|r| r[s].abs() > 0.0))
        .collect();
    if keep.len() < MIN_SAMPLES || rows.len() < 2 * keep.len() {
        return StandingApart::default();
    }
    let width = keep.len();
    let Some(fit) = at_noise_level(&standardised_gram(rows, &keep), width) else {
        return StandingApart::default();
    };
    let cut = fit.lambda * gavish_donoho_omega(width, rows.len()).powi(2);
    let mut groups: Vec<Vec<usize>> = (0..width)
        .filter(|&s| fit.residual(&[s]) > cut)
        .map(|s| vec![s])
        .collect();
    let mut together: Vec<(f64, Vec<usize>)> = (0..width)
        .into_par_iter()
        .flat_map_iter(|s| fit.groups(s))
        .map(|g| (fit.residual(&g), g))
        .filter(|(resid, _)| *resid > cut)
        .collect();
    together.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    for (_, group) in together {
        if !groups.iter().flatten().any(|s| group.contains(s)) {
            groups.push(group);
        }
    }
    let marked = groups.iter().flatten().count();
    if marked as f64 > MAX_SHARE * width as f64 {
        return StandingApart {
            groups: Vec::new(),
            unmarked: marked,
        };
    }
    for s in groups.iter_mut().flatten() {
        *s = keep[*s];
    }
    groups.sort();
    StandingApart {
        groups,
        unmarked: 0,
    }
}

#[cfg(test)]
#[path = "cohort_guard_tests.rs"]
mod tests;
