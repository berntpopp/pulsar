//! Samples that would own a latent factor of a cohort autoencoder (`outrider --null nb-ae`,
//! `splice-screen --null bb-ae`).
//!
//! Both autoencoders fit every sample. A failed or swapped library differs from all others in many
//! genes at once, which is the strongest factor of the cohort: one latent dimension then describes
//! that single sample, its expected values equal its observed ones, and it is reported as clean.
//! In sample space such a factor is the sample itself, so the sample's leverage `sum_k v_jk^2` over
//! the leading factors `v_k` is close to 1 (it averages `q / N`, and a confounder shared by several
//! samples spreads over them). Leverage does not depend on how the factors are rotated. The samples
//! found here are left out of the fit and compared with the model of the others.

use crate::outrider_ae::{MAX_Q, gram};
use crate::outrider_qsel::gavish_donoho_rank_of_gram;
use crate::splicing::power_iter_svd_vec;

/// PCA leverage above which a sample is left out of the fit.
const MAX_LEVERAGE: f64 = 0.75;
/// Smallest cohort in which samples are left out.
const MIN_SAMPLES: usize = 8;

/// Gram of the samples in `keep`, each row centred on its mean over `keep` (from `Y^T Y` alone).
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
pub(crate) fn centred_gram(gram: &[f64], n: usize, keep: &[usize]) -> Vec<f64> {
    let width = keep.len();
    let row_sums: Vec<f64> = keep
        .iter()
        .map(|&i| keep.iter().map(|&k| gram[i * n + k]).sum())
        .collect();
    let total: f64 = row_sums.iter().sum();
    let wf = width as f64;
    let mut out = vec![0.0_f64; width * width];
    for (r, &i) in keep.iter().enumerate() {
        for (col, &j) in keep.iter().enumerate() {
            out[r * width + col] =
                gram[i * n + j] - (row_sums[r] + row_sums[col]) / wf + total / (wf * wf);
        }
    }
    out
}

/// Leverage of each sample on the top `rank` factors of the centred Gram matrix.
fn leverages(mut gram: Vec<f64>, n: usize, rank: usize) -> Vec<f64> {
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(rank);
    for _ in 0..rank {
        let vec = power_iter_svd_vec(&mut gram, n, &basis).1;
        basis.push(vec);
    }
    (0..n)
        .map(|s| basis.iter().map(|v| v[s] * v[s]).sum())
        .collect()
}

/// Samples of the log-scale rows `xc` (rows x `n`) to leave out of an autoencoder fit, ascending.
/// Factors considered: one more than the Gavish-Donoho rank (the largest automatic choice), or `q`
/// if larger. The worst sample goes first and the factors are recomputed without it; at most a
/// quarter of the cohort is left out.
#[must_use]
pub(crate) fn dominating_samples(xc: &[Vec<f64>], n: usize, q: usize) -> Vec<usize> {
    let full = gram(xc, n);
    // Samples without data are all-zero columns: no factor can load on them.
    let mut keep: Vec<usize> = (0..n).filter(|&s| full[s * n + s] > 0.0).collect();
    let mut out = Vec::new();
    while keep.len() >= MIN_SAMPLES && out.len() < n >> 2 {
        let sub = centred_gram(&full, n, &keep);
        let rank = (gavish_donoho_rank_of_gram(sub.clone(), keep.len(), xc.len()) + 1)
            .max(q)
            .min(MAX_Q.min(keep.len() - 2));
        let lev = leverages(sub, keep.len(), rank);
        let worst = (0..keep.len())
            .filter(|&i| lev[i] > MAX_LEVERAGE)
            .max_by(|&a, &b| lev[a].total_cmp(&lev[b]).then(b.cmp(&a)));
        let Some(worst) = worst else {
            break;
        };
        out.push(keep.remove(worst));
    }
    out.sort_unstable();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::outrider_qsel::std_normal;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    /// `rows x n` noise (SD 0.2) with two cohort factors; `odd(row, sample)` is added.
    fn matrix(n: usize, rows: usize, odd: impl Fn(usize, usize) -> f64) -> Vec<Vec<f64>> {
        let mut rng = ChaCha8Rng::seed_from_u64(45);
        let h: Vec<[f64; 2]> = (0..n)
            .map(|_| [std_normal(&mut rng), std_normal(&mut rng)])
            .collect();
        (0..rows)
            .map(|r| {
                let d = [0.3 * std_normal(&mut rng), 0.3 * std_normal(&mut rng)];
                (0..n)
                    .map(|s| {
                        d[0] * h[s][0] + d[1] * h[s][1] + 0.2 * std_normal(&mut rng) + odd(r, s)
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn a_sample_with_its_own_factor_is_found_and_shared_factors_are_not() {
        let none = Vec::<usize>::new();
        assert_eq!(
            dominating_samples(&matrix(40, 800, |_, _| 0.0), 40, 1),
            none
        );
        // 30 % of the rows shifted in sample 7 only.
        let shift = |r: usize| if r.is_multiple_of(2) { 1.5 } else { -1.5 };
        let one = |r: usize, s: usize| if s == 7 && r % 10 < 3 { shift(r) } else { 0.0 };
        assert_eq!(
            dominating_samples(&matrix(40, 800, one), 40, 1),
            [7],
            "automatic rank"
        );
        assert_eq!(dominating_samples(&matrix(40, 800, one), 40, 3), [7]);
        // A batch of four samples with the same shift is a confounder, not a bad sample.
        let batch = |r: usize, s: usize| if s < 4 && r % 10 < 3 { shift(r) } else { 0.0 };
        assert_eq!(dominating_samples(&matrix(40, 800, batch), 40, 1), none);
        // Two different failures are both found.
        let two = |r: usize, s: usize| match s {
            3 if r % 10 < 3 => shift(r),
            9 if r % 10 > 6 => shift(r >> 1),
            _ => 0.0,
        };
        assert_eq!(dominating_samples(&matrix(40, 800, two), 40, 1), [3, 9]);
    }
}
