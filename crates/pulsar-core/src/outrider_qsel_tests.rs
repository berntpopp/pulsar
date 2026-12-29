use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    std_normal(rng)
}

/// Gamma-Poisson draw with integer shape `theta`.
fn nb_draw(rng: &mut ChaCha8Rng, mu: f64, theta: u32) -> f64 {
    let rate: f64 = (0..theta)
        .map(|_| -fmath::ln(rng.gen_range(1e-12..1.0_f64)))
        .sum::<f64>()
        * mu
        / f64::from(theta);
    let (mut k, mut acc) = (0.0, -fmath::ln(rng.gen_range(1e-12..1.0_f64)));
    while acc < rate {
        k += 1.0;
        acc -= fmath::ln(rng.gen_range(1e-12..1.0_f64));
    }
    k
}

/// NB counts `[gene][sample]` with a rank-`rank` log-mean (factor loadings sd 0.6) and size factors.
fn low_rank(n: usize, genes: usize, rank: usize, seed: u64) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sf: Vec<f64> = (0..n).map(|_| fmath::exp(0.2 * normal(&mut rng))).collect();
    let latent: Vec<Vec<f64>> = (0..n)
        .map(|_| (0..rank).map(|_| normal(&mut rng)).collect())
        .collect();
    let counts = (0..genes)
        .map(|_| {
            let level = rng.gen_range(3.0..6.0_f64);
            let load: Vec<f64> = (0..rank).map(|_| 0.6 * normal(&mut rng)).collect();
            (0..n)
                .map(|s| {
                    let eta: f64 = latent[s].iter().zip(&load).map(|(h, d)| h * d).sum();
                    nb_draw(&mut rng, sf[s] * fmath::exp(level + eta), 20)
                })
                .collect()
        })
        .collect();
    (counts, sf)
}

/// The former cyclic Jacobi eigenvalue iteration (oracle of the tridiagonal solver).
fn jacobi_eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    let scale: f64 = a.iter().map(|v| v * v).sum();
    for _ in 0..60 {
        let off: f64 = (0..n)
            .flat_map(|p| (p + 1..n).map(move |q| (p, q)))
            .map(|(p, q)| a[p * n + q] * a[p * n + q])
            .sum();
        if off <= 1e-26 * scale {
            break;
        }
        for (p, q) in (0..n).flat_map(|p| (p + 1..n).map(move |q| (p, q))) {
            let apq = a[p * n + q];
            if apq == 0.0 {
                continue;
            }
            let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
            let sign = if theta >= 0.0 { 1.0 } else { -1.0 };
            let tan = sign / (theta.abs() + theta.mul_add(theta, 1.0).sqrt());
            let cs = 1.0 / tan.mul_add(tan, 1.0).sqrt();
            let sn = tan * cs;
            for k in 0..n {
                let (x, y) = (a[k * n + p], a[k * n + q]);
                (a[k * n + p], a[k * n + q]) = (cs * x - sn * y, sn * x + cs * y);
            }
            for k in 0..n {
                let (x, y) = (a[p * n + k], a[q * n + k]);
                (a[p * n + k], a[q * n + k]) = (cs * x - sn * y, sn * x + cs * y);
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    ev.sort_by(f64::total_cmp);
    ev
}

#[test]
fn tridiagonal_eigenvalues_match_known_matrices_and_jacobi() {
    let near = |got: &[f64], want: &[f64], tol: f64| {
        got.len() == want.len() && got.iter().zip(want).all(|(g, w)| (g - w).abs() <= tol)
    };
    let ev = sym_eigenvalues(vec![2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0], 3);
    assert!(near(&ev, &[1.0, 3.0, 5.0], 1e-12), "{ev:?}");
    assert!(near(&sym_eigenvalues(vec![4.0], 1), &[4.0], 1e-12));
    assert_eq!(sym_eigenvalues(Vec::new(), 0), Vec::<f64>::new());
    assert!(near(&sym_eigenvalues(vec![0.0; 16], 4), &[0.0; 4], 1e-12));
    // Repeated eigenvalues: diag(3, 3, 3, 1).
    let mut rep = vec![0.0; 16];
    for (i, v) in [3.0, 3.0, 3.0, 1.0].into_iter().enumerate() {
        rep[i * 5] = v;
    }
    assert!(near(&sym_eigenvalues(rep, 4), &[1.0, 3.0, 3.0, 3.0], 1e-12));
    // Gram matrices, full rank and rank-deficient (12 rows, 30 samples).
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    for (rows, n) in [(200, 40), (12, 30), (90, 61)] {
        let x: Vec<Vec<f64>> = (0..rows)
            .map(|_| (0..n).map(|_| normal(&mut rng)).collect())
            .collect();
        let g = gram(&x, n);
        let trace: f64 = (0..n).map(|i| g[i * n + i]).sum();
        let (got, want) = (sym_eigenvalues(g.clone(), n), jacobi_eigenvalues(g, n));
        assert!(near(&got, &want, 1e-12 * trace), "{got:?} {want:?}");
    }
}

#[test]
fn gavish_donoho_recovers_the_planted_rank() {
    for (rank, seed) in [(1, 1), (3, 2), (5, 3)] {
        let (counts, sf) = low_rank(40, 800, rank, seed);
        assert_eq!(gavish_donoho_rank(&counts, &sf), rank, "rank {rank}");
    }
}

#[test]
fn injection_is_deterministic_under_a_fixed_seed() {
    let (counts, sf) = low_rank(30, 400, 2, 4);
    let a = inject_outliers(&counts, &sf, INJECT_SEED);
    assert_eq!(a, inject_outliers(&counts, &sf, INJECT_SEED));
    assert_ne!(a.1, inject_outliers(&counts, &sf, INJECT_SEED + 1).1);
    let hits = a.1.iter().flatten().filter(|&&h| h).count();
    assert!((60..=180).contains(&hits), "{hits} of 12000 cells");
    for ((row, inj), mask) in counts.iter().zip(&a.0).zip(&a.1) {
        for ((k, k2), &m) in row.iter().zip(inj).zip(mask) {
            assert_eq!(m, (k - k2).abs() > 0.5);
        }
    }
}

#[test]
fn injection_search_picks_the_planted_rank() {
    let (counts, sf) = low_rank(40, 800, 3, 5);
    let choice = select_latent_q(&counts, &sf);
    assert_eq!(choice.gd_rank, 3);
    assert_eq!(
        choice.scores.iter().map(|s| s.0).collect::<Vec<_>>(),
        [2, 3, 4]
    );
    assert!((3..=4).contains(&choice.q), "{choice:?}");
    assert_eq!(choice, select_latent_q(&counts, &sf));
}

#[test]
fn auprc_steps_over_ties() {
    assert!(
        (auprc(&[0.1, 0.2, 0.3], &[true, false, true]) - f64::midpoint(1.0, 2.0 / 3.0)).abs()
            < 1e-12
    );
    // One tie group holding everything: precision = prevalence.
    assert!((auprc(&[0.5; 4], &[true, false, false, false]) - 0.25).abs() < 1e-12);
}
