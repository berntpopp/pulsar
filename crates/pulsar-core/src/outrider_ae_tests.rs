//! Tests and micro-benchmark of the NB autoencoder and its dispersion fit (#367).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;
use crate::outrider_null::{fit_nb_theta, nb_log_likelihood, nb_theta_score};
use crate::stats::negative_binomial_two_sided_p;

/// The pre-Newton golden-section maximiser of [`nb_log_likelihood`] (50 steps on `ln theta`).
fn fit_nb_theta_golden(k: &[f64], mu: &[f64]) -> f64 {
    let ll = |lt: f64| nb_log_likelihood(k, mu, fmath::exp(lt));
    let (mut lo, mut hi) = (fmath::ln(1e-2_f64), fmath::ln(1e3_f64));
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = (hi - phi * (hi - lo), lo + phi * (hi - lo));
    let (mut fc, mut fd) = (ll(c), ll(d));
    for _ in 0..50 {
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
    fmath::exp(f64::midpoint(lo, hi))
}

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.r#gen());
    (-2.0 * fmath::ln(u)).sqrt() * fmath::cos(core::f64::consts::TAU * v)
}

/// `NB(mu, theta)` as Poisson(Gamma(theta, mu / theta)): integer shape = sum of exponentials;
/// Poisson by counting exponentials, normal approximation above rate 200 (benchmark realism only).
fn nb_draw(rng: &mut ChaCha8Rng, mu: f64, theta: u32) -> f64 {
    let rate = (0..theta)
        .map(|_| -fmath::ln(rng.gen_range(1e-12..1.0_f64)))
        .sum::<f64>()
        * mu
        / f64::from(theta);
    if rate > 200.0 {
        return (rate + rate.sqrt() * normal(rng)).round().max(0.0);
    }
    let (mut k, mut acc) = (0.0, -fmath::ln(rng.gen_range(1e-12..1.0_f64)));
    while acc < rate {
        k += 1.0;
        acc -= fmath::ln(rng.gen_range(1e-12..1.0_f64));
    }
    k
}

/// Rank-3 log-mean NB counts `[gene][sample]` with size factors, levels `e^0 .. e^7`, sizes
/// 1 .. 200 and a Poisson-like `theta = 5000` group, plus about 1/1000 injected 5x / 0.1x cells.
fn cohort(n: usize, genes: usize, seed: u64) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sf: Vec<f64> = (0..n).map(|_| fmath::exp(0.2 * normal(&mut rng))).collect();
    let latent: Vec<[f64; 3]> = (0..n)
        .map(|_| [normal(&mut rng), normal(&mut rng), normal(&mut rng)])
        .collect();
    let counts = (0..genes)
        .map(|g| {
            let level = rng.gen_range(0.0..7.0_f64);
            let load = [0.4, 0.3, 0.2].map(|w| w * normal(&mut rng));
            let theta = [1_u32, 3, 10, 30, 200, 5000][g % 6];
            (0..n)
                .map(|s| {
                    let eta: f64 = latent[s].iter().zip(&load).map(|(h, d)| h * d).sum();
                    let k = nb_draw(&mut rng, sf[s] * fmath::exp(level + eta), theta);
                    match rng.gen_range(0..2000) {
                        0 => (5.0 * k).round() + 5.0,
                        1 => (0.1 * k).round(),
                        _ => k,
                    }
                })
                .collect()
        })
        .collect();
    (counts, sf)
}

/// Two-sided NB `p` of every cell, gene-major.
fn p_values(counts: &[Vec<f64>], fit: &NbAeFit) -> Vec<f64> {
    (counts.par_iter().zip(&fit.mu).zip(&fit.theta))
        .flat_map_iter(|((k, mu), &th)| {
            k.iter()
                .zip(mu)
                .map(move |(&k, &m)| negative_binomial_two_sided_p(k, m, 1.0 / th))
        })
        .collect()
}

/// Cell indices of the `top` smallest `p` in rank order (ties by index).
fn top_cells(p: &[f64], top: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..p.len()).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]).then(a.cmp(&b)));
    order.truncate(top);
    order
}

fn max_rel(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x / y - 1.0).abs())
        .fold(0.0, f64::max)
}

#[test]
fn theta_score_is_the_derivative_of_the_log_likelihood() {
    let (counts, sf) = cohort(30, 60, 5);
    let fit = fit_nb_autoencoder(&counts, &sf, 3);
    for (k, mu) in counts.iter().zip(&fit.mu) {
        for t in [-3.0, -0.5, 1.0, 3.0, 6.0] {
            let (g, h) = nb_theta_score(k, mu, t);
            let ll = |t: f64| nb_log_likelihood(k, mu, fmath::exp(t));
            let fd = (ll(t + 1e-5) - ll(t - 1e-5)) / 2e-5;
            let score = |t: f64| nb_theta_score(k, mu, t).0;
            let fd2 = (score(t + 1e-6) - score(t - 1e-6)) / 2e-6;
            assert!((g - fd).abs() <= 1e-4 * (1.0 + g.abs()), "{t}: {g} {fd}");
            assert!((h - fd2).abs() <= 1e-4 * (1.0 + h.abs()), "{t}: {h} {fd2}");
        }
    }
}

/// Within `1e-6` relative of the golden-section `theta`, except where the likelihood is too flat for
/// golden section to resolve (its comparisons see only rounding of `ll`): there the two
/// likelihoods agree to rounding and the Newton root has the smaller score, i.e. is the better one.
#[test]
fn theta_solver_matches_the_golden_section_maximiser() {
    let (counts, sf) = cohort(60, 1_200, 367);
    let fit = fit_nb_autoencoder(&counts, &sf, 3);
    let mut close = 0;
    for (k, mu) in counts.iter().zip(&fit.mu) {
        let (new, old) = (fit_nb_theta(k, mu), fit_nb_theta_golden(k, mu));
        if (new / old - 1.0).abs() < 1e-6 {
            close += 1;
            continue;
        }
        let (l_new, l_old) = (nb_log_likelihood(k, mu, new), nb_log_likelihood(k, mu, old));
        let g = |th: f64| nb_theta_score(k, mu, fmath::ln(th)).0.abs();
        assert!(
            (l_new - l_old).abs() <= 1e-10 + 1e-13 * l_old.abs(),
            "{new} {old}: {l_new} {l_old}"
        );
        assert!(g(new) < g(old), "{new} {old}: score {} {}", g(new), g(old));
    }
    assert!(close >= 980, "{close} of 1200 within 1e-6");
}

#[test]
fn theta_solver_handles_bounds_and_degenerate_genes() {
    let mu = vec![20.0; 200];
    assert!((fit_nb_theta(&mu, &mu) - 1e3).abs() < 1e-6);
    let wild: Vec<f64> = (0..200)
        .map(|i| if i % 2 == 0 { 0.0 } else { 400.0 })
        .collect();
    let (new, old) = (fit_nb_theta(&wild, &mu), fit_nb_theta_golden(&wild, &mu));
    assert!((new / old - 1.0).abs() < 1e-5, "{new} {old}");
    assert!(fit_nb_theta(&[0.0; 50], &[1e-6; 50]).is_finite());
    let empty = fit_nb_autoencoder(&[], &[], 2);
    assert_eq!(empty.rounds, 0);
    let no_samples = fit_nb_autoencoder(&[Vec::new()], &[], 2);
    assert_eq!((no_samples.rounds, no_samples.mu.len()), (0, 1));
}

#[test]
fn nb_ae_fit_is_bit_identical_across_rayon_pool_sizes_on_mixed_genes() {
    let (counts, sf) = cohort(30, 400, 368);
    let bits = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| e.to_string())?;
        let fit = pool.install(|| fit_nb_autoencoder(&counts, &sf, 3));
        let mut out: Vec<u64> = fit.mu.iter().flatten().map(|m| m.to_bits()).collect();
        out.extend(fit.theta.iter().map(|t| t.to_bits()));
        out.extend(p_values(&counts, &fit).iter().map(|p| p.to_bits()));
        Ok::<_, String>(out)
    };
    assert_eq!(bits(1), bits(4));
}

/// `cargo test --profile profiling -p pulsar-core nb_theta_bench -- --ignored --nocapture`:
/// whole nb-ae fit + p pass on 100 x 20k, golden-section vs Newton `theta`.
#[test]
#[ignore = "micro-benchmark"]
fn nb_theta_bench() {
    let (counts, sf) = cohort(100, 20_000, 7);
    let run = |theta_fit: ThetaFit| {
        let start = std::time::Instant::now();
        let fit = fit_with(&counts, &sf, 5, theta_fit);
        let mid = start.elapsed();
        let p = p_values(&counts, &fit);
        (mid, start.elapsed().saturating_sub(mid), fit, p)
    };
    let (old_fit, old_p, old, p_old) = run(fit_nb_theta_golden);
    let (new_fit, new_p, new, p_new) = run(fit_nb_theta);
    let (top_old, top_new) = (top_cells(&p_old, 200), top_cells(&p_new, 200));
    let same = top_old
        .iter()
        .zip(&top_new)
        .take_while(|(a, b)| a == b)
        .count();
    println!(
        "old: fit {old_fit:?} ({} rounds) + p {old_p:?}; new: fit {new_fit:?} ({} rounds) + p \
         {new_p:?}; speedup {:.2}x; max rel theta {:.2e}, max rel mu {:.2e}; top-200 identical \
         prefix {same}",
        old.rounds,
        new.rounds,
        (old_fit + old_p).as_secs_f64() / (new_fit + new_p).as_secs_f64(),
        max_rel(&new.theta, &old.theta),
        max_rel(&new.mu.concat(), &old.mu.concat()),
    );
}
