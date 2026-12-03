use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;
use crate::splicing::{PackedJunctionKey, SpliceStrand};

/// Beta-binomial draw by the Polya urn (`a` white, `b` black balls, one ball added per draw).
fn polya(rng: &mut ChaCha8Rng, draws: u32, white: f64, black: f64) -> f64 {
    let (mut urn_white, mut urn, mut hits) = (white, white + black, 0.0);
    for _ in 0..draws {
        if rng.r#gen::<f64>() * urn < urn_white {
            (urn_white, hits) = (urn_white + 1.0, hits + 1.0);
        }
        urn += 1.0;
    }
    hits
}

/// Rank-`rank` logit-mean cohort (`samples` x `junctions`, `n ~ U[20, 200)`, `rho = 0.02`) and
/// the true `logit mu`; `planted` cells get `logit mu + 4` (or `- 4` above `0`).
fn cohort(
    (samples, junctions, rank): (usize, usize, usize),
    seed: u64,
    planted: &[(usize, usize)],
) -> JunctionCounts {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let latent: Vec<Vec<f64>> = (0..samples)
        .map(|_| (0..rank).map(|_| std_normal(&mut rng)).collect())
        .collect();
    let theta = (1.0 - 0.02) / 0.02;
    let mut c = JunctionCounts::default();
    for i in 0..junctions {
        let level = rng.gen_range(-1.5..1.5_f64);
        let load: Vec<f64> = (0..rank).map(|_| 0.5 * std_normal(&mut rng)).collect();
        let (mut k_row, mut n_row) = (Vec::new(), Vec::new());
        for (s, hs) in latent.iter().enumerate() {
            let mut eta = level + dot(hs, &load);
            if planted.contains(&(i, s)) {
                eta += if eta > 0.0 { -4.0 } else { 4.0 };
            }
            let n: u32 = rng.gen_range(20..200);
            let mu = logistic(eta);
            k_row.push(polya(&mut rng, n, mu * theta, (1.0 - mu) * theta));
            n_row.push(f64::from(n));
        }
        c.k.push(k_row);
        c.n.push(n_row);
    }
    c
}

fn all_p(c: &JunctionCounts, fit: &BbAeFit) -> Vec<Vec<f64>> {
    (0..c.k.len())
        .map(|i| {
            (0..c.k[i].len())
                .map(|s| cell_p(c.k[i][s], c.n[i][s], fit.mu[i][s], fit.rho[i]))
                .collect()
        })
        .collect()
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "cell counts fit in f64")]
fn null_cohort_gives_roughly_uniform_p_values() {
    let c = cohort((40, 400, 2), 11, &[]);
    let fit = fit_bb_autoencoder(&c, 2);
    let mut p: Vec<f64> = all_p(&c, &fit).into_iter().flatten().collect();
    p.sort_by(f64::total_cmp);
    let frac = |cut: f64| p.iter().filter(|&&v| v <= cut).count() as f64 / p.len() as f64;
    let (f01, f05, f20) = (frac(0.01), frac(0.05), frac(0.2));
    assert!((0.003..=0.02).contains(&f01), "p <= 0.01: {f01}");
    assert!((0.025..=0.075).contains(&f05), "p <= 0.05: {f05}");
    assert!((0.14..=0.26).contains(&f20), "p <= 0.2: {f20}");
    let rho_med = {
        let mut r = fit.rho.clone();
        r.sort_by(f64::total_cmp);
        r[r.len() >> 1]
    };
    assert!((0.01..=0.04).contains(&rho_med), "median rho {rho_med}");
}

#[test]
fn injected_outliers_are_recovered_and_the_fit_is_deterministic() {
    let planted = [(3, 0), (40, 5), (77, 9), (150, 12), (222, 20), (301, 33)];
    let c = cohort((40, 400, 2), 12, &planted);
    let fit = fit_bb_autoencoder(&c, 2);
    assert_eq!(fit, fit_bb_autoencoder(&c, 2));
    let p = all_p(&c, &fit);
    let flat: Vec<f64> = p.iter().flatten().copied().collect();
    let y: Vec<bool> = (0..c.k.len())
        .flat_map(|i| (0..40).map(move |s| planted.contains(&(i, s))))
        .collect();
    let area = auprc(&flat, &y);
    assert!(area > 0.8, "AUPRC {area}");
    for &(i, s) in &planted {
        assert!(p[i][s] < 2e-6, "planted ({i}, {s}) p = {}", p[i][s]);
    }
}

#[test]
fn latent_q_search_starts_at_the_planted_rank() {
    let c = cohort((40, 600, 3), 13, &[]);
    let choice = select_splice_latent_q(&c, 10.0);
    assert!((2..=4).contains(&choice.gd_rank), "{choice:?}");
    assert!((2..=4).contains(&choice.q), "{choice:?}");
    assert_eq!(choice, select_splice_latent_q(&c, 10.0));
    let (inj, hit) = inject_splice_outliers(&c, 10.0, INJECT_SEED);
    for ((k, k2), m) in
        c.k.iter()
            .flatten()
            .zip(inj.k.iter().flatten())
            .zip(hit.iter().flatten())
    {
        assert_eq!(*m, (k - k2).abs() > 0.5);
    }
}

#[test]
fn expression_filter_needs_one_deep_sample_and_a_covered_quartile() {
    let k = [20.0, 0.0, 0.0, 0.0, 0.0];
    assert!(keep_junction(&k, &[30.0, 10.0, 10.0, 10.0, 0.0]));
    assert!(!keep_junction(
        &[19.0, 0.0, 0.0, 0.0, 0.0],
        &[30.0, 10.0, 10.0, 10.0, 0.0]
    ));
    assert!(!keep_junction(&k, &[30.0, 10.0, 10.0, 0.0, 0.0]));
}

/// Cohort rows with one private junction per site: `denominator = k + u_nonsplit`.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "test counts are small non-negative integers"
)]
fn rows_of(c: &JunctionCounts) -> Vec<Vec<Fraser2JaccardRow>> {
    (0..c.k[0].len())
        .map(|s| {
            (0..c.k.len())
                .filter_map(|i| {
                    let don = 1_000 + 1_000 * u32::try_from(i).ok()?;
                    let key = PackedJunctionKey::new(0, don, don + 500, SpliceStrand::Forward)?;
                    let (k, n) = (c.k[i][s] as u32, c.n[i][s] as u32);
                    Some(Fraser2JaccardRow {
                        key,
                        split_count: k,
                        h1_alt_count: 0,
                        h2_ref_count: 0,
                        donor_split_sum: k,
                        acceptor_split_sum: k,
                        unsplit_donor: n - k,
                        unsplit_acceptor: 0,
                        jaccard: f64::from(k) / f64::from(n),
                    })
                })
                .collect()
        })
        .collect()
}

#[test]
fn screen_reports_the_planted_cell_first_with_per_sample_fdr() {
    let c = cohort((40, 300, 2), 14, &[(17, 2)]);
    let rows = rows_of(&c);
    let ae = SpliceAeConfig {
        latent_q: Some(2),
        fdr_method: FdrMethod::By,
    };
    let res = screen_bb_ae(&rows, &Fraser2OutlierConfig::default(), &ae, 10);
    assert_eq!((res.q, res.q_choice.is_none()), (2, true));
    assert!(res.junctions > 250 && res.rounds >= 1, "{}", res.junctions);
    assert!(res.cells.iter().all(|x| x.sample_idx < 10));
    let s2: Vec<_> = res.cells.iter().filter(|x| x.sample_idx == 2).collect();
    assert_eq!(s2[0].row.key.donor_pos(), 18_000);
    assert!(
        s2[0].padj_fdr < 0.01 && s2[0].delta_jaccard.abs() > 0.2,
        "{:?}",
        s2[0]
    );
    let calls = res.cells.iter().filter(|x| x.padj_fdr <= 0.1).count();
    assert!(calls <= 3, "{calls} calls at FDR 0.1");
    assert!(
        res.cells
            .windows(2)
            .all(|w| { (w[0].sample_idx, w[0].p_value) <= (w[1].sample_idx, w[1].p_value) })
    );
}

#[test]
fn bb_score_matches_the_finite_difference_of_the_loss() {
    let x = [1.0];
    for (k, n, t, eta) in [
        (3.0, 40.0, 99.0, -1.2),
        (40.0, 40.0, 5.0, 2.0),
        (0.0, 15.0, 1e4, 0.3),
        (7.0, 200.0, 0.5, -3.0),
    ] {
        let o = BbObs {
            x: &x,
            off: 0.0,
            k,
            n,
            t,
        };
        let h = 1e-5;
        let fd = -(o.nll(eta + h) - o.nll(eta - h)) / (2.0 * h);
        let (weight, score) = o.weight_score(eta);
        assert!(weight > 0.0, "weight {weight}");
        assert!(
            (score - fd).abs() <= 1e-5 * fd.abs().max(1.0),
            "k {k} n {n} t {t}: score {score} vs {fd}"
        );
    }
}

#[test]
fn bb_ae_fit_is_bit_identical_across_rayon_pool_sizes() {
    let c = cohort((30, 300, 2), 15, &[(9, 4)]);
    let bits = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| e.to_string())?;
        let fit = pool.install(|| fit_bb_autoencoder(&c, 2));
        let mut out: Vec<u64> = fit.mu.iter().flatten().map(|m| m.to_bits()).collect();
        out.extend(fit.rho.iter().map(|r| r.to_bits()));
        out.extend(all_p(&c, &fit).iter().flatten().map(|p| p.to_bits()));
        Ok::<_, String>(out)
    };
    assert_eq!(bits(1), bits(4));
}

#[test]
fn fit_stays_finite_with_a_constant_psi_junction_and_an_uncovered_sample() {
    let mut c = cohort((30, 200, 2), 16, &[]);
    c.k[0].clone_from(&c.n[0]);
    for (k, n) in c.k.iter_mut().zip(&mut c.n) {
        (k[5], n[5]) = (0.0, 0.0);
    }
    let fit = fit_bb_autoencoder(&c, 2);
    assert!(
        fit.mu
            .iter()
            .flatten()
            .all(|m| m.is_finite() && *m > 0.0 && *m < 1.0)
    );
    assert!(fit.rho.iter().all(|r| (RHO.0..=RHO.1).contains(r)));
    assert!(fit.mu[0].iter().all(|&m| m > 0.9), "{:?}", fit.mu[0]);
    let p = all_p(&c, &fit);
    assert!(p.iter().flatten().all(|v| (0.0..=1.0).contains(v)));
    assert!(
        p.iter().all(|row| (row[5] - 1.0).abs() < 1e-12),
        "n = 0 cells have p = 1"
    );
}

#[test]
fn latent_q_is_capped_by_the_cohort_size() {
    assert_eq!(
        (effective_q(31, 10), effective_q(0, 10), effective_q(5, 3)),
        (8, 1, 1)
    );
    assert_eq!(SpliceAeConfig::default().fdr_method, FdrMethod::By);
}

#[test]
fn latent_q_falls_back_to_gavish_donoho_when_no_cell_can_be_injected() {
    // Every denominator is below `min_n`, so the injection search has nothing to score.
    let c = cohort((40, 300, 3), 17, &[]);
    let choice = select_splice_latent_q(&c, 1e9);
    assert!(choice.scores.is_empty(), "{choice:?}");
    assert_eq!(choice.q, choice.gd_rank.clamp(1, MAX_Q.min(38)));
    assert!((2..=4).contains(&choice.gd_rank), "{choice:?}");
}
