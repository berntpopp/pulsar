//! Unit tests for `quant_outrider` (split out for the 700-line file cap).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;

fn make_gene_rec(gene_idx: usize, tpm: f64, ase_padj_fdr: f64) -> GeneQuantRecord {
    GeneQuantRecord {
        gene_id: format!("ENSG{gene_idx:04}"),
        gene_name: format!("G{gene_idx}"),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exonic_length: 1_000,
        // Counts follow the expression level (the caller works on raw fragments).
        raw_fragments: f64_to_u32(tpm.round()),
        spliced_fragments: 50,
        cpm: tpm,
        tpm,
        h1_alt_count: 10,
        h2_ref_count: 10,
        ase_alt_fraction: 0.5,
        ase_p_value: ase_padj_fdr,
        ase_padj_fdr,
    }
}

fn f64_to_u32(x: f64) -> u32 {
    u32::try_from(format!("{x:.0}").parse::<u64>().unwrap_or(0)).unwrap_or(u32::MAX)
}

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.gen_range(0.0..1.0));
    (-2.0 * u.ln()).sqrt() * (core::f64::consts::TAU * v).cos()
}

/// `log2(TPM + 1)` = gene level + gene-specific batch / factor shifts + noise; `heavy` = t5-like.
fn cohort(n: usize, genes: usize, heavy: bool, seed: u64) -> Vec<Vec<f64>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let h: Vec<f64> = (0..n).map(|_| normal(&mut rng)).collect();
    let mut y = vec![vec![0.0; genes]; n];
    for g in 0..genes {
        let (level, load) = (rng.gen_range(5.0..11.0), 0.3 * normal(&mut rng));
        let sd = rng.gen_range(0.1..0.4);
        for (s, row) in y.iter_mut().enumerate() {
            let batch = if s % 2 == 0 { 0.7 } else { -0.7 } * if g % 2 == 0 { 1.0 } else { -0.6 };
            let mut e = normal(&mut rng);
            if heavy {
                let chi2: f64 = (0..5).map(|_| normal(&mut rng).powi(2)).sum();
                e /= (chi2 / 5.0).sqrt() * (5.0_f64 / 3.0).sqrt();
            }
            row[g] = level + batch + load * h[s] + sd * e;
        }
    }
    y
}

fn records(y: &[Vec<f64>], dropout: Option<(usize, usize)>) -> Vec<Vec<GeneQuantRecord>> {
    y.iter()
        .enumerate()
        .map(|(s, row)| {
            row.iter()
                .enumerate()
                .map(|(g, &v)| {
                    let hit = dropout == Some((s, g));
                    let log2 = if hit { v - 3.2 } else { v };
                    let ase = if hit { 0.001 } else { 1.0 };
                    make_gene_rec(g, (log2.exp2() - 1.0).max(0.0), ase)
                })
                .collect()
        })
        .collect()
}

#[test]
fn outrider_single_sample_loo_detects_nmd_dropout_and_regresses_batch_confounder() {
    let cohort = records(&cohort(12, 400, false, 3), Some((0, 0)));
    let cfg = OutriderConfig::default();
    assert_eq!(
        detect_cohort_expression_outliers(&cohort[..2], &[], &cfg),
        Vec::new()
    );
    let calls = detect_cohort_expression_outliers(&cohort, &[], &cfg);
    assert!(calls.len() <= 3, "{} calls", calls.len());
    let top = &calls[0];
    assert_eq!((top.sample_idx, top.gene_id.as_str()), (0, "ENSG0000"));
    assert!(
        top.log2_fc < -2.5 && top.padj_fdr < 0.05 && top.nmd_mae_coupled,
        "{top:?}"
    );
    let tsv = format_outrider_outliers_tsv(&calls[..1], &["chr1".into()]);
    assert!(tsv.contains("0\tENSG0000\tG0\tchr1\t+"));
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "test sizes fit in f64")]
fn outrider_null_is_calibrated_under_heavy_tailed_noise() {
    let cohort = records(&cohort(16, 3_000, true, 9), None);
    let all = OutriderConfig {
        max_fdr: 1.0,
        min_abs_log2_fc: 0.0,
        ..OutriderConfig::default()
    };
    let p: Vec<f64> = detect_cohort_expression_outliers(&cohort, &[], &all)
        .iter()
        .map(|c| c.p_value)
        .collect();
    assert_eq!(p.len(), 16 * 3_000);
    for a in [1e-2, 1e-3] {
        let rate = p.iter().filter(|&&x| x < a).count() as f64 / p.len() as f64;
        assert!(rate <= 1.5 * a, "null P(p < {a}) = {rate}");
    }
    let calls = detect_cohort_expression_outliers(&cohort, &[], &OutriderConfig::default());
    assert!(calls.len() <= 2, "{} calls on a null cohort", calls.len());
}

/// Parity with the pulsar-sim benchmark caller (`scripts/cluster/h7c_events.py`, branch
/// `fix/expr-benchmark`): `fixtures/outrider_parity.*` were written by
/// `make_outrider_parity_fixture.py` (NB counts, 1,500 genes x 16 samples, 8 injected 10x / 0.1x
/// outliers, one aberrant sample, seed 2026) with the Python caller's padj < 0.2 pairs and aberrant list.
#[test]
fn outrider_calls_match_the_python_benchmark_caller_on_the_parity_fixture() {
    let counts = include_str!("../../../fixtures/outrider_parity.counts.tsv");
    let expected = include_str!("../../../fixtures/outrider_parity.calls.tsv");
    let mut lines = counts.lines();
    let samples: Vec<&str> = lines
        .next()
        .unwrap_or_default()
        .split('\t')
        .skip(1)
        .collect();
    let mut cohort: Vec<Vec<GeneQuantRecord>> = vec![Vec::new(); samples.len()];
    for (g, line) in lines.enumerate() {
        for (s, v) in line.split('\t').skip(1).enumerate() {
            let mut rec = make_gene_rec(g, 1.0, 1.0);
            rec.gene_id = format!("G{g:04}");
            rec.raw_fragments = v.parse().unwrap_or(0);
            cohort[s].push(rec);
        }
    }
    let (calls, bad) =
        detect_outliers_and_aberrant_samples(&cohort, &[], &OutriderConfig::default());
    let aberrant = include_str!("../../../fixtures/outrider_parity.aberrant.tsv");
    let want_bad: Vec<&str> = aberrant.lines().skip(1).collect();
    let got_bad: Vec<&str> = bad.iter().map(|&s| samples[s]).collect();
    assert_eq!(got_bad, want_bad);
    let got: Vec<(String, String)> = calls
        .into_iter()
        .map(|c| (samples[c.sample_idx].to_owned(), c.gene_id))
        .collect();
    // Python lists every pair with padj < 0.2: clear calls (< 0.02) must be found here, and no
    // call may fall outside the list (df fit and power iteration differ slightly at the margin).
    let listed: Vec<(String, String, f64)> = expected
        .lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Some((
                f.first()?.to_string(),
                f.get(1)?.to_string(),
                f.get(2)?.parse().ok()?,
            ))
        })
        .collect();
    for (s, g, padj) in &listed {
        let found = got.iter().any(|(a, b)| a == s && b == g);
        assert!(
            *padj >= 0.02 || found,
            "clear call {s} {g} (padj {padj}) missing"
        );
    }
    for (s, g) in &got {
        assert!(
            listed.iter().any(|(a, b, _)| a == s && b == g),
            "call {s} {g} not near Python's"
        );
    }
}

/// `NB(mu, theta)` as Poisson(Gamma(theta, mu / theta)); integer `theta` = sum of exponentials.
fn nb_draw(rng: &mut ChaCha8Rng, mu: f64, theta: u32) -> f64 {
    let rate: f64 = (0..theta)
        .map(|_| -rng.gen_range(1e-12..1.0_f64).ln())
        .sum::<f64>()
        * mu
        / f64::from(theta);
    let (mut k, mut acc) = (0.0, -rng.gen_range(1e-12..1.0_f64).ln());
    while acc < rate {
        k += 1.0;
        acc -= rng.gen_range(1e-12..1.0_f64).ln();
    }
    k
}

#[test]
fn nb_theta_mle_recovers_simulated_dispersion() {
    let mut rng = ChaCha8Rng::seed_from_u64(367);
    for theta in [2_u32, 10, 40] {
        let mu: Vec<f64> = (0..3_000).map(|i| [5.0, 50.0, 400.0][i % 3]).collect();
        let k: Vec<f64> = mu.iter().map(|&m| nb_draw(&mut rng, m, theta)).collect();
        let fit = fit_nb_theta(&k, &mu);
        assert!(
            (fit / f64::from(theta) - 1.0).abs() < 0.15,
            "{theta}: {fit}"
        );
    }
    // Poisson counts (no overdispersion) hit the upper bound; huge spread the lower one.
    let mu = vec![20.0; 200];
    assert!(fit_nb_theta(&mu, &mu) > 999.0);
    let wild: Vec<f64> = (0..200)
        .map(|i| if i % 2 == 0 { 0.0 } else { 400.0 })
        .collect();
    assert!(fit_nb_theta(&wild, &mu) < 0.2);
}

/// NB counts (`theta = 20`): gene means `2^U(5, 11)` x sample size factors, as `log2(K + 1)` rows.
fn nb_cohort(n: usize, genes: usize, seed: u64) -> Vec<Vec<f64>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sf: Vec<f64> = (0..n).map(|_| (0.2 * normal(&mut rng)).exp()).collect();
    let level: Vec<f64> = (0..genes)
        .map(|_| rng.gen_range(5.0..11.0_f64).exp2())
        .collect();
    sf.iter()
        .map(|s| {
            level
                .iter()
                .map(|m| (nb_draw(&mut rng, s * m, 20) + 1.0).log2())
                .collect()
        })
        .collect()
}

#[test]
fn nb_ml_calls_the_planted_outlier_and_keeps_z_and_default_t() {
    let data = records(&nb_cohort(40, 800, 5), Some((0, 0)));
    let all = OutriderConfig {
        max_fdr: 1.0,
        ..OutriderConfig::default()
    };
    let key = |c: &OutriderOutlierCall| (c.sample_idx, c.gene_id.clone());
    let sorted = |cfg: &OutriderConfig| {
        let mut v = detect_cohort_expression_outliers(&data, &[], cfg);
        v.sort_by_key(key);
        v
    };
    let t = sorted(&all);
    assert_eq!(all.null, OutriderNull::T);
    let nb_cfg = OutriderConfig {
        null: OutriderNull::NbMl,
        ..all
    };
    let nb = sorted(&nb_cfg);
    let guard = sorted(&OutriderConfig {
        null: OutriderNull::NbMlGuard,
        ..all
    });
    assert_eq!(t.len(), nb.len());
    for ((a, b), c) in t.iter().zip(&nb).zip(&guard) {
        assert_eq!(c.p_value, a.p_value.max(b.p_value), "{c:?}");
    }
    for (a, b) in t.iter().zip(&nb) {
        assert_eq!(
            (key(a), a.z_score, a.log2_fc),
            (key(b), b.z_score, b.log2_fc)
        );
    }
    let calls = detect_cohort_expression_outliers(
        &data,
        &[],
        &OutriderConfig {
            max_fdr: 0.05,
            ..nb_cfg
        },
    );
    assert!(calls.len() <= 3, "{} calls", calls.len());
    let top = &calls[0];
    assert_eq!((top.sample_idx, top.gene_id.as_str()), (0, "ENSG0000"));
    assert!(top.padj_fdr < 0.01 && top.log2_fc < -2.5, "{top:?}");
}

/// Injected outliers `(sample, gene, fold)` of [`low_rank_nb`].
const PLANTED: [(usize, usize, f64); 5] = [
    (3, 10, 6.0),
    (7, 25, 0.05),
    (12, 42, 5.0),
    (21, 77, 0.04),
    (30, 101, 8.0),
];

/// NB counts (`theta` 5-40) with a planted rank-2 log mean `b_i + h_j . d_i` and size factors,
/// plus [`PLANTED`] outliers. Returns `(cohort records, true means [gene][sample])`.
fn low_rank_nb(n: usize, genes: usize, seed: u64) -> (Vec<Vec<GeneQuantRecord>>, Vec<Vec<f64>>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sf: Vec<f64> = (0..n).map(|_| (0.25 * normal(&mut rng)).exp()).collect();
    let latent: Vec<[f64; 2]> = (0..n)
        .map(|_| [normal(&mut rng), normal(&mut rng)])
        .collect();
    let mut mu = vec![vec![0.0; n]; genes];
    let mut recs = vec![Vec::with_capacity(genes); n];
    for (g, row) in mu.iter_mut().enumerate() {
        let level = if PLANTED.iter().any(|p| p.1 == g) {
            6.0
        } else {
            rng.gen_range(2.0..6.0_f64)
        };
        let load = [0.35 * normal(&mut rng), 0.35 * normal(&mut rng)];
        let theta = [5_u32, 10, 20, 40][g % 4];
        for (s, m) in row.iter_mut().enumerate() {
            *m = sf[s] * (level + latent[s][0] * load[0] + latent[s][1] * load[1]).exp();
            let mut k = nb_draw(&mut rng, *m, theta);
            if let Some(&(_, _, fold)) = PLANTED.iter().find(|p| (p.0, p.1) == (s, g)) {
                k = (*m * fold).round();
            }
            recs[s].push(make_gene_rec(g, k, 1.0));
        }
    }
    (recs, mu)
}

fn log_rmse(est: &[Vec<f64>], truth: &[Vec<f64>]) -> f64 {
    let mut acc = (0.0, 0.0);
    for (g, (e, t)) in est.iter().zip(truth).enumerate() {
        for (s, (a, b)) in e.iter().zip(t).enumerate() {
            if !PLANTED.iter().any(|p| (p.0, p.1) == (s, g)) {
                acc = (acc.0 + (a / b).ln().powi(2), acc.1 + 1.0);
            }
        }
    }
    (acc.0 / acc.1).sqrt()
}

#[test]
fn nb_ae_recovers_planted_means_better_than_the_loo_back_transform() {
    let (recs, truth) = low_rank_nb(40, 600, 367);
    let mut expressed = collect_expressed_genes(&recs, &[], 0.0);
    assert_eq!(expressed.len(), 600);
    let sf = normalise(&mut expressed, 40);
    let counts: Vec<Vec<f64>> = expressed.iter().map(|g| g.counts.clone()).collect();
    let ae = fit_nb_autoencoder(&counts, &sf, 2);
    let gram = sample_gram(&expressed, 40);
    let per: Vec<Vec<LooStat>> = (0..40)
        .map(|s| {
            let keep: Vec<usize> = (0..40).filter(|&k| k != s).collect();
            loo_sample(&expressed, &gram, s, &keep, 2)
        })
        .collect();
    let c = nb_thetas(&expressed, &sf, &per);
    let loo: Vec<Vec<f64>> = (0..600)
        .map(|g| {
            (0..40)
                .map(|s| c[g].1 * nb_mean(sf[s], per[s][g].1))
                .collect()
        })
        .collect();
    let (e_ae, e_loo) = (log_rmse(&ae.mu, &truth), log_rmse(&loo, &truth));
    assert!(e_ae < 0.92 * e_loo, "nb-ae {e_ae} vs loo {e_loo}");
    assert!(ae.rounds >= 2 && ae.rounds <= crate::outrider_ae::ROUNDS);
    let fit_theta: Vec<f64> = (0..4)
        .map(|r| {
            median(
                &ae.theta
                    .iter()
                    .skip(r)
                    .step_by(4)
                    .copied()
                    .collect::<Vec<_>>(),
            )
        })
        .collect();
    for (got, want) in fit_theta.iter().zip([5.0, 10.0, 20.0, 40.0]) {
        assert!((got / want).ln().abs() < 0.4, "theta {fit_theta:?}");
    }
}

#[test]
fn nb_ae_ranks_injected_outliers_first_and_by_is_stricter_than_bh() {
    let (recs, _) = low_rank_nb(40, 600, 368);
    let all = OutriderConfig {
        max_fdr: 1.0,
        min_median_count: 0.0,
        latent_q: Some(2),
        null: OutriderNull::NbAe,
        ..OutriderConfig::default()
    };
    let key = |c: &OutriderOutlierCall| (c.sample_idx, c.gene_id.clone());
    let mut bh = detect_cohort_expression_outliers(&recs, &[], &all);
    assert_eq!(bh.len(), 40 * 600);
    let mut want: Vec<_> = PLANTED
        .iter()
        .map(|p| (p.0, format!("ENSG{:04}", p.1)))
        .collect();
    let mut top: Vec<_> = bh[..5].iter().map(key).collect();
    want.sort();
    top.sort();
    assert_eq!(top, want);
    assert!(bh[..5].iter().all(|c| c.padj_fdr < 0.05), "{:?}", &bh[..5]);
    let by_cfg = OutriderConfig {
        fdr_method: FdrMethod::By,
        ..all
    };
    let mut by = detect_cohort_expression_outliers(&recs, &[], &by_cfg);
    bh.sort_by_key(key);
    by.sort_by_key(key);
    for (a, b) in bh.iter().zip(&by) {
        assert_eq!((key(a), a.p_value), (key(b), b.p_value));
        assert!(b.padj_fdr >= a.padj_fdr, "{a:?} {b:?}");
    }
    let calls = |f| {
        let cfg = OutriderConfig {
            max_fdr: 0.05,
            fdr_method: f,
            ..all
        };
        detect_cohort_expression_outliers(&recs, &[], &cfg).len()
    };
    let (loose, strict) = (calls(FdrMethod::Bh), calls(FdrMethod::By));
    assert!(
        strict < loose && strict >= 3 && (5..=8).contains(&loose),
        "BH {loose} BY {strict}"
    );
}
