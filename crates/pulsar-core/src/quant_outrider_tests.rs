//! Unit tests for `quant_outrider` (split out for the 700-line file cap).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;
use crate::outrider_ae::fit_nb_autoencoder;
use crate::outrider_null::fit_nb_theta;

/// The v0.21 default (`--null t`, `--fdr-method bh`): these tests pin the `t` caller, not the
/// v0.27 `nb-ae` + `by` default.
fn t_null() -> OutriderConfig {
    OutriderConfig {
        null: OutriderNull::T,
        fdr_method: FdrMethod::Bh,
        ..OutriderConfig::default()
    }
}

#[test]
fn outrider_default_fdr_method_is_by() {
    assert_eq!(OutriderConfig::default().fdr_method, FdrMethod::By);
    assert_eq!(FdrMethod::default(), FdrMethod::By);
}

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
    (-2.0 * fmath::ln(u)).sqrt() * fmath::cos(core::f64::consts::TAU * v)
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
                    make_gene_rec(g, (fmath::exp2(log2) - 1.0).max(0.0), ase)
                })
                .collect()
        })
        .collect()
}

/// A GTF can use one `gene_id` on two contigs (chrX/chrY PAR copies): `--out-counts` then has two rows.
#[test]
fn rows_of_one_gene_id_on_two_contigs_add_up() {
    let whole = records(&cohort(30, 400, false, 5), None);
    let mut split = whole.clone();
    let mut part = split[3][7].clone();
    (part.chrom_id, part.raw_fragments, part.tpm) = (1, 2, 2.0);
    split[3][7].raw_fragments -= 2;
    split[3][7].tpm -= 2.0;
    split[3].push(part);
    let counts = |c: &[Vec<GeneQuantRecord>]| {
        let genes = collect_expressed_genes(c, 10.0);
        let extra = build_extra(&c[3], &genes, 3);
        let rows: Vec<f64> = extra.rows.iter().map(|r| r.0).collect();
        (
            genes.into_iter().map(|g| g.counts).collect::<Vec<_>>(),
            rows,
        )
    };
    assert_eq!(counts(&split), counts(&whole));
}

#[test]
fn outrider_single_sample_loo_detects_nmd_dropout_and_regresses_batch_confounder() {
    let cohort = records(&cohort(12, 400, false, 3), Some((0, 0)));
    let cfg = t_null();
    assert_eq!(
        detect_cohort_expression_outliers(&cohort[..2], &cfg),
        Vec::new()
    );
    let calls = detect_cohort_expression_outliers(&cohort, &cfg);
    assert!(calls.len() <= 3, "{} calls", calls.len());
    let top = &calls[0];
    assert_eq!((top.sample_idx, top.gene_id.as_str()), (0, "ENSG0000"));
    assert!(
        top.log2_fc < -2.5 && top.padj_fdr < 0.05 && top.nmd_mae_coupled,
        "{top:?}"
    );
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "test sizes fit in f64")]
fn outrider_null_is_calibrated_under_heavy_tailed_noise() {
    let cohort = records(&cohort(16, 3_000, true, 9), None);
    let all = OutriderConfig {
        max_fdr: 1.0,
        min_abs_log2_fc: 0.0,
        ..t_null()
    };
    let p: Vec<f64> = detect_cohort_expression_outliers(&cohort, &all)
        .iter()
        .map(|c| c.p_value)
        .collect();
    assert_eq!(p.len(), 16 * 3_000);
    for a in [1e-2, 1e-3] {
        let rate = p.iter().filter(|&&x| x < a).count() as f64 / p.len() as f64;
        assert!(rate <= 1.5 * a, "null P(p < {a}) = {rate}");
    }
    let calls = detect_cohort_expression_outliers(&cohort, &t_null());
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
    let screen = detect_outliers_and_aberrant_samples(&cohort, &t_null());
    let (calls, bad) = (screen.calls, screen.aberrant);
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
    let sf: Vec<f64> = (0..n)
        .map(|_| fmath::exp(0.25 * normal(&mut rng)))
        .collect();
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
            *m = sf[s] * fmath::exp(level + latent[s][0] * load[0] + latent[s][1] * load[1]);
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
                acc = (acc.0 + fmath::ln(a / b).powi(2), acc.1 + 1.0);
            }
        }
    }
    (acc.0 / acc.1).sqrt()
}

#[test]
fn nb_ae_recovers_planted_means_better_than_the_loo_back_transform() {
    let (recs, truth) = low_rank_nb(40, 600, 367);
    let mut expressed = collect_expressed_genes(&recs, 0.0);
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
    // LOO count means `sf * exp_count` (floored at 0.5), rescaled per gene to the observed total.
    let loo: Vec<Vec<f64>> = (0..600)
        .map(|g| {
            let mu: Vec<f64> = (0..40).map(|s| (sf[s] * per[s][g].1).max(0.5)).collect();
            let c = expressed[g].counts.iter().sum::<f64>() / mu.iter().sum::<f64>();
            mu.iter().map(|m| c * m).collect()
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
        assert!(fmath::ln(got / want).abs() < 0.4, "theta {fit_theta:?}");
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
        ..t_null()
    };
    let key = |c: &OutriderOutlierCall| (c.sample_idx, c.gene_id.clone());
    let mut bh = detect_cohort_expression_outliers(&recs, &all);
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
    let mut by = detect_cohort_expression_outliers(&recs, &by_cfg);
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
        detect_cohort_expression_outliers(&recs, &cfg).len()
    };
    let (loose, strict) = (calls(FdrMethod::Bh), calls(FdrMethod::By));
    assert!(
        strict < loose && strict >= 3 && (5..=8).contains(&loose),
        "BH {loose} BY {strict}"
    );
}

#[test]
fn nb_ae_fit_is_bit_identical_across_rayon_pool_sizes() {
    let (recs, _) = low_rank_nb(40, 300, 369);
    let mut expressed = collect_expressed_genes(&recs, 0.0);
    let sf = normalise(&mut expressed, 40);
    let counts: Vec<Vec<f64>> = expressed.iter().map(|g| g.counts.clone()).collect();
    let bits = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| e.to_string())?;
        let fit = pool.install(|| fit_nb_autoencoder(&counts, &sf, 2));
        let mu: Vec<u64> = fit.mu.iter().flatten().map(|m| m.to_bits()).collect();
        let theta: Vec<u64> = fit.theta.iter().map(|t| t.to_bits()).collect();
        Ok::<_, String>((mu, theta))
    };
    assert_eq!(bits(1), bits(4));
    assert!(bits(1).is_ok_and(|(mu, _)| mu.len() == 40 * expressed.len()));
}

/// `low_rank_nb` cohort where 30 % of the genes of `sample` are shifted 6-fold up or down.
fn with_failed_sample(sample: usize, seed: u64) -> Vec<Vec<GeneQuantRecord>> {
    let (mut recs, _) = low_rank_nb(40, 600, seed);
    for (g, r) in recs[sample].iter_mut().enumerate() {
        r.raw_fragments = match g % 20 {
            0..3 => r.raw_fragments * 6,
            10..13 => r.raw_fragments.div_euclid(6),
            _ => r.raw_fragments,
        };
    }
    recs
}

#[test]
fn a_failed_sample_is_named_whatever_q_and_output_filters() {
    let recs = with_failed_sample(9, 371);
    let run = |cfg: &OutriderConfig| detect_outliers_and_aberrant_samples(&recs, cfg);
    let default = OutriderConfig::default();
    let qc = |s: &OutriderScreen| (s.aberrant.clone(), s.standing_apart.groups.clone());
    for null in [OutriderNull::NbAe, OutriderNull::T] {
        for latent_q in [None, Some(3)] {
            let base = OutriderConfig {
                latent_q,
                null,
                ..default
            };
            let all = OutriderConfig {
                max_fdr: 1.0,
                ..base
            };
            let strong = OutriderConfig {
                min_abs_log2_fc: 4.0,
                ..base
            };
            let got = run(&base);
            // Under `nb-ae` a latent factor describes the sample: no outlying genes, so it is only
            // named. The leave-one-out model sees them and removes it.
            let want = match null {
                OutriderNull::NbAe => (vec![], vec![vec![9]]),
                OutriderNull::T => (vec![9], vec![]),
            };
            assert_eq!(qc(&got), want, "{null:?} q {latent_q:?}");
            assert_eq!(qc(&run(&all)), want, "--all: {null:?} q {latent_q:?}");
            assert_eq!(
                qc(&run(&strong)),
                want,
                "|log2 FC|: {null:?} q {latent_q:?}"
            );
        }
    }
}

#[test]
fn two_samples_that_failed_the_same_way_are_named_together() {
    let mut recs = with_failed_sample(9, 371);
    for (g, r) in recs[23].iter_mut().enumerate() {
        r.raw_fragments = match g % 20 {
            0..3 => r.raw_fragments * 6,
            10..13 => r.raw_fragments.div_euclid(6),
            _ => r.raw_fragments,
        };
    }
    let cfg = OutriderConfig::default();
    let got = detect_outliers_and_aberrant_samples(&recs, &cfg);
    assert_eq!(got.aberrant, Vec::<usize>::new());
    assert_eq!(got.standing_apart.groups, [[9, 23]]);
    // One of the two has too many outliers and is removed: the other one is still named.
    let first = Tested::new(&recs, (0..recs.len()).collect(), &cfg);
    assert_eq!(first.standing_apart(&[9]).groups, [[23]]);
}

/// `n x 600` cohort with `factors` latent factors (log SD 0.6 together), NB noise.
fn many_factors(n: usize, factors: usize, seed: u64) -> Vec<Vec<GeneQuantRecord>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut draw = |len: usize| -> Vec<f64> { (0..len).map(|_| normal(&mut rng)).collect() };
    let h: Vec<Vec<f64>> = (0..n).map(|_| draw(factors)).collect();
    let d: Vec<Vec<f64>> = (0..600).map(|_| draw(factors)).collect();
    let mut noise = ChaCha8Rng::seed_from_u64(seed + 1_000);
    (h.iter())
        .map(|h| {
            (d.iter().enumerate())
                .map(|(g, d)| {
                    let dot: f64 = h.iter().zip(d).map(|(a, b)| a * b).sum();
                    let mu = 200.0 * fmath::exp(0.6 * dot / f64_len(factors).sqrt());
                    let mut r = make_gene_rec(g, 10.0, 1.0);
                    r.raw_fragments = f64_to_u32(nb_draw(&mut noise, mu, 40));
                    r
                })
                .collect()
        })
        .collect()
}

#[expect(clippy::cast_precision_loss, reason = "small test sizes")]
fn f64_len(n: usize) -> f64 {
    n as f64
}

/// Leaving normal samples out of the fit (many factors, small cohort, or a large `--latent-q`)
/// removed them with all their calls. How many losses are found is asked with the automatic `q`:
/// 10 factors for 25 samples absorb half of them whatever happens to the samples.
#[test]
fn a_lost_gene_is_called_and_no_normal_sample_is_flagged_with_many_factors() {
    for (n, factors, latent_q) in [(25, 8, None), (30, 6, None), (25, 3, Some(10))] {
        let mut recs = many_factors(n, factors, 380);
        let lost: Vec<(usize, usize)> = (0..8).map(|i| (3 * i, 40 + 60 * i)).collect();
        for &(s, g) in &lost {
            recs[s][g].raw_fragments = 0;
        }
        let cfg = OutriderConfig {
            latent_q,
            ..OutriderConfig::default()
        };
        let got = detect_outliers_and_aberrant_samples(&recs, &cfg);
        assert_eq!(got.aberrant, Vec::<usize>::new(), "{n} x {factors}");
        assert_eq!(
            got.standing_apart.groups,
            Vec::<Vec<usize>>::new(),
            "{n} x {factors}"
        );
        let found = (lost.iter())
            .filter(|&&(s, g)| {
                (got.calls.iter()).any(|c| c.sample_idx == s && c.gene_id == recs[s][g].gene_id)
            })
            .count();
        assert!(
            found >= 7 || latent_q.is_some(),
            "{n} x {factors} q {latent_q:?}: {found} of 8 found"
        );
    }
}

#[test]
fn no_sample_is_flagged_in_a_cohort_without_failures() {
    for seed in [372, 373, 374] {
        let (recs, _) = low_rank_nb(40, 600, seed);
        let got = detect_outliers_and_aberrant_samples(&recs, &OutriderConfig::default());
        assert_eq!(got.aberrant, Vec::<usize>::new(), "seed {seed}");
        assert_eq!(
            got.standing_apart.groups,
            Vec::<Vec<usize>>::new(),
            "seed {seed}"
        );
    }
}

#[test]
fn samples_without_reads_are_aberrant_and_do_not_change_the_others() {
    let (recs, _) = low_rank_nb(40, 600, 375);
    let cfg = OutriderConfig {
        latent_q: Some(2),
        ..OutriderConfig::default()
    };
    let all = OutriderConfig {
        max_fdr: 1.0,
        ..cfg
    };
    let clean = detect_outliers_and_aberrant_samples(&recs, &all);
    let mut with_empty = recs;
    let mut empty = with_empty[0].clone();
    for r in &mut empty {
        r.raw_fragments = 0;
    }
    with_empty.push(empty);
    with_empty.push(Vec::new());
    let got = detect_outliers_and_aberrant_samples(&with_empty, &all);
    assert_eq!(clean.aberrant, Vec::<usize>::new());
    assert_eq!(
        (got.aberrant.as_slice(), &got.no_reads),
        ([40, 41].as_slice(), &got.aberrant)
    );
    assert_eq!(got.calls, clean.calls);
}
