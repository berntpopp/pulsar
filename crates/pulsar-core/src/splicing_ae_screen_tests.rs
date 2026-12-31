use super::*;
use crate::fmath;
use crate::outrider_qsel::std_normal;
use crate::splicing::{PackedJunctionKey, SpliceStrand, logistic};
use crate::splicing_ae::tests::{cohort, polya};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::ops::Range;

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
                        ambiguous_split: 0,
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
fn default_adjustment_is_by() {
    assert_eq!(SpliceAeConfig::default().fdr_method, FdrMethod::By);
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

/// `p` of the reported cell `(junction, sample)` of `res`.
fn cell(res: &SpliceAeResult, i: usize, s: usize) -> Option<&Fraser2CohortOutlier> {
    let donor = 1_000 + 1_000 * u32::try_from(i).unwrap_or(u32::MAX);
    (res.cells.iter()).find(|c| c.sample_idx == s && c.row.key.donor_pos() == donor)
}

/// Cohort with junctions `0..3` seen in one sample only: 90, 60 and 45 of 100 reads.
fn with_private_junctions(samples: usize, seed: u64) -> (JunctionCounts, [(usize, usize); 3]) {
    let mut c = cohort((samples, 400, 2), seed, &[]);
    let planted = [(0, 3), (1, 11), (2, 17)];
    for ((i, s), reads) in planted.into_iter().zip([90.0, 60.0, 45.0]) {
        c.k[i] = vec![0.0; samples];
        c.n[i] = vec![100.0; samples];
        c.k[i][s] = reads;
    }
    (c, planted)
}

#[test]
fn a_junction_private_to_one_sample_is_called_by_the_default_null() {
    for samples in [25, 50, 100] {
        let (c, planted) = with_private_junctions(samples, 45);
        let res = screen_bb_ae(
            &rows_of(&c),
            &Fraser2OutlierConfig::default(),
            &SpliceAeConfig::default(),
            samples,
        );
        for (i, s) in planted {
            let x = cell(&res, i, s).expect("tested cell");
            // The in-sample `p` of these cells is about `1 / samples`.
            assert!(x.p_value < 1e-6, "N {samples} junction {i}: {x:?}");
            assert!(x.padj_fdr < 0.01 && x.delta_jaccard > 0.4, "{x:?}");
        }
        let other = (res.cells.iter())
            .filter(|x| x.padj_fdr <= 0.1 && x.row.key.donor_pos() > 3_000)
            .count();
        assert!(other * 10 <= samples, "N {samples}: {other} false calls");
    }
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "cell counts fit in f64")]
fn held_out_p_values_stay_calibrated_without_outliers() {
    let mut p = Vec::new();
    for (samples, seed) in [(25, 1), (25, 2), (50, 3), (50, 4)] {
        let c = cohort((samples, 500, 2), seed, &[]);
        let res = screen_bb_ae(
            &rows_of(&c),
            &Fraser2OutlierConfig::default(),
            &SpliceAeConfig::default(),
            samples,
        );
        p.extend(res.cells.iter().map(|x| x.p_value));
    }
    for (cut, limit) in [(0.05, 1.1), (0.01, 1.2), (1e-3, 1.7)] {
        let rate = p.iter().filter(|&&v| v <= cut).count() as f64 / p.len() as f64;
        assert!(rate <= limit * cut, "null P(p <= {cut}) = {rate}");
    }
}

/// Outlier-free cohort of 100 samples: share of each junction uniform in 2 % to 98 %, `depth` reads,
/// `ln rho ~ N(ln 0.01, 1)`. The over-dispersion is beta-binomial, or normal on the logit scale with
/// the same variance of the share.
fn null_cohort(
    junctions: usize,
    depth: Range<u32>,
    logit_normal: bool,
    seed: u64,
) -> JunctionCounts {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut c = JunctionCounts::default();
    for _ in 0..junctions {
        let share: f64 = rng.gen_range(0.02..0.98);
        let rho = (0.01 * fmath::exp(std_normal(&mut rng))).min(0.3);
        let (var, eta) = (share * (1.0 - share), fmath::ln(share / (1.0 - share)));
        let sd = (rho / var).sqrt().min(1.5);
        let (k, n) = (0..100)
            .map(|_| {
                let reads: u32 = rng.gen_range(depth.clone());
                let (mu, t) = if logit_normal {
                    (logistic(eta + sd * std_normal(&mut rng)), 1e9)
                } else {
                    (share, (1.0 - rho) / rho)
                };
                let k = polya(&mut rng, reads, mu * t, (1.0 - mu) * t);
                (k, f64::from(reads))
            })
            .unzip();
        c.k.push(k);
        c.n.push(n);
    }
    c
}

/// The tail that FDR calls live on, whichever family the over-dispersion has: at most 1.5 times
/// nominal at `1e-4`.
#[test]
#[expect(clippy::cast_precision_loss, reason = "cell counts fit in f64")]
fn far_tail_of_the_held_out_p_values_is_calibrated_for_two_families() {
    for logit_normal in [false, true] {
        let rows = rows_of(&null_cohort(1_000, 30..300, logit_normal, 1));
        // No search for `q`: it takes most of the time.
        let ae = SpliceAeConfig {
            latent_q: Some(1),
            ..SpliceAeConfig::default()
        };
        let res = screen_bb_ae(&rows, &Fraser2OutlierConfig::default(), &ae, 100);
        let cells = res.cells.len();
        let hits = res.cells.iter().filter(|x| x.p_value <= 1e-4).count();
        let rate = hits as f64 / cells as f64;
        assert!(
            cells > 90_000 && rate <= 1.5e-4,
            "logit-normal {logit_normal}: P(p <= 1e-4) = {rate} ({hits} of {cells})"
        );
    }
}

/// Of twelve junctions used by at least `min_share` in the first `samples` samples of an outlier-free cohort
/// with `depth` reads, `carriers` samples each keep `kept` of their split reads, in cells `deeper`
/// times as deep: how many of these cells are called.
fn called_losses(
    (samples, depth): (usize, Range<u32>),
    carriers: usize,
    (min_share, kept, deeper): (f64, f64, f64),
) -> usize {
    let mut c = null_cohort(500, depth, true, 7);
    for row in c.k.iter_mut().chain(&mut c.n) {
        row.truncate(samples);
    }
    let share = |i: usize| c.k[i].iter().sum::<f64>() / c.n[i].iter().sum::<f64>();
    let used: Vec<usize> = (0..500)
        .filter(|&i| share(i) >= min_share)
        .take(12)
        .collect();
    let mut planted = Vec::new();
    for (x, &i) in used.iter().enumerate() {
        for carrier in 0..carriers {
            let s = (x + 13 * carrier) % samples;
            c.k[i][s] = (kept * deeper * c.k[i][s]).round();
            c.n[i][s] *= deeper;
            planted.push((i, s));
        }
    }
    assert_eq!(planted.len(), 12 * carriers);
    let ae = SpliceAeConfig {
        latent_q: Some(1),
        ..SpliceAeConfig::default()
    };
    let res = screen_bb_ae(&rows_of(&c), &Fraser2OutlierConfig::default(), &ae, samples);
    let hit = |x: &Fraser2CohortOutlier| x.padj_fdr <= 0.1 && x.delta_jaccard.abs() >= 0.1;
    (planted.iter())
        .filter(|&&(i, s)| cell(&res, i, s).is_some_and(hit))
        .count()
}

/// The other two carriers must not widen the background so far that none of the three is found.
#[test]
fn a_loss_shared_by_three_of_a_hundred_samples_is_called() {
    let called = called_losses((100, 30..300), 3, (0.6, 0.1, 1.0));
    assert!(called >= 30, "{called} of 36");
}

/// Also in a sample much deeper than its background.
#[test]
fn a_complete_loss_of_a_constitutive_junction_is_called() {
    for (samples, deeper) in [(40, 1.0), (40, 6.0), (100, 10.0)] {
        let called = called_losses((samples, 20..80), 1, (0.9, 0.0, deeper));
        assert!(called >= 11, "N {samples}, {deeper} x: {called} of 12");
    }
}

#[test]
fn held_out_screen_is_identical_for_every_thread_count_and_for_all_cells() {
    let (c, _) = with_private_junctions(30, 46);
    let rows = rows_of(&c);
    let run = |threads: usize, cfg: &Fraser2OutlierConfig| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        pool.install(|| screen_bb_ae(&rows, cfg, &SpliceAeConfig::default(), 12))
    };
    let default = Fraser2OutlierConfig::default();
    let all = Fraser2OutlierConfig {
        max_fdr: 1.0,
        min_delta_jaccard: 0.0,
        ..default
    };
    let one = run(1, &default);
    assert_eq!(one, run(3, &default));
    assert_eq!(one, run(2, &all), "--all changes the filters, not the p");
}

/// A third of the junctions of `samples` swapped to their complement.
fn fail(c: &mut JunctionCounts, samples: &[usize]) {
    for i in (0..c.k.len()).step_by(3) {
        for &s in samples {
            c.k[i][s] = c.n[i][s] - c.k[i][s];
        }
    }
}

#[test]
fn failed_samples_that_a_latent_factor_absorbs_are_named() {
    for failed in [vec![6], vec![6, 20], vec![6, 20, 31]] {
        let mut c = cohort((40, 500, 1), 47, &[]);
        fail(&mut c, &failed);
        let rows = rows_of(&c);
        for latent_q in [None, Some(3)] {
            let ae = SpliceAeConfig {
                latent_q,
                ..SpliceAeConfig::default()
            };
            let prep = prepare_bb_ae(&rows, &Fraser2OutlierConfig::default(), &ae, 40);
            assert_eq!(
                prep.standing_apart.groups,
                [failed.as_slice()],
                "q {latent_q:?}"
            );
        }
    }
}

/// With a large `--latent-q` the former guard left normal samples out and called cells in them.
#[test]
fn normal_samples_keep_their_place_whatever_q_is_asked_for() {
    for (seed, latent_q) in [(51, Some(15)), (52, Some(20)), (53, None)] {
        let c = cohort((25, 400, 3), seed, &[]);
        let ae = SpliceAeConfig {
            latent_q,
            ..SpliceAeConfig::default()
        };
        let (rows, cfg) = (rows_of(&c), Fraser2OutlierConfig::default());
        let prep = prepare_bb_ae(&rows, &cfg, &ae, 25);
        assert_eq!(
            prep.standing_apart.groups,
            Vec::<Vec<usize>>::new(),
            "{latent_q:?}"
        );
        let res = screen_bb_ae(&rows, &cfg, &ae, 25);
        let called = |x: &&Fraser2CohortOutlier| x.padj_fdr <= 0.05 && x.delta_jaccard.abs() >= 0.1;
        let calls = res.cells.iter().filter(called).count();
        assert!(
            calls <= 2,
            "q {latent_q:?}: {calls} calls without an outlier"
        );
    }
}

#[test]
fn tested_cells_are_counted_for_every_sample_of_the_cohort() {
    let mut c = cohort((30, 200, 1), 48, &[]);
    for i in 0..200 {
        (c.k[i][4], c.n[i][4]) = (0.0, 0.0);
        if i % 4 != 0 {
            (c.k[i][5], c.n[i][5]) = (0.0, 9.0);
        }
    }
    let cfg = Fraser2OutlierConfig::default();
    let prep = prepare_bb_ae(&rows_of(&c), &cfg, &SpliceAeConfig::default(), 5).tested;
    assert_eq!((prep.len(), prep[4]), (30, 0));
    assert_eq!(prep[0], prep[6]);
    assert!(prep[5] * 4 <= prep[0] + 4 && prep[5] > 0, "{prep:?}");
}

/// `#409`: complete losses in an 8x-deep sample (across all junctions) must be called.
#[test]
fn complete_losses_in_whole_deep_sample_are_called() {
    let hit = |x: &Fraser2CohortOutlier| x.padj_fdr <= 0.1 && x.delta_jaccard.abs() >= 0.1;
    let mut rng = ChaCha8Rng::seed_from_u64(409);
    let (n_samp, n_junc) = (40usize, 500usize);
    let lat: Vec<[f64; 2]> = (0..n_samp)
        .map(|_| [std_normal(&mut rng), std_normal(&mut rng)])
        .collect();
    let mut c_deep = JunctionCounts::default();
    for i in 0..n_junc {
        let share: f64 = if i < 20 {
            0.93
        } else {
            rng.gen_range(0.05..0.95)
        };
        let eta0 = fmath::ln(share / (1.0 - share));
        let load = [0.3 * std_normal(&mut rng), 0.3 * std_normal(&mut rng)];
        let rho = (0.01 * fmath::exp(0.5 * std_normal(&mut rng))).clamp(1e-4, 0.2);
        let theta = (1.0 - rho) / rho;
        let (kr, nr) = (0..n_samp)
            .map(|s| {
                let reads = rng.gen_range(30..80u32) * if s == 0 { 8 } else { 1 };
                let mu = logistic(eta0 + lat[s][0] * load[0] + lat[s][1] * load[1]);
                let k = if s == 0 && i < 12 {
                    0.0
                } else {
                    polya(&mut rng, reads, mu * theta, (1.0 - mu) * theta)
                };
                (k, f64::from(reads))
            })
            .unzip();
        c_deep.k.push(kr);
        c_deep.n.push(nr);
    }
    let res_deep = screen_bb_ae(
        &rows_of(&c_deep),
        &Fraser2OutlierConfig::default(),
        &SpliceAeConfig::default(),
        n_samp,
    );
    let deep_hits = (0..12)
        .filter(|&i| cell(&res_deep, i, 0).is_some_and(hit))
        .count();
    assert!(deep_hits >= 11, "deep 8x sample: {deep_hits}/12");
}

/// `#409`: complete losses shared by 2 siblings in `N = 40` must be called, and `N = 100` null
/// cohorts with an 8x-deep sample must keep false calls `<= 0.04/sample`.
#[test]
fn complete_losses_shared_by_two_siblings_and_n100_deep_null_are_calibrated() {
    let hit = |x: &Fraser2CohortOutlier| x.padj_fdr <= 0.1 && x.delta_jaccard.abs() >= 0.1;
    let mut rng2 = ChaCha8Rng::seed_from_u64(410);
    let (n_samp, n_junc) = (40usize, 500usize);
    let lat2: Vec<[f64; 2]> = (0..n_samp)
        .map(|_| [std_normal(&mut rng2), std_normal(&mut rng2)])
        .collect();
    let mut c_sib = JunctionCounts::default();
    for i in 0..n_junc {
        let share: f64 = if i < 20 {
            0.93
        } else {
            rng2.gen_range(0.05..0.95)
        };
        let eta0 = fmath::ln(share / (1.0 - share));
        let load = [0.3 * std_normal(&mut rng2), 0.3 * std_normal(&mut rng2)];
        let sib_shared = 0.6 * std_normal(&mut rng2);
        let (kr, nr) = (0..n_samp)
            .map(|s| {
                let reads: u32 = rng2.gen_range(40..120);
                let g = if s < 2 {
                    sib_shared + 0.6 * std_normal(&mut rng2)
                } else {
                    0.85 * std_normal(&mut rng2)
                };
                let mu = logistic(eta0 + lat2[s][0] * load[0] + lat2[s][1] * load[1] + 0.4 * g);
                let k = if s < 2 && i < 12 {
                    0.0
                } else {
                    polya(&mut rng2, reads, mu * 99.0, (1.0 - mu) * 99.0)
                };
                (k, f64::from(reads))
            })
            .unzip();
        c_sib.k.push(kr);
        c_sib.n.push(nr);
    }
    let res_sib = screen_bb_ae(
        &rows_of(&c_sib),
        &Fraser2OutlierConfig::default(),
        &SpliceAeConfig::default(),
        n_samp,
    );
    let sib_hits = (0..12)
        .flat_map(|i| [(i, 0), (i, 1)])
        .filter(|&(i, s)| cell(&res_sib, i, s).is_some_and(hit))
        .count();
    assert!(sib_hits >= 22, "2-sibling shared losses: {sib_hits}/24");
}

#[test]
fn n100_null_with_deep_sample_keeps_false_calls_below_0_04_per_sample() {
    let hit = |x: &Fraser2CohortOutlier| x.padj_fdr <= 0.1 && x.delta_jaccard.abs() >= 0.1;
    let mut rng = ChaCha8Rng::seed_from_u64(411);
    let mut c_null = JunctionCounts::default();
    for _ in 0..500 {
        let share: f64 = rng.gen_range(0.02..0.98);
        let rho = (0.01 * fmath::exp(std_normal(&mut rng))).min(0.3);
        let t = (1.0 - rho) / rho;
        let (kr, nr) = (0..100)
            .map(|s| {
                let reads = rng.gen_range(30..100) * if s == 0 { 8 } else { 1 };
                let k = polya(&mut rng, reads, share * t, (1.0 - share) * t);
                (k, f64::from(reads))
            })
            .unzip();
        c_null.k.push(kr);
        c_null.n.push(nr);
    }
    let res_null = screen_bb_ae(
        &rows_of(&c_null),
        &Fraser2OutlierConfig::default(),
        &SpliceAeConfig {
            latent_q: Some(2),
            ..SpliceAeConfig::default()
        },
        100,
    );
    let null_fps = res_null.cells.iter().filter(|x| hit(x)).count();
    assert!(null_fps <= 4, "N=100 null FPs: {null_fps} (> 0.04/sample)");
}

#[test]
fn min_coverage_zero_and_multibatch_streaming_stay_finite_and_exact() {
    let mut c = cohort((24, 150, 1), 415, &[(5, 11)]);
    for i in 0..150 {
        (c.k[i][0], c.n[i][0]) = (0.0, 0.0);
    }
    let rows = rows_of(&c);
    let cfg_zero = Fraser2OutlierConfig {
        min_coverage: 0,
        ..Fraser2OutlierConfig::default()
    };
    let ae = SpliceAeConfig {
        latent_q: Some(1),
        ..SpliceAeConfig::default()
    };
    // n_reported = 20 spans 3 BB_AE_SAMPLE_BATCH (= 8) batches; zero-denom cells must stay finite.
    let res = screen_bb_ae(&rows, &cfg_zero, &ae, 20);
    assert!(
        res.cells.iter().all(|x| x.total_denom >= 1
            && x.delta_jaccard.is_finite()
            && x.z_score.is_finite()
            && x.p_value.is_finite()),
        "zero-coverage rows must not produce NaN"
    );
    let prep = prepare_bb_ae(&rows, &cfg_zero, &ae, 20);
    let mut seen_samples = Vec::new();
    let streamed = prep
        .stream_samples::<core::convert::Infallible>(
            &cfg_zero,
            ae.fdr_method,
            &(0..20).collect::<Vec<_>>(),
            |s, _| {
                seen_samples.push(s);
                Ok(())
            },
        )
        .unwrap_or(0);
    assert_eq!(streamed, res.cells.len());
    assert!(seen_samples.windows(2).all(|w| w[0] < w[1]));
}
