//! Unified `FRASER 2.0`-style LOO cohort screen (`#339`): logit-SVD confounder regression.

use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    recompute_cohort_leave_one_out_beta_binomial,
};

fn make_row(junc_idx: u32, split: u32, denom: u32) -> Fraser2JaccardRow {
    let donor = 1_024 + (junc_idx << 10);
    let key = PackedJunctionKey::new(0, donor, donor + 400, SpliceStrand::Forward)
        .unwrap_or(PackedJunctionKey(0));
    let (h1_alt_count, h2_ref_count, unsplit_acceptor) = (0, 0, 0);
    Fraser2JaccardRow {
        key,
        split_count: split,
        h1_alt_count,
        h2_ref_count,
        donor_split_sum: split,
        acceptor_split_sum: split,
        unsplit_donor: denom.saturating_sub(split),
        unsplit_acceptor,
        jaccard: (f64::from(split) + 0.1) / (f64::from(denom) + 0.2),
    }
}

fn call_coords(calls: &[Fraser2CohortOutlier]) -> Vec<(usize, u32)> {
    calls
        .iter()
        .map(|o| (o.sample_idx, (o.row.key.donor_pos() - 1_024) >> 10))
        .collect()
}

#[test]
fn fraser2_svd_confounder_regression_and_single_batch() {
    let cfg = Fraser2OutlierConfig::default();
    let mut mb: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 12];
    for j in 0..16u32 {
        for (s, rows) in mb.iter_mut().enumerate() {
            let b = [90, 62, 88]
                [usize::from(s >= 6) + usize::from(j >= 12) * (2 - usize::from(s >= 6))];
            let sp = match (s, j) {
                (0, 0) => 50,
                (7, 1) => 94,
                _ => b,
            };
            rows.push(make_row(j, sp, 100));
        }
    }
    let svd_out = recompute_cohort_leave_one_out_beta_binomial(&mb, &cfg);
    let svd_hits = call_coords(&svd_out);
    assert!(svd_hits.contains(&(0, 0)) && svd_hits.contains(&(7, 1)) && svd_hits.len() == 2);
    let mut mb_unsorted = mb.clone();
    mb_unsorted[0].reverse();
    assert_eq!(
        recompute_cohort_leave_one_out_beta_binomial(&mb_unsorted, &cfg),
        svd_out
    );

    let mut single: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 10];
    for j in 0..10u32 {
        for (s, rows) in single.iter_mut().enumerate() {
            let b = 90 + (u32::try_from(s).unwrap_or(0) & 1);
            rows.push(make_row(j, if (s, j) == (0, 0) { 42 } else { b }, 100));
        }
    }
    let single_out = recompute_cohort_leave_one_out_beta_binomial(&single, &cfg);
    assert_eq!(single_out.len(), 1);
}

#[test]
fn fraser2_svd_three_regime_benchmark_comparison() {
    let (cfg, mut cohort) = (Fraser2OutlierConfig::default(), vec![Vec::new(); 30]);
    let tp = [(0, 0), (8, 1), (15, 2), (22, 3), (4, 4), (27, 5)];
    let tp_sp = [54u32, 52, 36, 94, 55, 93];
    for j in 0..24u32 {
        for (s, rows) in cohort.iter_mut().enumerate() {
            let grp = usize::from(s >= 10) + usize::from(s >= 20);
            let b = [92, 76, 58, 88][if j >= 18 { 3 } else { grp }];
            let sp = tp.iter().position(|&x| x == (s, j)).map_or(b, |i| tp_sp[i]);
            rows.push(make_row(j, sp, 100));
        }
    }
    let svd_calls = call_coords(&recompute_cohort_leave_one_out_beta_binomial(&cohort, &cfg));
    assert!(svd_calls.len() == 6 && tp.iter().all(|x| svd_calls.contains(x)));
}
