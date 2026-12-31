//! Unified `FRASER 2.0`-style LOO cohort screen (`#339`): logit-SVD confounder regression.

use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    SpliceTensorConfig, SpliceTensorShard, call_fraser2_cohort_outliers,
    recompute_cohort_leave_one_out_beta_binomial, reduce_splice_shards,
};

fn make_row(junc_idx: u32, split: u32, denom: u32) -> Fraser2JaccardRow {
    let donor = 1_024 + (junc_idx << 10);
    let key = PackedJunctionKey::new(0, donor, donor + 400, SpliceStrand::Forward)
        .unwrap_or(PackedJunctionKey(0));
    let (h1_alt_count, h2_ref_count, unsplit_acceptor) = (0, 0, 0);
    Fraser2JaccardRow {
        key,
        split_count: split,
        ambiguous_split: 0,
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

/// `#357`: 100 % intron retention (split 0, unsplit at both sites, no other junction sharing the
/// sites) must be tested against the cohort, not dropped for lacking a junction row.
#[test]
fn fraser2_complete_intron_retention_split_zero_is_tested_and_called() {
    let mk = |split: u32, u_d: u32, u_a: u32| {
        let mut sh = SpliceTensorShard::new(SpliceTensorConfig::default());
        if let Some(k) = PackedJunctionKey::new(0, 1_200, 2_000, SpliceStrand::Forward) {
            sh.add_direct_junction_count(k, split);
        }
        sh.add_direct_unsplit_site_count(0, 1_200, u_d);
        sh.add_direct_unsplit_site_count(0, 2_000, u_a);
        if let Some(k) = PackedJunctionKey::new(0, 5_200, 6_000, SpliceStrand::Forward) {
            sh.add_direct_junction_count(k, 100);
        }
        reduce_splice_shards([sh])
    };
    let cfg = Fraser2OutlierConfig::default();
    let mut cohort = vec![mk(0, 25, 25)];
    cohort.extend((1..10).map(|_| mk(95, 3, 2)));
    let got = call_fraser2_cohort_outliers(&cohort, &cfg);
    let s0 = got
        .iter()
        .find(|c| c.sample_idx == 0 && c.row.key.donor_pos() == 1_200);
    assert!(
        s0.is_some_and(|c| c.delta_jaccard < -0.80 && c.padj_fdr <= cfg.max_fdr),
        "complete intron retention must be called, got {s0:?}"
    );
    // No cliff: the same cells are called as at 98 % retention (split 1).
    cohort[0] = mk(1, 25, 25);
    let near = call_fraser2_cohort_outliers(&cohort, &cfg);
    let called = |v: &[Fraser2CohortOutlier]| {
        v.iter()
            .map(|c| (c.sample_idx, c.row.key))
            .collect::<Vec<_>>()
    };
    assert_eq!(called(&got), called(&near));
}

/// `#359`: single-sample `--out-fraser` keeps the zero-split row of a fully retained GTF intron.
#[test]
fn single_sample_keeps_zero_split_row_for_fully_retained_annotated_intron() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::seq::{PackedRead2Bit, mix64};

    let mut seq: Vec<u8> = (0..4_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x0359_0359) & 3) as usize])
        .collect();
    seq[1_200..1_202].copy_from_slice(b"GT");
    seq[1_598..1_600].copy_from_slice(b"AG");
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_200), (1_600, 1_900)],
    }];
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    let q = [b'I'; 100];
    let pair = |a: usize, b: usize| {
        (
            PackedRead2Bit::from_ascii(&seq[a..a + 100], &q),
            PackedRead2Bit::from_ascii(&seq[b..b + 100], &q).revcomp(),
        )
    };
    // Unsplit pre-mRNA fragments straddling both intron boundaries; no split read at all.
    let mut pairs = vec![pair(1_150, 1_300); 4];
    pairs.extend(vec![pair(1_550, 1_700); 4]);
    let cfg = AlignConfig::default();
    let rows = crate::align_pairs(&idx, &pairs, &cfg).jaccard_rows;
    let row = rows
        .iter()
        .find(|r| (r.key.donor_pos(), r.key.acceptor_pos()) == (1_200, 1_600))
        .unwrap_or_else(|| panic!("no zero-split row for retained intron; rows = {rows:?}"));
    assert_eq!(row.key.strand(), SpliceStrand::Forward);
    assert_eq!(row.split_count, 0);
    assert!(
        row.unsplit_donor >= 1 && row.unsplit_acceptor >= 1,
        "{row:?}"
    );
    let denom = f64::from(row.unsplit_donor + row.unsplit_acceptor);
    let want = cfg.jaccard_pseudocount / (denom + 2.0 * cfg.jaccard_pseudocount);
    assert!((row.jaccard - want).abs() < 1e-12, "{row:?} want {want}");
}

#[test]
fn fraser2_confounded_cohort_batching_and_duplicate_tie_break_are_deterministic() {
    use pulsar_core::splicing::CohortScreen;

    let cfg = Fraser2OutlierConfig::default();
    let mut cohort: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 24];
    for j in 0..20u32 {
        for (s, rows) in cohort.iter_mut().enumerate() {
            let base = if s < 12 { 90 } else { 58 };
            let sp = if (s, j) == (2, 0) {
                40
            } else if (s, j) == (15, 1) {
                96
            } else {
                base
            };
            rows.push(make_row(j, sp, 100));
        }
    }
    // Duplicate key with different counts: order of duplicates must not affect CSR tie-break.
    let mut dup_a = cohort.clone();
    dup_a[0].push(make_row(0, 80, 100));
    let mut dup_b = cohort.clone();
    dup_b[0].insert(0, make_row(0, 80, 100));
    assert_eq!(
        recompute_cohort_leave_one_out_beta_binomial(&dup_a, &cfg),
        recompute_cohort_leave_one_out_beta_binomial(&dup_b, &cfg)
    );

    // Cached per-junction adjusted_rho must yield exact calls and batch-range invariance.
    let screen = CohortScreen::new(&cohort, &cfg);
    let (t_all, mut c_all) = screen.cells(|_| true, 1.0, |c| *c);
    let (t1, mut c1) = screen.cells(|s| s < 12, 1.0, |c| *c);
    let (t2, c2) = screen.cells(|s| s >= 12, 1.0, |c| *c);
    c1.extend(c2);
    c_all.sort_by_key(|c| (c.sample_idx, c.row.key));
    c1.sort_by_key(|c| (c.sample_idx, c.row.key));
    assert_eq!((t_all, c_all), (t1 + t2, c1));
    let hits = call_coords(&recompute_cohort_leave_one_out_beta_binomial(&cohort, &cfg));
    assert!(hits.contains(&(2, 0)) && hits.contains(&(15, 1)) && hits.len() == 2);
}
