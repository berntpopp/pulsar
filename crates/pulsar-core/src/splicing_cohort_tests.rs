//! Unit tests for `splicing_cohort` with paralog-consistent novel junctions (`#408`):
//! verifies that retained `NH>1` novel skips enter FRASER denominators cleanly so `SMN1` exon-skip
//! cases are detected, while unmerged `SMN1`/`SMN2` Exon-7 (`c.840C>T`) controls stay clean.

use super::*;
use crate::splicing::{DEFAULT_JACCARD_PSEUDOCOUNT, SpliceStrand};

fn key(d: u32, a: u32) -> PackedJunctionKey {
    PackedJunctionKey::new(0, d, a, SpliceStrand::Forward).expect("key")
}

fn build_sample(junctions: &[(PackedJunctionKey, u32, u32, u32, u32)]) -> Vec<Fraser2JaccardRow> {
    let mut rows: Vec<Fraser2JaccardRow> = junctions
        .iter()
        .map(|&(k, split, ambig, ud, ua)| Fraser2JaccardRow {
            key: k,
            split_count: split,
            ambiguous_split: ambig,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: 0,
            acceptor_split_sum: 0,
            unsplit_donor: ud,
            unsplit_acceptor: ua,
            jaccard: 0.0,
        })
        .collect();
    rows.sort_unstable_by_key(|r| r.key);
    let mut d_sums = std::collections::BTreeMap::<u32, u32>::new();
    let mut a_sums = std::collections::BTreeMap::<u32, u32>::new();
    for r in &rows {
        *d_sums.entry(r.key.donor_pos()).or_default() += r.split_count;
        *a_sums.entry(r.key.acceptor_pos()).or_default() += r.split_count;
    }
    let c = DEFAULT_JACCARD_PSEUDOCOUNT;
    for r in &mut rows {
        r.donor_split_sum = d_sums[&r.key.donor_pos()];
        r.acceptor_split_sum = a_sums[&r.key.acceptor_pos()];
        let d = intron_jaccard_denom(r);
        r.jaccard = if d > 0 {
            (f64::from(r.split_count) + c) / (f64::from(d) + 2.0 * c)
        } else {
            0.0
        };
    }
    rows
}

#[test]
fn retained_ambiguous_novel_e3_skip_drives_smn1_i2_i3_outlier_detection() {
    let (i2, i3, e3_skip) = (key(1_330, 2_030), key(2_230, 2_880), key(1_330, 2_880));
    let (smn1_i6, smn2_i6, smn2_e7skip) = (
        key(5_000, 6_600),
        key(105_000, 106_600),
        key(105_000, 107_854),
    );
    let mut cohort = Vec::new();
    for s in 0..30usize {
        // Controls have SMN2 CN=0..4 varying SMN2 counts, while SMN1_I6 stays unmerged at J~1.0.
        let cn = u32::try_from(s % 5).expect("cn");
        let (i2_sp, i3_sp, skip_sp) = if s == 0 {
            (40, 40, 160) // CASE: 80% SMN1 E3 skip, retained as NH=2 ambiguous
        } else {
            (200, 200, 0)
        };
        let mut juncs = vec![
            (i2, i2_sp, i2_sp, 0, 0),
            (i3, i3_sp, i3_sp, 0, 0),
            (smn1_i6, 180, 2, 0, 0),
            (smn2_i6, 15 * cn.max(1), 0, 0, 0),
            (smn2_e7skip, 85 * cn.max(1), 0, 0, 0),
        ];
        if skip_sp > 0 {
            juncs.push((e3_skip, skip_sp, skip_sp, 0, 0));
        }
        cohort.push(build_sample(&juncs));
    }

    let cfg = Fraser2OutlierConfig::default();
    let (_, calls) = recompute_cohort_beta_binomial(&cohort, &cfg);
    // CASE sample 0 must be called at I2, I3, and E3_skip; unmerged SMN1_I6 must have 0 calls.
    for target in [i2, i3, e3_skip] {
        let hit = calls
            .iter()
            .find(|c| c.sample_idx == 0 && c.row.key == target)
            .expect("CASE 0 outlier called");
        assert!(hit.delta_jaccard.abs() >= 0.5, "{hit:?}");
        assert_eq!(hit.row.ambiguous_split, hit.row.split_count);
    }
    assert!(
        calls
            .iter()
            .all(|c| c.sample_idx == 0 && c.row.key != smn1_i6),
        "zero false calls on controls or unmerged SMN1_I6: {calls:?}"
    );
}
