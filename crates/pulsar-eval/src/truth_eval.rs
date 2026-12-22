//! Splice-junction set comparison against an oracle aligner (`#7`, `#13`).
//!
//! Simulated ground truth is scored by `pulsar-sim score` (`scripts/cluster/run_b1_b2_b6.py`), which
//! owns the truth file formats; `crates/pulsar-cli/tests/sim_contract_test.rs` guards the columns it reads.

use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

pub use crate::cohort_screen::{LocusAgreementMetrics, compute_locus_agreement};
use crate::cohort_screen::{harmonic_f1, ratio_f64};

/// Honest splice-junction set comparison with exact (`0 bp`) primary metrics and `±10 bp` relaxed metrics (`#7`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct JunctionSetComparison {
    pub oracle_unique_junctions: usize,
    pub pulsar_unique_junctions: usize,
    pub exact_junction_matches: usize,
    pub exact_precision: f64,
    pub exact_recall: f64,
    pub exact_f1: f64,
    pub relaxed_tol10bp_matches: usize,
    pub relaxed_tol10bp_recalled: usize,
    pub relaxed_tol10bp_precision: f64,
    pub relaxed_tol10bp_recall: f64,
    pub relaxed_tol10bp_f1: f64,
}

fn collect_tol_candidates<C: Ord>(
    targets: &[(C, u32, u32)],
    matched: &[bool],
    (qi, (c, d, a)): (usize, &(C, u32, u32)),
    tol_bp: u32,
    cands: &mut Vec<(u32, usize, usize)>,
) {
    let (lo_d, hi_d) = (d.saturating_sub(tol_bp), d.saturating_add(tol_bp));
    let start = targets.partition_point(|(tc, td, _)| (tc, *td) < (c, lo_d));
    for (off, (tc, td, ta)) in targets[start..].iter().enumerate() {
        if tc != c || *td > hi_d {
            break;
        }
        let ti = start + off;
        let da = ta.abs_diff(*a);
        if !matched[ti] && da <= tol_bp {
            cands.push((td.abs_diff(*d) + da, qi, ti));
        }
    }
}

fn count_1to1_matches<C: Ord>(
    queries: &[(C, u32, u32)],
    targets: &[(C, u32, u32)],
    tol_bp: u32,
) -> usize {
    if tol_bp == 0 {
        return queries
            .iter()
            .filter(|q| targets.binary_search(q).is_ok())
            .count();
    }
    let (mut matched, mut q_done, mut hits) =
        (vec![false; targets.len()], vec![false; queries.len()], 0);
    for (qi, q) in queries.iter().enumerate() {
        if let Ok(ti) = targets.binary_search(q)
            && !matched[ti]
        {
            (matched[ti], q_done[qi], hits) = (true, true, hits + 1);
        }
    }
    let mut cands = Vec::new();
    for (qi, q) in queries.iter().enumerate() {
        if !q_done[qi] {
            collect_tol_candidates(targets, &matched, (qi, q), tol_bp, &mut cands);
        }
    }
    cands.sort_unstable();
    for (_, qi, ti) in cands {
        if !q_done[qi] && !matched[ti] {
            (q_done[qi], matched[ti], hits) = (true, true, hits + 1);
        }
    }
    hits
}

/// Compare predicted `(chrom_id, donor, acceptor)` splice junctions against an oracle set (`#7`).
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashSet is standard across pulsar-eval"
)]
pub fn compute_junction_set_comparison(
    pulsar_set: &FxHashSet<(u8, u32, u32)>,
    oracle_set: &FxHashSet<(u8, u32, u32)>,
) -> JunctionSetComparison {
    let exact_tp = pulsar_set.intersection(oracle_set).count();
    let exact_precision = ratio_f64(exact_tp, pulsar_set.len());
    let exact_recall = ratio_f64(exact_tp, oracle_set.len());
    let exact_f1 = harmonic_f1(exact_precision, exact_recall);

    let mut pulsar_sorted: Vec<(u8, u32, u32)> = pulsar_set.iter().copied().collect();
    pulsar_sorted.sort_unstable();
    let mut oracle_sorted: Vec<(u8, u32, u32)> = oracle_set.iter().copied().collect();
    oracle_sorted.sort_unstable();

    let relaxed_tp = count_1to1_matches(&pulsar_sorted, &oracle_sorted, 10);
    let relaxed_precision = ratio_f64(relaxed_tp, pulsar_set.len());
    let relaxed_recall = ratio_f64(relaxed_tp, oracle_set.len());
    let relaxed_f1 = harmonic_f1(relaxed_precision, relaxed_recall);

    JunctionSetComparison {
        oracle_unique_junctions: oracle_set.len(),
        pulsar_unique_junctions: pulsar_set.len(),
        exact_junction_matches: exact_tp,
        exact_precision,
        exact_recall,
        exact_f1,
        relaxed_tol10bp_matches: relaxed_tp,
        relaxed_tol10bp_recalled: relaxed_tp,
        relaxed_tol10bp_precision: relaxed_precision,
        relaxed_tol10bp_recall: relaxed_recall,
        relaxed_tol10bp_f1: relaxed_f1,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn relaxed(
        pulsar: &[(u8, u32, u32)],
        oracle: &[(u8, u32, u32)],
    ) -> (usize, JunctionSetComparison) {
        let (p, o) = (
            pulsar.iter().copied().collect(),
            oracle.iter().copied().collect(),
        );
        let c = compute_junction_set_comparison(&p, &o);
        (c.relaxed_tol10bp_matches, c)
    }

    #[test]
    fn two_calls_near_one_truth_junction_count_once() {
        let (tp, c) = relaxed(
            &[(0, 998, 2_000), (0, 1_002, 2_000)],
            &[(0, 1_000, 2_000), (0, 5_000, 6_000)],
        );
        assert_eq!((tp, c.exact_junction_matches), (1, 0));
        assert!((c.relaxed_tol10bp_precision - 0.5).abs() < 1e-12);
        assert!((c.relaxed_tol10bp_recall - 0.5).abs() < 1e-12);
    }

    /// #189: an exact match is taken first, so a shifted call cannot steal its truth junction.
    #[test]
    fn exact_match_wins_over_a_shifted_call() {
        let (tp, c) = relaxed(
            &[(0, 992, 2_000), (0, 1_000, 2_000)],
            &[(0, 983, 2_000), (0, 1_000, 2_000)],
        );
        assert_eq!((tp, c.exact_junction_matches), (2, 1));
    }

    /// #291: pairs are matched by increasing distance, not in call order.
    #[test]
    fn nearest_pairs_match_first() {
        let oracle = [(0, 998, 2_000), (0, 986, 2_000)];
        assert_eq!(relaxed(&[(0, 992, 2_000), (0, 999, 2_000)], &oracle).0, 2);
        // Another chromosome or a junction 11 bp away is no match.
        assert_eq!(relaxed(&[(1, 998, 2_000), (0, 1_009, 2_000)], &oracle).0, 0);
    }
}
