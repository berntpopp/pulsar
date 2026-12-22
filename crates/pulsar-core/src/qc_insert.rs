//! cDNA insert size of a mapped pair for `--out-qc`.

use crate::aligner_mate::{MAX_MATE_JUNCS, MateAlignment};
use crate::splicing::SpliceStrand;

/// Outer distance of the pair minus its introns: those its reads cross, and the annotated ones
/// (`introns`: sorted `(donor, acceptor, strand)`) that lie in the unsequenced gap between the
/// mates. `None` when gap introns overlap each other: the pair does not say which isoform it is
/// from, so its insert size is unknown.
pub(crate) fn cdna_insert_span(
    introns: &[(u32, u32, SpliceStrand)],
    a: &MateAlignment,
    b: &MateAlignment,
) -> Option<usize> {
    let outer = a.end_pos().max(b.end_pos()) - a.start_pos().min(b.start_pos());
    let mut juncs = [(0u32, 0u32); 2 * MAX_MATE_JUNCS];
    let mut n = 0usize;
    for jn in a.junctions_slice().iter().chain(b.junctions_slice()) {
        let pair = (jn.donor_pos, jn.acceptor_pos);
        if pair.0 < pair.1 && !juncs[..n].contains(&pair) && n < juncs.len() {
            juncs[n] = pair;
            n += 1;
        }
    }
    let seen: u32 = juncs[..n].iter().map(|&(d, ac)| ac - d).sum();
    let gap = (
        a.end_pos().min(b.end_pos()),
        a.start_pos().max(b.start_pos()),
    );
    let (mut hidden, mut last) = (0u32, (0, gap.0));
    for &(d, ac, _) in &introns[introns.partition_point(|i| i.0 < gap.0)..] {
        if d >= gap.1 {
            break;
        }
        if ac > gap.1 || (d, ac) == last {
            continue; // not inside the gap, or the same intron on the other strand
        }
        if d < last.1 {
            return None;
        }
        (hidden, last) = (hidden + (ac - d), (d, ac));
    }
    Some(outer.saturating_sub(seen.saturating_add(hidden)) as usize)
}

/// Shortest cDNA distance across the genomic gap `(from, to)` when the best set of disjoint annotated
/// introns (`introns`: sorted `(donor, acceptor, strand)`) inside it is spliced out.
pub(crate) fn min_cdna_gap(introns: &[(u32, u32, SpliceStrand)], (from, to): (u32, u32)) -> u32 {
    let i0 = introns.partition_point(|i| i.0 < from);
    let inside = &introns[i0..i0 + introns[i0..].partition_point(|i| i.0 < to)];
    // `saved[k]`: most intron bases that introns `k..` can remove (weighted interval scheduling).
    let mut saved = vec![0u32; inside.len() + 1];
    for (k, &(d, ac, _)) in inside.iter().enumerate().rev() {
        let take = if d < ac && ac <= to {
            ac - d + saved[inside.partition_point(|i| i.0 < ac)]
        } else {
            0
        };
        saved[k] = saved[k + 1].max(take);
    }
    to.saturating_sub(from).saturating_sub(saved[0])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::realign::RealignTier;
    use crate::splicing::{AlignedSpan, CandidateJunction};

    fn mate(start: u32, is_rc: bool) -> MateAlignment {
        MateAlignment::single_span(
            (0, is_rc, RealignTier::Tier0HammingVcf),
            (0, 0, 0, 0),
            (0, 100),
            AlignedSpan::new(start, start + 100, 100),
        )
    }

    /// Q8: a 300-bp cDNA fragment whose mates flank an annotated 300-bp intron.
    #[test]
    fn annotated_introns_in_the_mate_gap_are_not_insert() {
        let (a, b) = (mate(1_000, false), mate(1_500, true));
        let i = |d, ac| (d, ac, SpliceStrand::Forward);
        let span = |introns: &[_]| cdna_insert_span(introns, &a, &b);
        assert_eq!(span(&[]), Some(600));
        assert_eq!(span(&[i(1_150, 1_450)]), Some(300));
        let both_strands = [i(1_150, 1_450), (1_150, 1_450, SpliceStrand::Reverse)];
        assert_eq!(span(&both_strands), Some(300));
        assert_eq!(span(&[i(1_110, 1_200), i(1_300, 1_400)]), Some(410));
        // Introns that a mate's own sequence rules out, or that leave the gap, stay in.
        assert_eq!(span(&[i(1_050, 1_450), i(1_200, 1_550)]), Some(600));
        // Alternative introns: either isoform fits.
        assert_eq!(span(&[i(1_150, 1_250), i(1_150, 1_450)]), None);
        assert_eq!(span(&[i(1_120, 1_300), i(1_250, 1_480)]), None);
    }

    /// The best chain of disjoint introns counts, not the first or the longest one.
    #[test]
    fn shortest_gap_splices_out_the_best_disjoint_introns() {
        let i = |d, ac| (d, ac, SpliceStrand::Forward);
        assert_eq!(min_cdna_gap(&[], (100, 1_000)), 900);
        let tab = [
            i(50, 900),
            i(110, 400),
            i(150, 700),
            i(420, 980),
            i(500, 1_200),
        ];
        assert_eq!(min_cdna_gap(&tab, (100, 1_000)), 900 - 290 - 560);
        assert_eq!(min_cdna_gap(&tab, (120, 1_000)), 880 - 560);
        assert_eq!(min_cdna_gap(&tab, (1_000, 900)), 0);
    }

    /// Two mates can cross five junctions each.
    #[test]
    fn every_crossed_junction_is_subtracted() {
        let five = |m: &mut MateAlignment, from: u32| {
            for (k, j) in (0u32..).zip(&mut m.junctions) {
                let d = from + 100 * k;
                *j = CandidateJunction::new(d, d + 90, 10, 10, SpliceStrand::Forward);
            }
            m.junc_cnt = 5;
        };
        let (mut a, mut b) = (mate(1_000, false), mate(1_900, true));
        five(&mut a, 1_010);
        five(&mut b, 1_510);
        assert_eq!(cdna_insert_span(&[], &a, &b), Some(1_000 - 10 * 90));
    }
}
