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
        if n < juncs.len() {
            juncs[n] = (jn.donor_pos, jn.acceptor_pos);
            n += 1;
        }
    }
    // Overlapping mates can place one intron differently: its bases count once.
    juncs[..n].sort_unstable();
    let (mut seen, mut end) = (0u32, 0u32);
    for &(d, ac) in &juncs[..n] {
        seen += ac.saturating_sub(d.max(end));
        end = end.max(ac);
    }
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

/// Most annotated introns between two mates that [`cdna_gap_within`] weighs against each other.
const MAX_GAP_INTRONS: usize = 1_024;

/// Whether the genomic gap `(from, to)` is at most `max` bases of cDNA when the best set of disjoint
/// annotated introns (`introns`: sorted `(donor, acceptor, strand)`) inside it is spliced out. Most
/// long gaps end at the first `max` bases outside every intron. One over more than
/// [`MAX_GAP_INTRONS`] introns counts as longer: a gap of up to 500 kb is measured for every
/// fragment of a gene with a second copy.
pub(crate) fn cdna_gap_within(
    introns: &[(u32, u32, SpliceStrand)],
    (from, to): (u32, u32),
    max: u32,
) -> bool {
    let i0 = introns.partition_point(|i| i.0 < from);
    let inside = &introns[i0..];
    let usable = |d: u32, ac: u32| d < ac && ac <= to;
    let (mut end, mut exonic, mut n) = (from, 0, 0);
    for &(d, ac, _) in inside.iter().take_while(|i| i.0 < to) {
        n += 1;
        if usable(d, ac) {
            exonic += d.saturating_sub(end);
            end = end.max(ac);
        }
        if exonic > max || n > MAX_GAP_INTRONS {
            return false;
        }
    }
    if exonic + to.saturating_sub(end) > max {
        return false;
    }
    let inside = &inside[..n];
    // `saved[k]`: most intron bases that introns `k..` can remove (weighted interval scheduling).
    let mut saved = [0u32; MAX_GAP_INTRONS + 1];
    for (k, &(d, ac, _)) in inside.iter().enumerate().rev() {
        let take = if usable(d, ac) {
            ac - d + saved[first_from(inside, k, ac)]
        } else {
            0
        };
        saved[k] = saved[k + 1].max(take);
    }
    to.saturating_sub(from).saturating_sub(saved[0]) <= max
}

/// First of `introns[k..]` that starts at or after `pos`; near `k` for all but the longest introns.
fn first_from(introns: &[(u32, u32, SpliceStrand)], k: usize, pos: u32) -> usize {
    let (mut lo, mut step) = (k, 1);
    while lo + step < introns.len() && introns[lo + step].0 < pos {
        lo += step;
        step *= 2;
    }
    let hi = (lo + step).min(introns.len());
    lo + introns[lo..hi].partition_point(|i| i.0 < pos)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::realign::RealignTier;
    use crate::splicing::{AlignedSpan, CandidateJunction};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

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

    /// Overlapping mates that end one 900-bp intron 1 bp apart: 200 bp of cDNA, not 0.
    #[test]
    fn an_intron_that_both_mates_cross_counts_once() {
        let spliced = |start: u32, acceptor: u32, is_rc| {
            let mut m = mate(start, is_rc);
            let len = u16::try_from(1_100 - start).unwrap();
            m.spans[0] = AlignedSpan::new(start, 1_100, len);
            m.spans[1] = AlignedSpan::new(acceptor, acceptor + 100, 100);
            m.junctions[0] =
                CandidateJunction::new(1_100, acceptor, len, 100, SpliceStrand::Forward);
            (m.span_cnt, m.junc_cnt) = (2, 1);
            m
        };
        let (a, b) = (spliced(1_000, 2_000, false), spliced(1_020, 1_999, true));
        assert_eq!(cdna_insert_span(&[], &a, &b), Some(200));
    }

    /// The best chain of disjoint introns counts, not the first or the longest one.
    #[test]
    fn shortest_gap_splices_out_the_best_disjoint_introns() {
        let i = |d, ac| (d, ac, SpliceStrand::Forward);
        let is_gap = |introns: &[_], range, gap: u32| {
            assert!(cdna_gap_within(introns, range, gap), "{range:?} {gap}");
            assert!(
                gap == 0 || !cdna_gap_within(introns, range, gap - 1),
                "{range:?} {gap}"
            );
        };
        is_gap(&[], (100, 1_000), 900);
        let tab = [
            i(50, 900),
            i(110, 400),
            i(150, 700),
            i(420, 980),
            i(500, 1_200),
        ];
        is_gap(&tab, (100, 1_000), 900 - 290 - 560);
        is_gap(&tab, (120, 1_000), 880 - 560);
        is_gap(&tab, (1_000, 900), 0);
    }

    /// Against every choice of disjoint introns, for small random tables.
    #[test]
    fn cdna_gap_agrees_with_trying_every_chain() {
        fn shortest(introns: &[(u32, u32, SpliceStrand)], (from, to): (u32, u32)) -> u32 {
            let fits = introns
                .iter()
                .filter(|i| from <= i.0 && i.0 < i.1 && i.1 <= to);
            fits.map(|i| i.0 - from + shortest(introns, (i.1, to)))
                .fold(to - from, u32::min)
        }
        let mut rng = ChaCha8Rng::seed_from_u64(4);
        for _ in 0..300 {
            let mut tab: Vec<_> = (0..12)
                .map(|_| {
                    let d = rng.gen_range(0..900);
                    (d, d + rng.gen_range(1..400), SpliceStrand::Forward)
                })
                .collect();
            tab.sort_unstable_by_key(|i| (i.0, i.1));
            let want = shortest(&tab, (100, 1_000));
            assert!(cdna_gap_within(&tab, (100, 1_000), want), "{tab:?}");
            assert!(
                want > 0 && !cdna_gap_within(&tab, (100, 1_000), want - 1),
                "{tab:?}"
            );
        }
    }

    #[test]
    fn a_gap_over_too_many_introns_is_long() {
        let n = u32::try_from(MAX_GAP_INTRONS).unwrap();
        let tab: Vec<_> = (0..=n)
            .map(|k| (100 * k, 100 * k + 99, SpliceStrand::Forward))
            .collect();
        assert!(cdna_gap_within(&tab, (0, 100 * n), n));
        assert!(!cdna_gap_within(&tab, (0, 100 * n), n - 1));
        assert!(!cdna_gap_within(&tab, (0, 100 * (n + 1)), n + 1));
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
