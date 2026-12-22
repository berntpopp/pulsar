//! Fragments that can tell REF from an indel (`--out-vcf` indel `AD`).
//!
//! A read that ends inside the inserted sequence or the repeat tract of an indel, or a few bases
//! past it, aligns without a gap whichever allele it carries, so it is no REF observation. Each
//! mate counts only over its trusted range: from [`INDEL_END_MARGIN`] bases inside its first run of
//! [`MATCH_RUN`] matches to the same distance before the end of its last one, the margin that the
//! ALT side applies to a gap. An indel's REF fragments are those trusted from the first base after
//! the anchor to the first base in which the two alleles differ.

use std::collections::VecDeque;

use crate::aligner::MateAlignment;
use crate::pos_sums::PosSums;
use crate::short_vcf_indel::{INDEL_END_MARGIN, MateIndels, SrIndelKey};

#[expect(clippy::cast_possible_truncation, reason = "a few bases")]
const MARGIN: u32 = INDEL_END_MARGIN as u32;

/// Consecutive matching bases that end a mate's trusted range. A tail aligned straight through an
/// indel matches by chance at 1 base in 4, so it holds no such run.
const MATCH_RUN: usize = 8;
/// Mates whose trusted ranges share fewer bases are cut at the end of the first one: neither covers
/// both sides of an indel there. At least the largest indel length.
const MIN_JOINT: u32 = 16;
/// Trusted blocks of a fragment: per mate one for each span, and one more for each of two gaps.
const MAX_BLOCKS: usize = 2 * (crate::aligner_mate::MAX_MATE_SPANS + 2);

/// `(change of the trusted depth, blocks whose evidence ends here)`.
pub(crate) type SpanDelta = [i32; 2];

/// Trusted stretch of a fragment without a gap.
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Block {
    start: u32,
    end: u32,
    /// The evidence ends here (read end or unreadable gap); `false` at a splice junction, where the read goes on.
    is_last: bool,
}

/// The trusted blocks of one fragment.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct TrustedSpans {
    blocks: [Block; MAX_BLOCKS],
    n_blocks: usize,
}

/// One mate for [`TrustedSpans::of_pair`].
#[derive(Copy, Clone)]
pub(crate) struct MateEvidence<'a> {
    pub mate: Option<&'a MateAlignment>,
    /// Its high-quality `(pos, base, qual)`.
    pub bases: &'a [(u32, u8, u8)],
    pub indels: &'a MateIndels,
    pub ref_seq: &'a [u8],
}

impl MateEvidence<'_> {
    /// Add the mate's blocks within `[lo, hi)` to `frag`. A gap that gave no indel ends the evidence
    /// like a read end does, with the same margins: the mate does not show REF there. One that gave
    /// an indel is evidence against every other allele.
    fn push_to(&self, frag: &mut TrustedSpans, (lo, hi): (u32, u32), sj_margin: u32) {
        let spans = self.mate.map_or(&[][..], MateAlignment::spans_slice);
        for (i, sp) in spans.iter().enumerate() {
            let spliced = i + 1 < spans.len();
            let mut start = lo.max(sp.start + if i > 0 { sj_margin } else { 0 });
            let stop = sp.end - if spliced { sj_margin.min(sp.end) } else { 0 };
            let gaps = self.indels.unresolved.iter();
            for &(from, to) in gaps.filter(|g| (sp.start..sp.end).contains(&g.0)) {
                frag.push(start, hi.min(from.saturating_sub(MARGIN - 1)), true);
                start = start.max(to + MARGIN);
            }
            frag.push(start, hi.min(stop), !spliced || hi < stop);
        }
    }
}

/// First and one-past-last trusted position of a mate from its high-quality `(pos, base, qual)`.
fn trusted_range(bases: &[(u32, u8, u8)], ref_seq: &[u8]) -> Option<(u32, u32)> {
    let is_ref = |&(pos, b, _): &(u32, u8, u8)| {
        (ref_seq.get(pos as usize))
            .is_some_and(|r| r.eq_ignore_ascii_case(&b"ACGT"[usize::from(b)]))
    };
    let outer = |it: &mut dyn Iterator<Item = &(u32, u8, u8)>| {
        let (mut run, mut first) = (0usize, 0u32);
        for e in it {
            run = if is_ref(e) { run + 1 } else { 0 };
            if run == 1 {
                first = e.0;
            }
            if run == MATCH_RUN {
                return Some(first);
            }
        }
        None
    };
    let lo = outer(&mut bases.iter())?.checked_add(MARGIN)?;
    let hi = (outer(&mut bases.iter().rev())? + 1).checked_sub(MARGIN - 1)?;
    (lo < hi).then_some((lo, hi))
}

impl TrustedSpans {
    /// Trusted blocks of a fragment, per contig of its mates; bases next to a splice junction are left
    /// out as they are for the ALT allele.
    pub(crate) fn of_pair(mates: [MateEvidence<'_>; 2], sj_margin: u32) -> [(u8, Self); 2] {
        let mut out = mates.map(|m| (m.mate.map_or(0, |a| a.chrom_id), Self::default()));
        let [r1, r2] = mates.map(|m| trusted_range(m.bases, m.ref_seq));
        let (Some(a), Some(b), true) = (r1, r2, out[0].0 == out[1].0) else {
            for ((m, r), (_, frag)) in mates.iter().zip([r1, r2]).zip(&mut out) {
                if let Some(r) = r {
                    m.push_to(frag, r, sj_margin);
                }
            }
            return out;
        };
        let [m1, m2] = &mates;
        let ((m1, a), (m2, mut b)) = if a <= b {
            ((m1, a), (m2, b))
        } else {
            ((m2, b), (m1, a))
        };
        let joint = a.1.min(b.1).saturating_sub(b.0);
        let frag = &mut out[0].1;
        m1.push_to(frag, a, sj_margin);
        if joint > 0 && joint < MIN_JOINT {
            b.0 = a.1;
        }
        if b.0 < b.1 {
            m2.push_to(frag, b, sj_margin);
        }
        if joint >= MIN_JOINT {
            frag.coalesce();
        }
        out
    }

    fn push(&mut self, start: u32, end: u32, is_last: bool) {
        if start < end && self.n_blocks < MAX_BLOCKS {
            self.blocks[self.n_blocks] = Block {
                start,
                end,
                is_last,
            };
            self.n_blocks += 1;
        }
    }

    /// Merge overlapping blocks, so that a base under both mates counts once.
    fn coalesce(&mut self) {
        self.blocks[..self.n_blocks].sort_unstable();
        let mut kept = 0usize;
        for i in 0..self.n_blocks {
            let b = self.blocks[i];
            match kept.checked_sub(1).map(|k| &mut self.blocks[k]) {
                Some(last) if b.start <= last.end => {
                    if b.end > last.end {
                        (last.end, last.is_last) = (b.end, b.is_last);
                    }
                }
                _ => {
                    self.blocks[kept] = b;
                    kept += 1;
                }
            }
        }
        self.n_blocks = kept;
    }

    pub(crate) fn add_to(&self, cid: u8, sums: &mut PosSums<SpanDelta>) {
        for b in &self.blocks[..self.n_blocks] {
            sums.add((cid, b.start), [1, 0]);
            sums.add((cid, b.end), [-1, i32::from(b.is_last)]);
        }
    }

    /// This fragment's share of [`SpanningDepth::over`] at the same positions.
    pub(crate) fn over(&self, (first, last): (u32, u32)) -> i32 {
        let share = |b: &Block| {
            let covers = b.start <= first && first < b.end;
            i32::from(covers) - i32::from(b.is_last && first < b.end && b.end <= last)
        };
        self.blocks[..self.n_blocks].iter().map(share).sum()
    }
}

/// `(first base after the anchor, first base in which REF and the indel's haplotype differ)`: a read
/// from the left that ends before the second one fits both alleles.
pub(crate) fn distinguishing_span(ref_seq: &[u8], key: &SrIndelKey) -> (u32, u32) {
    let (first, after) = (key.1 as usize + 1, key.1 as usize + key.2.len());
    let tail = |p: usize| ref_seq.get(p..).unwrap_or(&[]);
    let alt = key.3.iter().skip(1).chain(tail(after));
    let same = (tail(first).iter().zip(alt))
        .take(crate::seq::MAX_PACKED_READ_LEN)
        .take_while(|(r, a)| r.eq_ignore_ascii_case(a))
        .count();
    let first = key.1.saturating_add(1);
    (
        first,
        first.saturating_add(u32::try_from(same).unwrap_or(0)),
    )
}

/// Walks one chromosome's [`SpanDelta`]s in position order.
pub(crate) struct SpanningDepth<I> {
    deltas: I,
    ahead: VecDeque<(u32, SpanDelta)>,
    depth: i64,
}

impl<I: Iterator<Item = (u32, SpanDelta)>> SpanningDepth<I> {
    pub(crate) const fn new(deltas: I) -> Self {
        Self {
            deltas,
            ahead: VecDeque::new(),
            depth: 0,
        }
    }

    /// Fragments trusted at `first` whose trusted range does not end before `last`. `first` must
    /// not decrease between calls.
    pub(crate) fn over(&mut self, (first, last): (u32, u32)) -> i64 {
        while self.ahead.back().is_none_or(|e| e.0 <= last) {
            let Some(e) = self.deltas.next() else { break };
            self.ahead.push_back(e);
        }
        while let Some((_, d)) = self.ahead.pop_front_if(|e| e.0 <= first) {
            self.depth += i64::from(d[0]);
        }
        let ends = self.ahead.iter().take_while(|e| e.0 <= last);
        self.depth - ends.map(|(_, d)| i64::from(d[1])).sum::<i64>()
    }
}

#[cfg(test)]
mod tests {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    use super::*;

    fn blocks(list: &[(u32, u32, bool)]) -> TrustedSpans {
        let mut s = TrustedSpans::default();
        for &(start, end, is_last) in list {
            s.push(start, end, is_last);
        }
        s
    }

    /// Bases `[from, to)` that match a reference of 200 `A`, except at `bad`.
    fn bases(from: u32, to: u32, bad: &[u32]) -> Vec<(u32, u8, u8)> {
        let base = |p| u8::from(bad.contains(&p));
        (from..to).map(|p| (p, base(p), 40)).collect()
    }

    #[test]
    fn a_tail_that_matches_by_chance_is_not_trusted() {
        let refs = [b'A'; 200];
        let range = |b: &[(u32, u8, u8)]| trusted_range(b, &refs);
        assert_eq!(range(&bases(10, 110, &[])), Some((14, 107)));
        // A single mismatch far inside does not end the range, a mismatching tail does.
        assert_eq!(range(&bases(10, 110, &[60])), Some((14, 107)));
        assert_eq!(range(&bases(10, 110, &[96, 99, 101, 106])), Some((14, 93)));
        assert_eq!(range(&bases(10, 110, &[13, 17])), Some((22, 107)));
        assert_eq!(range(&bases(10, 17, &[])), None);
        assert_eq!(range(&[]), None);
    }

    #[test]
    fn distinguishing_span_is_the_repeat_tract() {
        let refs = b"GCAAAATGCACACAGTT";
        let key = |p, r: &str, a: &str| (0u8, p, r.as_bytes().to_vec(), a.as_bytes().to_vec());
        // One A less or more of four: they differ first at the T behind the tract.
        assert_eq!(distinguishing_span(refs, &key(1, "CA", "C")), (2, 5));
        assert_eq!(distinguishing_span(refs, &key(1, "C", "CA")), (2, 6));
        assert_eq!(distinguishing_span(refs, &key(7, "GCA", "G")), (8, 12));
        // No repeat: the first base tells.
        assert_eq!(distinguishing_span(refs, &key(6, "T", "TAC")), (7, 7));
        assert_eq!(distinguishing_span(refs, &key(16, "T", "TA")), (17, 17));
    }

    /// The walk over the position deltas gives the sum of each fragment's own share, which is how
    /// an indel's carriers are taken out of it.
    #[test]
    fn spanning_depth_equals_the_sum_over_fragments() {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        for _ in 0..50 {
            let mut sums = PosSums::<SpanDelta>::default();
            let frags: Vec<TrustedSpans> = (0..40)
                .map(|_| {
                    let (a, n, m) = (
                        rng.gen_range(0..80),
                        rng.gen_range(1..30),
                        rng.gen_range(1..30),
                    );
                    let gap = rng.gen_range(1..20);
                    let f = blocks(&[
                        (a, a + n, rng.gen_bool(0.5)),
                        (a + n + gap, a + n + gap + m, true),
                    ]);
                    f.add_to(0, &mut sums);
                    f
                })
                .collect();
            let mut walk = SpanningDepth::new(sums.chrom_iter(0));
            for first in 0..150 {
                let at = (first, first + rng.gen_range(0..12));
                let want: i64 = frags.iter().map(|f| i64::from(f.over(at))).sum();
                assert_eq!(walk.over(at), want, "{at:?}");
            }
        }
    }

    #[test]
    fn overlapping_mates_count_once() {
        let mut s = blocks(&[(10, 100, true), (60, 150, true), (200, 220, true)]);
        s.coalesce();
        let want = blocks(&[(10, 150, true), (200, 220, true)]);
        assert_eq!(s.blocks[..s.n_blocks], want.blocks[..want.n_blocks]);
        assert_eq!(s.over((90, 95)), 1);
        assert_eq!(s.over((140, 150)), 0);
    }
}
