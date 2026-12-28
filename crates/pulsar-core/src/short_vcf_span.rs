//! Fragments that can tell REF from an indel (`--out-vcf` indel `AD`).
//!
//! A read that ends inside the inserted sequence or the repeat tract of an indel, or a few bases
//! past it, aligns without a gap whichever allele it carries, so it is no REF observation. Each
//! mate counts only over its trusted range. That ends [`INDEL_END_MARGIN`] bases before the end of
//! the mate, the margin that the ALT side applies to a gap, and at any mismatch that an indel there
//! explains as well as an SNV or a read error does. Other mismatches do not matter. An indel's REF
//! fragments are those trusted from the first base after the anchor to the first base in which the
//! two alleles differ.

use std::collections::VecDeque;

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::pos_sums::PosSums;
use crate::short_vcf_indel::{INDEL_END_MARGIN, MAX_SR_INDEL_LEN, MateIndels, SrIndelKey};

#[expect(clippy::cast_possible_truncation, reason = "a few bases")]
const MARGIN: u32 = INDEL_END_MARGIN as u32;

/// Evidence against an allele, in units of the 1/4 chance that a random inserted base matches the
/// reference: a mismatch (an unlisted SNV or an error, about 1 in 250 bases) weighs four times it.
const MISMATCH: usize = 4;
/// Longest indel considered, the longest that `--out-vcf` reports.
const MAX_SHIFT: usize = MAX_SR_INDEL_LEN;
/// Mates whose trusted ranges share fewer bases are cut at the end of the first one: neither covers
/// both sides of an indel there. At least the largest indel length.
const MIN_JOINT: u32 = 16;
/// Trusted blocks of a fragment: per mate one for each span, and one more for each of two gaps.
const MAX_BLOCKS: usize = 2 * (crate::aligner_mate::MAX_MATE_SPANS + 2);

/// Longest tract compared; no short read spans more.
#[expect(clippy::cast_possible_truncation, reason = "192")]
const MAX_SPAN: u32 = crate::seq::MAX_PACKED_READ_LEN as u32;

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
    /// `None` for a mate that is not aligned.
    pub chr: Option<&'a IndexedChrom>,
}

impl MateEvidence<'_> {
    /// Add the mate's blocks within `[lo, hi)` to `frag`. A gap that gave no indel ends the evidence
    /// like a read end does, with the same margins: the mate does not show REF there. One that gave
    /// an indel is evidence against every other allele. A junction ends nothing.
    fn push_to(&self, frag: &mut TrustedSpans, (lo, hi): (u32, u32)) {
        let spans = self.mate.map_or(&[][..], MateAlignment::spans_slice);
        for (i, sp) in spans.iter().enumerate() {
            let spliced = i + 1 < spans.len();
            // The haplotype behind a long clip differs from every allele near it.
            let mut start = if i == 0 && self.indels.clipped[0] {
                sp.start.saturating_sub(MARGIN)
            } else {
                lo.max(sp.start)
            };
            let other = !spliced && self.indels.clipped[1];
            let stop = if other {
                sp.end + MARGIN
            } else {
                hi.min(sp.end)
            };
            let gaps = self.indels.unresolved.iter();
            for &(from, to) in gaps.filter(|g| (sp.start..sp.end).contains(&g.0)) {
                frag.push(start, stop.min(from.saturating_sub(MARGIN - 1)), true);
                start = start.max(to + MARGIN);
            }
            frag.push(start, stop, !other && (!spliced || hi < sp.end));
        }
    }

    /// Whether the mate has mismatches that its gaps and the known ALTs do not explain.
    pub(crate) fn is_in_snv_cluster(&self) -> bool {
        let Some(chr) = self.chr else { return false };
        let odd = |b: &&(u32, u8, u8)| !is_known_base(chr, b.0, b.1);
        self.bases.iter().filter(odd).nth(1).is_some()
    }

    /// First and one-past-last trusted position, plus `(tail_lo, tail_hi)` bounds outside which
    /// non-reference bases sit in an indel-explaining read end (`pos < tail_lo || pos >= tail_hi`).
    fn trusted_range_and_tails(&self) -> (Option<(u32, u32)>, (u32, u32)) {
        let Some(chr) = self.chr else {
            return (None, (0, u32::MAX));
        };
        let (Some(first), Some(last)) = (self.bases.first(), self.bases.last()) else {
            return (None, (0, u32::MAX));
        };
        let (mut lo, mut hi) = (
            first.0.saturating_add(MARGIN),
            (last.0 + 1).saturating_sub(MARGIN - 1),
        );
        let (mut tail_lo, mut tail_hi) = (0u32, u32::MAX);
        let odd = |b: &&(u32, u8, u8)| !is_known_base(chr, b.0, b.1);
        if self.bases.iter().any(|b| odd(&b)) {
            let tract = Tract::new(self, chr);
            let mut odd_bases = self.bases.iter().filter(odd);
            if let Some(m) = odd_bases.clone().find(|m| tract.fits_an_indel(m.0, 1)) {
                hi = hi.min(m.0);
                tail_hi = m.0;
            }
            if let Some(m) = odd_bases.rfind(|m| tract.fits_an_indel(m.0, -1)) {
                lo = lo.max(m.0 + 2); // the anchor is the last base that must be REF
                tail_lo = m.0 + 1;
            }
        }
        ((lo < hi).then_some((lo, hi)), (tail_lo, tail_hi))
    }

    #[cfg(test)]
    fn trusted_range(&self) -> Option<(u32, u32)> {
        self.trusted_range_and_tails().0
    }
}

/// A mate with a mismatch, and the reference along its spliced exons.
struct Tract<'a> {
    chr: &'a IndexedChrom,
    /// `(offset, base)` along `positions`.
    bases: Vec<(usize, u8)>,
    /// Genomic positions of the exons, and [`MAX_SHIFT`] more at both ends.
    positions: Vec<u32>,
}

impl<'a> Tract<'a> {
    fn new(mate: &MateEvidence<'_>, chr: &'a IndexedChrom) -> Self {
        let spans = mate.mate.map_or(&[][..], MateAlignment::spans_slice);
        let (from, to) = (spans.first(), spans.last());
        let pad = u32::try_from(MAX_SHIFT).unwrap_or(0);
        let before = from.map_or(0..0, |s| s.start.wrapping_sub(pad)..s.start);
        let after = to.map_or(0..0, |s| s.end..s.end.saturating_add(pad));
        let before = (0..pad).map(|i| before.start.wrapping_add(i));
        let positions: Vec<u32> = before
            .chain(spans.iter().flat_map(|s| s.start..s.end))
            .chain(after)
            .collect();
        let mut at = 0;
        let bases = (mate.bases.iter())
            .filter_map(|&(pos, b, _)| {
                at += positions.get(at..)?.iter().position(|&p| p == pos)?;
                Some((at, b))
            })
            .collect();
        Self {
            chr,
            bases,
            positions,
        }
    }

    /// Whether the bases from the mismatch at `pos` to the mate's end in direction `dir` fit an
    /// indel at `pos` no worse than the reference.
    fn fits_an_indel(&self, pos: u32, dir: isize) -> bool {
        let Some(i) = (self.bases.iter()).position(|b| self.positions[b.0] == pos) else {
            return false;
        };
        let (left, right) = (&self.bases[..=i], &self.bases[i..]);
        let tail = if dir > 0 { right } else { left };
        let odd = |t: usize, b: u8| {
            let known = |&p: &u32| is_known_base(self.chr, p, b);
            !self.positions.get(t).is_some_and(known)
        };
        let budget = MISMATCH * tail.iter().filter(|b| odd(b.0, b.1)).count();
        // An insertion up to the end of the mate.
        let start = self.bases[i].0;
        if tail.len() <= budget {
            return true;
        }
        let fits = |len: usize, is_ins: bool| {
            let mut cost = 0;
            for &(t, b) in tail {
                if is_ins && t.abs_diff(start) < len {
                    cost += 1; // an inserted base
                    continue;
                }
                let to_end = (dir > 0) != is_ins;
                let shifted = if to_end { t + len } else { t.wrapping_sub(len) };
                cost += if odd(shifted, b) { MISMATCH } else { 0 };
                if cost > budget {
                    return false;
                }
            }
            cost <= budget
        };
        (1..=MAX_SHIFT).any(|len| fits(len, false) || fits(len, true))
    }
}

/// Whether the 2-bit `base` is the reference base or a `--vcf` ALT at `pos`.
fn is_known_base(chr: &IndexedChrom, pos: u32, base: u8) -> bool {
    let base = b"ACGT"[usize::from(base)];
    let p = pos as usize;
    let is = |b: Option<u8>| b.is_some_and(|b| b.eq_ignore_ascii_case(&base));
    let alt2 = || {
        let i = chr.alt2_bases.binary_search_by_key(&pos, |e| e.0).ok()?;
        Some(chr.alt2_bases[i].1)
    };
    is(chr.ref_seq.get(p).copied()) || is(chr.alt_base_at(p)) || is(alt2())
}

/// Trusted blocks per mate contig and each mate's indel-explaining read-end bounds.
pub(crate) type PairSpans = ([(u8, TrustedSpans); 2], [(u32, u32); 2]);

impl TrustedSpans {
    /// Trusted blocks of a fragment per contig, plus each mate's indel-explaining read-end bounds.
    pub(crate) fn of_pair(mates: [MateEvidence<'_>; 2]) -> PairSpans {
        let mut out = mates.map(|m| (m.mate.map_or(0, |a| a.chrom_id), Self::default()));
        let [(r1, t1), (r2, t2)] = mates.map(|m| m.trusted_range_and_tails());
        let tails = [t1, t2];
        let (Some(a), Some(b), true) = (r1, r2, out[0].0 == out[1].0) else {
            for ((m, r), (_, frag)) in mates.iter().zip([r1, r2]).zip(&mut out) {
                if let Some(r) = r {
                    m.push_to(frag, r);
                }
            }
            return (out, tails);
        };
        let [m1, m2] = &mates;
        let ((m1, a), (m2, mut b)) = if a <= b {
            ((m1, a), (m2, b))
        } else {
            ((m2, b), (m1, a))
        };
        let joint = a.1.min(b.1).saturating_sub(b.0);
        let frag = &mut out[0].1;
        m1.push_to(frag, a);
        if joint > 0 && joint < MIN_JOINT {
            b.0 = a.1;
        }
        if b.0 < b.1 {
            m2.push_to(frag, b);
        }
        if joint >= MIN_JOINT {
            frag.coalesce();
        }
        (out, tails)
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
}

/// The fragments that carry one indel, and their share of [`SpanningDepth`].
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct Carriers {
    pub fragments: u32,
    /// Those whose mate with the indel [`MateEvidence::is_in_snv_cluster`].
    pub in_cluster: u32,
    /// Their trusted blocks near the indel.
    blocks: Vec<Block>,
    /// First base of the exon with the gap, where that lies after the normalized anchor.
    exon_start: Option<u32>,
}

impl Carriers {
    /// Add the blocks of a fragment with an indel after `anchor`; `exon_start` as in the struct.
    pub(crate) fn add(&mut self, frag: &TrustedSpans, anchor: u32) {
        let near = |b: &&Block| b.end > anchor && b.start <= anchor.saturating_add(MAX_SPAN);
        (self.blocks).extend(frag.blocks[..frag.n_blocks].iter().filter(near));
    }

    /// An indel in a repeat that runs over an exon's start is normalized to an anchor in the
    /// intron, which no spliced read covers.
    pub(crate) fn add_exon_start(&mut self, start: Option<u32>) {
        self.exon_start = [self.exon_start, start].into_iter().flatten().min();
    }

    pub(crate) fn merge(&mut self, other: Self) {
        self.fragments += other.fragments;
        self.in_cluster += other.in_cluster;
        self.blocks.extend(other.blocks);
        self.add_exon_start(other.exon_start);
    }

    /// Their share of [`SpanningDepth::over`].
    fn over(&self, (first, last): (u32, u32)) -> i64 {
        let share = |b: &Block| {
            let covers = b.start <= first && first < b.end;
            i64::from(covers) - i64::from(b.is_last && first < b.end && b.end <= last)
        };
        self.blocks.iter().map(share).sum()
    }
}

/// REF fragments of a site with the indels `keys`, by falling fragment count.
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub(crate) struct RefDepth {
    /// Fragments that can tell REF from the first indel and carry none.
    pub vs_first: u32,
    /// Those that are REF in a comparison of REF and the first two indels.
    pub vs_two: u32,
}

/// Depth and carriers of an allele are counted over the same span. The span of the second indel can
/// be longer; the fragments that rule out only the first indel are then shared between REF and the
/// second one like those that can tell the two apart.
pub(crate) fn indel_ref_depth<I: Iterator<Item = (u32, SpanDelta)>>(
    spanning: &mut SpanningDepth<I>,
    ref_seq: &[u8],
    keys: &[(&SrIndelKey, &Carriers)],
) -> RefDepth {
    let span = |i: usize| {
        let (key, carriers) = keys.get(i)?;
        let (first, last) = distinguishing_span(ref_seq, key);
        let start = carriers.exon_start.filter(|&s| s <= last);
        Some((first.max(start.unwrap_or(0)), last))
    };
    let (Some(one), Some(anchor)) = (span(0), keys.first().map(|(k, _)| k.1)) else {
        return RefDepth::default();
    };
    spanning.advance(anchor);
    let mut over = |span: (u32, u32)| {
        let carriers: i64 = keys.iter().map(|(_, c)| c.over(span)).sum();
        u64::try_from(spanning.over(span) - carriers).unwrap_or(0)
    };
    let vs_first = over(one);
    let vs_two = match span(1) {
        Some((_, last)) if last > one.1 => {
            let both = over((one.0, last)).min(vs_first);
            let second = u64::try_from(keys[1].1.over((one.0, last))).unwrap_or(0);
            if second == 0 {
                vs_first
            } else {
                (vs_first * both).div_ceil(both + second)
            }
        }
        _ => vs_first,
    };
    let [vs_first, vs_two] = [vs_first, vs_two].map(|n| u32::try_from(n).unwrap_or(u32::MAX));
    RefDepth { vs_first, vs_two }
}

/// `(first base after the anchor, first base in which REF and the indel's haplotype differ)`: a read
/// from the left that ends before the second one fits both alleles.
pub(crate) fn distinguishing_span(ref_seq: &[u8], key: &SrIndelKey) -> (u32, u32) {
    let (first, after) = (key.1 as usize + 1, key.1 as usize + key.2.len());
    let tail = |p: usize| ref_seq.get(p..).unwrap_or(&[]);
    let alt = key.3.iter().skip(1).chain(tail(after));
    let same = (tail(first).iter().zip(alt))
        .take(MAX_SPAN as usize)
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

    /// Move on to sites with the anchor `anchor`, which must not decrease between calls.
    pub(crate) fn advance(&mut self, anchor: u32) {
        while self.ahead.back().is_none_or(|e| e.0 <= anchor) {
            let Some(e) = self.deltas.next() else { break };
            self.ahead.push_back(e);
        }
        while let Some((_, d)) = self.ahead.pop_front_if(|e| e.0 <= anchor) {
            self.depth += i64::from(d[0]);
        }
    }

    /// Fragments trusted at `first`, after the anchor, whose evidence does not end before `last`.
    pub(crate) fn over(&mut self, (first, last): (u32, u32)) -> i64 {
        while self.ahead.back().is_none_or(|e| e.0 <= last.max(first)) {
            let Some(e) = self.deltas.next() else { break };
            self.ahead.push_back(e);
        }
        let near = self.ahead.iter().take_while(|e| e.0 <= last.max(first));
        near.fold(self.depth, |n, &(pos, [change, ends])| {
            n + i64::from(if pos <= first { change } else { -ends })
        })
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

    /// The trusted range of an 80-base mate at 40 that reads `seq` without a gap.
    fn range(chr: &IndexedChrom, seq: &[u8]) -> Option<(u32, u32)> {
        let end = 40 + u32::try_from(seq.len()).unwrap();
        let bases: Vec<(u32, u8, u8)> = (40..end)
            .zip(seq)
            .map(|(p, b)| {
                (
                    p,
                    (0..4).find(|&i| b"ACGT"[usize::from(i)] == *b).unwrap(),
                    40,
                )
            })
            .collect();
        let mate = MateAlignment::single_span(
            (0, false, crate::realign::RealignTier::Tier0HammingVcf),
            (1, 1, 1, 0),
            (0, u16::try_from(seq.len()).unwrap()),
            crate::splicing::AlignedSpan::new(40, end, 80),
        );
        MateEvidence {
            mate: Some(&mate),
            bases: &bases,
            indels: &MateIndels::default(),
            chr: Some(chr),
        }
        .trusted_range()
    }

    fn random_chrom() -> IndexedChrom {
        let mut rng = ChaCha8Rng::seed_from_u64(5);
        IndexedChrom {
            ref_seq: (0..200).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect(),
            ..IndexedChrom::default()
        }
    }

    const fn swap(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'A',
            b'G' => b'T',
            _ => b'G',
        }
    }

    /// Only a mismatch that an indel explains as well ends the range (R2Q-2, R2Q-3).
    #[test]
    fn mismatches_end_the_trusted_range_only_where_an_indel_fits() {
        let chr = random_chrom();
        let refs = &chr.ref_seq;
        assert_eq!(range(&chr, &refs[40..120]), Some((44, 117)));
        let with = |odd: &[usize]| {
            let mut seq = refs[40..120].to_vec();
            for &p in odd {
                seq[p - 40] = swap(seq[p - 40]);
            }
            range(&chr, &seq)
        };
        // Isolated mismatches and SNVs every 6 bases say nothing; near the end one can be a gap.
        assert_eq!(with(&[80]), Some((44, 117)));
        assert_eq!(with(&[70, 76, 82, 88, 94]), Some((44, 117)));
        assert_eq!(with(&[118]), Some((44, 117)));
        assert_eq!(with(&[117]), Some((44, 117)));
        assert_eq!(with(&[116]), Some((44, 116)));
        assert_eq!(with(&[44]), Some((46, 117)));
        // The haplotype of a 3-base deletion after 99 and of a 5-base insertion before 60.
        let deletion = [&refs[40..100], &refs[103..123]].concat();
        let first = (100..120u32).find(|&p| refs[p as usize] != refs[p as usize + 3]);
        assert_eq!(range(&chr, &deletion), first.map(|p| (44, p)));
        let insertion = [&refs[45..60], b"ACGTA", &refs[60..120]].concat();
        let (lo, hi) = range(&chr, &insertion).unwrap();
        assert!((58..=61).contains(&lo) && hi == 117, "{lo} {hi}");
        assert_eq!(range(&chr, b""), None);
    }

    /// R2Q-2: a `--vcf` ALT is no mismatch, whichever of the two of its site.
    #[test]
    fn known_alts_are_no_mismatches() {
        let mut chr = random_chrom();
        let mut seq = chr.ref_seq[40..120].to_vec();
        seq[76] = swap(seq[76]);
        assert_eq!(range(&chr, &seq), Some((44, 116)));
        chr.alt2_bases = vec![(116, seq[76])];
        assert_eq!(range(&chr, &seq), Some((44, 117)));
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
                let mut all = Carriers::default();
                for f in &frags {
                    all.add(f, first);
                }
                walk.advance(first);
                let at = (at.0 + 1, at.1 + 1);
                assert_eq!(walk.over(at), all.over(at), "{at:?}");
            }
        }
    }

    #[test]
    fn overlapping_mates_count_once() {
        let mut s = blocks(&[(10, 100, true), (60, 150, true), (200, 220, true)]);
        s.coalesce();
        let want = blocks(&[(10, 150, true), (200, 220, true)]);
        assert_eq!(s.blocks[..s.n_blocks], want.blocks[..want.n_blocks]);
        let mut c = Carriers::default();
        c.add(&s, 80);
        assert_eq!(c.over((90, 95)), 1);
        assert_eq!(c.over((140, 150)), 0);
    }
}
