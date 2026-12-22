//! How many loci a read has: which of two placements are one locus, the best placement with its
//! ties, and which of them the other mate of the fragment decides for.

use crate::aligner::IndexedChrom;
use crate::aligner_denovo::MATE_RESCUE_WINDOW;
use crate::aligner_exec::AlignConfig;
use crate::aligner_mate::MateAlignment;
use crate::aligner_verify::cmp_mate_quality;
use crate::junction_learn::MIN_KNOWN_OVERHANG;
use crate::qc_insert::cdna_gap_within;
use crate::splicing::AlignedSpan;

/// Two placements that differ by at most this many bases at one read end can be the same locus.
const SAME_LOCUS_SLACK: u32 = 16;

/// An end block of at most this many bases often fits a second exon by chance: 3-5 bp match 1 in
/// 64-1024 of them.
const SHORT_END: u32 = 5;

/// Two exons that agree in at least the second number of the first number of bases from their
/// junction on are copies of each other; two that share 5 bp by chance do so in 1 of 100 cases.
const COPY_BP: (u32, usize) = (16, 12);

/// Equally good placements kept next to the best one.
const MAX_TIES: usize = 4;

/// One end of a placement: its outermost block and the block next to it, seen from that end.
#[derive(Copy, Clone)]
struct ReadEnd {
    outer: AlignedSpan,
    /// Edge of the neighbouring block at the junction, if there is one.
    inner_site: Option<u32>,
}

impl ReadEnd {
    /// The 5'-most (`left`) or 3'-most end on the genome.
    fn of(m: &MateAlignment, left: bool) -> Self {
        let (spans, n) = (&m.spans, usize::from(m.span_cnt).max(1));
        let (o, i) = if left {
            (0, 1)
        } else {
            (n - 1, n.wrapping_sub(2))
        };
        let site = |s: &AlignedSpan| if left { s.start } else { s.end };
        Self {
            outer: spans[o],
            inner_site: (n > 1).then(|| site(&spans[i])),
        }
    }

    const fn bp(self) -> u32 {
        self.outer.end.saturating_sub(self.outer.start)
    }

    /// Whether this unspliced end runs through the junction at which `other` leaves the same exon.
    fn reads_through(self, other: Self) -> bool {
        (other.inner_site).is_some_and(|s| self.outer.start <= s && s <= self.outer.end)
    }

    /// Whether two ends that lie apart are one locus, given that the rest of the read lies in one
    /// place. A read ending a few bases past a junction fits the next exon and the intron. Blocks in
    /// two different exons are two loci, unless they are too short to call any junction, or
    /// `unequal`: one of the two needs more edits or clips more of the read.
    fn same_locus(self, other: Self, unequal: bool) -> bool {
        self.bp().min(other.bp()) <= SAME_LOCUS_SLACK
            && (unequal
                || self.reads_through(other)
                || other.reads_through(self)
                || (self.bp().max(other.bp()) as usize) < MIN_KNOWN_OVERHANG)
    }

    /// Whether one of two ends runs a few bases through the junction at which the other leaves the
    /// same exon, at the same place of the read.
    fn one_exon(self, other: Self, left: bool) -> bool {
        let runs_through = |long: Self, short: Self| {
            // Where the read would end if the shorter end stayed in the exon.
            let (end, straight) = if left {
                (long.outer.start, i64::from(short.bp()))
            } else {
                (long.outer.end, -i64::from(short.bp()))
            };
            short.bp() <= SAME_LOCUS_SLACK
                && long.reads_through(short)
                && short.inner_site.is_some_and(|s| {
                    (i64::from(s) - straight).abs_diff(i64::from(end))
                        <= u64::from(SAME_LOCUS_SLACK)
                })
        };
        runs_through(self, other) || runs_through(other, self)
    }
}

/// Same strand and both ends within [`SAME_LOCUS_SLACK`], or one shared end and the other one no
/// evidence for a second place ([`ReadEnd::same_locus`]), or each end a few bases past a junction in
/// one of the two only ([`ReadEnd::one_exon`]).
pub(crate) fn same_locus(a: &MateAlignment, b: &MateAlignment) -> bool {
    let near = |x: u32, y: u32| x.abs_diff(y) <= SAME_LOCUS_SLACK;
    let (start, end) = (
        near(a.start_pos(), b.start_pos()),
        near(a.end_pos(), b.end_pos()),
    );
    let unequal = (a.core_edits, a.soft_clipped) != (b.core_edits, b.soft_clipped);
    let one_end = |left| ReadEnd::of(a, left).same_locus(ReadEnd::of(b, left), unequal);
    (a.chrom_id, a.is_rc) == (b.chrom_id, b.is_rc)
        && match (start, end) {
            (true, true) => true,
            (true, false) => one_end(false),
            (false, true) => one_end(true),
            (false, false) => [true, false]
                .into_iter()
                .all(|left| ReadEnd::of(a, left).one_exon(ReadEnd::of(b, left), left)),
        }
}

/// Whether two placements of a read differ at most in the exon that an outermost block of up to
/// [`SHORT_END`] bp lies in, and the two exons are not copies of each other ([`COPY_BP`]). They are
/// two answers to which junction the read crosses, so both stay candidates for
/// [`BestMateTracker::decide_by_mate`], but the read has one locus.
fn differ_in_short_end(chr: &IndexedChrom, a: &MateAlignment, b: &MateAlignment) -> bool {
    let near = |x: u32, y: u32| x.abs_diff(y) <= SAME_LOCUS_SLACK;
    let end_ok = |left: bool, x: u32, y: u32| {
        let (e, f) = (ReadEnd::of(a, left), ReadEnd::of(b, left));
        let next = e.inner_site.zip(f.inner_site);
        near(x, y)
            || (e.bp().max(f.bp()) <= SHORT_END
                && next.is_some_and(|(s, t)| near(s, t))
                && !exon_copies(chr, (e.outer, f.outer), left))
    };
    (a.chrom_id, a.is_rc) == (b.chrom_id, b.is_rc)
        && end_ok(true, a.start_pos(), b.start_pos())
        && end_ok(false, a.end_pos(), b.end_pos())
}

/// Whether the exons that two `left` or right end blocks reach into look alike from the junction on,
/// also where the read has ended.
fn exon_copies(chr: &IndexedChrom, (a, b): (AlignedSpan, AlignedSpan), left: bool) -> bool {
    let base = |s: &AlignedSpan, k: u32| {
        let p = if left {
            s.end.checked_sub(k + 1)?
        } else {
            s.start + k
        };
        chr.ref_seq.get(p as usize).map(u8::to_ascii_uppercase)
    };
    let alike = (0..COPY_BP.0).filter(|&k| base(&a, k).is_some_and(|x| base(&b, k) == Some(x)));
    alike.count() >= COPY_BP.1
}

/// The best placement of a read and up to [`MAX_TIES`] others of the same score.
#[derive(Default)]
pub(crate) struct BestMateTracker {
    pub(crate) best: Option<MateAlignment>,
    tied: [Option<MateAlignment>; MAX_TIES],
}

#[inline]
const fn is_near_best_mate(cand: &MateAlignment, best: &MateAlignment) -> bool {
    cand.edit_distance == best.edit_distance
        && cand.soft_clipped <= best.soft_clipped.saturating_add(4)
}

impl BestMateTracker {
    fn add_tie(&mut self, m: MateAlignment) {
        if let Some(slot) = self.tied.iter_mut().find(|t| t.is_none()) {
            *slot = Some(m);
        }
    }

    /// Add one candidate. Among equal scores the one that is proper with `anchor` is reported, then
    /// the one that explains more of the read: an exact novel junction before a known one with an
    /// insertion or a clip.
    pub(crate) fn observe(
        &mut self,
        mut cand: MateAlignment,
        anchor: Option<&MateAlignment>,
        cfg: &AlignConfig,
    ) {
        cand.nh = cand.nh.max(1);
        let Some(cur) = self.best else {
            self.best = Some(cand);
            return;
        };
        let (cmp, same) = (cmp_mate_quality(&cand, &cur), same_locus(&cand, &cur));
        if cmp.is_lt() {
            self.replace_best(
                cand,
                (!same && is_near_best_mate(&cur, &cand)).then_some(cur),
            );
            return;
        }
        let known = |t: &MateAlignment| same_locus(&cand, t);
        if (cmp.is_gt() && !is_near_best_mate(&cand, &cur))
            || (!same && self.tied.iter().flatten().any(known))
        {
            return;
        }
        let max_intron = cfg.max_intron_len as usize;
        let rank = |m: &MateAlignment| {
            let proper = anchor.is_some_and(|a| a.is_proper_pair_with_max(m, max_intron));
            let unexplained = u16::from(m.core_edits) + m.soft_clipped;
            (proper, core::cmp::Reverse(unexplained))
        };
        let swap = cmp.is_eq() && rank(&cand) > rank(&cur);
        let add = if same { 0 } else { cand.nh };
        let nh = cur.nh.max(1).saturating_add(add);
        let (mut best, tie) = if swap { (cand, cur) } else { (cur, cand) };
        best.nh = nh;
        self.best = Some(best);
        if !same {
            self.add_tie(tie);
        }
    }

    /// `cand` scores better than the best: keep the earlier placements that still tie with it.
    fn replace_best(&mut self, mut cand: MateAlignment, old_best: Option<MateAlignment>) {
        let old = std::mem::take(&mut self.tied);
        let ties = old.into_iter().flatten();
        for t in ties.filter(|t| t.edit_distance <= cand.edit_distance && !same_locus(&cand, t)) {
            self.add_tie(t);
        }
        if let Some(b) = old_best {
            self.add_tie(b);
        }
        cand.nh = self.tied.iter().flatten().fold(1, |n, _| n + 1);
        self.best = Some(cand);
    }

    /// Add the placements of the other strand.
    pub(crate) fn merge(
        &mut self,
        other: &Self,
        anchor: Option<&MateAlignment>,
        cfg: &AlignConfig,
    ) {
        let Some(mut best) = other.best else { return };
        let ties = other.tied.iter().flatten().fold(0, |n, _| n + 1);
        best.nh = best.nh.saturating_sub(ties).max(1); // ties beyond the stored ones stay counted
        self.observe(best, anchor, cfg);
        for mut t in other.tied.iter().flatten().copied() {
            t.nh = 1;
            self.observe(t, anchor, cfg);
        }
    }

    /// Let the uniquely placed other mate decide between equal placements. Those within a fragment's
    /// reach of it, annotated introns not counted, come first, then any proper pair. Of several in
    /// the first group with one, the read takes the one that explains most of it, then the one next
    /// to the mate, and counts them all as loci.
    /// Returns whether a placement within reach was found.
    pub(crate) fn decide_by_mate(
        &mut self,
        chr: &IndexedChrom,
        mate: &MateAlignment,
        cfg: &AlignConfig,
    ) -> bool {
        let Some(best) = self.best else { return false };
        let mate = &without_stubs(mate);
        let level = |m: &MateAlignment| -> u8 {
            let proper = mate.is_proper_pair_with_max(m, cfg.max_intron_len as usize);
            u8::from(proper) + u8::from(proper && in_reach(chr, mate, m))
        };
        let all = || core::iter::once(&best).chain(self.tied.iter().flatten());
        let top = all().map(level).fold(0, u8::max);
        if top == 0 {
            return false;
        }
        let span = |m: &MateAlignment| {
            m.end_pos().max(mate.end_pos()) - m.start_pos().min(mate.start_pos())
        };
        let unexplained = |m: &MateAlignment| u16::from(m.core_edits) + m.soft_clipped;
        let chosen = all()
            .enumerate()
            .filter(|(_, t)| level(t) == top && cmp_mate_quality(t, &best).is_le())
            .min_by_key(|(_, t)| (unexplained(t), span(t), t.start_pos()));
        let Some((at, &(mut m))) = chosen else {
            return false;
        };
        let mut rest = Self::default();
        for (_, &t) in (all().enumerate()).filter(|&(i, t)| i != at && level(t) == top) {
            rest.add_tie(t);
        }
        m.nh = rest.tied.iter().flatten().fold(1, |n, _| n + 1);
        rest.best = Some(m);
        *self = rest;
        top == 2
    }

    /// Loci of the read: its equal placements without those that only put a short end elsewhere.
    pub(crate) fn loci(&self, chroms: &[IndexedChrom]) -> u8 {
        self.best.map_or(0, |b| {
            let chr = chroms.get(usize::from(b.chrom_id));
            let ties = self.tied.iter().flatten();
            let short = ties.filter(|t| chr.is_some_and(|c| differ_in_short_end(c, &b, t)));
            short.fold(b.nh, |n, _| n.saturating_sub(1)).max(1)
        })
    }

    /// The best placement with the number of its loci as `NH`.
    pub(crate) fn finish(&self, chroms: &[IndexedChrom]) -> Option<MateAlignment> {
        let nh = self.loci(chroms);
        self.best.map(|b| MateAlignment { nh, ..b })
    }
}

/// `m` without outermost blocks too short to say which exon they lie in ([`MIN_KNOWN_OVERHANG`]).
fn without_stubs(m: &MateAlignment) -> MateAlignment {
    let (mut out, stub) = (*m, |m: &MateAlignment, left| {
        m.span_cnt > 1 && (ReadEnd::of(m, left).bp() as usize) < MIN_KNOWN_OVERHANG
    });
    if stub(&out, false) {
        out.span_cnt -= 1;
    }
    if stub(&out, true) {
        out.spans.rotate_left(1);
        out.span_cnt -= 1;
    }
    out
}

/// Whether the unsequenced gap between `mate` and the placement `m` of a proper pair is at most
/// [`MATE_RESCUE_WINDOW`] without the annotated introns in it, and the forward one does not end
/// beyond the reverse one. A few bases of `mate` past a junction may lie on the wrong side of it;
/// those of `m` are what is being judged.
fn in_reach(chr: &IndexedChrom, mate: &MateAlignment, m: &MateAlignment) -> bool {
    let (fwd, rev) = if mate.is_rc { (m, mate) } else { (mate, m) };
    if fwd.end_pos() > rev.end_pos().saturating_add(SAME_LOCUS_SLACK) {
        return false;
    }
    let left = mate.is_rc; // the end of `mate` that faces `m`
    let e = ReadEnd::of(mate, left);
    let site = (e.inner_site).filter(|_| e.bp() <= SAME_LOCUS_SLACK);
    let (from, to) = if left {
        (m.end_pos(), site.unwrap_or(e.outer.start))
    } else {
        (site.unwrap_or(e.outer.end), m.start_pos())
    };
    let gap = (
        from.saturating_sub(SAME_LOCUS_SLACK),
        to.saturating_add(SAME_LOCUS_SLACK),
    );
    to.saturating_sub(from) <= MATE_RESCUE_WINDOW
        || cdna_gap_within(&chr.annotated_donors, gap, MATE_RESCUE_WINDOW)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    use crate::realign::RealignTier;
    use crate::splicing::{CandidateJunction, SpliceStrand};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// A placement with these blocks, an alignment score of 1 and `core_edits`.
    fn mate(blocks: &[(u32, u32)], core_edits: u8, is_rc: bool) -> MateAlignment {
        let meta = (0, is_rc, RealignTier::Tier0HammingVcf);
        let first = AlignedSpan::new(blocks[0].0, blocks[0].1, 0);
        let mut m = MateAlignment::single_span(meta, (1, core_edits, 0, 0), (0, 100), first);
        m.span_cnt = u8::try_from(blocks.len()).unwrap();
        m.junc_cnt = m.span_cnt - 1;
        for (i, &(s, e)) in blocks.iter().enumerate() {
            m.spans[i] = AlignedSpan::new(s, e, 0);
            if i > 0 {
                let donor = blocks[i - 1].1;
                m.junctions[i - 1] = CandidateJunction::new(donor, s, 3, 3, SpliceStrand::Forward);
            }
        }
        m
    }

    fn observe_all(cands: &[MateAlignment], anchor: Option<&MateAlignment>) -> MateAlignment {
        let mut t = BestMateTracker::default();
        for &c in cands {
            t.observe(c, anchor, &AlignConfig::default());
        }
        t.best.unwrap()
    }

    /// `9M586N141M` with `NM 0` and `3M125N1M6I140M` with `NM 6` score the same: the exact one is
    /// reported, in either order, as one locus.
    #[test]
    fn exact_novel_junction_beats_a_known_one_with_an_insertion() {
        let novel = mate(&[(1_000, 1_009), (1_595, 1_686)], 0, false);
        let stub = mate(&[(1_461, 1_464), (1_589, 1_686)], 6, false);
        for cands in [[novel, stub], [stub, novel]] {
            let best = observe_all(&cands, None);
            assert_eq!(
                (best.start_pos(), best.core_edits, best.nh),
                (1_000, 0, 1),
                "{cands:?}"
            );
        }
    }

    /// `8M1640N92M` at a novel skip and `2S6M390N92M` at the known junction score the same: the read
    /// is not a copy of the one that has to clip it.
    #[test]
    fn exact_novel_junction_beats_a_known_one_with_a_clip() {
        let novel = mate(&[(9_452, 9_460), (11_100, 11_192)], 0, false);
        let mut known = mate(&[(10_704, 10_710), (11_100, 11_192)], 0, false);
        (known.r_start, known.soft_clipped) = (2, 2);
        for cands in [[novel, known], [known, novel]] {
            let best = observe_all(&cands, None);
            assert_eq!((best.start_pos(), best.nh), (9_452, 1), "{cands:?}");
        }
    }

    #[test]
    fn equal_placements_are_two_loci_and_the_proper_one_is_reported() {
        let near = mate(&[(9_114, 9_121), (12_001, 12_094)], 0, true);
        let far = mate(&[(7_114, 7_121), (12_001, 12_094)], 0, true);
        let anchor = mate(&[(9_022, 9_121), (12_001, 12_002)], 0, false);
        for cands in [[near, far], [far, near]] {
            let best = observe_all(&cands, Some(&anchor));
            assert_eq!((best.start_pos(), best.nh), (9_114, 2));
        }
    }

    /// Reading a few bases past a junction or into the intron is one locus at either read end; two
    /// exons are two. Both ends may differ by up to [`SAME_LOCUS_SLACK`], as next to an indel.
    #[test]
    fn same_locus_at_either_end() {
        let one = |blocks: &[(u32, u32)]| mate(blocks, 0, false);
        let (left, right) = (one(&[(5_000, 5_100)]), one(&[(8_000, 8_100)]));
        for bp in [3, 10, 16, 17] {
            let past_donor = one(&[(5_000, 5_100 - bp), (8_000, 8_000 + bp)]);
            let past_acceptor = one(&[(5_100 - bp, 5_100), (8_000 + bp, 8_100)]);
            assert_eq!(
                same_locus(&left, &past_donor),
                bp <= 16,
                "right end, {bp} bp"
            );
            assert_eq!(
                same_locus(&right, &past_acceptor),
                bp <= 16,
                "left end, {bp} bp"
            );
            let other_donor = one(&[(4_000, 4_000 + bp), (8_000 + bp, 8_100)]);
            let other_acceptor = one(&[(5_000, 5_100 - bp), (9_000, 9_000 + bp)]);
            assert!(
                !same_locus(&past_donor, &other_acceptor),
                "right end, {bp} bp"
            );
            assert!(
                !same_locus(&past_acceptor, &other_donor),
                "left end, {bp} bp"
            );
            // Past a junction at both ends, and the same with the bases at one end in another exon.
            let mid = one(&[(5_000, 5_100)]);
            let across = |l, r| one(&[(l, l + bp), (5_000 + bp, 5_100 - bp), (r, r + bp)]);
            let both = across(4_000, 8_000);
            assert_eq!(same_locus(&mid, &both), bp <= 16, "both ends, {bp} bp");
            assert_eq!(same_locus(&both, &mid), bp <= 16, "both ends, {bp} bp");
            assert!(
                !same_locus(&both, &across(3_000, 9_000)),
                "both ends, {bp} bp"
            );
            let repeat = one(&[(5_040, 5_140)]);
            assert!(!same_locus(&repeat, &both), "both ends, {bp} bp");
            let shifted = one(&[(5_000 + bp, 5_100 + bp)]);
            assert_eq!(same_locus(&left, &shifted), bp <= 16, "shifted by {bp} bp");
        }
    }

    /// Placements that differ only in the exon of a 5 bp end stay apart for the mate to choose from,
    /// but count as one locus; a longer end, a tie elsewhere, or a copy of the exon counts.
    #[test]
    fn short_ends_do_not_count_as_loci() {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let mut seq: Vec<u8> = (0..16_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        let copy = seq[8_000..8_030].to_ascii_lowercase();
        seq[10_000..10_030].copy_from_slice(&copy);
        let name = "c".into();
        let chroms = VariantSplicedIndex::build(&[IndexContig { name, seq }], &[], &[]).chroms;
        let end = |bp: u32, a: u32| {
            let body = (5_000 + bp, 5_100);
            mate(&[body, (a, a + bp)], 0, false)
        };
        let elsewhere = mate(&[(15_000, 15_100)], 0, false);
        for (bp, other, others, loci) in [
            (5, 9_000, 0, 1),
            (6, 9_000, 0, 2),
            (5, 9_000, 1, 2),
            (6, 9_000, 1, 3),
            (3, 10_000, 0, 2),
            (5, 10_000, 0, 2),
        ] {
            let mut t = BestMateTracker::default();
            let ties = [end(bp, 8_000), end(bp, other), elsewhere];
            for &c in &ties[..2 + others] {
                t.observe(c, None, &AlignConfig::default());
            }
            let nh = t.best.unwrap().nh;
            assert_eq!(usize::from(nh), 2 + others);
            let got = (t.loci(&chroms), t.finish(&chroms).unwrap().nh);
            assert_eq!(got, (loci, loci), "{bp} bp, {other}");
        }
    }
}
