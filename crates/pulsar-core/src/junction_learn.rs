//! Sample-learned novel junctions for short-overhang rescue (clean-room, from the published idea of
//! re-using junctions found in other reads: STAR two-pass, HISAT2 splice-site reuse).
//!
//! A de novo junction needs a long overhang (`>= 12` bp off-reference motifs, a 16 kb scan), so a
//! read crossing it with `5..12` bp soft-clips or aligns through into the intron. Once enough
//! fragments of the sample support a novel junction, it joins a per-chromosome `learned` table
//! that the overhang rescue scans exactly like the GTF table. Tables change only between FASTQ
//! chunks, so output is identical for every thread count; learned junctions stay "novel" for
//! every report because the GTF tables are never touched.

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::aligner_rescue::OverhangHit;
use crate::splicing::{CandidateJunction, SpliceStrand};

/// `(site, partner, strand)`: `(donor, acceptor, ..)` in donor tables, `(acceptor, donor, ..)` in acceptor tables.
pub(crate) type Site = (u32, u32, SpliceStrand);

/// Distinct uniquely mapped fragments a novel junction needs before it is learned (default).
pub const MIN_LEARN_FRAGMENTS: u16 = 3;
/// Opt-in single-fragment learning (`--learn-single-fragment`): one long-anchored read suffices for
/// a canonical motif, as STAR's two-pass inserts every canonical junction seen in one unique read
/// (H13b hidden junctions are mostly covered by 1-2 fragments). Off by default: it also learns
/// paralog reads (H7b HLA/CFH), see `results/H13b_denovo.md`.
const SINGLE_FRAGMENT: [u16; 2] = [1, MIN_LEARN_FRAGMENTS];
/// With single-fragment learning a longer intron needs more fragments: one more beyond each of
/// these lengths (STAR's 1/2/3-read gap limits), so a paralog read split across a long false intron
/// is not learned alone.
const LEARN_INTRON_TIERS: [u32; 3] = [50_000, 100_000, 200_000];

/// Fragments a novel junction needs before it is learned.
fn learn_need(j: &CandidateJunction, single_fragment: bool) -> u16 {
    if !single_fragment {
        return MIN_LEARN_FRAGMENTS;
    }
    let intron = j.acceptor_pos.saturating_sub(j.donor_pos);
    let tier = 1 + LEARN_INTRON_TIERS.iter().filter(|&&t| intron > t).count();
    let base = SINGLE_FRAGMENT[usize::from(j.strand == SpliceStrand::NonCanonical)];
    base.max(u16::try_from(tier).unwrap_or(u16::MAX))
}

/// At least one supporting fragment must anchor this many bases on both sides.
pub const MIN_LEARN_ANCHOR: u16 = 12;

/// `(canonical, non-canonical)` gap penalty of a read using a learned junction. Learning removes
/// only the search, not the per-read evidence: a 3-bp insertion next to a repeat copy must not be
/// pulled onto a learned repeat "junction" (H7b chr14:90266086-90273385) for free.
pub const LEARNED_PENALTY: [u8; 2] = [1, 2];

/// `(entry, learned)` with `site` in `[lo, hi]` from the GTF table, then the learned table (each sorted).
pub(crate) fn sites_in<'a>(
    gtf: &'a [Site],
    learned: &'a [Site],
    lo: u32,
    hi: u32,
) -> impl Iterator<Item = (Site, bool)> + 'a {
    let window = move |t: &'a [Site], is_learned: bool| {
        let i = t.partition_point(|s| s.0 < lo);
        t[i..]
            .iter()
            .take_while(move |s| s.0 <= hi)
            .map(move |&s| (s, is_learned))
    };
    window(gtf, false).chain(window(learned, true))
}

/// Charge a rescue hit on a learned junction its gap penalty; non-canonical ones need an exact overhang.
/// An exact overhang shorter than `min_a` (already vetted by [`short_overhang_ok`]) pays one less, so
/// it beats the 1-point soft clip it replaces (STAR instead adds a bonus for inserted junctions).
pub(crate) fn learned_cost(
    mut hit: OverhangHit,
    learned: bool,
    min_a: usize,
) -> Option<OverhangHit> {
    if !learned {
        return Some(hit);
    }
    let short = hit.r_outer.abs_diff(hit.r_inner) < min_a;
    let pen = learned_penalty(true, hit.junc.2, hit.edits)? - u8::from(short);
    hit.penalty = hit.penalty.saturating_add(pen); // keeps a chained 2nd junction's cost
    Some(hit)
}

/// Gap penalty of a junction (0 unless `learned`) with an overhang of `edits`; `None` for a learned
/// non-canonical one whose overhang is inexact. Also charged on the 2nd junction of a chained overhang.
pub(crate) fn learned_penalty(learned: bool, strand: SpliceStrand, edits: u8) -> Option<u8> {
    let nc = strand == SpliceStrand::NonCanonical;
    if learned {
        (!nc || edits == 0).then_some(LEARNED_PENALTY[usize::from(nc)])
    } else {
        Some(0)
    }
}

/// Shortest overhang a known (annotated or learned) junction accepts; below the de novo/anchor
/// floor (`min_splice_anchor`, 5) only under `short_overhang_ok` (STAR's `alignSJDBoverhangMin` idea).
pub const MIN_KNOWN_OVERHANG: usize = 3;

/// A known-site overhang shorter than `min_a` must reach the read end exactly, and the unspliced
/// continuation must mismatch it, so a read ending in the intron with a chance 3-4 bp exon match
/// (1 in 64-256) is not split. One mismatch suffices: an exon ending `AG` before an intron ending
/// `AG` (the splice consensus) already matches 2 of 4 bases (H7b `CASE_03:R8003915`).
pub(crate) fn short_overhang_ok(
    hit: &OverhangHit,
    read_end: usize,
    unspliced_mismatches: usize,
    min_a: usize,
) -> bool {
    hit.r_outer.abs_diff(hit.r_inner) >= min_a
        || (hit.edits == 0
            && hit.chain.is_none()
            && hit.r_outer == read_end
            && unspliced_mismatches >= 1)
}

type JuncKey = (u8, u32, u32, SpliceStrand);

/// Running per-junction support; `count == u16::MAX` marks an already learned junction.
#[derive(Debug, Default)]
pub struct JunctionLearner {
    support: FxHashMap<JuncKey, (u16, u16)>,
    single_fragment: bool,
}

impl JunctionLearner {
    /// A learner; `single_fragment` learns canonical junctions from one fragment (opt-in).
    #[must_use]
    pub fn new(single_fragment: bool) -> Self {
        Self {
            single_fragment,
            ..Self::default()
        }
    }

    /// Count the novel junctions of one aligned chunk and add newly qualifying ones to `chroms`.
    /// Returns how many junctions were learned from this chunk.
    pub fn learn_chunk(
        &mut self,
        chroms: &mut [IndexedChrom],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    ) -> usize {
        let mut fresh: Vec<JuncKey> = Vec::new();
        let mut seen: Vec<JuncKey> = Vec::with_capacity(8);
        for (m1, m2) in mates {
            seen.clear();
            for m in [m1, m2].into_iter().flatten().filter(|m| m.nh == 1) {
                let Some(chr) = chroms.get(usize::from(m.chrom_id)) else {
                    continue;
                };
                for j in &m.junctions[..usize::from(m.junc_cnt)] {
                    let key = (m.chrom_id, j.donor_pos, j.acceptor_pos, j.strand);
                    if is_annotated(chr, key) || seen.contains(&key) {
                        continue;
                    }
                    seen.push(key);
                    let e = self.support.entry(key).or_insert((0, 0));
                    if e.0 == u16::MAX {
                        continue;
                    }
                    e.0 += 1;
                    e.1 = e.1.max(j.left_anchor.min(j.right_anchor));
                    if e.0 >= learn_need(j, self.single_fragment) && e.1 >= MIN_LEARN_ANCHOR {
                        e.0 = u16::MAX;
                        fresh.push(key);
                    }
                }
            }
        }
        insert_learned(chroms, &mut fresh);
        fresh.len()
    }
}

fn is_annotated(chr: &IndexedChrom, (_, d, a, _): JuncKey) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < d);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == d)
        .any(|s| s.1 == a)
}

/// Every junction of `m` is annotated or learned (no de novo junction).
pub(crate) fn all_junctions_known(chr: &IndexedChrom, m: &MateAlignment) -> bool {
    m.junctions_slice().iter().all(|j| {
        let key = (m.chrom_id, j.donor_pos, j.acceptor_pos, j.strand);
        is_annotated(chr, key)
            || chr
                .learned_donors
                .binary_search(&(key.1, key.2, key.3))
                .is_ok()
    })
}

/// Whether a mate's junction enters the splice tables: a multi-mapped read never supports a novel
/// junction (STAR/FRASER count unique reads), else paralog copies become recurrent novel junctions
/// (H7b NBPF, HLA, 10q11 once annotated sites can pair).
pub(crate) fn supports_junction(
    chroms: &[IndexedChrom],
    m: &MateAlignment,
    jn: &CandidateJunction,
) -> bool {
    let key = (m.chrom_id, jn.donor_pos, jn.acceptor_pos, jn.strand);
    m.nh <= 1
        || chroms
            .get(usize::from(m.chrom_id))
            .is_some_and(|c| is_annotated(c, key))
}

fn insert_learned(chroms: &mut [IndexedChrom], fresh: &mut [JuncKey]) {
    fresh.sort_unstable();
    for &(c, d, a, s) in fresh.iter() {
        if let Some(chr) = chroms.get_mut(usize::from(c)) {
            chr.learned_donors.push((d, a, s));
            chr.learned_acceptors.push((a, d, s));
        }
    }
    let mut touched: Vec<u8> = fresh.iter().map(|k| k.0).collect();
    touched.dedup();
    for c in touched {
        if let Some(chr) = chroms.get_mut(usize::from(c)) {
            chr.learned_donors.sort_unstable();
            chr.learned_acceptors.sort_unstable();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::realign::RealignTier;
    use crate::splicing::CandidateJunction;

    fn mate(d: u32, a: u32, anchors: (u16, u16)) -> MateAlignment {
        mate_st(d, a, anchors, SpliceStrand::NonCanonical)
    }

    fn mate_st(d: u32, a: u32, anchors: (u16, u16), st: SpliceStrand) -> MateAlignment {
        let mut junctions = MateAlignment::empty_juncs();
        junctions[0] = CandidateJunction::new(d, a, anchors.0, anchors.1, st);
        MateAlignment {
            chrom_id: 0,
            is_rc: false,
            nh: 1,
            edit_distance: 0,
            core_edits: 0,
            alt_matches: 0,
            hp: 0,
            ps: 0,
            soft_clipped: 0,
            concordant: None,
            r_start: 0,
            r_end: 0,
            indel_r_pos: 0,
            indel_delta: 0,
            tier: RealignTier::Tier0HammingVcf,
            span_cnt: 0,
            spans: MateAlignment::empty_spans(),
            junc_cnt: 1,
            junctions,
        }
    }

    fn chroms() -> Vec<IndexedChrom> {
        vec![IndexedChrom {
            annotated_donors: vec![(100, 900, SpliceStrand::Forward)],
            annotated_acceptors: vec![(900, 100, SpliceStrand::Forward)],
            ..IndexedChrom::default()
        }]
    }

    #[test]
    fn multi_mapped_reads_support_only_annotated_junctions() {
        let idx = chroms();
        let (novel, ann) = (mate(300, 700, (60, 40)), mate(100, 900, (60, 40)));
        let multi = |mut m: MateAlignment| {
            m.nh = 6;
            m
        };
        assert!(supports_junction(&idx, &novel, &novel.junctions[0]));
        assert!(!supports_junction(&idx, &multi(novel), &novel.junctions[0]));
        assert!(supports_junction(&idx, &multi(ann), &ann.junctions[0]));
    }

    #[test]
    fn rescue_rule_accepts_only_annotated_or_learned_junctions() {
        let mut idx = chroms();
        let novel = mate(300, 700, (60, 40));
        assert!(all_junctions_known(&idx[0], &mate(100, 900, (60, 40))));
        assert!(!all_junctions_known(&idx[0], &novel), "de novo junction");
        let mut unspliced = novel;
        unspliced.junc_cnt = 0;
        assert!(all_junctions_known(&idx[0], &unspliced));
        let mut l = JunctionLearner::default();
        assert_eq!(l.learn_chunk(&mut idx, &[(Some(novel), None); 3]), 1);
        assert!(all_junctions_known(&idx[0], &novel), "learned");
    }

    #[test]
    fn learns_only_well_supported_novel_junctions() {
        let mut idx = chroms();
        let mut l = JunctionLearner::default();
        let short = (Some(mate(300, 700, (60, 8))), None);
        let long = (Some(mate(300, 700, (60, 40))), None);
        let annotated = (Some(mate(100, 900, (60, 40))), None);
        // Both mates of one fragment count once.
        let both = (Some(mate(300, 700, (60, 8))), Some(mate(300, 700, (8, 60))));
        assert_eq!(
            l.learn_chunk(&mut idx, &[short, both, annotated, annotated]),
            0
        );
        assert_eq!(idx[0].learned_donors.len(), 0);
        assert_eq!(l.learn_chunk(&mut idx, &[long]), 1);
        assert_eq!(
            idx[0].learned_donors,
            vec![(300, 700, SpliceStrand::NonCanonical)]
        );
        assert_eq!(
            idx[0].learned_acceptors,
            vec![(700, 300, SpliceStrand::NonCanonical)]
        );
        assert_eq!(
            l.learn_chunk(&mut idx, &[long, long, long]),
            0,
            "learned once"
        );
        let gtf = &idx[0].annotated_donors;
        let got: Vec<(Site, bool)> = sites_in(gtf, &idx[0].learned_donors, 90, 310).collect();
        assert_eq!(got.iter().map(|g| g.1).collect::<Vec<_>>(), [false, true]);
        assert_eq!(sites_in(gtf, &idx[0].learned_donors, 101, 299).count(), 0);
    }

    #[test]
    fn one_long_anchored_read_learns_a_canonical_junction() {
        let mut idx = chroms();
        let fwd = SpliceStrand::Forward;
        let mut off = JunctionLearner::default();
        let one = (Some(mate_st(300, 700, (40, 36), fwd)), None);
        assert_eq!(off.learn_chunk(&mut idx, &[one]), 0, "default: 3 fragments");
        let mut l = JunctionLearner::new(true);
        let short = (Some(mate_st(300, 700, (60, 8), fwd)), None);
        assert_eq!(l.learn_chunk(&mut idx, &[short]), 0, "anchor < 12");
        let long = (Some(mate_st(300, 700, (40, 36), fwd)), None);
        assert_eq!(l.learn_chunk(&mut idx, &[long]), 1);
        assert_eq!(idx[0].learned_donors, vec![(300, 700, fwd)]);
        let far = |anchors| (Some(mate_st(1_000, 120_000, anchors, fwd)), None);
        let both = [far((60, 40)), far((50, 50))];
        assert_eq!(
            l.learn_chunk(&mut idx, &both),
            0,
            "119 kb intron: 3 fragments"
        );
        assert_eq!(l.learn_chunk(&mut idx, &[far((40, 60))]), 1);
    }

    #[test]
    fn learned_hits_pay_a_gap_penalty_and_noncanonical_ones_need_an_exact_overhang() {
        let hit = |strand, edits| OverhangHit {
            r_inner: 0,
            r_outer: 8,
            junc: (300, 700, strand),
            span: crate::splicing::AlignedSpan::new(700, 708, 8),
            chain: None,
            edits,
            alt_matches: 0,
            penalty: 0,
        };
        let nc = SpliceStrand::NonCanonical;
        assert_eq!(
            learned_cost(hit(nc, 1), false, 5).map(|h| h.penalty),
            Some(0)
        );
        assert!(learned_cost(hit(nc, 1), true, 5).is_none());
        assert_eq!(
            learned_cost(hit(nc, 0), true, 5).map(|h| h.penalty),
            Some(LEARNED_PENALTY[1])
        );
        // Chained 2nd junctions share this rule: canonical learned pays 1, annotated 0.
        assert_eq!(
            learned_penalty(true, SpliceStrand::Forward, 1),
            Some(LEARNED_PENALTY[0])
        );
        assert_eq!(learned_penalty(false, nc, 3), Some(0));
        let fwd = learned_cost(hit(SpliceStrand::Forward, 1), true, 5);
        assert_eq!(fwd.map(|h| h.penalty), Some(LEARNED_PENALTY[0]));
        let short = OverhangHit {
            r_outer: 4,
            ..hit(SpliceStrand::Forward, 0)
        };
        let short = learned_cost(short, true, 5).map(|h| h.penalty);
        assert_eq!(
            short,
            Some(LEARNED_PENALTY[0] - 1),
            "a short exact overhang beats a clip"
        );
    }
}
