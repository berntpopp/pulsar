//! Sample-learned novel junctions for short-overhang rescue (clean-room, from the published idea of
//! re-using junctions found in other reads: STAR two-pass, HISAT2 splice-site reuse).
//!
//! A de novo junction needs a long overhang (`>= 12` bp off-reference motifs, a 16 kb scan), so a
//! read crossing it with `5..12` bp soft-clips or aligns through into the intron. Once enough
//! fragments of the sample support a novel junction, it joins a per-chromosome `learned` table
//! that the overhang rescue scans exactly like the GTF table. Tables change only between FASTQ
//! chunks, so output is identical for every thread count; learned junctions stay "novel" for
//! every report because the GTF tables are never touched.

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::aligner_rescue::OverhangHit;
use crate::splicing::{
    CandidateJunction, Fraser2JaccardRow, PackedJunctionKey, SpliceStrand, intron_jaccard_denom,
};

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

/// Maximum multi-mapping multiplicity (`NH`) for retaining a clean canonical novel junction in
/// paralogous genes (e.g. `SMN1`/`SMN2`, `PMS2`/`PMS2CL`, `STRC`/`pSTRC`, `PKD1` family) while
/// rejecting high-copy interspersed repeats (`NBPF`/Alu/LINE).
pub const MAX_PARALOG_NOVEL_NH: u8 = 8;

/// Maximum intron length for retaining an `NH > 1` novel junction (blocks long inter-paralog
/// tandem-copy false splices in segmental duplications like `NBPF`/`10q11`).
const MAX_PARALOG_NOVEL_INTRON: u32 = 100_000;

fn has_annotated_site(chr: &IndexedChrom, d: u32, a: u32) -> bool {
    chr.annotated_donors
        .binary_search_by_key(&d, |s| s.0)
        .is_ok()
        || chr
            .annotated_acceptors
            .binary_search_by_key(&a, |s| s.0)
            .is_ok()
}

/// Paralog-consistent novel junction (`#408`): canonical motif, bounded multiplicity, exact
/// unclipped alignment, strong anchors (`>= MIN_LEARN_ANCHOR`), bounded intron, non-discordant
/// pair, and at least one annotated splice site. Counted with `ambiguous = true` so genuine
/// `SMN1`/`SMN2` novel exon skips and cryptic sites enter FRASER denominators while diverged or
/// high-copy multimappers stay excluded.
fn is_paralog_novel(chr: &IndexedChrom, m: &MateAlignment, jn: &CandidateJunction) -> bool {
    let canonical = matches!(jn.strand, SpliceStrand::Forward | SpliceStrand::Reverse);
    let intron = jn.acceptor_pos.saturating_sub(jn.donor_pos);
    canonical
        && m.nh <= MAX_PARALOG_NOVEL_NH
        && m.core_edits == 0
        && m.soft_clipped == 0
        && m.indel_delta == 0
        && m.concordant != Some(false)
        && jn.left_anchor.min(jn.right_anchor) >= MIN_LEARN_ANCHOR
        && intron > 0
        && intron <= MAX_PARALOG_NOVEL_INTRON
        && has_annotated_site(chr, jn.donor_pos, jn.acceptor_pos)
}

/// Whether a mate's junction enters the splice tables: unique reads always do; multi-mapped reads
/// enter for annotated junctions and clean paralog-consistent novel junctions (`#408`, marked
/// `ambiguous = true`), while noisy/diverged/high-copy multimappers stay excluded.
pub(crate) fn supports_junction(
    chroms: &[IndexedChrom],
    m: &MateAlignment,
    jn: &CandidateJunction,
) -> bool {
    if m.nh <= 1 {
        return true;
    }
    let key = (m.chrom_id, jn.donor_pos, jn.acceptor_pos, jn.strand);
    chroms
        .get(usize::from(m.chrom_id))
        .is_some_and(|c| is_annotated(c, key) || is_paralog_novel(c, m, jn))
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

const PARALOG_FLANK_BP: usize = 24;

/// Pack `<= 32` ACGT bases into `(forward, revcomp)` 2-bit integers, returning `None` on non-ACGT.
fn pack_flank_fwd_rc(bases: &[u8]) -> Option<(u64, u64)> {
    let (mut fwd, mut rc) = (0u64, 0u64);
    for (i, &b) in bases.iter().enumerate() {
        let code = match b | 0x20 {
            b'a' => 0u64,
            b'c' => 1,
            b'g' => 2,
            b't' => 3,
            _ => return None,
        };
        fwd = (fwd << 2) | code;
        rc |= (3 - code) << (2 * i);
    }
    Some((fwd, rc))
}

/// Strand-invariant `±24 bp` exon-junction flank signature for reference-guided paralog matching.
fn paralog_flank_sig(chroms: &[IndexedChrom], k: PackedJunctionKey) -> Option<(u64, u64)> {
    let seq = &chroms.get(usize::from(k.chrom_id()))?.ref_seq;
    let (d, a) = (k.donor_pos() as usize, k.acceptor_pos() as usize);
    let (lf, lr) = pack_flank_fwd_rc(seq.get(d.checked_sub(PARALOG_FLANK_BP)?..d)?)?;
    let (rf, rr) = pack_flank_fwd_rc(seq.get(a..a.checked_add(PARALOG_FLANK_BP)?)?)?;
    Some((lf, rf).min((rr, lr)))
}

/// Post-alignment zero-hot-loop paralog partner pooling (`#408`): probes only junctions with
/// `2 * ambiguous >= split`, finds sequence-identical (`±24 bp` exon-flank) paralog partners, and
/// pools groups whose aggregate `2 * ambiguous >= split` onto the deterministic minimum key with
/// deduplicated `(chrom, donor)` / `(chrom, acceptor)` denominators. Junctions below `50%`
/// ambiguity (e.g. `SMN1` Exon 7 `I6`/`I7` separated by `c.840C>T`) remain unmerged.
pub(crate) fn pool_paralog_rows(
    chroms: &[IndexedChrom],
    rows: &mut Vec<Fraser2JaccardRow>,
    pseudocount: f64,
) {
    let is_ambig = |r: &Fraser2JaccardRow| {
        r.split_count > 0 && u64::from(r.ambiguous_split) * 2 >= u64::from(r.split_count)
    };
    let mut sigs: FxHashMap<(u64, u64), Vec<usize>> = FxHashMap::default();
    for (i, r) in rows.iter().enumerate().filter(|(_, r)| is_ambig(r)) {
        if let Some(sig) = paralog_flank_sig(chroms, r.key) {
            sigs.entry(sig).or_default().push(i);
        }
    }
    if sigs.is_empty() {
        return;
    }
    for (i, r) in rows.iter().enumerate().filter(|(_, r)| !is_ambig(r)) {
        if let Some(sig) = paralog_flank_sig(chroms, r.key)
            && let Some(grp) = sigs.get_mut(&sig)
        {
            grp.push(i);
        }
    }
    let mut groups: Vec<Vec<usize>> = sigs
        .into_values()
        .filter(|g| g.len() >= 2)
        .filter(|g| {
            let (sp, am, am_mem_sp) = g.iter().fold((0u64, 0u64, 0u64), |(s, a, ms), &i| {
                let r = &rows[i];
                let rs = u64::from(r.split_count);
                (
                    s + rs,
                    a + u64::from(r.ambiguous_split),
                    ms + if is_ambig(r) { rs } else { 0 },
                )
            });
            sp > 0 && (am * 2 >= sp || am_mem_sp * 2 >= sp)
        })
        .collect();
    if groups.is_empty() {
        return;
    }
    for g in &mut groups {
        g.sort_unstable();
    }
    groups.sort_unstable_by_key(|g| g[0]);
    apply_pooled_groups(rows, &groups, pseudocount);
}

fn apply_pooled_groups(rows: &mut Vec<Fraser2JaccardRow>, groups: &[Vec<usize>], pseudocount: f64) {
    let mut removed = vec![false; rows.len()];
    let (mut abs_d, mut abs_a) = (BTreeMap::new(), BTreeMap::new());
    for g in groups {
        let (canon_idx, canon_key) = (g[0], rows[g[0]].key);
        let (mut seen_d, mut seen_a) = (
            BTreeMap::<(u8, u32), u32>::new(),
            BTreeMap::<(u8, u32), u32>::new(),
        );
        let (mut split, mut ambig, mut h1, mut h2) = (0u32, 0u32, 0u32, 0u32);
        for &idx in g {
            let r = rows[idx];
            (split, ambig) = (
                split.saturating_add(r.split_count),
                ambig.saturating_add(r.ambiguous_split),
            );
            (h1, h2) = (
                h1.saturating_add(r.h1_alt_count),
                h2.saturating_add(r.h2_ref_count),
            );
            let (ds, as_) = (
                (r.key.chrom_id(), r.key.donor_pos()),
                (r.key.chrom_id(), r.key.acceptor_pos()),
            );
            seen_d
                .entry(ds)
                .and_modify(|v| *v = (*v).max(r.unsplit_donor))
                .or_insert(r.unsplit_donor);
            seen_a
                .entry(as_)
                .and_modify(|v| *v = (*v).max(r.unsplit_acceptor))
                .or_insert(r.unsplit_acceptor);
            if idx != canon_idx {
                removed[idx] = true;
                if ds != (canon_key.chrom_id(), canon_key.donor_pos()) {
                    abs_d.insert(ds, canon_key);
                }
                if as_ != (canon_key.chrom_id(), canon_key.acceptor_pos()) {
                    abs_a.insert(as_, canon_key);
                }
            }
        }
        let dst = &mut rows[canon_idx];
        (
            dst.split_count,
            dst.ambiguous_split,
            dst.h1_alt_count,
            dst.h2_ref_count,
        ) = (split, ambig.min(split), h1, h2);
        dst.unsplit_donor = seen_d.values().fold(0u32, |a, &v| a.saturating_add(v));
        dst.unsplit_acceptor = seen_a.values().fold(0u32, |a, &v| a.saturating_add(v));
    }
    let mut keep = removed.into_iter();
    rows.retain(|_| !keep.next().unwrap_or(false));
    recompute_pooled_sums(rows, &abs_d, &abs_a, pseudocount);
}

fn recompute_pooled_sums(
    rows: &mut [Fraser2JaccardRow],
    abs_d: &BTreeMap<(u8, u32), PackedJunctionKey>,
    abs_a: &BTreeMap<(u8, u32), PackedJunctionKey>,
    pseudocount: f64,
) {
    let (mut donors, mut acceptors) = (
        BTreeMap::<(u8, u32), u32>::new(),
        BTreeMap::<(u8, u32), u32>::new(),
    );
    let (mut extra_d, mut extra_a) = (
        BTreeMap::<PackedJunctionKey, u32>::new(),
        BTreeMap::<PackedJunctionKey, u32>::new(),
    );
    for r in rows.iter() {
        let (ds, as_) = (
            (r.key.chrom_id(), r.key.donor_pos()),
            (r.key.chrom_id(), r.key.acceptor_pos()),
        );
        *donors.entry(ds).or_default() = donors
            .get(&ds)
            .copied()
            .unwrap_or(0)
            .saturating_add(r.split_count);
        *acceptors.entry(as_).or_default() = acceptors
            .get(&as_)
            .copied()
            .unwrap_or(0)
            .saturating_add(r.split_count);
        if let Some(&c) = abs_d.get(&ds) {
            *extra_d.entry(c).or_default() = extra_d
                .get(&c)
                .copied()
                .unwrap_or(0)
                .saturating_add(r.split_count);
        }
        if let Some(&c) = abs_a.get(&as_) {
            *extra_a.entry(c).or_default() = extra_a
                .get(&c)
                .copied()
                .unwrap_or(0)
                .saturating_add(r.split_count);
        }
    }
    for r in rows.iter_mut() {
        let c = r.key.chrom_id();
        r.donor_split_sum = donors
            .get(&(c, r.key.donor_pos()))
            .copied()
            .unwrap_or(0)
            .saturating_add(extra_d.get(&r.key).copied().unwrap_or(0));
        r.acceptor_split_sum = acceptors
            .get(&(c, r.key.acceptor_pos()))
            .copied()
            .unwrap_or(0)
            .saturating_add(extra_a.get(&r.key).copied().unwrap_or(0));
        let d = intron_jaccard_denom(r);
        r.jaccard = if d > 0 {
            (f64::from(r.split_count) + pseudocount) / (f64::from(d) + 2.0 * pseudocount)
        } else {
            0.0
        };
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
    fn multi_mapped_reads_support_annotated_and_clean_paralog_novel_junctions() {
        let idx = chroms();
        let (novel_nc, ann) = (mate(300, 700, (60, 40)), mate(100, 900, (60, 40)));
        let with_nh = |mut m: MateAlignment, nh: u8| {
            m.nh = nh;
            m
        };
        assert!(supports_junction(&idx, &novel_nc, &novel_nc.junctions[0]));
        assert!(!supports_junction(
            &idx,
            &with_nh(novel_nc, 6),
            &novel_nc.junctions[0]
        ));
        assert!(supports_junction(&idx, &with_nh(ann, 6), &ann.junctions[0]));

        // Clean NH=2 canonical novel skip sharing annotated donor (100) or acceptor (900).
        let skip = with_nh(mate_st(100, 1_500, (40, 35), SpliceStrand::Forward), 2);
        let cryp = with_nh(mate_st(250, 900, (30, 45), SpliceStrand::Reverse), 2);
        assert!(supports_junction(&idx, &skip, &skip.junctions[0]));
        assert!(supports_junction(&idx, &cryp, &cryp.junctions[0]));
        let at_cap = with_nh(skip, MAX_PARALOG_NOVEL_NH);
        assert!(supports_junction(&idx, &at_cap, &at_cap.junctions[0]));

        // Spurious NH>1 novel junctions must stay rejected.
        let mut edited = skip;
        edited.core_edits = 1;
        assert!(!supports_junction(&idx, &edited, &edited.junctions[0]));
        let mut clipped = skip;
        clipped.soft_clipped = 2;
        assert!(!supports_junction(&idx, &clipped, &clipped.junctions[0]));
        let mut indel = skip;
        indel.indel_delta = 1;
        assert!(!supports_junction(&idx, &indel, &indel.junctions[0]));
        let mut disc = skip;
        disc.concordant = Some(false);
        assert!(!supports_junction(&idx, &disc, &disc.junctions[0]));
        let over_nh = with_nh(skip, MAX_PARALOG_NOVEL_NH + 1);
        assert!(!supports_junction(&idx, &over_nh, &over_nh.junctions[0]));
        let short_anchor = with_nh(mate_st(100, 1_500, (11, 40), SpliceStrand::Forward), 2);
        assert!(!supports_junction(
            &idx,
            &short_anchor,
            &short_anchor.junctions[0]
        ));
        let untethered = with_nh(mate_st(300, 700, (40, 40), SpliceStrand::Forward), 2);
        assert!(!supports_junction(
            &idx,
            &untethered,
            &untethered.junctions[0]
        ));
        let too_long = with_nh(
            mate_st(
                100,
                100 + MAX_PARALOG_NOVEL_INTRON + 1,
                (40, 40),
                SpliceStrand::Forward,
            ),
            2,
        );
        assert!(!supports_junction(&idx, &too_long, &too_long.junctions[0]));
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
