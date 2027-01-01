//! Advanced splice-junction refinement (`v0.5.0`): deferred soft-clip rescue (`1.1-Pass`),
//! seedless `AG..GT` micro-exon scanning and `MaxEnt` PWM snapping (fusions: `splice_fusion.rs`).

use std::cmp::Reverse;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, populate_long_nm_fast};
use crate::aligner_long_chain::find_exon_a_end_q_offset;
use crate::aligner_long_cigar::{
    count_exact, is_canonical_splice_motif, populate_long_alignment_cigar, resize_span,
    sync_junction_anchors,
};
use crate::seq_flat::ReadSeqs;
pub use crate::splice_fusion::{
    BackSpliceCircRna, FusionCandidate, detect_fusions_and_circrna,
    detect_fusions_and_circrna_store, detect_fusions_and_circrna_with_spans,
};
use crate::splice_motif::{
    find_exon_b_q_offset, insert_microexon_into_aln, scan_intron_for_microexon,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand, classify_intron_motif};

/// Summary report from running the 4-stage splice refinement & structural RNA pipeline on a cohort.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpliceRefineReport {
    pub snapped_junctions: usize,
    pub rescued_softclip_overhangs: usize,
    pub recovered_microexons: usize,
    pub fusions: Vec<FusionCandidate>,
    pub circ_rnas: Vec<BackSpliceCircRna>,
}

/// Score a candidate splice junction `(donor_0b, acceptor_0b)` on `ref_seq` using a fast
/// `5'ss` (`MAG|GTRAGT`) + `3'ss` (`YYYYYYYYYYNCAG|G`) log-odds Position Weight Matrix (`MaxEnt`-lite).
#[inline]
#[must_use]
pub fn score_splice_motif_pwm(
    ref_seq: &[u8],
    donor_0b: u32,
    acceptor_0b: u32,
    strand: SpliceStrand,
) -> f32 {
    let (d, a) = (donor_0b as usize, acceptor_0b as usize);
    if d + 6 > ref_seq.len() || a < 16 || a + 4 > ref_seq.len() || d < 3 {
        return 0.0;
    }
    let up = |i: usize| ref_seq[i].to_ascii_uppercase();
    let core = (up(d), up(d + 1), up(a - 2), up(a - 1));
    let is_rev = strand == SpliceStrand::Reverse
        || (matches!(strand, SpliceStrand::Unknown | SpliceStrand::NonCanonical)
            && classify_intron_motif(core.0, core.1, core.2, core.3).0 == SpliceStrand::Reverse);
    score_directional_pwm(ref_seq, d, a, core, is_rev)
}

#[inline]
fn score_directional_pwm(
    ref_seq: &[u8],
    d: usize,
    a: usize,
    core: (u8, u8, u8, u8),
    is_rev: bool,
) -> f32 {
    let (mut score, pos, bases, b3, ppt, ppt_b) = if is_rev {
        let sc = match core {
            (b'C', b'T', b'A', b'C') => 8.0,
            (b'C', b'T', b'G', b'C') => 4.5,
            (b'G', b'T', b'A', b'T') => 3.5,
            _ => return -4.0,
        };
        let (pe, p) = ((d + 16).min(ref_seq.len()), [a + 1, a, a - 4, a - 5, a - 6]);
        (
            sc,
            p,
            b"tctca",
            (a - 3, b"ct"),
            &ref_seq[(d + 3).min(pe)..pe],
            b"ag",
        )
    } else {
        let sc = match core {
            (b'G', b'T', b'A', b'G') => 8.0,
            (b'G', b'C', b'A', b'G') => 4.5,
            (b'A', b'T', b'A', b'C') => 3.5,
            _ => return -4.0,
        };
        let p = [d - 2, d - 1, d + 3, d + 4, d + 5];
        (
            sc,
            p,
            b"agagt",
            (d + 2, b"ag"),
            &ref_seq[a - 16..a - 3],
            b"ct",
        )
    };
    for ((&i, &b), w) in pos.iter().zip(bases).zip([0.6, 1.0, 0.7, 0.9, 0.6]) {
        score += [0.0, w][usize::from((ref_seq[i] | 0x20) == b)];
    }
    score += [0.0, 0.8][usize::from(b3.1.contains(&(ref_seq[b3.0] | 0x20)))];
    let tr = ppt.iter().filter(|&&b| ppt_b.contains(&(b | 0x20))).count();
    #[expect(clippy::cast_precision_loss, reason = "ppt count <= 13")]
    let res = score + (tr as f32) * 0.2;
    res
}

/// Run the 4-stage splice refinement pipeline (`ESPRESSO_C` snapping, micro-exon recovery,
/// `1.1-Pass` soft-clip rescue, and fusion/`circRNA` `BSJ` detection) on long-read alignments in-place.
pub fn refine_long_cohort_splicing<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &AlignConfig,
) -> SpliceRefineReport {
    let (snapped_junctions, recovered_microexons, rescued_softclip_overhangs) =
        refine_long_alignments(index, reads, alignments);
    let (fusions, circ_rnas) = detect_fusions_and_circrna(index, reads, alignments, cfg);
    SpliceRefineReport {
        snapped_junctions,
        rescued_softclip_overhangs,
        recovered_microexons,
        fusions,
        circ_rnas,
    }
}

/// Stages 1-3 of [`refine_long_cohort_splicing`] (snapping, micro-exons, soft-clip rescue, CIGAR/NM
/// refresh) without the read-only fusion/`circRNA` re-alignment; returns `(snapped, microexons, rescued)`.
pub fn refine_long_alignments<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
) -> (usize, usize, usize) {
    refine_long_alignments_store(index, reads, alignments)
}

/// [`refine_long_alignments`] over any [`ReadSeqs`] store (including [`crate::seq_flat::FlatSeqStore`]).
pub fn refine_long_alignments_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &mut [Option<LongReadAlignment>],
) -> (usize, usize, usize) {
    let had_cigar: Vec<bool> = alignments
        .iter()
        .map(|a| a.as_ref().is_some_and(|x| !x.cigar.is_empty()))
        .collect();
    let snapped_junctions = snap_noisy_long_junctions(index, reads, alignments);
    let recovered_microexons = resolve_gap_microexons_store(index, reads, alignments);
    let rescued_softclip_overhangs = rescue_deferred_softclips_long_store(index, reads, alignments);
    // Modified stages mark dirty alignments with `aln.nm = u32::MAX` and `aln.cigar.clear()`.
    alignments
        .par_iter_mut()
        .zip(&had_cigar)
        .enumerate()
        .for_each_init(Vec::new, |seq_buf, (r_idx, (aln_opt, &had))| {
            if let Some(aln) = aln_opt.as_mut().filter(|a| a.nm == u32::MAX)
                && let Some(chr) = index.chroms.get(usize::from(aln.chrom_id))
            {
                reads.with_oriented_seq(r_idx, aln.is_rc, seq_buf, |seq| {
                    if had {
                        populate_long_alignment_cigar(&chr.ref_seq, seq, aln);
                    } else {
                        populate_long_nm_fast(&chr.ref_seq, seq, aln);
                    }
                });
            }
        });
    (
        snapped_junctions,
        recovered_microexons,
        rescued_softclip_overhangs,
    )
}

/// Stage 1 (`ESPRESSO_C`-style): Snap low-support (`1`-read) noisy junctions within `±10 bp` of a
/// high-confidence GTF or multi-read canonical consensus junction, unless the read matches its own exactly.
pub fn snap_noisy_long_junctions<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let (junc_counts, consensus) = build_consensus_junctions(index, alignments);
    alignments
        .par_iter_mut()
        .enumerate()
        .map_init(Vec::new, |seq_buf, (r_idx, aln)| {
            let Some(aln) = aln else {
                return 0;
            };
            let cid = aln.chrom_id;
            let Some(chr) = index.chroms.get(usize::from(cid)) else {
                return 0;
            };
            let mut snapped = 0usize;
            for (j_idx, j) in aln.junctions.iter_mut().enumerate() {
                let (d_pos, a_pos) = (j.donor_pos, j.acceptor_pos);
                let cnt = junc_counts.get(&(cid, d_pos, a_pos)).map_or(0, |v| v.0);
                let lo = consensus
                    .partition_point(|&(c, d, _, _)| (c, d) < (cid, d_pos.saturating_sub(15)));
                let dist = |d: u32, a: u32| d.abs_diff(d_pos) + a.abs_diff(a_pos);
                if let Some(&(_, c_don, c_acc, c_st)) = consensus[lo..]
                    .iter()
                    .take_while(|&&(c, d, _, _)| c == cid && d <= d_pos.saturating_add(15))
                    .filter(|&&(_, d, a, _)| (d, a) != (d_pos, a_pos) && dist(d, a) <= 10)
                    .min_by_key(|&&(_, d, a, _)| dist(d, a))
                    && !should_keep_unsnapped(chr, d_pos, a_pos, cnt)
                    && j_idx + 1 < aln.spans.len()
                    && aln.spans[j_idx].end == d_pos
                    && aln.spans[j_idx + 1].start == a_pos
                    && c_don >= aln.spans[j_idx].start + 8
                    && c_acc + 8 <= aln.spans[j_idx + 1].end
                    && (score_splice_motif_pwm(&chr.ref_seq, d_pos, a_pos, c_st) < GT_AG_SCORE
                        || !reads.with_oriented_seq(r_idx, aln.is_rc, seq_buf, |seq| {
                            is_exact_crossing(&chr.ref_seq, seq, &aln.cigar, (j_idx, d_pos, a_pos))
                        }))
                {
                    let (s0_start, s1_end) = (aln.spans[j_idx].start, aln.spans[j_idx + 1].end);
                    resize_span(&mut aln.spans[j_idx], s0_start, c_don);
                    resize_span(&mut aln.spans[j_idx + 1], c_acc, s1_end);
                    (j.donor_pos, j.acceptor_pos, j.strand) = (c_don, c_acc, c_st);
                    snapped += 1;
                }
            }
            if snapped > 0 {
                sync_junction_anchors(&aln.spans, &mut aln.junctions);
                (aln.cigar, aln.nm) = (Vec::new(), u32::MAX);
            }
            snapped
        })
        .sum()
}

/// Exact read bases per side that keep a junction: the snap radius, so a snap would cost an indel.
const EXACT_FLANK: usize = 10;

/// Lowest [`score_splice_motif_pwm`] of `GT-AG`; of other motifs Illumina reads confirm 1 in 393.
const GT_AG_SCORE: f32 = 8.0;

/// Whether the read crosses its `k`-th junction with [`EXACT_FLANK`] exact bases on both sides.
fn is_exact_crossing(
    ref_seq: &[u8],
    seq: &[u8],
    cigar: &[u32],
    (k, don, acc): (usize, u32, u32),
) -> bool {
    let q: usize = cigar
        .split(|w| w & 0xF == 3)
        .take(k + 1)
        .flatten()
        .filter(|&&w| matches!(w & 0xF, 0 | 1 | 4))
        .map(|w| (w >> 4) as usize)
        .sum();
    let exact = |q: usize, g: usize| {
        let (x, y) = (seq.get(q..q + EXACT_FLANK), ref_seq.get(g..g + EXACT_FLANK));
        x.zip(y).is_some_and(|(x, y)| x.eq_ignore_ascii_case(y))
    };
    let (don, acc) = (don as usize, acc as usize);
    q >= EXACT_FLANK
        && don >= EXACT_FLANK
        && exact(q - EXACT_FLANK, don - EXACT_FLANK)
        && exact(q, acc)
}

fn is_annotated_junc(chr: &IndexedChrom, d: u32, a: u32) -> bool {
    let lo = chr.annotated_donors.partition_point(|&(x, _, _)| x < d);
    chr.annotated_donors[lo..]
        .iter()
        .take_while(|&&(x, _, _)| x == d)
        .any(|&(_, acc, _)| acc == a)
}

/// Keep annotated junctions and multi-read (`cnt >= 2` canonical, `>= 3` non-canonical) sites
/// unsnapped without `+100`-inflated consensus ratios (`ID-08`), preserving real 3-bp NAGNAGs.
fn should_keep_unsnapped(chr: &IndexedChrom, d_pos: u32, a_pos: u32, cnt: u32) -> bool {
    is_annotated_junc(chr, d_pos, a_pos)
        || cnt >= 3
        || (cnt >= 2 && is_canonical_splice_motif(&chr.ref_seq, d_pos, a_pos))
}

type JuncCountMap = FxHashMap<(u8, u32, u32), (u32, SpliceStrand)>;

fn count_cohort_junctions(alignments: &[Option<LongReadAlignment>]) -> JuncCountMap {
    let mut junc_counts: JuncCountMap = FxHashMap::default();
    for aln in alignments.iter().flatten() {
        for j in &aln.junctions {
            junc_counts
                .entry((aln.chrom_id, j.donor_pos, j.acceptor_pos))
                .or_insert((0, j.strand))
                .0 += 1;
        }
    }
    junc_counts
}

fn build_consensus_junctions(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
) -> (JuncCountMap, Vec<(u8, u32, u32, SpliceStrand)>) {
    let junc_counts = count_cohort_junctions(alignments);
    let mut consensus: Vec<_> = junc_counts
        .iter()
        .filter_map(|(&(cid, don, acc), &(cnt, st))| {
            let chr = index.chroms.get(usize::from(cid))?;
            (cnt >= 3 || (cnt >= 2 && score_splice_motif_pwm(&chr.ref_seq, don, acc, st) >= 6.0))
                .then_some((cid, don, acc, st))
        })
        .collect();
    for &(cid, d_pos, _) in junc_counts.keys() {
        if let Some(chr) = index.chroms.get(usize::from(cid)) {
            let (lo, hi) = (d_pos.saturating_sub(15), d_pos.saturating_add(15));
            let s = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo);
            for &(don, acc, strand) in chr.annotated_donors[s..].iter().take_while(|d| d.0 <= hi) {
                consensus.push((cid, don, acc, strand));
            }
        }
    }
    let st_ord = |st: SpliceStrand| match st {
        SpliceStrand::Forward => 0u8,
        SpliceStrand::Reverse => 1,
        SpliceStrand::NonCanonical => 2,
        SpliceStrand::Unknown => 3,
    };
    consensus.sort_unstable_by_key(|&(c, d, a, st)| (c, d, a, st_ord(st)));
    consensus.dedup_by_key(|&mut (c, d, a, _)| (c, d, a));
    (junc_counts, consensus)
}

type MicroExonCand = (usize, (u32, u32), (u32, u32), SpliceStrand);

/// Stage 2: Seedless `AG..GT` Gap-Bridge Micro-Exon Scanner (`3..=30 bp` internal micro-exons).
/// Caller must refresh NM/CIGAR; [`refine_long_cohort_splicing`] does this.
pub fn resolve_gap_microexons<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    resolve_gap_microexons_store(index, reads, alignments)
}

fn resolve_gap_microexons_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let cands: Vec<Option<Vec<MicroExonCand>>> = alignments
        .par_iter()
        .enumerate()
        .map_init(Vec::new, |seq_buf, (r_idx, aln_opt)| {
            let aln = aln_opt.as_ref().filter(|a| !a.junctions.is_empty())?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            Some(reads.with_oriented_seq(r_idx, aln.is_rc, seq_buf, |seq| {
                find_read_microexon(chr, seq, aln)
            }))
        })
        .collect();
    let mut counts: FxHashMap<(u8, u32, u32), u32> = FxHashMap::default();
    for (aln_opt, rc) in alignments.iter().zip(&cands) {
        if let (Some(aln), Some(rc)) = (aln_opt, rc) {
            for &(_, _, (me_pos, me_end), _) in rc {
                *counts.entry((aln.chrom_id, me_pos, me_end)).or_insert(0) += 1;
            }
        }
    }
    let mut recovered = 0usize;
    for (aln_opt, rc) in alignments.iter_mut().zip(cands) {
        if let (Some(aln), Some(rc)) = (aln_opt.as_mut(), rc)
            && let Some(chr) = index.chroms.get(usize::from(aln.chrom_id))
        {
            let has =
                |v: &[(u32, u32, SpliceStrand)], k| v.binary_search_by_key(&k, |x| x.0).is_ok();
            let mut any = false;
            for (i, bounds, me, st) in rc.into_iter().rev() {
                let n = counts
                    .get(&(aln.chrom_id, me.0, me.1))
                    .copied()
                    .unwrap_or(0);
                if n >= 2
                    || (has(&chr.annotated_acceptors, me.0) && has(&chr.annotated_donors, me.1))
                {
                    insert_microexon_into_aln(aln, i, bounds, me, st);
                    any = true;
                }
            }
            if any {
                (aln.cigar, aln.nm, recovered) = (Vec::new(), u32::MAX, recovered + 1);
            }
        }
    }
    recovered
}

pub(crate) fn find_read_microexon(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
) -> Vec<MicroExonCand> {
    let (ref_seq, mut out, mut q_cur) = (&chr.ref_seq, Vec::new(), aln.q_start as usize);
    for i in 0..aln.junctions.len().min(aln.spans.len().saturating_sub(1)) {
        let (span_a, span_b) = (aln.spans[i], aln.spans[i + 1]);
        let len_a = (span_a.end - span_a.start) as usize;
        let Some((q_after_a, d_a)) = find_exon_a_end_q_offset(ref_seq, seq, &span_a, q_cur + len_a)
        else {
            q_cur = q_cur.saturating_add(len_a);
            continue;
        };
        if q_after_a + 12 >= seq.len() {
            break;
        }
        let Some((qb, a_b)) = find_exon_b_q_offset(ref_seq, seq, &span_b, q_after_a) else {
            q_cur = q_after_a;
            continue;
        };
        let (m_seq, st) = (&seq[q_after_a..qb], aln.junctions[i].strand);
        let (m_len, m_u32) = (m_seq.len(), u32::try_from(m_seq.len()).unwrap_or(0));
        let me_pos = if (6..=30).contains(&m_len) {
            scan_intron_for_microexon(ref_seq, d_a, a_b, m_seq, st)
        } else if (3..=5).contains(&m_len) {
            let s = chr.annotated_acceptors.partition_point(|x| x.0 < d_a + 20);
            chr.annotated_acceptors[s..]
                .iter()
                .take_while(|&&(a, _, _)| a < a_b.saturating_sub(20))
                .find_map(|&(a, _, a_st)| {
                    let st_ok = a_st == st || st == SpliceStrand::Unknown;
                    let r = ref_seq.get(a as usize..a as usize + m_len)?;
                    let key = a + m_u32;
                    let d_idx = chr.annotated_donors.partition_point(|x| x.0 < key);
                    let d_st_ok = chr.annotated_donors[d_idx..]
                        .iter()
                        .take_while(|x| x.0 == key)
                        .any(|x| x.2 == st || st == SpliceStrand::Unknown);
                    (st_ok && d_st_ok && r.eq_ignore_ascii_case(m_seq)).then_some(a)
                })
        } else {
            None
        };
        if let Some(pos) = me_pos {
            out.push((i, (d_a, a_b), (pos, pos + m_u32), st));
        }
        q_cur = qb.saturating_sub((a_b - span_b.start) as usize);
    }
    out
}

type PartnerMap = FxHashMap<(u8, u32), Vec<(u32, SpliceStrand, u32)>>;

fn rescue_deferred_softclips_long_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let junc_counts = count_cohort_junctions(alignments);
    let (mut novel_donors, mut novel_acceptors) = (PartnerMap::default(), PartnerMap::default());
    for (&(cid, don, acc), &(cnt, st)) in &junc_counts {
        let ann = index
            .chroms
            .get(usize::from(cid))
            .is_some_and(|chr| is_annotated_junc(chr, don, acc));
        if cnt < 2 && !ann {
            continue;
        }
        novel_donors
            .entry((cid, don))
            .or_default()
            .push((acc, st, cnt));
        novel_acceptors
            .entry((cid, acc))
            .or_default()
            .push((don, st, cnt));
    }
    for v in novel_donors
        .values_mut()
        .chain(novel_acceptors.values_mut())
    {
        v.sort_unstable_by_key(|&(p, _, cnt)| (Reverse(cnt), p));
    }
    alignments
        .par_iter_mut()
        .enumerate()
        .map_init(Vec::new, |seq_buf, (r_idx, aln_opt)| {
            let aln = aln_opt.as_mut()?;
            let r_len = reads.seq_len(r_idx);
            let (q_start, q_end) = aln_query_bounds(aln, r_len);
            if !(5..=24).contains(&q_start) && !(5..=24).contains(&r_len.saturating_sub(q_end)) {
                return None;
            }
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let (d_map, a_map) = (&novel_donors, &novel_acceptors);
            let rescued = reads.with_oriented_seq(r_idx, aln.is_rc, seq_buf, |seq| {
                try_rescue_softclip(&chr.ref_seq, seq, aln, d_map, true)
                    | try_rescue_softclip(&chr.ref_seq, seq, aln, a_map, false)
            });
            if rescued {
                (aln.cigar, aln.nm) = (Vec::new(), u32::MAX);
            }
            rescued.then_some(1usize)
        })
        .flatten()
        .sum()
}

fn try_rescue_softclip(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &mut LongReadAlignment,
    partners_map: &PartnerMap,
    is_right: bool,
) -> bool {
    let (q_start, q_end) = aln_query_bounds(aln, seq.len());
    let (base_q, clip) =
        [(q_start, q_start), (q_end, seq.len().saturating_sub(q_end))][usize::from(is_right)];
    let Some(&sp) = [aln.spans.first(), aln.spans.last()][usize::from(is_right)]
        .filter(|_| (5..=24).contains(&clip))
    else {
        return false;
    };
    for delta in -4i32..=4i32 {
        let cand = [sp.start, sp.end][usize::from(is_right)].saturating_add_signed(delta);
        let adj_q = base_q.saturating_add_signed(delta as isize);
        let rem = [adj_q, seq.len().saturating_sub(adj_q)][usize::from(is_right)];
        let ok = [cand + 8 < sp.end, cand > sp.start + 8][usize::from(is_right)]
            && adj_q <= seq.len()
            && rem <= seq.len();
        let Some(list) = partners_map
            .get(&(aln.chrom_id, cand))
            .filter(|_| ok && (5..=24).contains(&rem))
        else {
            continue;
        };
        let q_sl = if is_right {
            &seq[adj_q..adj_q + rem]
        } else {
            &seq[..rem]
        };
        for &(p, st, _) in list {
            let (pu, r_u32) = (p as usize, u32::try_from(rem).unwrap_or(0));
            let Some(r_sl) = [pu.checked_sub(rem), Some(pu)][usize::from(is_right)]
                .and_then(|rs| ref_seq.get(rs..rs + rem))
            else {
                continue;
            };
            let m = count_exact(q_sl, r_sl);
            if rem - m <= 1 {
                let mb = u16::try_from(m).unwrap_or(0);
                if is_right {
                    if let Some(last) = aln.spans.last_mut() {
                        resize_span(last, last.start, cand);
                    }
                    aln.spans.push(AlignedSpan::new(p, p + r_u32, mb));
                    aln.junctions
                        .push(CandidateJunction::new(cand, p, mb, mb, st));
                    (aln.end, aln.q_end) =
                        (p + r_u32, u32::try_from(seq.len()).unwrap_or(u32::MAX));
                } else {
                    resize_span(&mut aln.spans[0], cand, sp.end);
                    aln.spans.insert(0, AlignedSpan::new(p - r_u32, p, mb));
                    aln.junctions
                        .insert(0, CandidateJunction::new(p, cand, mb, mb, st));
                    (aln.start, aln.q_start) = (p - r_u32, 0);
                }
                sync_junction_anchors(&aln.spans, &mut aln.junctions);
                return true;
            }
        }
    }
    false
}

#[inline]
pub(crate) fn aln_query_bounds(aln: &LongReadAlignment, seq_len: usize) -> (usize, usize) {
    let q_start = (aln.q_start as usize).min(seq_len);
    let sum_len: usize = aln.spans.iter().map(|s| (s.end - s.start) as usize).sum();
    let q_end = [q_start + sum_len, aln.q_end as usize][usize::from(aln.q_end > aln.q_start)];
    (q_start, q_end.min(seq_len))
}

#[cfg(test)]
#[path = "splice_refine_tests.rs"]
mod tests;

#[cfg(test)]
mod id08_tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};

    fn make_chr_idx(exons: Vec<(u32, u32)>) -> (VariantSplicedIndex, Vec<u8>) {
        let mut x = 0x0808_2026_1234_5678u64;
        let mut r: Vec<u8> = (0..6_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect();
        r[1_200..1_202].copy_from_slice(b"GT");
        r[1_204..1_206].copy_from_slice(b"GT");
        r[3_998..4_000].copy_from_slice(b"AG");
        r[4_001..4_003].copy_from_slice(b"AG"); // 3-bp NAGNAG acceptor at 4003
        let tx = [IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons,
        }];
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: r.clone(),
            }],
            &[],
            &tx,
        );
        (idx, r)
    }

    fn mk(d: u32, a: u32) -> LongReadAlignment {
        LongReadAlignment {
            start: 1_000,
            end: 4_200,
            q_end: 400,
            spans: vec![
                AlignedSpan::new(1_000, d, 200),
                AlignedSpan::new(a, 4_200, 200),
            ],
            junctions: vec![CandidateJunction::new(
                d,
                a,
                200,
                200,
                SpliceStrand::Forward,
            )],
            ..Default::default()
        }
    }

    /// ID-08: `cnt >= 2` canonical NAGNAG stays unsnapped (no `+100`-inflated consensus wipeout),
    /// while a `cnt == 1` unannotated canonical shift snaps onto the annotated intron; deferred
    /// soft-clip rescue requires `cnt >= 2 || annotated`.
    #[test]
    fn id08_cnt2_or_annotated_snapping_and_softclip_rescue() {
        let (idx, r) = make_chr_idx(vec![(1_000, 1_200), (4_000, 4_200)]);
        let mut alns = vec![
            Some(mk(1_200, 4_003)),
            Some(mk(1_200, 4_003)),
            Some(mk(1_204, 4_000)),
        ];
        let no_seqs = vec![Vec::<u8>::new(); 3];
        assert_eq!(snap_noisy_long_junctions(&idx, &no_seqs[..], &mut alns), 1);
        let juncs: Vec<_> = alns
            .iter()
            .flatten()
            .map(|a| (a.junctions[0].donor_pos, a.junctions[0].acceptor_pos))
            .collect();
        assert_eq!(juncs, [(1_200, 4_003), (1_200, 4_003), (1_200, 4_000)]);

        let mk_clip = |end: u32| LongReadAlignment {
            start: 1_000,
            end,
            q_end: end - 1_000,
            spans: vec![AlignedSpan::new(
                1_000,
                end,
                u16::try_from(end - 1_000).unwrap_or(u16::MAX),
            )],
            ..Default::default()
        };
        let run_clip = |partners: &[LongReadAlignment], end: u32| {
            let mut reads: Vec<Vec<u8>> = (0..partners.len())
                .map(|_| r[1_000..1_400].to_vec())
                .collect();
            reads.push([&r[1_000..end as usize], &r[4_000..4_012]].concat());
            let mut v: Vec<_> = partners.iter().cloned().map(Some).collect();
            v.push(Some(mk_clip(end)));
            rescue_deferred_softclips_long_store(&idx, reads.as_slice(), &mut v)
        };
        assert_eq!(run_clip(&[mk(1_204, 4_000)], 1_204), 0); // cnt=1 unannotated -> skip
        assert_eq!(run_clip(&[mk(1_204, 4_000), mk(1_204, 4_000)], 1_204), 1); // cnt=2 -> rescue
        assert_eq!(run_clip(&[mk(1_200, 4_000)], 1_200), 1); // cnt=1 annotated -> rescue
    }

    /// A single read keeps its exact `GT-AG` junction; not with an error near it or on the other strand.
    #[test]
    fn exact_single_read_junction_is_not_snapped() {
        for (motif, error, snapped) in [(b"GTAG", 0, 0), (b"GTAG", 1, 1), (b"CTAC", 0, 1)] {
            let (mut idx, r) = make_chr_idx(vec![(1_000, 1_200), (4_000, 4_200)]);
            idx.chroms[0].ref_seq[1_204..1_206].copy_from_slice(&motif[..2]);
            idx.chroms[0].ref_seq[3_998..4_000].copy_from_slice(&motif[2..]);
            let mut read = [&r[1_000..1_204], &r[4_000..4_200]].concat();
            read[200..200 + error].fill(b'N');
            let mut aln = mk(1_204, 4_000);
            aln.cigar = vec![204 << 4, (2_796 << 4) | 3, 200 << 4];
            let n = snap_noisy_long_junctions(&idx, &[read][..], &mut [Some(aln)]);
            assert_eq!(n, snapped);
        }
    }
}
