//! Advanced splice-junction refinement (`v0.5.0`): deferred soft-clip rescue (`1.1-Pass`),
//! seedless `AG..GT` micro-exon scanning, `MaxEnt` PWM snapping, and fusion/`circRNA` `BSJ` detection.
// loc-allow: microexon GTF strand filtering and regression tests

use std::cmp::Reverse;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{
    LongCoreOpts, LongReadAlignment, align_long_read_core, populate_long_nm_fast,
};
use crate::aligner_long_chain::find_exon_a_end_q_offset;
use crate::aligner_long_cigar::{
    count_exact, is_canonical_splice_motif, orient_seq, populate_long_alignment_cigar, resize_span,
    sync_junction_anchors,
};
use crate::fusion_flank::partner_flanks_similar;
use crate::splice_motif::{
    find_exon_b_q_offset, insert_microexon_into_aln, scan_intron_for_microexon,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand, classify_intron_motif};

/// Chimeric gene fusion alignment candidate with `GA4GH` `SA:Z` supplementary tag metadata.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FusionCandidate {
    pub read_idx: usize,
    pub chrom_a: u8,
    pub breakpoint_a_0b: u32,
    pub strand_a: SpliceStrand,
    pub chrom_b: u8,
    pub breakpoint_b_0b: u32,
    pub strand_b: SpliceStrand,
    pub split_query_offset: u32,
    pub sa_tag: String,
}

/// Circular RNA (`circRNA`) Back-Spliced Junction (`BSJ`) call where downstream read sequence splices
/// into an upstream genomic acceptor (`acceptor_0b < donor_0b` on `+` strand).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BackSpliceCircRna {
    pub chrom_id: u8,
    pub donor_0b: u32,
    pub acceptor_0b: u32,
    pub strand: SpliceStrand,
    pub support_reads: u32,
}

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
    let had_cigar: Vec<bool> = alignments
        .iter()
        .map(|a| a.as_ref().is_some_and(|x| !x.cigar.is_empty()))
        .collect();
    let snapped_junctions = snap_noisy_long_junctions(index, alignments);
    let recovered_microexons = resolve_gap_microexons(index, reads, alignments);
    let rescued_softclip_overhangs = rescue_deferred_softclips_long(index, reads, alignments);
    // Modified stages mark dirty alignments with `aln.nm = u32::MAX` and `aln.cigar.clear()`.
    reads
        .par_iter()
        .zip(alignments.par_iter_mut())
        .zip(&had_cigar)
        .for_each(|((read, aln_opt), &had)| {
            if let Some(aln) = aln_opt.as_mut().filter(|a| a.nm == u32::MAX)
                && let Some(chr) = index.chroms.get(usize::from(aln.chrom_id))
            {
                let seq = orient_seq(read.as_ref(), aln.is_rc);
                if had {
                    populate_long_alignment_cigar(&chr.ref_seq, &seq, aln);
                } else {
                    populate_long_nm_fast(&chr.ref_seq, &seq, aln);
                }
            }
        });
    (
        snapped_junctions,
        recovered_microexons,
        rescued_softclip_overhangs,
    )
}

/// Stage 1 (`ESPRESSO_C`-style): Snap low-support (`1`-read) noisy junctions within `±10 bp` of a
/// high-confidence GTF or multi-read canonical consensus junction.
pub fn snap_noisy_long_junctions(
    index: &VariantSplicedIndex,
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let (junc_counts, consensus) = build_consensus_junctions(index, alignments);
    alignments
        .par_iter_mut()
        .flatten()
        .map(|aln| {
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
                    && !should_keep_unsnapped(
                        &chr.ref_seq,
                        (d_pos, a_pos, j.strand, cnt),
                        (c_don, c_acc, c_st),
                    )
                    && j_idx + 1 < aln.spans.len()
                    && aln.spans[j_idx].end == d_pos
                    && aln.spans[j_idx + 1].start == a_pos
                    && c_don >= aln.spans[j_idx].start + 8
                    && c_acc + 8 <= aln.spans[j_idx + 1].end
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

fn should_keep_unsnapped(
    ref_seq: &[u8],
    (d_pos, a_pos, orig_st, cnt): (u32, u32, SpliceStrand, u32),
    (c_don, c_acc, c_st): (u32, u32, SpliceStrand),
) -> bool {
    let is_can = is_canonical_splice_motif(ref_seq, d_pos, a_pos);
    if cnt >= 3 || (is_can && cnt >= 2) {
        return true;
    }
    let dist = c_don.abs_diff(d_pos) + c_acc.abs_diff(a_pos);
    let own_pwm = score_splice_motif_pwm(ref_seq, d_pos, a_pos, orig_st);
    let strong_pwm = score_splice_motif_pwm(ref_seq, c_don, c_acc, c_st);
    is_can && (3..=15).contains(&dist) && own_pwm > 0.0 && own_pwm + 4.0 >= strong_pwm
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
    let mut junc_counts = count_cohort_junctions(alignments);
    let observed_keys: Vec<(u8, u32)> = junc_counts.keys().map(|&(c, d, _)| (c, d)).collect();
    for (cid, d_pos) in observed_keys {
        if let Some(chr) = index.chroms.get(usize::from(cid)) {
            let (lo, hi) = (d_pos.saturating_sub(15), d_pos.saturating_add(15));
            let s = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo);
            for &(don, acc, strand) in chr.annotated_donors[s..].iter().take_while(|d| d.0 <= hi) {
                junc_counts.entry((cid, don, acc)).or_insert((0, strand)).0 += 100;
            }
        }
    }
    let mut consensus: Vec<_> = junc_counts
        .iter()
        .filter_map(|(&(cid, don, acc), &(cnt, st))| {
            let chr = index.chroms.get(usize::from(cid))?;
            (cnt >= 3 || (cnt >= 2 && score_splice_motif_pwm(&chr.ref_seq, don, acc, st) >= 6.0))
                .then_some((cid, don, acc, st))
        })
        .collect();
    consensus.sort_unstable_by_key(|&(c, d, a, _)| (c, d, a));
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
    let cands: Vec<Option<Vec<MicroExonCand>>> = reads
        .par_iter()
        .zip(alignments.par_iter())
        .map(|(read, aln_opt)| {
            let aln = aln_opt.as_ref().filter(|a| !a.junctions.is_empty())?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            Some(find_read_microexon(chr, &seq, aln))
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

/// Stage 3 ("1.1-Pass" Deferred Soft-Clip Rescue): Rescue `5..=24 bp` terminal overhangs at novel splice sites.
/// Caller must refresh NM/CIGAR; [`refine_long_cohort_splicing`] does this.
pub fn rescue_deferred_softclips_long<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let junc_counts = count_cohort_junctions(alignments);
    let (mut novel_donors, mut novel_acceptors) = (PartnerMap::default(), PartnerMap::default());
    for (&(cid, don, acc), &(cnt, st)) in &junc_counts {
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
    reads
        .par_iter()
        .zip(alignments.par_iter_mut())
        .filter_map(|(read, aln_opt)| {
            let (aln, r_len) = (aln_opt.as_mut()?, read.as_ref().len());
            let (q_start, q_end) = aln_query_bounds(aln, r_len);
            if !(5..=24).contains(&q_start) && !(5..=24).contains(&r_len.saturating_sub(q_end)) {
                return None;
            }
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let (d_map, a_map) = (&novel_donors, &novel_acceptors);
            let rescued = try_rescue_softclip(&chr.ref_seq, &seq, aln, d_map, true)
                | try_rescue_softclip(&chr.ref_seq, &seq, aln, a_map, false);
            if rescued {
                (aln.cigar, aln.nm) = (Vec::new(), u32::MAX);
            }
            rescued.then_some(1usize)
        })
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
        let ok = [cand + 8 < sp.end, cand > sp.start + 8][usize::from(is_right)];
        let Some(list) = partners_map
            .get(&(aln.chrom_id, cand))
            .filter(|_| ok && (5..=24).contains(&rem))
        else {
            continue;
        };
        for &(p, st, _) in list {
            let (pu, r_u32) = (p as usize, u32::try_from(rem).unwrap_or(0));
            let Some(rs) = [pu.checked_sub(rem), Some(pu)][usize::from(is_right)] else {
                continue;
            };
            let Some(r_sl) = ref_seq.get(rs..rs + rem) else {
                continue;
            };
            let q_sl = if is_right {
                &seq[adj_q..adj_q + rem]
            } else {
                &seq[..rem]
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

/// Stage 4: Split-Chain Chimeric Gene Fusion (`SA:Z`) & Circular RNA (`circRNA` Back-Splicing `BSJ`) Detector.
#[must_use]
pub fn detect_fusions_and_circrna<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
) -> (Vec<FusionCandidate>, Vec<BackSpliceCircRna>) {
    // Partners are annotated genes: without the annotation bonus a spliced partner segment loses
    // to its processed pseudogene or falls below the `MAPQ` 20 gate (RPS27, #364/#365); for the same
    // reason no annotation-blind second opinion (it lost 2 B7 cDNA fusions, #365).
    let mut cfg = *cfg;
    cfg.junction.neutral_rank = false;
    let cfg = &cfg;
    let opts = LongCoreOpts {
        emit_cigar: false,
        second_opinion: false,
    };
    let supp_hits: Vec<(usize, usize, usize, bool, LongReadAlignment)> = reads
        .par_iter()
        .zip(alignments.par_iter())
        .enumerate()
        .filter_map(|(r_idx, (read, aln_opt))| {
            let (aln, r_len) = (aln_opt.as_ref()?, read.as_ref().len());
            let (q_start, q_end) = aln_query_bounds(aln, r_len);
            let rem_tail = r_len.saturating_sub(q_end);
            if q_end.saturating_sub(q_start) + 45 >= r_len || (rem_tail < 35 && q_start < 35) {
                return None;
            }
            let _chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let (sub_seq, split_q, is_head) = if !is_low_complexity_tail(&seq[q_end..]) {
                (&seq[q_end..], q_end, false)
            } else if !is_low_complexity_tail(&seq[..q_start]) {
                (&seq[..q_start], q_start, true)
            } else {
                return None;
            };
            align_long_read_core(index, sub_seq, cfg, opts)
                .map(|sub_aln| (r_idx, split_q, seq.len(), is_head, sub_aln))
        })
        .collect();

    let (mut fusions, mut bsj_counts) = (Vec::new(), FxHashMap::default());
    for &(r_idx, split_q, seq_len, is_head, ref sub) in &supp_hits {
        if let Some(aln) = alignments.get(r_idx).and_then(Option::as_ref) {
            let m = (r_idx, split_q, seq_len, is_head);
            classify_supplementary_split(index, m, (aln, sub), (&mut fusions, &mut bsj_counts));
        }
    }
    let mut circ_rnas: Vec<_> = bsj_counts
        .into_iter()
        .map(|(k, support_reads)| BackSpliceCircRna {
            chrom_id: k.0,
            donor_0b: k.1,
            acceptor_0b: k.2,
            strand: k.3,
            support_reads,
        })
        .collect();
    circ_rnas.sort_by_key(|c| (c.chrom_id, c.acceptor_0b, c.donor_0b));
    (fusions, circ_rnas)
}

type SplitOut<'a> = (
    &'a mut Vec<FusionCandidate>,
    &'a mut FxHashMap<(u8, u32, u32, SpliceStrand), u32>,
);

pub(crate) fn classify_supplementary_split(
    index: &VariantSplicedIndex,
    (r_idx, split_q, seq_len, is_head): (usize, usize, usize, bool),
    (primary, supp): (&LongReadAlignment, &LongReadAlignment),
    (fusions, bsj_counts): SplitOut<'_>,
) {
    let (sub_len, qe) = (
        [seq_len - split_q, split_q][usize::from(is_head)],
        supp.q_end as usize,
    );
    let m = (supp.q_end.saturating_sub(supp.q_start) as usize).max(1);
    let supp_lead = [supp.q_start as usize, sub_len.saturating_sub(qe)][usize::from(supp.is_rc)];
    let split_gap = [supp_lead, sub_len.saturating_sub(supp_lead + m)][usize::from(is_head)];
    if supp.mapq < 20 || split_gap > 30 {
        return;
    }
    let actual_supp_rc = primary.is_rc ^ supp.is_rc;
    let ((s5, rc5), (s3, rc3)) = [
        ((primary, primary.is_rc), (supp, actual_supp_rc)),
        ((supp, actual_supp_rc), (primary, primary.is_rc)),
    ][usize::from(is_head)];
    if supp.chrom_id == primary.chrom_id
        && !supp.is_rc
        && s3.start <= s5.start
        && s5.end.saturating_sub(s3.start) <= 100_000
    {
        let st = primary
            .junctions
            .first()
            .or(supp.junctions.first())
            .map_or(SpliceStrand::Forward, |j| j.strand);
        *bsj_counts
            .entry((primary.chrom_id, s5.end, s3.start, st))
            .or_insert(0) += 1;
        return;
    }
    let bp_supp = [supp.start, supp.end][usize::from(supp.is_rc != is_head)];
    let (bp_a, bp_b) = [(primary.end, bp_supp), (bp_supp, primary.start)][usize::from(is_head)];
    // Junction ends in the primary-forward frame (the supplementary may be reverse-complemented).
    let (p_end, s_end) = (
        (primary.chrom_id, [bp_a, bp_b][usize::from(is_head)], false),
        (supp.chrom_id, bp_supp, supp.is_rc),
    );
    let (end_a, end_b) = [(p_end, s_end), (s_end, p_end)][usize::from(is_head)];
    if (supp.chrom_id != primary.chrom_id || supp.is_rc || bp_b.abs_diff(bp_a) > 500_000)
        && !partner_flanks_similar(index, end_a, end_b)
    {
        let lead = [split_q, 0][usize::from(is_head)] + supp_lead;
        let sa_tag = supp_sa_tag(index, supp, actual_supp_rc, (lead, seq_len, m));
        let st = |rc: bool| [SpliceStrand::Forward, SpliceStrand::Reverse][usize::from(rc)];
        fusions.push(FusionCandidate {
            read_idx: r_idx,
            chrom_a: s5.chrom_id,
            breakpoint_a_0b: bp_a,
            strand_a: st(rc5),
            chrom_b: s3.chrom_id,
            breakpoint_b_0b: bp_b,
            strand_b: st(rc3),
            split_query_offset: u32::try_from(split_q).unwrap_or(0),
            sa_tag,
        });
    }
}

/// `SA:Z` tag of the supplementary part of a read: `lead` query bases before its `m` aligned ones.
fn supp_sa_tag(
    index: &VariantSplicedIndex,
    supp: &LongReadAlignment,
    actual_supp_rc: bool,
    (lead, seq_len, m): (usize, usize, usize),
) -> String {
    let chr_b = index
        .chroms
        .get(usize::from(supp.chrom_id))
        .map_or("chr?", |c| c.name.as_str());
    let st_c = ['+', '-'][usize::from(actual_supp_rc)];
    let tail = seq_len.saturating_sub(lead + m);
    let (l_c, r_c) = [(lead, tail), (tail, lead)][usize::from(supp.is_rc)];
    let (mut ls, mut rs) = (format!("{l_c}S"), format!("{r_c}S"));
    ls.truncate(usize::from(l_c > 0) * ls.len());
    rs.truncate(usize::from(r_c > 0) * rs.len());
    let (pos_b, mq) = (supp.start + 1, supp.mapq);
    format!("SA:Z:{chr_b},{pos_b},{st_c},{ls}{m}M{rs},{mq},0;")
}

fn is_low_complexity_tail(seq: &[u8]) -> bool {
    let n = seq.len();
    let cnt = |c: u8| seq.iter().filter(|b| b.eq_ignore_ascii_case(&c)).count();
    n < 35 || cnt(b'A') * 4 >= n * 3 || cnt(b'T') * 4 >= n * 3
}

#[inline]
fn aln_query_bounds(aln: &LongReadAlignment, seq_len: usize) -> (usize, usize) {
    let q_start = (aln.q_start as usize).min(seq_len);
    let sum_len: usize = aln.spans.iter().map(|s| (s.end - s.start) as usize).sum();
    let q_end = [q_start + sum_len, aln.q_end as usize][usize::from(aln.q_end > aln.q_start)];
    (q_start, q_end.min(seq_len))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};

    #[test]
    fn pwm_symmetry_annotated_4bp_microexon_multipass_circrna_and_inverted_supp() {
        let mut fwd = vec![b'C'; 200];
        fwd[58..66].copy_from_slice(b"AGGTAAGT");
        fwd[125..142].copy_from_slice(b"TTTTTTTCCTCTTAGGA");
        let (rc, st) = (orient_seq(&fwd, true), SpliceStrand::Forward);
        let sf = score_splice_motif_pwm(&fwd, 60, 140, st);
        let sr = score_splice_motif_pwm(&rc, 60, 140, SpliceStrand::Reverse);
        assert!(sf > 10.0 && (sf - sr).abs() < 1e-6);

        let r: Vec<u8> = (0..4000).map(|i| b"ACGT"[((i * 997) >> 4) & 3]).collect();
        let exons = vec![(900, 1000), (2000, 2004), (3000, 3100)];
        let tx = [IndexTranscript {
            chrom_id: 0,
            strand: st,
            exons,
        }];
        let c1 = [IndexContig {
            name: "c1".into(),
            seq: r.clone(),
        }];
        let idx = VariantSplicedIndex::build(&c1, &[], &tx);
        let seq = [&r[900..1000], &r[2000..2004], &r[3000..3100]].concat();
        let (spans, junctions) = (
            vec![
                AlignedSpan::new(900, 1000, 100),
                AlignedSpan::new(3000, 3100, 100),
            ],
            vec![CandidateJunction::new(1000, 3000, 100, 100, st)],
        );
        let aln = LongReadAlignment {
            spans,
            junctions,
            ..Default::default()
        };
        assert_eq!(
            find_read_microexon(&idx.chroms[0], &seq, &aln)[0].2,
            (2000, 2004)
        );

        // Test microexon strand filtering (issue #302): opposite strand should not match
        let rev_tx = [IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: vec![(900, 1000), (2000, 2004), (3000, 3100)],
        }];
        let rev_idx = VariantSplicedIndex::build(&c1, &[], &rev_tx);
        assert_eq!(find_read_microexon(&rev_idx.chroms[0], &seq, &aln), vec![]);

        let (mut fus, mut bsj) = (Vec::new(), FxHashMap::default());
        let (mut p, mut c2, mut inv) = (aln.clone(), aln.clone(), aln);
        (p.start, p.end, c2.start, c2.end, c2.q_end) = (1000, 1500, 1000, 1400, 400);
        classify_supplementary_split(&idx, (0, 500, 900, false), (&p, &c2), (&mut fus, &mut bsj));
        assert_eq!(bsj.get(&(0, 1500, 1000, st)), Some(&1));
        inv.chrom_id = 1;
        inv.is_rc = true;
        inv.start = 2000;
        inv.end = 2140;
        inv.q_start = 10;
        inv.q_end = 150;
        classify_supplementary_split(&idx, (0, 400, 560, false), (&p, &inv), (&mut fus, &mut bsj));
        assert_eq!(
            (fus[0].breakpoint_a_0b, fus[0].breakpoint_b_0b),
            (1500, 2140)
        );
        assert!(fus[0].sa_tag.contains("2001,-,10S140M410S,"));
    }
}
