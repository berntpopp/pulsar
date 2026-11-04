//! Advanced splice-junction refinement (`v0.5.0`): deferred soft-clip rescue (`1.1-Pass`),
//! seedless `AG..GT` micro-exon scanning, `MaxEnt` PWM snapping, and fusion/`circRNA` `BSJ` detection.

use std::cmp::Reverse;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{VariantSplicedIndex, align_long_read};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{
    LongReadAlignment, find_exon_b_q_offset, insert_microexon_into_aln, populate_long_nm_fast,
    scan_intron_for_microexon,
};
use crate::aligner_long_chain::find_exon_a_end_q_offset;
use crate::aligner_long_cigar::{
    is_canonical_splice_motif, orient_seq, populate_long_alignment_cigar, resize_span,
    sync_junction_anchors,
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
    let is_rev = match strand {
        SpliceStrand::Reverse => true,
        SpliceStrand::Forward => false,
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => {
            classify_intron_motif(core.0, core.1, core.2, core.3).0 == SpliceStrand::Reverse
                || core == (b'G', b'T', b'A', b'T')
        }
    };
    if is_rev {
        score_reverse_pwm(ref_seq, d, a, core)
    } else {
        score_forward_pwm(ref_seq, d, a, core)
    }
}

#[inline]
fn score_forward_pwm(ref_seq: &[u8], d: usize, a: usize, core: (u8, u8, u8, u8)) -> f32 {
    let mut score = match core {
        (b'G', b'T', b'A', b'G') => 8.0,
        (b'G', b'C', b'A', b'G') => 4.5,
        (b'A', b'T', b'A', b'C') => 3.5,
        _ => return -4.0,
    };
    for (idx, exp, w) in [
        (d - 2, b'A', 0.6),
        (d - 1, b'G', 1.0),
        (d + 3, b'A', 0.7),
        (d + 4, b'G', 0.9),
        (d + 5, b'T', 0.6),
    ] {
        if ref_seq[idx].eq_ignore_ascii_case(&exp) {
            score += w;
        }
    }
    score += if matches!(ref_seq[d + 2].to_ascii_uppercase(), b'A' | b'G') {
        0.8
    } else {
        0.0
    };
    let pyr = ref_seq[a.saturating_sub(16)..a.saturating_sub(3)]
        .iter()
        .filter(|&&b| matches!(b.to_ascii_uppercase(), b'C' | b'T'))
        .count();
    #[expect(clippy::cast_precision_loss, reason = "pyr count <= 13")]
    let res = score + (pyr as f32) * 0.2;
    res
}

#[inline]
fn score_reverse_pwm(ref_seq: &[u8], d: usize, a: usize, core: (u8, u8, u8, u8)) -> f32 {
    let mut score = match core {
        (b'C', b'T', b'A', b'C') => 8.0,
        (b'C', b'T', b'G', b'C') => 4.5,
        (b'G', b'T', b'A', b'T') => 3.5,
        _ => return -4.0,
    };
    for (idx, exp, w) in [(a, b'C', 1.0), (a + 1, b'T', 0.6)] {
        if ref_seq[idx].eq_ignore_ascii_case(&exp) {
            score += w;
        }
    }
    if a >= 6 && matches!(ref_seq[a - 3].to_ascii_uppercase(), b'C' | b'T') {
        score += 0.8;
    }
    let ppt_end = (d + 16).min(ref_seq.len());
    let pur = ref_seq[(d + 3).min(ppt_end)..ppt_end]
        .iter()
        .filter(|&&b| matches!(b.to_ascii_uppercase(), b'A' | b'G'))
        .count();
    #[expect(clippy::cast_precision_loss, reason = "pur count <= 13")]
    let res = score + (pur as f32) * 0.2;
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
        .zip(had_cigar.par_iter())
        .for_each(|((read, aln_opt), &had)| {
            let Some(aln) = aln_opt.as_mut().filter(|a| a.nm == u32::MAX) else {
                return;
            };
            if let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) {
                let seq = orient_seq(read.as_ref(), aln.is_rc);
                if had {
                    populate_long_alignment_cigar(&chr.ref_seq, &seq, aln);
                } else {
                    populate_long_nm_fast(&chr.ref_seq, &seq, aln);
                }
            }
        });
    let (fusions, circ_rnas) = detect_fusions_and_circrna(index, reads, alignments, cfg);
    SpliceRefineReport {
        snapped_junctions,
        rescued_softclip_overhangs,
        recovered_microexons,
        fusions,
        circ_rnas,
    }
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
                if let Some(&(_, c_don, c_acc, c_st)) = consensus[lo..]
                    .iter()
                    .take_while(|&&(c, d, _, _)| c == cid && d <= d_pos.saturating_add(15))
                    .filter(|&&(_, d, a, _)| {
                        (d != d_pos || a != a_pos) && d.abs_diff(d_pos) + a.abs_diff(a_pos) <= 10
                    })
                    .min_by_key(|&&(_, d, a, _)| d.abs_diff(d_pos) + a.abs_diff(a_pos))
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
                aln.cigar.clear();
                aln.nm = u32::MAX;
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

fn build_consensus_junctions(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
) -> (JuncCountMap, Vec<(u8, u32, u32, SpliceStrand)>) {
    let mut junc_counts: JuncCountMap = FxHashMap::default();
    for aln in alignments.iter().flatten() {
        for j in &aln.junctions {
            junc_counts
                .entry((aln.chrom_id, j.donor_pos, j.acceptor_pos))
                .or_insert((0, j.strand))
                .0 += 1;
        }
    }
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

/// Stage 2: Seedless `AG..GT` Gap-Bridge Micro-Exon Scanner (`6..=30 bp` internal micro-exons).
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
            let aln = aln_opt.as_ref()?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            Some(find_read_microexon(
                &chr.ref_seq,
                &orient_seq(read.as_ref(), aln.is_rc),
                aln,
            ))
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
                let is_gtf =
                    has(&chr.annotated_acceptors, me.0) && has(&chr.annotated_donors, me.1);
                if counts
                    .get(&(aln.chrom_id, me.0, me.1))
                    .copied()
                    .unwrap_or(0)
                    >= 2
                    || is_gtf
                {
                    insert_microexon_into_aln(aln, i, bounds, me, st);
                    any = true;
                }
            }
            if any {
                aln.cigar.clear();
                aln.nm = u32::MAX;
                recovered += 1;
            }
        }
    }
    recovered
}

fn find_read_microexon(ref_seq: &[u8], seq: &[u8], aln: &LongReadAlignment) -> Vec<MicroExonCand> {
    let mut out = Vec::new();
    if aln.spans.len() < 2 || aln.junctions.is_empty() {
        return out;
    }
    let mut q_cursor = aln.q_start as usize;
    let n_pairs = aln.junctions.len().min(aln.spans.len().saturating_sub(1));
    for i in 0..n_pairs {
        let (span_a, span_b) = (aln.spans[i], aln.spans[i + 1]);
        let len_a = (span_a.end - span_a.start) as usize;
        let Some((q_after_a, d_a)) =
            find_exon_a_end_q_offset(ref_seq, seq, &span_a, q_cursor + len_a)
        else {
            q_cursor = q_cursor.saturating_add(len_a);
            continue;
        };
        if q_after_a + 12 >= seq.len() {
            break;
        }
        let Some((qb, a_b)) = find_exon_b_q_offset(ref_seq, seq, &span_b, q_after_a) else {
            q_cursor = q_after_a;
            continue;
        };
        let (micro_len, st) = (qb.saturating_sub(q_after_a), aln.junctions[i].strand);
        if (6..=30).contains(&micro_len)
            && let Some(me_pos) =
                scan_intron_for_microexon(ref_seq, d_a, a_b, &seq[q_after_a..qb], st)
        {
            let me_end = me_pos + u32::try_from(micro_len).unwrap_or(0);
            out.push((i, (d_a, a_b), (me_pos, me_end), st));
        }
        q_cursor = qb.saturating_sub((a_b - span_b.start) as usize);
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
    let mut junc_counts: FxHashMap<(u8, u32, u32), (u32, SpliceStrand)> = FxHashMap::default();
    for aln in alignments.iter().flatten() {
        for j in &aln.junctions {
            junc_counts
                .entry((aln.chrom_id, j.donor_pos, j.acceptor_pos))
                .or_insert((0, j.strand))
                .0 += 1;
        }
    }
    let (mut novel_donors, mut novel_acceptors) = (PartnerMap::default(), PartnerMap::default());
    for (&(cid, don, acc), &(cnt, st)) in &junc_counts {
        for (map, k, p) in [
            (&mut novel_donors, (cid, don), acc),
            (&mut novel_acceptors, (cid, acc), don),
        ] {
            map.entry(k).or_default().push((p, st, cnt));
        }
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
            let aln = aln_opt.as_mut()?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let rescued = try_rescue_right_softclip(&chr.ref_seq, &seq, aln, &novel_donors)
                | try_rescue_left_softclip(&chr.ref_seq, &seq, aln, &novel_acceptors);
            if rescued {
                aln.cigar.clear();
                aln.nm = u32::MAX;
            }
            rescued.then_some(1usize)
        })
        .sum()
}

#[inline]
fn count_mm(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|(x, y)| !x.eq_ignore_ascii_case(y))
        .count()
}

fn try_rescue_right_softclip(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &mut LongReadAlignment,
    novel_donors: &PartnerMap,
) -> bool {
    let Some(&last_span) = aln.spans.last() else {
        return false;
    };
    let (_, q_end) = aln_query_bounds(aln, seq.len());
    if !(5..=24).contains(&seq.len().saturating_sub(q_end)) {
        return false;
    }
    for delta in -4i32..=4i32 {
        let cand_don = last_span.end.saturating_add_signed(delta);
        let Some(partners) = novel_donors.get(&(aln.chrom_id, cand_don)) else {
            continue;
        };
        let adj_q = q_end.saturating_add_signed(delta as isize);
        let rem = seq.len().saturating_sub(adj_q);
        if cand_don <= last_span.start + 8 || !(5..=24).contains(&rem) {
            continue;
        }
        for &(acc, strand, _) in partners {
            if (acc as usize) + rem > ref_seq.len() {
                continue;
            }
            let mm = count_mm(
                &seq[adj_q..adj_q + rem],
                &ref_seq[acc as usize..(acc as usize) + rem],
            );
            if mm <= 1 {
                let new_end = acc + u32::try_from(rem).unwrap_or(0);
                let r_mb = u16::try_from(rem - mm).unwrap_or(0);
                if let Some(last_mut) = aln.spans.last_mut() {
                    resize_span(last_mut, last_mut.start, cand_don);
                }
                aln.spans.push(AlignedSpan::new(acc, new_end, r_mb));
                aln.junctions
                    .push(CandidateJunction::new(cand_don, acc, r_mb, r_mb, strand));
                sync_junction_anchors(&aln.spans, &mut aln.junctions);
                (aln.end, aln.q_end) = (new_end, u32::try_from(seq.len()).unwrap_or(u32::MAX));
                return true;
            }
        }
    }
    false
}

fn try_rescue_left_softclip(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &mut LongReadAlignment,
    novel_acceptors: &PartnerMap,
) -> bool {
    let Some(&first_span) = aln.spans.first() else {
        return false;
    };
    let q_start = aln.q_start as usize;
    if !(5..=24).contains(&q_start) {
        return false;
    }
    for delta in -4i32..=4i32 {
        let cand_acc = first_span.start.saturating_add_signed(delta);
        let Some(partners) = novel_acceptors.get(&(aln.chrom_id, cand_acc)) else {
            continue;
        };
        let adj_q = q_start.saturating_add_signed(delta as isize);
        if cand_acc + 8 >= first_span.end || !(5..=24).contains(&adj_q) {
            continue;
        }
        for &(don, strand, _) in partners {
            if (don as usize) < adj_q {
                continue;
            }
            let r_start = (don as usize) - adj_q;
            let mm = count_mm(&seq[..adj_q], &ref_seq[r_start..don as usize]);
            if mm <= 1 {
                let new_start = u32::try_from(r_start).unwrap_or(0);
                let l_mb = u16::try_from(adj_q - mm).unwrap_or(0);
                resize_span(&mut aln.spans[0], cand_acc, first_span.end);
                aln.spans.insert(0, AlignedSpan::new(new_start, don, l_mb));
                aln.junctions
                    .insert(0, CandidateJunction::new(don, cand_acc, l_mb, l_mb, strand));
                sync_junction_anchors(&aln.spans, &mut aln.junctions);
                (aln.start, aln.q_start) = (new_start, 0);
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
    let supp_hits: Vec<(usize, usize, usize, bool, LongReadAlignment)> = reads
        .par_iter()
        .zip(alignments.par_iter())
        .enumerate()
        .filter_map(|(r_idx, (read, aln_opt))| {
            let aln = aln_opt.as_ref()?;
            let _chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let (q_start, q_end) = aln_query_bounds(aln, seq.len());
            if q_end.saturating_sub(q_start) + 45 >= seq.len() {
                return None;
            }
            let rem_tail = seq.len().saturating_sub(q_end);
            let (sub_seq, split_q, is_head) = if (35..=400).contains(&rem_tail) {
                (&seq[q_end..], q_end, false)
            } else if rem_tail < 35 && (35..=400).contains(&q_start) {
                (&seq[..q_start], q_start, true)
            } else {
                return None;
            };
            (!is_low_complexity_tail(sub_seq))
                .then(|| align_long_read(index, sub_seq, cfg))
                .flatten()
                .map(|sub_aln| (r_idx, split_q, seq.len(), is_head, sub_aln))
        })
        .collect();

    let mut fusions = Vec::new();
    let mut bsj_counts: FxHashMap<(u8, u32, u32, SpliceStrand), u32> = FxHashMap::default();
    for &(r_idx, split_q, seq_len, is_head, ref sub_aln) in &supp_hits {
        if let Some(aln) = alignments.get(r_idx).and_then(Option::as_ref) {
            classify_supplementary_split(
                index,
                (r_idx, split_q, seq_len, is_head),
                (aln, sub_aln),
                (&mut fusions, &mut bsj_counts),
            );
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

fn classify_supplementary_split(
    index: &VariantSplicedIndex,
    (r_idx, split_q, seq_len, is_head): (usize, usize, usize, bool),
    (primary, supp): (&LongReadAlignment, &LongReadAlignment),
    (fusions, bsj_counts): SplitOut<'_>,
) {
    if supp.mapq < 20 {
        return;
    }
    let actual_supp_rc = primary.is_rc ^ supp.is_rc;
    let ((s5, rc5), (s3, rc3)) = [
        ((primary, primary.is_rc), (supp, actual_supp_rc)),
        ((supp, actual_supp_rc), (primary, primary.is_rc)),
    ][usize::from(is_head)];
    if supp.chrom_id == primary.chrom_id
        && !supp.is_rc
        && s3.end <= s5.start
        && s5.end.saturating_sub(s3.start) <= 100_000
    {
        let st = primary
            .junctions
            .first()
            .or_else(|| supp.junctions.first())
            .map_or(SpliceStrand::Forward, |j| j.strand);
        *bsj_counts
            .entry((primary.chrom_id, s5.end, s3.start, st))
            .or_insert(0) += 1;
        return;
    }
    if supp.chrom_id != primary.chrom_id || s3.start.abs_diff(s5.end) > 500_000 {
        let chr_b = index
            .chroms
            .get(usize::from(supp.chrom_id))
            .map_or("chr?", |c| c.name.as_str());
        let st_c = ['+', '-'][usize::from(actual_supp_rc)];
        let lead = (if is_head { 0 } else { split_q }) + supp.q_start as usize;
        let m = (supp.q_end.saturating_sub(supp.q_start) as usize).max(1);
        let tail = seq_len.saturating_sub(lead + m);
        let (l_c, r_c) = [(lead, tail), (tail, lead)][usize::from(supp.is_rc)];
        let clip_s = |n: usize| {
            if n > 0 {
                format!("{n}S")
            } else {
                String::new()
            }
        };
        let (ls, rs) = (clip_s(l_c), clip_s(r_c));
        let sa_tag = format!(
            "SA:Z:{chr_b},{},{st_c},{ls}{m}M{rs},{},0;",
            supp.start + 1,
            supp.mapq
        );
        let st = |rc: bool| [SpliceStrand::Forward, SpliceStrand::Reverse][usize::from(rc)];
        fusions.push(FusionCandidate {
            read_idx: r_idx,
            chrom_a: s5.chrom_id,
            breakpoint_a_0b: s5.end,
            strand_a: st(rc5),
            chrom_b: s3.chrom_id,
            breakpoint_b_0b: s3.start,
            strand_b: st(rc3),
            split_query_offset: u32::try_from(split_q).unwrap_or(0),
            sa_tag,
        });
    }
}

fn is_low_complexity_tail(seq: &[u8]) -> bool {
    let n = seq.len().min(32);
    let cnt = |c: u8| {
        seq[..n]
            .iter()
            .filter(|b| b.eq_ignore_ascii_case(&c))
            .count()
    };
    n == 0 || cnt(b'A') * 4 >= n * 3 || cnt(b'T') * 4 >= n * 3
}

#[inline]
fn aln_query_bounds(aln: &LongReadAlignment, seq_len: usize) -> (usize, usize) {
    let q_start = (aln.q_start as usize).min(seq_len);
    let sum_len: usize = aln.spans.iter().map(|s| (s.end - s.start) as usize).sum();
    let q_end = [q_start + sum_len, aln.q_end as usize][usize::from(aln.q_end > aln.q_start)];
    (q_start, q_end.min(seq_len))
}
