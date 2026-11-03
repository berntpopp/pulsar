//! Advanced splice-junction refinement (`v0.5.0`):
//! 1. **"1.1-Pass" Deferred Soft-Clip Rescue** (rescues `5..24 bp` terminal overhangs on novel junctions).
//! 2. **Seedless `AG..GT` Gap-Bridge Micro-Exon Scanner** (resolves unannotated `3..27 bp` internal micro-exons).
//! 3. **Bayesian `MaxEnt` PWM Splice Scoring & `ESPRESSO_C` Cohort Junction Snapping** (eliminates ONT `±1..10 bp` jitter).
//! 4. **Split-Chain Chimeric Gene Fusion (`SA:Z`) & Circular RNA (`circRNA` Back-Splicing `BSJ`) Detection**.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{VariantSplicedIndex, align_long_read};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{
    LongReadAlignment, insert_microexon_into_aln, scan_intron_for_microexon,
};
use crate::aligner_long_cigar::{
    find_exon_b_q_offset, is_canonical_splice_motif, orient_seq, populate_long_alignment_cigar,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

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
    let d = donor_0b as usize;
    let a = acceptor_0b as usize;
    if d + 6 > ref_seq.len() || a < 16 || a + 4 > ref_seq.len() || d < 3 {
        return 0.0;
    }
    let d0 = ref_seq[d].to_ascii_uppercase();
    let d1 = ref_seq[d + 1].to_ascii_uppercase();
    let a0 = ref_seq[a - 2].to_ascii_uppercase();
    let a1 = ref_seq[a - 1].to_ascii_uppercase();

    let is_rev = match strand {
        SpliceStrand::Reverse => true,
        SpliceStrand::Forward => false,
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => {
            matches!((d0, d1, a0, a1), (b'C', b'T', b'A', b'C'))
        }
    };
    if is_rev {
        score_reverse_pwm(ref_seq, d, a, (d0, d1, a0, a1))
    } else {
        score_forward_pwm(ref_seq, d, a, (d0, d1, a0, a1))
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
    if matches!(ref_seq[d + 2].to_ascii_uppercase(), b'A' | b'G') {
        score += 0.8;
    }
    let pyr = ref_seq[a.saturating_sub(16)..a.saturating_sub(3)]
        .iter()
        .filter(|&&b| matches!(b.to_ascii_uppercase(), b'C' | b'T'))
        .count();
    #[expect(clippy::cast_precision_loss, reason = "pyr count <= 13")]
    {
        score + (pyr as f32) * 0.2
    }
}

#[inline]
fn score_reverse_pwm(ref_seq: &[u8], d: usize, a: usize, core: (u8, u8, u8, u8)) -> f32 {
    let mut score = match core {
        (b'C', b'T', b'A', b'C') => 8.0,
        (b'C', b'T', b'G', b'C') => 4.5,
        (b'G', b'T', b'A', b'T') => 3.5,
        _ => return -4.0,
    };
    if ref_seq[a].eq_ignore_ascii_case(&b'C') {
        score += 1.0;
    }
    if ref_seq[a + 1].eq_ignore_ascii_case(&b'T') {
        score += 0.6;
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
    {
        score + (pur as f32) * 0.2
    }
}

/// Run the 4-stage splice refinement pipeline (`ESPRESSO_C` snapping, micro-exon recovery,
/// `1.1-Pass` soft-clip rescue, and fusion/`circRNA` `BSJ` detection) on long-read alignments in-place.
pub fn refine_long_cohort_splicing<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &AlignConfig,
) -> SpliceRefineReport {
    let had_cigars = alignments.iter().flatten().any(|a| !a.cigar.is_empty());
    let snapped_junctions = snap_noisy_long_junctions(index, alignments);
    let recovered_microexons = resolve_gap_microexons(index, reads, alignments);
    let rescued_softclip_overhangs = rescue_deferred_softclips_long(index, reads, alignments);
    if had_cigars && (snapped_junctions > 0 || rescued_softclip_overhangs > 0) {
        reads
            .par_iter()
            .zip(alignments.par_iter_mut())
            .for_each(|(read, aln_opt)| {
                if let Some(aln) = aln_opt.as_mut()
                    && aln.cigar.is_empty()
                    && let Some(chr) = index.chroms.get(usize::from(aln.chrom_id))
                {
                    let seq = orient_seq(read.as_ref(), aln.is_rc);
                    populate_long_alignment_cigar(&chr.ref_seq, &seq, aln);
                }
            });
    }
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
                    && c_don > aln.spans[j_idx].start
                    && c_acc < aln.spans[j_idx + 1].end
                {
                    aln.spans[j_idx].end = c_don;
                    aln.spans[j_idx + 1].start = c_acc;
                    j.donor_pos = c_don;
                    j.acceptor_pos = c_acc;
                    j.strand = c_st;
                    snapped += 1;
                }
            }
            if snapped > 0 {
                aln.cigar.clear();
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
    if cnt >= 3 {
        return true;
    }
    let is_can = is_canonical_splice_motif(ref_seq, d_pos, a_pos);
    if is_can && cnt >= 2 {
        return true;
    }
    let dist = c_don.abs_diff(d_pos) + c_acc.abs_diff(a_pos);
    if is_can && (3..=15).contains(&dist) {
        let own_pwm = score_splice_motif_pwm(ref_seq, d_pos, a_pos, orig_st);
        let strong_pwm = score_splice_motif_pwm(ref_seq, c_don, c_acc, c_st);
        return own_pwm > 0.0 && own_pwm + 4.0 >= strong_pwm;
    }
    false
}

type JuncCountMap = FxHashMap<(u8, u32, u32), (u32, SpliceStrand)>;

fn build_consensus_junctions(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
) -> (JuncCountMap, Vec<(u8, u32, u32, SpliceStrand)>) {
    let mut junc_counts: JuncCountMap = FxHashMap::default();
    for aln in alignments.iter().flatten() {
        for j in &aln.junctions {
            let entry = junc_counts
                .entry((aln.chrom_id, j.donor_pos, j.acceptor_pos))
                .or_insert((0, j.strand));
            entry.0 = entry.0.saturating_add(1);
        }
    }
    let observed_keys: Vec<(u8, u32)> = junc_counts.keys().map(|&(c, d, _)| (c, d)).collect();
    for (cid, d_pos) in observed_keys {
        if let Some(chr) = index.chroms.get(usize::from(cid)) {
            let (lo, hi) = (d_pos.saturating_sub(15), d_pos.saturating_add(15));
            let s = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo);
            for &(don, acc, strand) in chr.annotated_donors[s..].iter().take_while(|d| d.0 <= hi) {
                let e = junc_counts.entry((cid, don, acc)).or_insert((0, strand));
                e.0 = e.0.saturating_add(100);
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

/// Stage 2: Seedless `AG..GT` Gap-Bridge Micro-Exon Scanner (`6..=30 bp` internal micro-exons).
pub fn resolve_gap_microexons<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let cands: Vec<_> = reads
        .par_iter()
        .zip(alignments.par_iter())
        .map(|(read, aln_opt)| {
            let aln = aln_opt.as_ref()?;
            if aln.spans.len() < 2 || aln.junctions.is_empty() {
                return None;
            }
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            find_read_microexon(&chr.ref_seq, &seq, aln)
                .map(|(i, me_pos, me_end, st)| (aln.chrom_id, i, me_pos, me_end, st))
        })
        .collect();
    let mut counts: FxHashMap<(u8, u32, u32), u32> = FxHashMap::default();
    for &(cid, _, me_pos, me_end, _) in cands.iter().flatten() {
        *counts.entry((cid, me_pos, me_end)).or_insert(0) += 1;
    }
    let mut recovered = 0usize;
    for ((read, aln_opt), cand_opt) in reads.iter().zip(alignments.iter_mut()).zip(cands) {
        let (Some(aln), Some((cid, i, me_pos, me_end, st))) = (aln_opt.as_mut(), cand_opt) else {
            continue;
        };
        let Some(chr) = index.chroms.get(usize::from(cid)) else {
            continue;
        };
        let is_gtf = chr
            .annotated_acceptors
            .binary_search_by_key(&me_pos, |&(a, _, _)| a)
            .is_ok()
            && chr
                .annotated_donors
                .binary_search_by_key(&me_end, |&(d, _, _)| d)
                .is_ok();
        if counts.get(&(cid, me_pos, me_end)).copied().unwrap_or(0) >= 2 || is_gtf {
            insert_microexon_into_aln(aln, i, me_pos, me_end, st);
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            populate_long_alignment_cigar(&chr.ref_seq, &seq, aln);
            recovered += 1;
        }
    }
    recovered
}

fn find_read_microexon(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &LongReadAlignment,
) -> Option<(usize, u32, u32, SpliceStrand)> {
    if aln.spans.len() < 2 || aln.junctions.is_empty() {
        return None;
    }
    let mut q_off = find_initial_q_offset(ref_seq, seq, &aln.spans[0]);
    let n_pairs = aln.junctions.len().min(aln.spans.len().saturating_sub(1));
    for i in 0..n_pairs {
        let (span_a, span_b) = (aln.spans[i], aln.spans[i + 1]);
        let len_a = (span_a.end - span_a.start) as usize;
        let Some(q_after_a) = find_exon_a_end_q_offset(ref_seq, seq, &span_a, q_off + len_a) else {
            q_off = q_off.saturating_add(len_a);
            continue;
        };
        if q_after_a + 12 >= seq.len() {
            break;
        }
        let Some(qb) = find_exon_b_q_offset(ref_seq, seq, &span_b, q_after_a) else {
            q_off = q_after_a;
            continue;
        };
        let micro_len = qb.saturating_sub(q_after_a);
        let st = aln.junctions[i].strand;
        if (6..=30).contains(&micro_len)
            && let Some(me_pos) = scan_intron_for_microexon(
                ref_seq,
                span_a.end,
                span_b.start,
                &seq[q_after_a..qb],
                st,
            )
        {
            let me_end = me_pos + u32::try_from(micro_len).unwrap_or(0);
            return Some((i, me_pos, me_end, st));
        }
        q_off = qb;
    }
    None
}

/// Stage 3 ("1.1-Pass" Deferred Soft-Clip Rescue): Build a dynamic table of novel splice junctions
/// discovered in Pass 1 and rescue `5..=24 bp` terminal overhangs on reads that stopped at a novel donor/acceptor.
pub fn rescue_deferred_softclips_long<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let mut novel_donors: FxHashMap<(u8, u32), (u32, SpliceStrand, u32)> = FxHashMap::default();
    let mut novel_acceptors: FxHashMap<(u8, u32), (u32, SpliceStrand, u32)> = FxHashMap::default();
    for aln in alignments.iter().flatten() {
        for j in &aln.junctions {
            novel_donors
                .entry((aln.chrom_id, j.donor_pos))
                .or_insert((j.acceptor_pos, j.strand, 0))
                .2 += 1;
            novel_acceptors
                .entry((aln.chrom_id, j.acceptor_pos))
                .or_insert((j.donor_pos, j.strand, 0))
                .2 += 1;
        }
    }
    reads
        .par_iter()
        .zip(alignments.par_iter_mut())
        .filter_map(|(read, aln_opt)| {
            let aln = aln_opt.as_mut()?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let rescued = try_rescue_right_softclip(&chr.ref_seq, &seq, aln, &novel_donors)
                || try_rescue_left_softclip(&chr.ref_seq, &seq, aln, &novel_acceptors);
            if rescued {
                aln.cigar.clear();
            }
            rescued.then_some(1usize)
        })
        .sum()
}

fn try_rescue_right_softclip(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &mut LongReadAlignment,
    novel_donors: &FxHashMap<(u8, u32), (u32, SpliceStrand, u32)>,
) -> bool {
    let Some(&last_span) = aln.spans.last() else {
        return false;
    };
    let total_aligned: usize = aln.spans.iter().map(|s| (s.end - s.start) as usize).sum();
    let q_start = find_initial_q_offset(ref_seq, seq, &aln.spans[0]);
    let q_end = q_start + total_aligned;
    let tail_len = seq.len().saturating_sub(q_end);
    if !(5..=24).contains(&tail_len) {
        return false;
    }
    for delta in -4i32..=4i32 {
        let cand_don = last_span.end.saturating_add_signed(delta);
        let Some(&(acc, strand, cnt)) = novel_donors.get(&(aln.chrom_id, cand_don)) else {
            continue;
        };
        if cnt == 0 || cand_don <= last_span.start + 8 {
            continue;
        }
        let adj_q = q_end.saturating_add_signed(delta as isize);
        let rem = seq.len().saturating_sub(adj_q);
        if !(5..=24).contains(&rem) || (acc as usize) + rem > ref_seq.len() {
            continue;
        }
        let mm = seq[adj_q..adj_q + rem]
            .iter()
            .zip(ref_seq[acc as usize..(acc as usize) + rem].iter())
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .count();
        if mm <= 1 {
            let rem_u16 = u16::try_from(rem).unwrap_or(u16::MAX);
            let new_end = acc + u32::from(rem_u16);
            if let Some(last_mut) = aln.spans.last_mut() {
                last_mut.end = cand_don;
            }
            aln.spans.push(AlignedSpan {
                start: acc,
                end: new_end,
                matched_bases: u16::try_from(rem - mm).unwrap_or(0),
            });
            aln.junctions.push(CandidateJunction {
                donor_pos: cand_don,
                acceptor_pos: acc,
                strand,
                left_anchor: u16::try_from(cand_don - last_span.start).unwrap_or(u16::MAX),
                right_anchor: rem_u16,
            });
            aln.end = new_end;
            return true;
        }
    }
    false
}

fn try_rescue_left_softclip(
    ref_seq: &[u8],
    seq: &[u8],
    aln: &mut LongReadAlignment,
    novel_acceptors: &FxHashMap<(u8, u32), (u32, SpliceStrand, u32)>,
) -> bool {
    let Some(&first_span) = aln.spans.first() else {
        return false;
    };
    let q_start = find_initial_q_offset(ref_seq, seq, &first_span);
    if !(5..=24).contains(&q_start) {
        return false;
    }
    for delta in -4i32..=4i32 {
        let cand_acc = first_span.start.saturating_add_signed(delta);
        let Some(&(don, strand, cnt)) = novel_acceptors.get(&(aln.chrom_id, cand_acc)) else {
            continue;
        };
        if cnt == 0 || cand_acc + 8 >= first_span.end {
            continue;
        }
        let adj_q = q_start.saturating_add_signed(delta as isize);
        if !(5..=24).contains(&adj_q) || (don as usize) < adj_q {
            continue;
        }
        let r_start = (don as usize) - adj_q;
        let mm = seq[..adj_q]
            .iter()
            .zip(ref_seq[r_start..don as usize].iter())
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .count();
        if mm <= 1 {
            let new_start = u32::try_from(r_start).unwrap_or(0);
            aln.spans[0].start = cand_acc;
            aln.spans.insert(
                0,
                AlignedSpan {
                    start: new_start,
                    end: don,
                    matched_bases: u16::try_from(adj_q - mm).unwrap_or(0),
                },
            );
            aln.junctions.insert(
                0,
                CandidateJunction {
                    donor_pos: don,
                    acceptor_pos: cand_acc,
                    strand,
                    left_anchor: u16::try_from(adj_q).unwrap_or(u16::MAX),
                    right_anchor: u16::try_from(first_span.end - cand_acc).unwrap_or(u16::MAX),
                },
            );
            aln.start = new_start;
            return true;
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
    let supp_hits: Vec<(usize, usize, LongReadAlignment)> = reads
        .par_iter()
        .zip(alignments.par_iter())
        .enumerate()
        .filter_map(|(r_idx, (read, aln_opt))| {
            let aln = aln_opt.as_ref()?;
            let chr = index.chroms.get(usize::from(aln.chrom_id))?;
            let seq = orient_seq(read.as_ref(), aln.is_rc);
            let total_aligned: usize = aln.spans.iter().map(|s| (s.end - s.start) as usize).sum();
            let q_start = find_initial_q_offset(&chr.ref_seq, &seq, &aln.spans[0]);
            let q_end = (q_start + total_aligned).min(seq.len());
            let rem_tail = seq.len().saturating_sub(q_end);
            if !(35..=400).contains(&rem_tail) || total_aligned + 45 >= seq.len() {
                return None;
            }
            let tail_seq = &seq[q_end..];
            (!is_low_complexity_tail(tail_seq))
                .then(|| align_long_read(index, tail_seq, cfg))
                .flatten()
                .map(|sub_aln| (r_idx, q_end, sub_aln))
        })
        .collect();

    let mut fusions = Vec::new();
    let mut bsj_counts: FxHashMap<(u8, u32, u32, SpliceStrand), u32> = FxHashMap::default();
    for (r_idx, q_end, sub_aln) in &supp_hits {
        if let Some(aln) = alignments.get(*r_idx).and_then(Option::as_ref) {
            classify_supplementary_split(
                index,
                (*r_idx, *q_end),
                (aln, sub_aln),
                (&mut fusions, &mut bsj_counts),
            );
        }
    }
    let mut circ_rnas: Vec<BackSpliceCircRna> = bsj_counts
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
    (r_idx, split_q): (usize, usize),
    (primary, supp): (&LongReadAlignment, &LongReadAlignment),
    (fusions, bsj_counts): SplitOut<'_>,
) {
    if supp.mapq < 20 {
        return;
    }
    if supp.chrom_id == primary.chrom_id && !supp.is_rc && supp.end <= primary.start {
        let dist = primary.end.saturating_sub(supp.start);
        if dist <= 100_000 {
            let st = primary
                .junctions
                .first()
                .map_or(SpliceStrand::Forward, |j| j.strand);
            *bsj_counts
                .entry((primary.chrom_id, primary.end, supp.start, st))
                .or_insert(0) += 1;
            return;
        }
    }
    if supp.chrom_id != primary.chrom_id || supp.start.abs_diff(primary.end) > 500_000 {
        let chr_b = index
            .chroms
            .get(usize::from(supp.chrom_id))
            .map_or("chr?", |c| c.name.as_str());
        let st_c = if supp.is_rc { '-' } else { '+' };
        let supp_len: u32 = supp.spans.iter().map(|s| s.end - s.start).sum();
        let sa_tag = format!(
            "SA:Z:{chr_b},{},{st_c},{split_q}S{supp_len}M,{},0;",
            supp.start + 1,
            supp.mapq
        );
        let st_of = |rc: bool| {
            if rc {
                SpliceStrand::Reverse
            } else {
                SpliceStrand::Forward
            }
        };
        fusions.push(FusionCandidate {
            read_idx: r_idx,
            chrom_a: primary.chrom_id,
            breakpoint_a_0b: primary.end,
            strand_a: st_of(primary.is_rc),
            chrom_b: supp.chrom_id,
            breakpoint_b_0b: supp.start,
            strand_b: st_of(supp.is_rc),
            split_query_offset: u32::try_from(split_q).unwrap_or(0),
            sa_tag,
        });
    }
}

fn is_low_complexity_tail(seq: &[u8]) -> bool {
    let n = seq.len().min(32);
    let a = seq[..n]
        .iter()
        .filter(|&&b| b.eq_ignore_ascii_case(&b'A'))
        .count();
    let t = seq[..n]
        .iter()
        .filter(|&&b| b.eq_ignore_ascii_case(&b'T'))
        .count();
    n == 0 || a * 4 >= n * 3 || t * 4 >= n * 3
}

fn find_initial_q_offset(ref_seq: &[u8], seq: &[u8], first_span: &AlignedSpan) -> usize {
    find_exon_b_q_offset(ref_seq, seq, first_span, 0).unwrap_or(0)
}

fn find_exon_a_end_q_offset(
    ref_seq: &[u8],
    seq: &[u8],
    span_a: &AlignedSpan,
    q_est: usize,
) -> Option<usize> {
    let r_end = span_a.end as usize;
    if r_end < 9 || r_end > ref_seq.len() || seq.len() < 9 {
        return None;
    }
    let probe = &ref_seq[r_end - 9..r_end];
    let lo = q_est.saturating_sub(20).max(9);
    let hi = (q_est + 20).min(seq.len());
    (lo..=hi)
        .filter(|&q| seq[q - 9..q].eq_ignore_ascii_case(probe))
        .min_by_key(|&q| q.abs_diff(q_est))
}
