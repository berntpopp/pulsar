//! Gene fusions and back-spliced `circRNA` junctions from the clipped ends of long-read alignments.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongCoreOpts, LongReadAlignment, align_long_read_core};
use crate::aligner_long_cigar::{
    CIGAR_OP_S, cigar_to_string, orient_seq, populate_long_alignment_cigar, push_cigar_op,
};
use crate::fusion_flank::partner_flanks_similar;
use crate::seq_flat::ReadSeqs;
use crate::splice_refine::aln_query_bounds;
use crate::splicing::SpliceStrand;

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

/// Stage 4: Split-Chain Chimeric Gene Fusion (`SA:Z`) & Circular RNA (`circRNA` Back-Splicing `BSJ`) Detector.
#[must_use]
pub fn detect_fusions_and_circrna<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
) -> (Vec<FusionCandidate>, Vec<BackSpliceCircRna>) {
    detect_fusions_and_circrna_with_spans(index, reads, alignments, cfg, None)
}

/// Stage 4 with optional per-chrom sorted transcript spans (`(start_0b, end_0b)`):
/// when spans are available for a contig, `circRNA` requires a single span covering both
/// breakpoints, and same-strand `< 500 kb` splits in distinct spans are accepted as fusions unless
/// they are collinear and as short as an unannotated intron (half of `max_intron_len`).
#[must_use]
pub fn detect_fusions_and_circrna_with_spans<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
    tx_spans: Option<&[Vec<(u32, u32)>]>,
) -> (Vec<FusionCandidate>, Vec<BackSpliceCircRna>) {
    detect_fusions_and_circrna_store(index, reads, alignments, cfg, tx_spans)
}

/// [`detect_fusions_and_circrna_with_spans`] over any [`ReadSeqs`] store.
#[must_use]
pub fn detect_fusions_and_circrna_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
    tx_spans: Option<&[Vec<(u32, u32)>]>,
) -> (Vec<FusionCandidate>, Vec<BackSpliceCircRna>) {
    // Partners are annotated genes: without the annotation bonus a spliced partner segment loses
    // to its processed pseudogene or falls below the `MAPQ` 20 gate (RPS27, #364/#365); for the same
    // reason no annotation-blind second opinion (it lost 2 B7 cDNA fusions, #365).
    let mut cfg = *cfg;
    cfg.junction.neutral_rank = false;
    let opts = LongCoreOpts {
        emit_cigar: false,
        second_opinion: false,
    };
    let supp_hits: Vec<_> = alignments
        .par_iter()
        .enumerate()
        .map_init(Vec::new, |seq_buf, (r_idx, aln_opt)| {
            let aln = aln_opt.as_ref()?;
            let bounds = clipped_bounds(aln, reads.seq_len(r_idx))?;
            reads
                .with_seq(r_idx, seq_buf, |raw| {
                    align_best_clip(index, raw, (aln, bounds), &cfg, opts)
                })
                .map(|(split_q, len, is_head, subs)| (r_idx, split_q, len, is_head, subs))
        })
        .flatten()
        .collect();

    let (mut fusions, mut bsj_counts) = (Vec::new(), FxHashMap::default());
    for &(r_idx, split_q, seq_len, is_head, (ref sub, ref full)) in &supp_hits {
        if let Some(aln) = alignments.get(r_idx).and_then(Option::as_ref) {
            let spans = tx_spans
                .and_then(|s| s.get(usize::from(aln.chrom_id)))
                .map_or(&[][..], Vec::as_slice);
            let m = (r_idx, split_q, seq_len, is_head);
            classify_supplementary_split(
                index,
                (spans, cfg.max_intron_len >> 1),
                m,
                (aln, sub, full),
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
    circ_rnas.sort_by_key(|c| (c.chrom_id, c.acceptor_0b, c.donor_0b, c.strand));
    (fusions, circ_rnas)
}

/// The aligned query range of a read with an unaligned end long enough for a second alignment.
fn clipped_bounds(aln: &LongReadAlignment, r_len: usize) -> Option<(usize, usize)> {
    let (q_start, q_end) = aln_query_bounds(aln, r_len);
    let rem_tail = r_len.saturating_sub(q_end);
    let covered = q_end.saturating_sub(q_start) + 45 >= r_len || (rem_tail < 35 && q_start < 35);
    (!covered).then_some((q_start, q_end))
}

/// The better clipped end of a read: `(split, read length, is head, (alignment, same with CIGAR))`.
/// Calls use the first alignment; the second, with its exact ends, `CIGAR` and `NM`, is written out.
fn align_best_clip(
    index: &VariantSplicedIndex,
    raw_read: &[u8],
    (aln, (q_start, q_end)): (&LongReadAlignment, (usize, usize)),
    cfg: &AlignConfig,
    opts: LongCoreOpts,
) -> Option<(usize, usize, bool, (LongReadAlignment, LongReadAlignment))> {
    let r_len = raw_read.len();
    let rem_tail = r_len.saturating_sub(q_end);
    let _chr = index.chroms.get(usize::from(aln.chrom_id))?;
    let seq = orient_seq(raw_read, aln.is_rc);
    let (tail, head) = (
        (&seq[q_end..], q_end, false),
        (&seq[..q_start], q_start, true),
    );
    let order = if q_start > rem_tail {
        [head, tail]
    } else {
        [tail, head]
    };
    order.into_iter().find_map(|(sub_seq, split_q, is_head)| {
        (!is_low_complexity_tail(sub_seq))
            .then(|| align_long_read_core(index, sub_seq, cfg, opts))
            .flatten()
            .filter(|s| s.mapq >= 20)
            .and_then(|sub| {
                let chr = index.chroms.get(usize::from(sub.chrom_id))?;
                let mut full = sub.clone();
                let oriented = orient_seq(sub_seq, sub.is_rc);
                populate_long_alignment_cigar(&chr.ref_seq, &oriented, &mut full);
                Some((split_q, seq.len(), is_head, (sub, full)))
            })
    })
}

fn span_relation(spans: &[(u32, u32)], a: u32, b: u32) -> (bool, bool, bool) {
    if spans.is_empty() {
        return (false, false, false);
    }
    let in_span = |p: u32| {
        let hi = spans.partition_point(|&(s, _)| s <= p);
        spans[..hi].iter().any(|&(_, e)| p <= e)
    };
    let (in_a, in_b) = (in_span(a), in_span(b));
    let (lo, hi_p) = (a.min(b), a.max(b));
    let same = in_a
        && in_b
        && spans[..spans.partition_point(|&(s, _)| s <= lo)]
            .iter()
            .any(|&(_, e)| hi_p <= e);
    (same, !same && in_a && in_b, in_a || in_b)
}

type SplitOut<'a> = (
    &'a mut Vec<FusionCandidate>,
    &'a mut FxHashMap<(u8, u32, u32, SpliceStrand), u32>,
);

pub(crate) fn classify_supplementary_split(
    index: &VariantSplicedIndex,
    (chrom_spans, max_novel_intron): (&[(u32, u32)], u32),
    (r_idx, split_q, seq_len, is_head): (usize, usize, usize, bool),
    (primary, supp, full): (&LongReadAlignment, &LongReadAlignment, &LongReadAlignment),
    (fusions, bsj_counts): SplitOut<'_>,
) {
    let sub_len = [seq_len - split_q, split_q][usize::from(is_head)];
    let m = (supp.q_end.saturating_sub(supp.q_start) as usize).max(1);
    let supp_lead = [
        supp.q_start as usize,
        sub_len.saturating_sub(supp.q_end as usize),
    ][usize::from(supp.is_rc)];
    let split_gap = [supp_lead, sub_len.saturating_sub(supp_lead + m)][usize::from(is_head)];
    if supp.mapq < 20 || split_gap > 30 {
        return;
    }
    let actual_supp_rc = primary.is_rc ^ supp.is_rc;
    let ((s5, rc5), (s3, rc3)) = [
        ((primary, primary.is_rc), (supp, actual_supp_rc)),
        ((supp, actual_supp_rc), (primary, primary.is_rc)),
    ][usize::from(is_head)];
    let bp_supp = [supp.start, supp.end][usize::from(supp.is_rc != is_head)];
    let (bp_a, bp_b) = [(primary.end, bp_supp), (bp_supp, primary.start)][usize::from(is_head)];
    let same_cs = supp.chrom_id == primary.chrom_id && !supp.is_rc;
    let (same_span, distinct_spans, any_in_span) = span_relation(chrom_spans, bp_a, bp_b);
    if same_cs
        && s3.start <= s5.start
        && s5.end.saturating_sub(s3.start) <= 100_000
        && (chrom_spans.is_empty() || same_span || !any_in_span)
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
    let (p_end, s_end) = (
        (primary.chrom_id, [bp_a, bp_b][usize::from(is_head)], false),
        (supp.chrom_id, bp_supp, supp.is_rc),
    );
    let (end_a, end_b) = [(p_end, s_end), (s_end, p_end)][usize::from(is_head)];
    // Reads whose end exon chains align this step as an unannotated intron: so does this one.
    let intron = same_cs && bp_b > bp_a && bp_b - bp_a <= max_novel_intron;
    if (!same_cs || (distinct_spans && !intron) || bp_b.abs_diff(bp_a) > 500_000)
        && !partner_flanks_similar(index, end_a, end_b)
    {
        let rest = [(split_q, 0), (0, seq_len - split_q)][usize::from(is_head)];
        let sa_tag = supp_sa_tag(index, full, actual_supp_rc, rest);
        let st = |rc: bool| [SpliceStrand::Forward, SpliceStrand::Reverse][usize::from(rc)];
        let ends = [(s5.chrom_id, bp_a, st(rc5)), (s3.chrom_id, bp_b, st(rc3))];
        fusions.push(read_order_candidate(
            (r_idx, split_q),
            ends,
            primary.is_rc,
            sa_tag,
        ));
    }
}

/// The candidate of a split whose `ends` follow the primary's genome strand: `a` is the read's own
/// 5' part, so a reverse-strand primary swaps them.
fn read_order_candidate(
    (read_idx, split_q): (usize, usize),
    mut ends: [(u8, u32, SpliceStrand); 2],
    is_rc: bool,
    sa_tag: String,
) -> FusionCandidate {
    if is_rc {
        ends.reverse();
    }
    let [a, b] = ends;
    FusionCandidate {
        read_idx,
        chrom_a: a.0,
        breakpoint_a_0b: a.1,
        strand_a: a.2,
        chrom_b: b.0,
        breakpoint_b_0b: b.1,
        strand_b: b.2,
        split_query_offset: u32::try_from(split_q).unwrap_or(0),
        sa_tag,
    }
}

/// `SA:Z` tag of the supplementary part of a read, which has `before` and `after` more bases on its
/// two sides (in the orientation of the primary).
fn supp_sa_tag(
    index: &VariantSplicedIndex,
    supp: &LongReadAlignment,
    actual_supp_rc: bool,
    (before, after): (usize, usize),
) -> String {
    let chr_b = index
        .chroms
        .get(usize::from(supp.chrom_id))
        .map_or("chr?", |c| c.name.as_str());
    let st_c = ['+', '-'][usize::from(actual_supp_rc)];
    let [l_c, r_c] = if supp.is_rc {
        [after, before]
    } else {
        [before, after]
    }
    .map(|n| u32::try_from(n).unwrap_or(0));
    let mut cigar = Vec::with_capacity(supp.cigar.len() + 2);
    push_cigar_op(&mut cigar, l_c, CIGAR_OP_S);
    for &w in &supp.cigar {
        push_cigar_op(&mut cigar, w >> 4, w & 0xF);
    }
    push_cigar_op(&mut cigar, r_c, CIGAR_OP_S);
    let (pos_b, cig_b) = (supp.start + 1, cigar_to_string(&cigar));
    let (mq, nm) = (supp.mapq, supp.nm);
    format!("SA:Z:{chr_b},{pos_b},{st_c},{cig_b},{mq},{nm};")
}

fn is_low_complexity_tail(seq: &[u8]) -> bool {
    let n = seq.len();
    let cnt = |c: u8| seq.iter().filter(|b| b.eq_ignore_ascii_case(&c)).count();
    n < 35 || cnt(b'A') * 4 >= n * 3 || cnt(b'T') * 4 >= n * 3
}
