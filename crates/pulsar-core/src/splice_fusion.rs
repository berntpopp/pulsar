//! Gene fusions and back-spliced `circRNA` junctions from the clipped ends of long-read alignments.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongCoreOpts, LongReadAlignment, align_long_read_core};
use crate::aligner_long_cigar::orient_seq;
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
/// breakpoints, and same-strand `< 500 kb` splits in distinct spans are accepted as fusions.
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
            reads
                .with_seq(r_idx, seq_buf, |raw| {
                    align_best_clip(index, raw, aln, &cfg, opts)
                })
                .map(|(split_q, len, is_head, sub)| (r_idx, split_q, len, is_head, sub))
        })
        .flatten()
        .collect();

    let (mut fusions, mut bsj_counts) = (Vec::new(), FxHashMap::default());
    for &(r_idx, split_q, seq_len, is_head, ref sub) in &supp_hits {
        if let Some(aln) = alignments.get(r_idx).and_then(Option::as_ref) {
            let spans = tx_spans
                .and_then(|s| s.get(usize::from(aln.chrom_id)))
                .map_or(&[][..], Vec::as_slice);
            let m = (r_idx, split_q, seq_len, is_head);
            classify_supplementary_split(
                index,
                spans,
                m,
                (aln, sub),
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

fn align_best_clip(
    index: &VariantSplicedIndex,
    raw_read: &[u8],
    aln: &LongReadAlignment,
    cfg: &AlignConfig,
    opts: LongCoreOpts,
) -> Option<(usize, usize, bool, LongReadAlignment)> {
    let r_len = raw_read.len();
    let (q_start, q_end) = aln_query_bounds(aln, r_len);
    let rem_tail = r_len.saturating_sub(q_end);
    if q_end.saturating_sub(q_start) + 45 >= r_len || (rem_tail < 35 && q_start < 35) {
        return None;
    }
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
            .map(|sub| (split_q, seq.len(), is_head, sub))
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
    chrom_spans: &[(u32, u32)],
    (r_idx, split_q, seq_len, is_head): (usize, usize, usize, bool),
    (primary, supp): (&LongReadAlignment, &LongReadAlignment),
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
    if (!same_cs || distinct_spans || bp_b.abs_diff(bp_a) > 500_000)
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
