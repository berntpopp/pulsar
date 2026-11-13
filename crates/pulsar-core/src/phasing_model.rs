//! Short-read paired-end to pseudo-long-read phasing adapter (`#327`).
use crate::aligner::MateAlignment;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::orient_seq;
use crate::splicing::{AlignedSpan, CandidateJunction, HaplotypeTag};
impl AlignedSpan {
    /// Aligned query base length for this span (`matched_bases` when non-zero, else `end - start`).
    #[inline]
    #[must_use]
    pub const fn q_len(&self) -> u32 {
        if self.matched_bases > 0 {
            self.matched_bases as u32
        } else {
            self.end.saturating_sub(self.start)
        }
    }
}
/// Sentinel `dp_score` indicating an unstranded short-read pseudo-long alignment.
pub const PSEUDO_LONG_UNSTRANDED: i32 = i32::MIN;
/// Sentinel `dp_score` indicating a library-stranded short-read pseudo-long alignment.
pub const PSEUDO_LONG_STRANDED: i32 = i32::MIN + 1;
/// Return `true` iff `dp_score` marks a short-read [`pair_to_pseudo_long`] alignment.
#[inline]
#[must_use]
pub const fn is_pseudo_long_score(dp_score: i32) -> bool {
    dp_score <= PSEUDO_LONG_STRANDED
}
struct OrientedMateSlice {
    chrom_id: u8,
    is_rc: bool,
    mapq: u8,
    nm: u8,
    seq: Vec<u8>,
    qual: Vec<u8>,
    spans: Vec<AlignedSpan>,
    junctions: Vec<CandidateJunction>,
}

/// Convert a short-read pair `(m1, m2)` and raw `(seq, qual)` tuples `(r1, r2)` into a forward-genomic
/// pseudo-long read `(q_merged, LongReadAlignment)` for VCF-free variant discovery, phasing, and `ASJ`.
///
/// `strandedness`: `0` = unstranded, `1` = forward/sense (`R1` sense), `2` = reverse/dUTP (`R2` sense).
#[must_use]
pub fn pair_to_pseudo_long(
    m1: Option<&MateAlignment>,
    m2: Option<&MateAlignment>,
    r1: (&[u8], &[u8]),
    r2: (&[u8], &[u8]),
    strandedness: u8,
) -> Option<(Vec<u8>, LongReadAlignment)> {
    let s1 = m1.and_then(|m| extract_mate_slice(m, r1));
    let s2 = m2.and_then(|m| extract_mate_slice(m, r2));
    let tx_is_rc = infer_pair_rc(m1, m2, strandedness);
    let dp_sentinel = if strandedness == 0 {
        PSEUDO_LONG_UNSTRANDED
    } else {
        PSEUDO_LONG_STRANDED
    };
    match (s1, s2) {
        (None, None) => None,
        (Some(s), None) | (None, Some(s)) => Some(single_slice_to_long(s, tx_is_rc, dp_sentinel)),
        (Some(a), Some(b)) if a.chrom_id != b.chrom_id => {
            let pick = if (a.mapq, b.nm) >= (b.mapq, a.nm) {
                a
            } else {
                b
            };
            Some(single_slice_to_long(pick, tx_is_rc, dp_sentinel))
        }
        (Some(a), Some(b)) => Some(merge_same_chrom_mates(a, b, tx_is_rc, dp_sentinel)),
    }
}

fn infer_pair_rc(m1: Option<&MateAlignment>, m2: Option<&MateAlignment>, strandedness: u8) -> bool {
    match strandedness {
        1 => m1.map_or_else(|| m2.is_some_and(|m| !m.is_rc), |m| m.is_rc),
        2 => m1.map_or_else(|| m2.is_some_and(|m| m.is_rc), |m| !m.is_rc),
        _ => m1.is_some_and(|a| a.is_rc) && m2.is_none_or(|b| b.is_rc),
    }
}

fn extract_mate_slice(
    m: &MateAlignment,
    (raw_seq, raw_qual): (&[u8], &[u8]),
) -> Option<OrientedMateSlice> {
    if m.span_cnt == 0 || raw_seq.is_empty() {
        return None;
    }
    let full_seq = orient_seq(raw_seq, m.is_rc);
    let mut full_qual: Vec<u8> = if raw_qual.len() == raw_seq.len() {
        raw_qual.to_vec()
    } else {
        vec![b'I'; raw_seq.len()]
    };
    if m.is_rc {
        full_qual.reverse();
    }
    let r_s = usize::from(m.r_start).min(full_seq.len());
    let raw_e = usize::from(m.r_end_u16());
    let r_e = if raw_e > r_s {
        raw_e.min(full_seq.len())
    } else {
        full_seq.len()
    };
    if r_e <= r_s {
        return None;
    }
    let seq = full_seq[r_s..r_e].to_vec();
    let qual = full_qual[r_s..r_e].to_vec();
    let spans = normalize_mate_spans(m, seq.len());
    if spans.is_empty() {
        return None;
    }
    Some(OrientedMateSlice {
        chrom_id: m.chrom_id,
        is_rc: m.is_rc,
        mapq: m.mapq(),
        nm: m.nm(),
        seq,
        qual,
        spans,
        junctions: m.junctions_slice().to_vec(),
    })
}

fn normalize_mate_spans(m: &MateAlignment, q_len: usize) -> Vec<AlignedSpan> {
    let raw = m.spans_slice();
    if raw.is_empty() || q_len == 0 {
        return Vec::new();
    }
    let q_u16 = u16::try_from(q_len).unwrap_or(u16::MAX);
    if raw.len() == 1 {
        return vec![AlignedSpan::new(raw[0].start, raw[0].end, q_u16)];
    }
    let mut out: Vec<AlignedSpan> = raw
        .iter()
        .map(|s| {
            let g_len = u16::try_from(s.end.saturating_sub(s.start)).unwrap_or(0);
            AlignedSpan::new(
                s.start,
                s.end,
                if s.matched_bases > 0 {
                    s.matched_bases
                } else {
                    g_len
                },
            )
        })
        .collect();
    let sum_first: u16 = out[..out.len() - 1].iter().map(|s| s.matched_bases).sum();
    if let Some(last) = out.last_mut() {
        last.matched_bases = q_u16.saturating_sub(sum_first).max(1);
    }
    out
}

fn single_slice_to_long(
    s: OrientedMateSlice,
    tx_is_rc: bool,
    dp_sentinel: i32,
) -> (Vec<u8>, LongReadAlignment) {
    let start = s.spans.first().map_or(0, |sp| sp.start);
    let end = s.spans.last().map_or(0, |sp| sp.end);
    let q_end = u32::try_from(s.seq.len()).unwrap_or(0);
    let is_rc = if s.junctions.is_empty() && dp_sentinel == PSEUDO_LONG_UNSTRANDED {
        s.is_rc
    } else {
        tx_is_rc
    };
    let aln = LongReadAlignment {
        chrom_id: s.chrom_id,
        is_rc,
        start,
        end,
        q_start: 0,
        q_end,
        mapq: s.mapq,
        chain_score: i32::from(s.mapq),
        dp_score: dp_sentinel,
        nm: u32::from(s.nm),
        is_secondary: false,
        haplotype: HaplotypeTag::Unknown,
        cigar: Vec::new(),
        spans: s.spans,
        junctions: s.junctions,
    };
    (s.seq, aln)
}

fn merge_same_chrom_mates(
    a: OrientedMateSlice,
    b: OrientedMateSlice,
    tx_is_rc: bool,
    dp_sentinel: i32,
) -> (Vec<u8>, LongReadAlignment) {
    let chrom_id = a.chrom_id;
    let a_key = (a.spans[0].start, a.spans.last().map_or(0, |s| s.end));
    let b_key = (b.spans[0].start, b.spans.last().map_or(0, |s| s.end));
    let (left, right) = if a_key <= b_key { (a, b) } else { (b, a) };
    let l_end = left.spans.last().map_or(0, |s| s.end);
    let r_end = right.spans.last().map_or(0, |s| s.end);
    let r_start = right.spans[0].start;
    if r_end < l_end {
        return single_slice_to_long(left, tx_is_rc, dp_sentinel);
    }
    let mapq = left.mapq.min(right.mapq);
    let nm = u32::from(left.nm) + u32::from(right.nm);
    let (q_merged, spans, junctions) = if l_end <= r_start {
        let mut q = Vec::with_capacity(left.seq.len() + right.seq.len());
        q.extend_from_slice(&left.seq);
        q.extend_from_slice(&right.seq);
        let mut sp = left.spans;
        sp.extend(right.spans);
        let juncs = merge_junction_lists(&left.junctions, &right.junctions);
        (q, sp, juncs)
    } else if !junctions_compatible_in_overlap(&left, &right, r_start, l_end) {
        let pick = if left.mapq >= right.mapq { left } else { right };
        return single_slice_to_long(pick, tx_is_rc, dp_sentinel);
    } else {
        reconcile_overlapping_mates(&left, &right)
    };
    let start = spans.first().map_or(0, |s| s.start);
    let end = spans.last().map_or(0, |s| s.end);
    let q_end = u32::try_from(q_merged.len()).unwrap_or(0);
    let aln = LongReadAlignment {
        chrom_id,
        is_rc: tx_is_rc,
        start,
        end,
        q_start: 0,
        q_end,
        mapq,
        chain_score: i32::from(mapq),
        dp_score: dp_sentinel,
        nm,
        is_secondary: false,
        haplotype: HaplotypeTag::Unknown,
        cigar: Vec::new(),
        spans,
        junctions,
    };
    (q_merged, aln)
}

fn junctions_compatible_in_overlap(
    left: &OrientedMateSlice,
    right: &OrientedMateSlice,
    ov_start: u32,
    ov_end: u32,
) -> bool {
    let no_indel = |m: &OrientedMateSlice| {
        m.spans
            .iter()
            .map(|s| (s.end - s.start) as usize)
            .sum::<usize>()
            == m.seq.len()
    };
    let check = |src: &[CandidateJunction], dst: &[CandidateJunction]| {
        src.iter()
            .filter(|j| j.donor_pos >= ov_start && j.acceptor_pos <= ov_end)
            .all(|j| {
                dst.iter()
                    .any(|o| o.donor_pos == j.donor_pos && o.acceptor_pos == j.acceptor_pos)
            })
    };
    no_indel(left)
        && no_indel(right)
        && check(&left.junctions, &right.junctions)
        && check(&right.junctions, &left.junctions)
}

fn merge_junction_lists(
    a: &[CandidateJunction],
    b: &[CandidateJunction],
) -> Vec<CandidateJunction> {
    let mut out: Vec<CandidateJunction> = a.to_vec();
    for j in b {
        if let Some(ex) = out
            .iter_mut()
            .find(|x| x.donor_pos == j.donor_pos && x.acceptor_pos == j.acceptor_pos)
        {
            ex.left_anchor = ex.left_anchor.max(j.left_anchor);
            ex.right_anchor = ex.right_anchor.max(j.right_anchor);
        } else {
            out.push(*j);
        }
    }
    out.sort_by_key(|j| (j.donor_pos, j.acceptor_pos));
    out
}

fn reconcile_overlapping_mates(
    left: &OrientedMateSlice,
    right: &OrientedMateSlice,
) -> (Vec<u8>, Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let mut raw_spans = left.spans.clone();
    raw_spans.extend(right.spans.iter().copied());
    raw_spans.sort_by_key(|s| (s.start, s.end));
    let mut ov_bp = 0usize;
    for ls in &left.spans {
        for rs in &right.spans {
            let s = ls.start.max(rs.start);
            let e = ls.end.min(rs.end);
            if e > s {
                ov_bp += (e - s) as usize;
            }
        }
    }
    let ov_q = ov_bp.min(left.seq.len()).min(right.seq.len());
    let l_prefix = left.seq.len().saturating_sub(ov_q);
    let mut q_merged = Vec::with_capacity(l_prefix + right.seq.len());
    q_merged.extend_from_slice(&left.seq[..l_prefix]);
    for i in 0..ov_q {
        let (lb, lq) = (left.seq[l_prefix + i], left.qual[l_prefix + i]);
        let (rb, rq) = (right.seq[i], right.qual[i]);
        let pick = if lb == rb || rb == b'N' {
            lb
        } else if lb == b'N' || rq > lq {
            rb
        } else {
            lb
        };
        q_merged.push(pick);
    }
    if right.seq.len() > ov_q {
        q_merged.extend_from_slice(&right.seq[ov_q..]);
    }
    let merged_spans = collapse_overlapping_spans(&raw_spans, q_merged.len());
    let junctions = merge_junction_lists(&left.junctions, &right.junctions);
    (q_merged, merged_spans, junctions)
}

fn collapse_overlapping_spans(raw: &[AlignedSpan], total_q_len: usize) -> Vec<AlignedSpan> {
    let mut out: Vec<AlignedSpan> = Vec::with_capacity(raw.len());
    for &sp in raw {
        if let Some(last) = out.last_mut()
            && sp.start <= last.end
        {
            let ov = u16::try_from(last.end.min(sp.end).saturating_sub(sp.start)).unwrap_or(0);
            last.end = last.end.max(sp.end);
            last.matched_bases = last
                .matched_bases
                .saturating_add(sp.matched_bases.saturating_sub(ov));
        } else {
            out.push(sp);
        }
    }
    let total_u16 = u16::try_from(total_q_len).unwrap_or(u16::MAX);
    if out.len() == 1 {
        out[0].matched_bases = total_u16;
    } else if out.len() > 1 {
        let sum_prefix: u16 = out[..out.len() - 1].iter().map(|s| s.matched_bases).sum();
        if let Some(last) = out.last_mut() {
            last.matched_bases = total_u16.saturating_sub(sum_prefix).max(1);
        }
    }
    out
}
