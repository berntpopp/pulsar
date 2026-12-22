//! Long-read base-level `CIGAR` generation, splice-motif PWM, banded spliced DP, and `SAM` formatting.
// loc-allow: spliced CIGAR alignment, de novo intron split refinement, and SAM formatting

use std::fmt::Write as _;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_chain::best_shifted_matches;
use crate::aligner_long_nw::banded_spliced_nw;
use crate::splice_motif::{canonical_motif_score, collect_motif_sites};
use crate::splice_refine::score_splice_motif_pwm;
use crate::splicing::{
    AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand, classify_intron_motif,
};

/// Standard BAM CIGAR op code `0` (`M`: alignment match / sequence match or mismatch).
pub const CIGAR_OP_M: u32 = 0;
/// Standard BAM CIGAR op code `1` (`I`: insertion to the reference).
pub const CIGAR_OP_I: u32 = 1;
/// Standard BAM CIGAR op code `2` (`D`: deletion from the reference).
pub const CIGAR_OP_D: u32 = 2;
/// Standard BAM CIGAR op code `3` (`N`: skipped intron region from the reference).
pub const CIGAR_OP_N: u32 = 3;
/// Standard BAM CIGAR op code `4` (`S`: soft clipping on the read).
pub const CIGAR_OP_S: u32 = 4;

const MIN_INTRON_BP: u32 = 50;

/// Pack a `(len, op_code)` pair into the standard BAM 32-bit CIGAR integer `(len << 4) | op_code`.
#[inline]
#[must_use]
pub const fn encode_cigar_op(len: u32, op: u32) -> u32 {
    (len << 4) | (op & 0xF)
}

/// Push a BAM-encoded CIGAR operation onto `cigar`, coalescing adjacent identical `op` codes.
#[inline]
pub fn push_cigar_op(cigar: &mut Vec<u32>, len: u32, op: u32) {
    if len == 0 {
        return;
    }
    let op_code = op & 0xF;
    if let Some(last) = cigar.last_mut()
        && (*last & 0xF) == op_code
    {
        *last = encode_cigar_op((*last >> 4).saturating_add(len), op_code);
        return;
    }
    cigar.push(encode_cigar_op(len, op_code));
}

/// Format a slice of BAM-encoded CIGAR words (`(len << 4) | op_code`) into a SAM CIGAR string.
#[must_use]
pub fn cigar_to_string(cigar: &[u32]) -> String {
    let mut out = String::with_capacity(cigar.len().max(1) * 4);
    append_cigar(&mut out, cigar);
    out
}

fn append_cigar(out: &mut String, cigar: &[u32]) {
    if cigar.is_empty() {
        out.push('*');
        return;
    }
    for &w in cigar {
        let op = b"MIDNSH?=X?"[(w as usize & 0xF).min(9)] as char;
        let _ = write!(out, "{}{op}", w >> 4);
    }
}

/// Quantize the `5'ss` + `3'ss` `MaxEnt`-lite splice-motif PWM log-odds score into a compact `i8`.
#[inline]
#[must_use]
#[expect(
    clippy::cast_possible_truncation,
    reason = "clamped to [-32.0, 64.0] before i8 cast"
)]
pub fn quantize_splice_pwm_i8(ref_seq: &[u8], d0: u32, a0: u32, strand: SpliceStrand) -> i8 {
    (score_splice_motif_pwm(ref_seq, d0, a0, strand) * 2.0)
        .round()
        .clamp(-32.0, 64.0) as i8
}

/// Split-point junction placement (`#36`): find the optimal donor/acceptor split between chained
/// exon anchors `left = (r1, g1)` and `right = (r2, g2)` without running DP across the intron.
pub(crate) fn refine_denovo_intron_split(
    chr: &IndexedChrom,
    seq: &[u8],
    (r1, g1): (u32, u32),
    (r2, g2): (u32, u32),
) -> (u32, u32, SpliceStrand) {
    let (diag_l, diag_r) = (i64::from(g1) - i64::from(r1), i64::from(g2) - i64::from(r2));
    let (r_mid, half_w) = (
        i64::midpoint(i64::from(r1), i64::from(r2)),
        i64::from(r1.abs_diff(r2) >> 1) + 14,
    );
    let d_cands = collect_motif_sites(&chr.ref_seq, diag_l + r_mid, half_w, true);
    let a_cands = collect_motif_sites(&chr.ref_seq, diag_r + r_mid, half_w, false);
    let mut best = (i32::MIN, g1, g2.max(g1 + 50), SpliceStrand::Unknown);
    let r_base = (r1.min(r2).saturating_sub(10) as usize).min(seq.len());
    let r_stop = ((r1.max(r2) + 10) as usize).min(seq.len());
    let a_cands: Vec<AcceptorCand> = a_cands
        .iter()
        .map(|&(a, bon)| acceptor_cand(chr, seq, (a, bon), diag_r, r_stop))
        .collect();
    for &(d, d_bon) in &d_cands {
        let du = d as usize;
        let r_l = usize::try_from(i64::from(d) - diag_l)
            .unwrap_or(0)
            .min(seq.len());
        let kl = r_l.saturating_sub(r_base).clamp(8, 64).min(r_l.min(du));
        let m_l = count_exact(&seq[r_l - kl..r_l], &chr.ref_seq[du - kl..du]);
        let sc_l = i32::try_from(m_l * 4).unwrap_or(0) - i32::try_from(kl * 2).unwrap_or(0) + d_bon;
        for c in &a_cands {
            if let Some((sc, st)) = score_denovo_acceptor_cand(chr, (d, r_l, sc_l), c)
                && sc > best.0
            {
                best = (sc, d, c.a, st);
            }
        }
    }
    (best.1, best.2, best.3)
}

/// The terms of a de novo split that depend on its acceptor only (scored once per acceptor, not once
/// per donor-acceptor pair).
struct AcceptorCand {
    a: u32,
    r_r: usize,
    sc_r: i32,
}

fn acceptor_cand(
    chr: &IndexedChrom,
    seq: &[u8],
    (a, a_bon): (u32, i32),
    diag_r: i64,
    r_stop: usize,
) -> AcceptorCand {
    let au = a as usize;
    let r_r = usize::try_from(i64::from(a) - diag_r)
        .unwrap_or(0)
        .min(seq.len());
    let kr = r_stop
        .saturating_sub(r_r)
        .clamp(8, 64)
        .min((seq.len() - r_r).min(chr.ref_seq.len() - au));
    let m_r = count_exact(&seq[r_r..r_r + kr], &chr.ref_seq[au..au + kr]);
    let sc_r = i32::try_from(m_r * 4).unwrap_or(0) - i32::try_from(kr * 2).unwrap_or(0) + a_bon;
    AcceptorCand { a, r_r, sc_r }
}

fn score_denovo_acceptor_cand(
    chr: &IndexedChrom,
    (d, r_l, sc_l): (u32, usize, i32),
    &AcceptorCand { a, r_r, sc_r }: &AcceptorCand,
) -> Option<(i32, SpliceStrand)> {
    if a < d + MIN_INTRON_BP || r_l.abs_diff(r_r) > 10 {
        return None;
    }
    let (pair_bon, st) = canonical_motif_score(&chr.ref_seq, d as usize, a as usize);
    let pwm_bon = i32::from(quantize_splice_pwm_i8(&chr.ref_seq, d, a, st)).max(0);
    let pen = i32::try_from(r_l.abs_diff(r_r) * 2).unwrap_or(0);
    Some((sc_l + sc_r + pair_bon + pwm_bon - pen, st))
}

pub(crate) fn rescue_terminal_splices(chr: &IndexedChrom, seq: &[u8], aln: &mut LongReadAlignment) {
    if !aln.spans.is_empty() && seq.len() >= 24 {
        let (r_0, r_end) = poly_tail_bounds(seq);
        for _ in 0..2 {
            rescue_5p_terminal(chr, seq, r_0, aln);
            rescue_3p_terminal(chr, seq, r_end, aln);
        }
        sync_junction_anchors(&aln.spans, &mut aln.junctions);
    }
}

pub(crate) fn sync_junction_anchors(spans: &[AlignedSpan], junctions: &mut [CandidateJunction]) {
    for (j, sp) in junctions.iter_mut().zip(spans.windows(2)) {
        (j.left_anchor, j.right_anchor) = (sp[0].matched_bases, sp[1].matched_bases);
    }
}

pub(crate) fn resize_span(sp: &mut AlignedSpan, new_start: u32, new_end: u32) {
    let ed = (sp.end - sp.start).saturating_sub(u32::from(sp.matched_bases));
    (sp.start, sp.end) = (new_start, new_end);
    sp.matched_bases = u16::try_from(new_end.saturating_sub(new_start + ed)).unwrap_or(u16::MAX);
}

pub(crate) fn poly_tail_bounds(seq: &[u8]) -> (usize, usize) {
    let n = seq.len();
    let lt = seq.iter().take_while(|&&b| (b | 0x20) == b't').count();
    let ta = seq.iter().rev().take_while(|&&b| b | 32 == b'a').count();
    let r0 = usize::from(lt >= 6 && lt > ta && lt + 16 <= n) * lt;
    let re = n - usize::from(ta >= 6 && ta >= lt && ta + 16 <= n) * ta;
    if r0 < re { (r0, re) } else { (0, n) }
}

fn rescue_5p_terminal(chr: &IndexedChrom, seq: &[u8], r_0: usize, aln: &mut LongReadAlignment) {
    let (g0, g_end0) = (aln.spans[0].start, aln.spans[0].end);
    let idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g0.saturating_sub(160));
    for &(a, d, st) in &chr.annotated_acceptors[idx..] {
        if a + 12 > g_end0 {
            break;
        }
        let au = a as usize;
        if aln.junctions.first().is_some_and(|j| j.acceptor_pos == a) || au + 12 > chr.ref_seq.len()
        {
            continue;
        }
        let r_exp = i64::from(aln.q_start) + i64::from(a) - i64::from(g0);
        let lo_r = usize::try_from(r_exp - 20).unwrap_or(0).max(r_0 + 4);
        let hi_r = usize::try_from(r_exp + 20).map_or(0, |h| h.min(seq.len().saturating_sub(12)));
        for r_j in lo_r..=hi_r {
            let (over, chk) = (r_j - r_0, (r_j - r_0).min(20));
            let seg = &seq[r_j - chk..r_j];
            if (d as usize) >= over
                && count_exact(&seq[r_j..r_j + 12], &chr.ref_seq[au..au + 12]) >= 9
                && best_shifted_matches(seg, &chr.ref_seq, (d as usize) - chk, 3) * 3
                    > seg.len() * 2
            {
                let ov16 = u16::try_from(over).unwrap_or(12);
                let g_new = d - u32::from(ov16);
                resize_span(&mut aln.spans[0], a, g_end0);
                let r_mb = aln.spans[0].matched_bases;
                aln.spans.insert(0, AlignedSpan::new(g_new, d, ov16));
                aln.junctions
                    .insert(0, CandidateJunction::new(d, a, ov16, r_mb, st));
                aln.q_start = u32::try_from(r_0).unwrap_or(0);
                (aln.start, aln.chain_score) = (g_new, aln.chain_score + 12);
                return;
            }
        }
    }
}

fn rescue_3p_terminal(chr: &IndexedChrom, seq: &[u8], r_end: usize, aln: &mut LongReadAlignment) {
    let (g_start_last, g_last) = aln.spans.last().map_or((0, 0), |s| (s.start, s.end));
    let idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g_start_last + 12);
    for &(d, a, st) in &chr.annotated_donors[idx..] {
        if d > g_last + 160 {
            break;
        }
        let du = d as usize;
        if aln.junctions.last().is_some_and(|j| j.donor_pos == d) || du < 12 {
            continue;
        }
        let r_exp = i64::from(aln.q_end) + i64::from(d) - i64::from(g_last);
        let lo_r = usize::try_from(r_exp - 20).unwrap_or(0).max(12);
        let hi_r = usize::try_from(r_exp + 20).map_or(0, |h| h.min(r_end.saturating_sub(4)));
        for r_j in lo_r..=hi_r {
            let (over, chk) = (r_end - r_j, (r_end - r_j).min(20));
            let seg = &seq[r_j..r_j + chk];
            if (a as usize) + over <= chr.ref_seq.len()
                && count_exact(&seq[r_j - 12..r_j], &chr.ref_seq[du - 12..du]) >= 9
                && best_shifted_matches(seg, &chr.ref_seq, a as usize, 3) * 3 > seg.len() * 2
            {
                let ov16 = u16::try_from(over).unwrap_or(12);
                let g_new = a + u32::from(ov16);
                if let Some(last) = aln.spans.last_mut() {
                    resize_span(last, g_start_last, d);
                }
                let l_mb = aln.spans.last().map_or(ov16, |s| s.matched_bases);
                aln.spans.push(AlignedSpan::new(a, g_new, ov16));
                aln.junctions
                    .push(CandidateJunction::new(d, a, l_mb, ov16, st));
                aln.q_end = u32::try_from(r_end).unwrap_or(aln.q_end);
                (aln.end, aln.chain_score) = (g_new, aln.chain_score + 12);
                return;
            }
        }
    }
}

/// Populate `q_start`, `q_end`, `cigar`, `nm`, and `dp_score` on `aln` against `ref_seq` and `oriented_seq`.
pub fn populate_long_alignment_cigar(
    ref_seq: &[u8],
    oriented_seq: &[u8],
    aln: &mut LongReadAlignment,
) {
    if aln.spans.is_empty() || oriented_seq.is_empty() {
        (aln.q_start, aln.q_end, aln.nm, aln.dp_score) = (0, 0, 0, 0);
        aln.cigar.clear();
        return;
    }
    let (mut q_start, mut q_end) = poly_tail_bounds(oriented_seq);
    let orig = (aln.spans[0].start, aln.spans.last().map_or(0, |s| s.end));
    let (mut t_concat, q_5p) = (
        build_spliced_ref_seq(ref_seq, &aln.spans),
        &oriented_seq[..q_end],
    );
    refine_5p_terminal_bound(ref_seq, q_5p, &t_concat, &mut q_start, aln);
    refine_3p_terminal_bound(ref_seq, oriented_seq, &t_concat, (q_start, &mut q_end), aln);
    q_end = q_end.max(q_start);
    if (aln.spans[0].start, aln.spans.last().map_or(0, |s| s.end)) != orig {
        t_concat = build_spliced_ref_seq(ref_seq, &aln.spans);
    }
    let (q_core, mut dp_score) = (&oriented_seq[q_start..q_end], 0i32);
    let ops = banded_spliced_nw(q_core, &t_concat, &mut dp_score);
    let (qs, qe) = (
        u32::try_from(q_start).unwrap_or(0),
        u32::try_from(q_end).unwrap_or(0),
    );
    let tail_clip = u32::try_from(oriented_seq.len().saturating_sub(q_end)).unwrap_or(0);
    (aln.q_start, aln.q_end, aln.dp_score) = (qs, qe, dp_score);
    project_spliced_ops_to_cigar(ref_seq, q_core, &ops, (qs, tail_clip), aln);
}

fn build_spliced_ref_seq(ref_seq: &[u8], spans: &[AlignedSpan]) -> Vec<u8> {
    let n = ref_seq.len();
    spans
        .iter()
        .flat_map(|s| &ref_seq[(s.start as usize).min(n)..(s.end as usize).min(n)])
        .copied()
        .collect()
}

fn refine_5p_terminal_bound(
    ref_seq: &[u8],
    seq: &[u8],
    t_concat: &[u8],
    q_start: &mut usize,
    aln: &mut LongReadAlignment,
) {
    let (poly_t, q_h) = (
        *q_start > 0,
        (aln.q_start as usize).clamp(*q_start, seq.len()),
    );
    let Some((qa0, ta0)) = find_edge_anchor(seq, (*q_start, seq.len()), t_concat, q_h, false)
    else {
        *q_start = q_h;
        return;
    };
    let q_lo = qa0.saturating_sub(qa0.saturating_sub(*q_start).min(240));
    *q_start = q_h;
    let sp0_start = (aln.spans[0].start as usize).min(ref_seq.len());
    let g_pad_start = sp0_start.saturating_sub(qa0.saturating_sub(q_lo) + 36);
    let mut t_left = ref_seq[g_pad_start..sp0_start].to_vec();
    t_left.extend_from_slice(&t_concat[..ta0]);
    let (r_left, c_left) = free_end_extension_len(&seq[q_lo..qa0], &t_left, true);
    let (mut new_qs, mut g0) = (
        qa0.saturating_sub(r_left),
        g_pad_start + t_left.len().saturating_sub(c_left),
    );
    while poly_t
        && new_qs > 0
        && g0 > 0
        && (ref_seq[g0 - 1] | 0x20) == b't'
        && (seq[new_qs - 1] | 0x20) == b't'
    {
        (new_qs, g0) = (new_qs - 1, g0 - 1);
    }
    if let Ok(g0_u32) = u32::try_from(g0)
        && g0_u32 < aln.spans[0].end
    {
        *q_start = new_qs;
        (aln.spans[0].start, aln.start) = (g0_u32, g0_u32);
    }
}

fn refine_3p_terminal_bound(
    ref_seq: &[u8],
    seq: &[u8],
    t_concat: &[u8],
    (q_start, q_end): (usize, &mut usize),
    aln: &mut LongReadAlignment,
) {
    let poly_a = *q_end < seq.len();
    let q_h = [*q_end, (aln.q_end as usize).clamp(q_start, *q_end)][usize::from(aln.q_end > 0)];
    let Some((qa, ta)) = find_edge_anchor(seq, (q_start, *q_end), t_concat, q_h, true) else {
        *q_end = q_h;
        return;
    };
    let q_hi = (qa + q_end.saturating_sub(qa).min(240)).min(*q_end);
    *q_end = q_h;
    let last_idx = aln.spans.len() - 1;
    let sp_end = (aln.spans[last_idx].end as usize).min(ref_seq.len());
    let pad_r = (q_hi.saturating_sub(qa) + 36).min(ref_seq.len().saturating_sub(sp_end));
    let rem_t = t_concat.len().saturating_sub(ta);
    let mut t_right = t_concat[ta..].to_vec();
    t_right.extend_from_slice(&ref_seq[sp_end..sp_end + pad_r]);
    let (r_right, c_right) = free_end_extension_len(&seq[qa..q_hi], &t_right, false);
    let (mut new_qe, mut g_end) = (qa + r_right, (sp_end + c_right).saturating_sub(rem_t));
    while poly_a
        && new_qe < seq.len()
        && g_end < ref_seq.len()
        && (ref_seq[g_end] | 0x20) == b'a'
        && (seq[new_qe] | 0x20) == b'a'
    {
        (new_qe, g_end) = (new_qe + 1, g_end + 1);
    }
    if let Ok(ge_u32) = u32::try_from(g_end)
        && ge_u32 > aln.spans[last_idx].start
    {
        *q_end = new_qe;
        (aln.spans[last_idx].end, aln.end) = (ge_u32, ge_u32);
    }
}

fn find_edge_anchor(
    seq: &[u8],
    (q_min, q_max): (usize, usize),
    t_concat: &[u8],
    q_hint: usize,
    rev: bool,
) -> Option<(usize, usize)> {
    let n = t_concat.len();
    for k in [12usize, 9usize] {
        if n < k || q_max.saturating_sub(q_min) < k {
            continue;
        }
        for off in (n - k).min(16)..=(n - k).min(260) {
            let t_pos = if rev { n - k - off } else { off };
            let q_c = if rev {
                (if q_hint > 0 { q_hint.min(q_max) } else { q_max }).saturating_sub(k + off)
            } else {
                q_hint.max(q_min) + off
            }
            .clamp(q_min, q_max - k);
            let (lo, hi) = (q_c.saturating_sub(48).max(q_min), (q_c + 48).min(q_max - k));
            if let Some(q) = (lo..=hi)
                .filter(|&q| seq[q..q + k].eq_ignore_ascii_case(&t_concat[t_pos..t_pos + k]))
                .min_by_key(|&q| q.abs_diff(q_c))
            {
                return Some(if rev { (q + k, t_pos + k) } else { (q, t_pos) });
            }
        }
    }
    None
}

fn free_end_extension_len(q_slice: &[u8], t_slice: &[u8], rev: bool) -> (usize, usize) {
    let (rows, cols) = (q_slice.len(), t_slice.len());
    if rows == 0 || cols == 0 {
        return (0, 0);
    }
    let (band, neg_inf) = (cols.saturating_sub(rows).max(28), i32::MIN >> 2);
    let (mut prev_dp, mut curr_dp) = (vec![neg_inf; cols + 1], vec![neg_inf; cols + 1]);
    let mut was_ins = vec![false; cols + 1];
    prev_dp[0] = 0;
    for (c, slot) in prev_dp[..=cols.min(band)].iter_mut().enumerate().skip(1) {
        *slot = -4 - 2 * i32::try_from(c).unwrap_or(0);
    }
    let mut best = (0i32, 0usize, 0usize);
    for r in 1..=rows {
        let (c_lo, c_hi) = (r.saturating_sub(band), (r + band).min(cols));
        if c_lo > c_hi {
            break;
        }
        curr_dp[c_lo.saturating_sub(1)..=c_hi].fill(neg_inf);
        if c_lo == 0 {
            curr_dp[0] = -4 - 2 * i32::try_from(r).unwrap_or(0);
            was_ins[0] = true;
        }
        let qb = q_slice[if rev { rows - r } else { r - 1 }];
        let mut was_del = false;
        for c in c_lo.max(1)..=c_hi {
            let tb = t_slice[if rev { cols - c } else { c - 1 }];
            let sub = prev_dp[c - 1] + if qb.eq_ignore_ascii_case(&tb) { 2 } else { -4 };
            let ins = prev_dp[c] - if was_ins[c] { 2 } else { 6 };
            let del = curr_dp[c - 1] - if was_del { 2 } else { 6 };
            (curr_dp[c], was_ins[c], was_del) = if ins >= del && ins >= sub {
                (ins, true, false)
            } else if sub >= del {
                (sub, false, false)
            } else {
                (del, false, true)
            };
        }
        if let Some(c_b) =
            (c_lo..=c_hi).max_by_key(|&c| (curr_dp[c], -i32::try_from(c.abs_diff(r)).unwrap_or(0)))
            && (curr_dp[c_b] >= best.0 || (r == rows && rows <= 16 && curr_dp[c_b] + 8 >= best.0))
        {
            best = (curr_dp[c_b].max(best.0), r, c_b);
        }
        std::mem::swap(&mut prev_dp, &mut curr_dp);
    }
    (best.1, best.2)
}

fn project_spliced_ops_to_cigar(
    ref_seq: &[u8],
    q_core: &[u8],
    ops: &[u8],
    (lead_clip, tail_clip): (u32, u32),
    aln: &mut LongReadAlignment,
) {
    let mut cigar = Vec::with_capacity(aln.spans.len() * 4 + 4);
    push_cigar_op(&mut cigar, lead_clip, CIGAR_OP_S);
    let (mut nm, mut q_idx, mut k, mut t_in_exon, mut exon_edits) =
        (0u32, 0usize, 0usize, 0u32, 0u32);
    for &op in ops {
        while op != 1
            && k + 1 < aln.spans.len()
            && t_in_exon >= aln.spans[k].end.saturating_sub(aln.spans[k].start)
        {
            let ex_len = aln.spans[k].end.saturating_sub(aln.spans[k].start);
            aln.spans[k].matched_bases =
                u16::try_from(ex_len.saturating_sub(exon_edits)).unwrap_or(u16::MAX);
            let n_len = aln.spans[k + 1].start.saturating_sub(aln.spans[k].end);
            push_cigar_op(&mut cigar, n_len, CIGAR_OP_N);
            (k, t_in_exon, exon_edits) = (k + 1, 0, 0);
        }
        let g = (aln.spans[k].start + t_in_exon) as usize;
        let mm = q_idx < q_core.len()
            && g < ref_seq.len()
            && !q_core[q_idx].eq_ignore_ascii_case(&ref_seq[g]);
        let (cigar_op, dq, dt, is_ed) = [
            (CIGAR_OP_M, 1usize, 1u32, mm),
            (CIGAR_OP_I, 1, 0, true),
            (CIGAR_OP_D, 0, 1, true),
        ][(op as usize).min(2)];
        push_cigar_op(&mut cigar, 1, cigar_op);
        (q_idx, t_in_exon, nm) = (q_idx + dq, t_in_exon + dt, nm + u32::from(is_ed));
        exon_edits += u32::from(op != 1 && is_ed);
    }
    let last_len = aln.spans[k].end - aln.spans[k].start;
    aln.spans[k].matched_bases = u16::try_from(last_len - exon_edits).unwrap_or(u16::MAX);
    sync_junction_anchors(&aln.spans, &mut aln.junctions);
    push_cigar_op(&mut cigar, tail_clip, CIGAR_OP_S);
    (aln.cigar, aln.nm) = (cigar, nm);
}

/// Format one long-read `SAM` v1.6 record into `out` (after clearing `out`) without per-record
/// heap allocations on valid ASCII reads.
pub fn format_long_sam_record_into(
    out: &mut String,
    (qname, seq, qual): (&str, &[u8], &[u8]),
    aln: &LongReadAlignment,
    chrom_name: &str,
    (nh, hi): (u8, u8),
) {
    out.clear();
    if aln.spans.is_empty() {
        let _ = write!(out, "{qname}\t4\t*\t0\t0\t*\t*\t0\t0\t");
        append_oriented_seq(out, seq, aln.is_rc);
        out.push('\t');
        append_long_qual(out, qual, aln.is_rc, seq.len());
        return;
    }
    let flag: u16 = (if aln.is_rc { 16 } else { 0 }) | (if aln.is_secondary { 0x0100 } else { 0 });
    let (pos, xs, tp) = (
        aln.start + 1,
        infer_xs_strand_char(aln),
        if aln.is_secondary { 'S' } else { 'P' },
    );
    let (mapq, nm, sc, nh_v, hi_v) = (aln.mapq, aln.nm, aln.dp_score, nh.max(1), hi.max(1));
    let _ = write!(out, "{qname}\t{flag}\t{chrom_name}\t{pos}\t{mapq}\t");
    append_cigar(out, &aln.cigar);
    out.push_str("\t*\t0\t0\t");
    append_oriented_seq(out, seq, aln.is_rc);
    out.push('\t');
    append_long_qual(out, qual, aln.is_rc, seq.len());
    let _ = write!(
        out,
        "\tNM:i:{nm}\tAS:i:{sc}\tXS:A:{xs}\tNH:i:{nh_v}\tHI:i:{hi_v}\ttp:A:{tp}"
    );
    let hp: u8 = match aln.haplotype {
        HaplotypeTag::AltH1 => 1,
        HaplotypeTag::RefH2 => 2,
        HaplotypeTag::Unknown => 0,
    };
    if hp > 0 {
        let _ = write!(out, "\tHP:i:{hp}");
        if aln.phase_set > 0 {
            let _ = write!(out, "\tPS:i:{}", aln.phase_set);
        }
    }
}

fn append_oriented_seq(out: &mut String, seq: &[u8], is_rc: bool) {
    if seq.is_empty() {
        out.push('*');
        return;
    }
    if is_rc {
        out.reserve(seq.len());
        out.extend(seq.iter().rev().map(|&b| match b | 0x20 {
            b'a' => 'T',
            b'c' => 'G',
            b'g' => 'C',
            b't' | b'u' => 'A',
            _ => 'N',
        }));
        return;
    }
    if seq
        .iter()
        .all(|&b| b.is_ascii() && !b.is_ascii_lowercase() && b != b'U')
        && let Ok(s) = std::str::from_utf8(seq)
    {
        out.push_str(s);
        return;
    }
    let oriented = orient_seq(seq, false);
    out.push_str(std::str::from_utf8(&oriented).unwrap_or("*"));
}

/// Format a single long-read alignment as a spec-compliant `GA4GH` `SAM` v1.6 record line.
#[expect(
    clippy::too_many_arguments,
    reason = "SAM record formatter takes read + alignment + NH/HI tags"
)]
#[must_use]
pub fn format_long_sam_record(
    qname: &str,
    seq: &[u8],
    qual: &[u8],
    aln: &LongReadAlignment,
    chrom_name: &str,
    nh: u8,
    hi: u8,
) -> String {
    let mut out = String::with_capacity(seq.len() * 2 + 128);
    format_long_sam_record_into(&mut out, (qname, seq, qual), aln, chrom_name, (nh, hi));
    out
}

fn append_long_qual(out: &mut String, qual: &[u8], is_rc: bool, read_len: usize) {
    if qual.len() != read_len || qual.is_empty() {
        out.push('*');
        return;
    }
    if qual.is_ascii() {
        out.reserve(qual.len());
        if is_rc {
            out.extend(qual.iter().rev().map(|&b| b as char));
        } else if let Ok(s) = std::str::from_utf8(qual) {
            out.push_str(s);
        }
        return;
    }
    let mut b = qual.to_vec();
    if is_rc {
        b.reverse();
    }
    out.push_str(&String::from_utf8_lossy(&b));
}

fn infer_xs_strand_char(aln: &LongReadAlignment) -> char {
    aln.junctions
        .iter()
        .find_map(|j| match j.strand {
            SpliceStrand::Forward => Some('+'),
            SpliceStrand::Reverse => Some('-'),
            _ => None,
        })
        .unwrap_or(['+', '-'][usize::from(aln.is_rc)])
}

pub(crate) fn orient_seq(raw: &[u8], is_rc: bool) -> std::borrow::Cow<'_, [u8]> {
    if !is_rc {
        if raw.iter().all(|&b| !b.is_ascii_lowercase() && b != b'U') {
            return std::borrow::Cow::Borrowed(raw);
        }
        let up = |&b: &u8| [b.to_ascii_uppercase(), b'T'][usize::from((b | 0x20) == b'u')];
        return std::borrow::Cow::Owned(raw.iter().map(up).collect());
    }
    let map_rc = |&b: &u8| match b | 0x20 {
        b'a' => b'T',
        b'c' => b'G',
        b'g' => b'C',
        b't' | b'u' => b'A',
        _ => b'N',
    };
    std::borrow::Cow::Owned(raw.iter().rev().map(map_rc).collect())
}

pub(crate) fn is_canonical_splice_motif(ref_seq: &[u8], d_pos: u32, a_pos: u32) -> bool {
    let (d, a) = (d_pos as usize, a_pos as usize);
    d + 2 <= ref_seq.len()
        && (2..=ref_seq.len()).contains(&a)
        && classify_intron_motif(ref_seq[d], ref_seq[d + 1], ref_seq[a - 2], ref_seq[a - 1]).1
}

pub(crate) fn find_9mer_in_window(
    ref_seq: &[u8],
    seq: &[u8],
    r_start: usize,
    (q_lo, q_hi): (usize, usize),
) -> Option<usize> {
    (r_start + 9 <= ref_seq.len() && q_lo + 9 <= seq.len()).then(|| {
        (q_lo..=q_hi.min(seq.len() - 9))
            .find(|&q| seq[q..q + 9].eq_ignore_ascii_case(&ref_seq[r_start..r_start + 9]))
    })?
}

#[inline]
pub(crate) fn count_exact(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|(x, y)| x.eq_ignore_ascii_case(y))
        .count()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rescue_5p_terminal_skips_negative_expected_read_offset() {
        let chr = IndexedChrom {
            name: "c".into(),
            ref_seq: vec![b'C'; 600],
            annotated_donors: vec![(112, 300, SpliceStrand::Forward)],
            annotated_acceptors: vec![(300, 112, SpliceStrand::Forward)],
            ..IndexedChrom::default()
        };
        let (mut aln, sp) = (LongReadAlignment::default(), AlignedSpan::new(350, 440, 90));
        (aln.q_start, aln.q_end, aln.spans) = (10, 100, vec![sp]);
        rescue_terminal_splices(&chr, &[b'C'; 100], &mut aln);
        assert_eq!(aln.spans.len(), 1);
    }

    #[test]
    fn refine_denovo_intron_split_handles_overlapping_anchors_symmetrically() {
        let mut ref_seq = vec![b'A'; 2000];
        ref_seq[500..502].copy_from_slice(b"GT");
        ref_seq[1498..1500].copy_from_slice(b"AG");
        let chr = IndexedChrom {
            name: "chr1".into(),
            ref_seq,
            ..IndexedChrom::default()
        };
        let read = vec![b'A'; 100];
        // Pass overlapping read anchors: r1 = 60, r2 = 40 (r1 > r2), centered around r_mid = 50
        let (d, a, st) = refine_denovo_intron_split(&chr, &read, (60, 510), (40, 1490));
        assert_eq!(d, 500);
        assert_eq!(a, 1500);
        assert_eq!(st, SpliceStrand::Forward);
    }

    #[test]
    fn append_oriented_seq_matches_orient_seq_across_edge_cases() {
        let cases: &[&[u8]] = &[b"", b"ACGTN", b"acgtUuRr!", b"ACGTU", &[0xFF, b'A', b'C']];
        for &raw in cases {
            for is_rc in [false, true] {
                let mut got = String::new();
                append_oriented_seq(&mut got, raw, is_rc);
                let oriented = orient_seq(raw, is_rc);
                let want = std::str::from_utf8(&oriented)
                    .ok()
                    .filter(|s| !s.is_empty())
                    .unwrap_or("*");
                assert_eq!(got, want, "raw={raw:?} is_rc={is_rc}");
            }
        }
    }

    #[test]
    fn format_long_sam_emits_hp_and_ps_tags_when_phased() {
        let mut aln = LongReadAlignment {
            start: 100,
            end: 110,
            q_end: 10,
            cigar: vec![encode_cigar_op(10, CIGAR_OP_M)],
            spans: vec![AlignedSpan::new(100, 110, 10)],
            haplotype: HaplotypeTag::AltH1,
            phase_set: 101,
            ..LongReadAlignment::default()
        };
        let sam = format_long_sam_record("r1", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
        assert!(sam.ends_with("\tHP:i:1\tPS:i:101"), "{sam}");
        aln.haplotype = HaplotypeTag::RefH2;
        let sam2 = format_long_sam_record("r2", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
        assert!(sam2.ends_with("\tHP:i:2\tPS:i:101"), "{sam2}");
        aln.phase_set = 0;
        let sam3 = format_long_sam_record("r3", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
        assert!(
            sam3.ends_with("\tHP:i:2") && !sam3.contains("PS:i:"),
            "{sam3}"
        );
        aln.haplotype = HaplotypeTag::Unknown;
        aln.phase_set = 101;
        let sam4 = format_long_sam_record("r4", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
        assert!(!sam4.contains("HP:i:") && !sam4.contains("PS:i:"), "{sam4}");
    }
}
