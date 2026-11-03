//! Long-read base-level `CIGAR` generation, exact-tile skip, split-point junction placement
//! with quantized `i8` splice-motif PWM, banded exon-block DP traceback, and `GA4GH` `SAM` formatting.

use std::fmt::Write as _;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_chain::{canonical_motif_score, collect_motif_sites};
use crate::splice_refine::score_splice_motif_pwm;
use crate::splicing::{AlignedSpan, SpliceStrand};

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
        let prev_len = *last >> 4;
        *last = encode_cigar_op(prev_len.saturating_add(len), op_code);
        return;
    }
    cigar.push(encode_cigar_op(len, op_code));
}

/// Format a slice of BAM-encoded CIGAR words (`(len << 4) | op_code`) into a SAM CIGAR string.
#[must_use]
pub fn cigar_to_string(cigar: &[u32]) -> String {
    if cigar.is_empty() {
        return "*".to_owned();
    }
    let mut out = String::with_capacity(cigar.len() * 4);
    for &w in cigar {
        let len = w >> 4;
        let op = match w & 0xF {
            CIGAR_OP_M => 'M',
            CIGAR_OP_I => 'I',
            CIGAR_OP_D => 'D',
            CIGAR_OP_N => 'N',
            CIGAR_OP_S => 'S',
            5 => 'H',
            7 => '=',
            8 => 'X',
            _ => '?',
        };
        let _ = write!(out, "{len}{op}");
    }
    out
}

/// Quantize the `5'ss` + `3'ss` `MaxEnt`-lite splice-motif PWM log-odds score into a compact `i8`.
#[inline]
#[must_use]
pub fn quantize_splice_pwm_i8(
    ref_seq: &[u8],
    donor_0b: u32,
    acceptor_0b: u32,
    strand: SpliceStrand,
) -> i8 {
    let raw = (score_splice_motif_pwm(ref_seq, donor_0b, acceptor_0b, strand) * 2.0).round();
    #[expect(
        clippy::cast_possible_truncation,
        reason = "clamped to [-32.0, 64.0] before i8 cast"
    )]
    {
        raw.clamp(-32.0, 64.0) as i8
    }
}

/// Split-point junction placement (`#36`): find the optimal donor/acceptor split between chained
/// exon anchors `left = (r1, g1)` and `right = (r2, g2)` without running DP across the intron.
pub(crate) fn refine_denovo_intron_split(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> (u32, u32, SpliceStrand) {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let (diag_l, diag_r) = (i64::from(g1) - i64::from(r1), i64::from(g2) - i64::from(r2));
    let r_mid = i64::midpoint(i64::from(r1), i64::from(r2));
    let half_w = i64::from(r2.abs_diff(r1) >> 1) + 14;
    let d_cands = collect_motif_sites(&chr.ref_seq, diag_l + r_mid, half_w, true);
    let a_cands = collect_motif_sites(&chr.ref_seq, diag_r + r_mid, half_w, false);

    let mut best = (
        i32::MIN,
        g1,
        g2.max(g1 + MIN_INTRON_BP),
        SpliceStrand::Unknown,
    );
    let r_base = (r1.min(r2).saturating_sub(10) as usize).min(seq.len());
    let r_stop = ((r1.max(r2) + 10) as usize).min(seq.len());
    for &(d, d_bon) in &d_cands {
        let r_l = usize::try_from((i64::from(d) - diag_l).max(0))
            .unwrap_or(0)
            .min(seq.len());
        let kl = r_l
            .saturating_sub(r_base)
            .clamp(8, 64)
            .min(r_l)
            .min(d as usize);
        let m_l = count_exact(
            &seq[r_l - kl..r_l],
            &chr.ref_seq[d as usize - kl..d as usize],
        );
        let sc_l = i32::try_from(m_l * 4).unwrap_or(0) - i32::try_from(kl * 2).unwrap_or(0) + d_bon;
        for &(a, a_bon) in &a_cands {
            if let Some((sc, st)) =
                score_denovo_acceptor_cand(chr, seq, (d, r_l, sc_l), (a, a_bon, diag_r, r_stop))
                && sc > best.0
            {
                best = (sc, d, a, st);
            }
        }
    }
    (best.1, best.2, best.3)
}

fn score_denovo_acceptor_cand(
    chr: &IndexedChrom,
    seq: &[u8],
    (d, r_l, sc_l): (u32, usize, i32),
    (a, a_bon, diag_r, r_stop): (u32, i32, i64, usize),
) -> Option<(i32, SpliceStrand)> {
    if a < d + MIN_INTRON_BP {
        return None;
    }
    let r_r = usize::try_from((i64::from(a) - diag_r).max(0))
        .unwrap_or(0)
        .min(seq.len());
    let indel_err = r_l.abs_diff(r_r);
    if indel_err > 10 {
        return None;
    }
    let kr = r_stop
        .saturating_sub(r_r)
        .clamp(8, 64)
        .min(seq.len() - r_r)
        .min(chr.ref_seq.len() - a as usize);
    let m_r = count_exact(
        &seq[r_r..r_r + kr],
        &chr.ref_seq[a as usize..a as usize + kr],
    );
    let sc_r = i32::try_from(m_r * 4).unwrap_or(0) - i32::try_from(kr * 2).unwrap_or(0) + a_bon;
    let (pair_bon, st) = canonical_motif_score(&chr.ref_seq, d as usize, a as usize);
    let pwm_bon = i32::from(quantize_splice_pwm_i8(&chr.ref_seq, d, a, st)).max(0);
    let sc = sc_l + sc_r + pair_bon + pwm_bon - i32::try_from(indel_err * 2).unwrap_or(0);
    Some((sc, st))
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
    let bounds = resolve_exon_query_bounds(ref_seq, oriented_seq, &aln.spans, aln.q_start as usize);
    let q_start = bounds.first().map_or(0, |b| b.0);
    let q_end = bounds
        .last()
        .map_or(oriented_seq.len(), |b| b.1)
        .max(q_start);
    let (mut cigar, mut nm, mut dp_score) =
        (Vec::with_capacity(aln.spans.len() * 3 + 2), 0u32, 0i32);
    push_cigar_op(&mut cigar, u32::try_from(q_start).unwrap_or(0), CIGAR_OP_S);
    for (k, &(r_a, r_b)) in bounds.iter().enumerate() {
        let (sp_start, sp_end) = (aln.spans[k].start, aln.spans[k].end);
        let g_a = (sp_start as usize).min(ref_seq.len());
        let g_b = (sp_end as usize).min(ref_seq.len()).max(g_a);
        let q_slice = &oriented_seq[r_a.min(oriented_seq.len())..r_b.min(oriented_seq.len())];
        let t_slice = &ref_seq[g_a..g_b];
        let nm_before = nm;
        align_exon_block(q_slice, t_slice, &mut cigar, &mut nm, &mut dp_score);
        let exon_edits = nm.saturating_sub(nm_before);
        let exon_len = sp_end.saturating_sub(sp_start);
        aln.spans[k].matched_bases =
            u16::try_from(exon_len.saturating_sub(exon_edits)).unwrap_or(u16::MAX);

        if let Some(next_sp) = aln.spans.get(k + 1) {
            let intron_len = next_sp.start.saturating_sub(sp_end);
            push_cigar_op(&mut cigar, intron_len, CIGAR_OP_N);
        }
    }
    if q_end < oriented_seq.len()
        && let Ok(tail_s) = u32::try_from(oriented_seq.len() - q_end)
    {
        push_cigar_op(&mut cigar, tail_s, CIGAR_OP_S);
    }
    aln.q_start = u32::try_from(q_start).unwrap_or(0);
    aln.q_end = u32::try_from(q_end).unwrap_or(0);
    aln.cigar = cigar;
    aln.nm = nm;
    aln.dp_score = dp_score;
}

fn resolve_exon_query_bounds(
    ref_seq: &[u8],
    seq: &[u8],
    spans: &[AlignedSpan],
    q_start_hint: usize,
) -> Vec<(usize, usize)> {
    let mut bounds = Vec::with_capacity(spans.len());
    let mut cur_q = locate_first_exon_q_start(ref_seq, seq, &spans[0], q_start_hint);
    for i in 0..spans.len().saturating_sub(1) {
        let (span_a, span_b) = (&spans[i], &spans[i + 1]);
        let len_a = (span_a.end.saturating_sub(span_a.start)) as usize;
        let q_est = cur_q.saturating_add(len_a);
        let q_split = locate_junction_q_split(ref_seq, seq, (span_a, span_b), (cur_q, q_est));
        bounds.push((cur_q, q_split));
        cur_q = q_split;
    }
    if let Some(last) = spans.last() {
        let len_last = (last.end.saturating_sub(last.start)) as usize;
        let q_end_est = cur_q.saturating_add(len_last);
        let q_end = locate_last_exon_q_end(ref_seq, seq, last, (cur_q, q_end_est));
        bounds.push((cur_q, q_end));
    }
    bounds
}

fn locate_first_exon_q_start(
    ref_seq: &[u8],
    seq: &[u8],
    first_span: &AlignedSpan,
    q_hint: usize,
) -> usize {
    if let Some(q) = find_exon_b_q_offset(ref_seq, seq, first_span, q_hint.saturating_sub(24)) {
        return q;
    }
    let g0 = first_span.start as usize;
    let w = 16usize
        .min((first_span.end.saturating_sub(first_span.start)) as usize)
        .min(ref_seq.len().saturating_sub(g0))
        .min(seq.len());
    if w < 6 {
        return q_hint.min(seq.len());
    }
    let probe = &ref_seq[g0..g0 + w];
    let q_clamped = q_hint.min(seq.len().saturating_sub(w));
    let lo = q_clamped.saturating_sub(64);
    let hi = (seq.len() - w).min(if q_clamped > 0 { q_clamped + 64 } else { 320 });
    (lo..=hi)
        .map(|q| (q, count_exact(&seq[q..q + w], probe)))
        .filter(|&(_, m)| m * 4 >= w * 3)
        .max_by_key(|&(q, m)| (m * 8).saturating_sub(q.abs_diff(q_clamped) >> 2))
        .map_or(q_clamped, |(q, _)| q)
}

fn locate_junction_q_split(
    ref_seq: &[u8],
    seq: &[u8],
    (span_a, span_b): (&AlignedSpan, &AlignedSpan),
    (r_a, q_est): (usize, usize),
) -> usize {
    let (d, a) = (span_a.end as usize, span_b.start as usize);
    let lo = q_est.saturating_sub(24).max(r_a + 1).min(seq.len());
    let hi = (q_est + 24).min(seq.len().saturating_sub(1)).max(lo);
    let mut best = (i32::MIN, q_est.clamp(lo, hi));
    for q in lo..=hi {
        let wl = 16usize
            .min(q.saturating_sub(r_a))
            .min(d.saturating_sub(span_a.start as usize))
            .min(d);
        let wr = 16usize
            .min(seq.len().saturating_sub(q))
            .min((span_b.end.saturating_sub(span_b.start)) as usize)
            .min(ref_seq.len().saturating_sub(a));
        let ml = if wl > 0 && d <= ref_seq.len() {
            count_exact(&seq[q - wl..q], &ref_seq[d - wl..d])
        } else {
            0
        };
        let mr = if wr > 0 && a + wr <= ref_seq.len() {
            count_exact(&seq[q..q + wr], &ref_seq[a..a + wr])
        } else {
            0
        };
        let sc = i32::try_from((ml + mr) * 4).unwrap_or(0)
            - i32::try_from(q.abs_diff(q_est) >> 1).unwrap_or(0);
        if sc > best.0 {
            best = (sc, q);
        }
    }
    best.1
}

fn locate_last_exon_q_end(
    ref_seq: &[u8],
    seq: &[u8],
    last_span: &AlignedSpan,
    (r_a, q_end_est): (usize, usize),
) -> usize {
    let g_end = (last_span.end as usize).min(ref_seq.len());
    let lo = q_end_est.saturating_sub(24).max(r_a + 1).min(seq.len());
    let hi = (q_end_est + 24).min(seq.len()).max(lo);
    let mut best = (i32::MIN, q_end_est.clamp(lo, hi));
    for q in lo..=hi {
        let w = 16usize
            .min(q.saturating_sub(r_a))
            .min(g_end.saturating_sub(last_span.start as usize));
        if w == 0 {
            continue;
        }
        let m = count_exact(&seq[q - w..q], &ref_seq[g_end - w..g_end]);
        let sc = i32::try_from(m * 4).unwrap_or(0)
            - i32::try_from(q.abs_diff(q_end_est) >> 1).unwrap_or(0);
        if sc > best.0 {
            best = (sc, q);
        }
    }
    best.1
}

fn align_exon_block(
    q_slice: &[u8],
    t_slice: &[u8],
    cigar: &mut Vec<u32>,
    nm: &mut u32,
    dp_score: &mut i32,
) {
    let (m, n) = (q_slice.len(), t_slice.len());
    if m == 0 && n == 0 {
        return;
    }
    if m == n && !has_mismatch_cluster(q_slice, t_slice) {
        let mm = m.saturating_sub(count_exact(q_slice, t_slice));
        push_cigar_op(cigar, u32::try_from(m).unwrap_or(0), CIGAR_OP_M);
        *nm += u32::try_from(mm).unwrap_or(0);
        *dp_score += i32::try_from((m - mm) * 2).unwrap_or(0) - i32::try_from(mm * 4).unwrap_or(0);
        return;
    }
    let (pref, suff, pref_mm, suff_mm) = trim_diagonal_ends(q_slice, t_slice);
    if pref > 0 {
        push_cigar_op(cigar, u32::try_from(pref).unwrap_or(0), CIGAR_OP_M);
        *nm += pref_mm;
        let pm = pref.saturating_sub(pref_mm as usize);
        *dp_score += i32::try_from(pm * 2).unwrap_or(0) - i32::try_from(pref_mm * 4).unwrap_or(0);
    }
    let q_mid = &q_slice[pref..m.saturating_sub(suff)];
    let t_mid = &t_slice[pref..n.saturating_sub(suff)];
    if (q_mid.len() > 64 || t_mid.len() > 64)
        && let Some((qm_pos, tm_pos)) = find_mid_exact_tile(q_mid, t_mid)
    {
        align_exon_block(&q_mid[..qm_pos], &t_mid[..tm_pos], cigar, nm, dp_score);
        push_cigar_op(cigar, 10, CIGAR_OP_M);
        *dp_score += 20;
        align_exon_block(
            &q_mid[qm_pos + 10..],
            &t_mid[tm_pos + 10..],
            cigar,
            nm,
            dp_score,
        );
    } else if q_mid.len() > 160 || t_mid.len() > 160 {
        let (qh, th) = (q_mid.len() >> 1, t_mid.len() >> 1);
        align_exon_block(&q_mid[..qh], &t_mid[..th], cigar, nm, dp_score);
        align_exon_block(&q_mid[qh..], &t_mid[th..], cigar, nm, dp_score);
    } else {
        banded_nw_traceback(q_mid, t_mid, cigar, nm, dp_score);
    }
    if suff > 0 {
        push_cigar_op(cigar, u32::try_from(suff).unwrap_or(0), CIGAR_OP_M);
        *nm += suff_mm;
        let sm = suff.saturating_sub(suff_mm as usize);
        *dp_score += i32::try_from(sm * 2).unwrap_or(0) - i32::try_from(suff_mm * 4).unwrap_or(0);
    }
}

fn has_mismatch_cluster(q_slice: &[u8], t_slice: &[u8]) -> bool {
    q_slice
        .windows(8)
        .zip(t_slice.windows(8))
        .any(|(qw, tw)| count_exact(qw, tw) <= 3)
}

fn trim_diagonal_ends(q_slice: &[u8], t_slice: &[u8]) -> (usize, usize, u32, u32) {
    let (m, n) = (q_slice.len(), t_slice.len());
    let limit = m.min(n);
    let mut pref = 0usize;
    while pref < limit {
        if q_slice[pref].eq_ignore_ascii_case(&t_slice[pref])
            || (pref + 6 <= limit
                && count_exact(&q_slice[pref + 1..pref + 6], &t_slice[pref + 1..pref + 6]) >= 5)
        {
            pref += 1;
        } else {
            break;
        }
    }
    pref = pref.saturating_sub(2);
    let mut suff = 0usize;
    while pref + suff < limit {
        let (qi, ti) = (m - 1 - suff, n - 1 - suff);
        if q_slice[qi].eq_ignore_ascii_case(&t_slice[ti])
            || (qi >= 5
                && ti >= 5
                && pref + suff + 6 <= limit
                && count_exact(&q_slice[qi - 5..qi], &t_slice[ti - 5..ti]) >= 5)
        {
            suff += 1;
        } else {
            break;
        }
    }
    suff = suff.saturating_sub(2);
    let pref_mm =
        u32::try_from(pref.saturating_sub(count_exact(&q_slice[..pref], &t_slice[..pref])))
            .unwrap_or(0);
    let suff_mm =
        u32::try_from(suff.saturating_sub(count_exact(&q_slice[m - suff..], &t_slice[n - suff..])))
            .unwrap_or(0);
    (pref, suff, pref_mm, suff_mm)
}

fn find_mid_exact_tile(q_mid: &[u8], t_mid: &[u8]) -> Option<(usize, usize)> {
    if q_mid.len() < 28 || t_mid.len() < 28 {
        return None;
    }
    let q_center = q_mid.len() >> 1;
    let max_off = (q_mid.len() >> 2).min(160);
    let rad = q_mid.len().abs_diff(t_mid.len()).min(64) + 28;
    for off in (0..=max_off).step_by(2) {
        for q_pos in [q_center.saturating_sub(off), q_center + off] {
            if q_pos < 6 || q_pos + 16 > q_mid.len() {
                continue;
            }
            let probe = &q_mid[q_pos..q_pos + 10];
            let t_est = (q_pos * t_mid.len())
                .checked_div(q_mid.len())
                .unwrap_or(q_pos);
            let lo = t_est.saturating_sub(rad).max(6);
            let hi = (t_est + rad).min(t_mid.len().saturating_sub(16));
            if let Some(t_pos) =
                (lo..=hi).find(|&tp| t_mid[tp..tp + 10].eq_ignore_ascii_case(probe))
            {
                return Some((q_pos, t_pos));
            }
        }
    }
    None
}

fn banded_nw_traceback(
    qm: &[u8],
    tm: &[u8],
    cigar: &mut Vec<u32>,
    nm: &mut u32,
    dp_score: &mut i32,
) {
    let (rows, cols) = (qm.len(), tm.len());
    if rows == 0 || cols == 0 {
        if rows > 0 {
            push_cigar_op(cigar, u32::try_from(rows).unwrap_or(0), CIGAR_OP_I);
            *nm += u32::try_from(rows).unwrap_or(0);
            *dp_score -= i32::try_from(rows * 3).unwrap_or(0);
        }
        if cols > 0 {
            push_cigar_op(cigar, u32::try_from(cols).unwrap_or(0), CIGAR_OP_D);
            *nm += u32::try_from(cols).unwrap_or(0);
            *dp_score -= i32::try_from(cols * 3).unwrap_or(0);
        }
        return;
    }
    let band = rows.abs_diff(cols) + 24;
    let stride = cols + 1;
    let mut dp = vec![i32::MIN >> 2; (rows + 1) * stride];
    let mut tb = vec![0u8; (rows + 1) * stride];
    dp[0] = 0;
    for c in 1..=cols.min(band) {
        dp[c] = -3 * i32::try_from(c).unwrap_or(0);
        tb[c] = 2;
    }
    for r in 1..=rows {
        #[expect(clippy::integer_division, reason = "band center interpolation")]
        let center = (r * cols) / rows;
        let c_lo = center.saturating_sub(band);
        let c_hi = (center + band).min(cols);
        if c_lo == 0 {
            dp[r * stride] = -3 * i32::try_from(r).unwrap_or(0);
            tb[r * stride] = 1;
        }
        for c in c_lo.max(1)..=c_hi {
            let idx = r * stride + c;
            let is_match = qm[r - 1].eq_ignore_ascii_case(&tm[c - 1]);
            let sub = dp[(r - 1) * stride + (c - 1)] + if is_match { 2 } else { -4 };
            let ins = dp[(r - 1) * stride + c] - if tb[(r - 1) * stride + c] == 1 { 1 } else { 4 };
            let del = dp[r * stride + (c - 1)] - if tb[r * stride + (c - 1)] == 2 { 1 } else { 4 };
            if ins >= del && (ins > sub || (ins == sub && tb[(r - 1) * stride + c] == 1)) {
                (dp[idx], tb[idx]) = (ins, 1);
            } else if del > sub || (del == sub && tb[r * stride + (c - 1)] == 2) {
                (dp[idx], tb[idx]) = (del, 2);
            } else {
                (dp[idx], tb[idx]) = (sub, 0);
            }
        }
    }
    *dp_score += dp[rows * stride + cols];
    emit_nw_ops(qm, tm, (&tb, stride), cigar, nm);
}

fn emit_nw_ops(
    qm: &[u8],
    tm: &[u8],
    (tb, stride): (&[u8], usize),
    cigar: &mut Vec<u32>,
    nm: &mut u32,
) {
    let (mut r, mut c) = (qm.len(), tm.len());
    let mut rev_ops: Vec<u32> = Vec::with_capacity(r + c);
    while r > 0 || c > 0 {
        let dir = if r == 0 {
            2
        } else if c == 0 {
            1
        } else {
            tb[r * stride + c]
        };
        match dir {
            0 => {
                if !qm[r - 1].eq_ignore_ascii_case(&tm[c - 1]) {
                    *nm += 1;
                }
                rev_ops.push(CIGAR_OP_M);
                r -= 1;
                c -= 1;
            }
            1 => {
                *nm += 1;
                rev_ops.push(CIGAR_OP_I);
                r -= 1;
            }
            _ => {
                *nm += 1;
                rev_ops.push(CIGAR_OP_D);
                c -= 1;
            }
        }
    }
    for &op in rev_ops.iter().rev() {
        push_cigar_op(cigar, 1, op);
    }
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
    let oriented_seq = orient_seq(seq, aln.is_rc);
    let seq_str = if oriented_seq.is_empty() {
        "*"
    } else {
        std::str::from_utf8(&oriented_seq).unwrap_or("*")
    };
    let qual_str = format_long_qual(qual, aln.is_rc, seq.len());
    if aln.spans.is_empty() {
        return format!("{qname}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq_str}\t{qual_str}");
    }
    let mut flag: u16 = if aln.is_rc { 16 } else { 0 };
    if aln.is_secondary {
        flag |= 0x0100;
    }
    let pos = aln.start + 1;
    let cigar_str = cigar_to_string(&aln.cigar);
    let xs = infer_xs_strand_char(aln);
    let tp = if aln.is_secondary { 'S' } else { 'P' };
    let (nh_val, hi_val) = (nh.max(1), hi.max(1));
    format!(
        "{qname}\t{flag}\t{chrom_name}\t{pos}\t{}\t{cigar_str}\t*\t0\t0\t{seq_str}\t{qual_str}\tNM:i:{}\tAS:i:{}\tXS:A:{xs}\tNH:i:{nh_val}\tHI:i:{hi_val}\ttp:A:{tp}",
        aln.mapq, aln.nm, aln.dp_score
    )
}

fn format_long_qual(qual: &[u8], is_rc: bool, read_len: usize) -> String {
    if qual.len() != read_len || qual.is_empty() {
        return "*".to_owned();
    }
    let bytes: Vec<u8> = if is_rc {
        qual.iter().rev().copied().collect()
    } else {
        qual.to_vec()
    };
    String::from_utf8_lossy(&bytes).into_owned()
}

fn infer_xs_strand_char(aln: &LongReadAlignment) -> char {
    aln.junctions
        .iter()
        .find_map(|j| match j.strand {
            SpliceStrand::Forward => Some('+'),
            SpliceStrand::Reverse => Some('-'),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => None,
        })
        .unwrap_or(if aln.is_rc { '-' } else { '+' })
}

pub(crate) fn orient_seq(raw: &[u8], is_rc: bool) -> Vec<u8> {
    if !is_rc {
        return raw
            .iter()
            .map(|&b| match b {
                b'U' => b'T',
                b'u' => b't',
                other => other,
            })
            .collect();
    }
    raw.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

pub(crate) fn is_canonical_splice_motif(ref_seq: &[u8], d_pos: u32, a_pos: u32) -> bool {
    let (d, a) = (d_pos as usize, a_pos as usize);
    if d + 2 > ref_seq.len() || a < 2 || a > ref_seq.len() {
        return false;
    }
    let (dm, am) = (
        [ref_seq[d] | 0x20, ref_seq[d + 1] | 0x20],
        [ref_seq[a - 2] | 0x20, ref_seq[a - 1] | 0x20],
    );
    matches!((&dm, &am), (b"gt" | b"gc", b"ag") | (b"ct", b"ac" | b"gc"))
}

pub(crate) fn find_exon_b_q_offset(
    ref_seq: &[u8],
    seq: &[u8],
    span_b: &AlignedSpan,
    q_min: usize,
) -> Option<usize> {
    let r_start = span_b.start as usize;
    if r_start + 9 > ref_seq.len() || q_min + 9 > seq.len() {
        return None;
    }
    let probe = &ref_seq[r_start..r_start + 9];
    let limit = (seq.len() - 9).min(q_min + if q_min == 0 { 320 } else { 32 });
    (q_min..=limit).find(|&q| seq[q..q + 9].eq_ignore_ascii_case(probe))
}

#[inline]
pub(crate) fn count_exact(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|(x, y)| x.eq_ignore_ascii_case(y))
        .count()
}
