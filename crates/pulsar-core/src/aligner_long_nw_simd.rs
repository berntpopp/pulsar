//! AVX2 kernels for banded long-read NW (`run_rows`) and terminal free-end extension
//! (`free_end_extension`), each dispatching once per call (zero per-row `is_x86_feature_detected!`
//! or `vzeroupper` overhead) and fusing the diagonal/insertion pick with the 8-lane prefix-scan
//! deletion pass in a single pass over L1. Bit-identical to their scalar fallbacks/oracles.
//!
//! Deletion scan: a run opened at `s` (`w[s-1] - 6 > w[s]`) has key `K = w[s-1] - 6 + 2s` and
//! scores `K - 2j` at cell `j`. In `banded_spliced_nw`, an extending deletion also wins a tie with
//! a diagonal pick (`op == 0`), so keys and thresholds are doubled (`t = 2(w + 2j) - [op 0]`); in
//! `free_end_extension`, deletions never win ties (`del > max(ins, sub)` strictly), so undoubled
//! `t = w + 2j` suffices.
#![allow(
    unsafe_code,
    reason = "AVX2 8-lane fused banded-NW and free-end extension DP kernels"
)]

use std::cell::RefCell;

#[cfg(target_arch = "x86_64")]
#[path = "aligner_long_nw_simd_i16.rs"]
mod aligner_long_nw_simd_i16;

use crate::aligner_long_nw::{
    NEG_INF, NwScratch, Row, apply_deletions, diag_or_ins, fill_row_scalar, run_nw_rows,
};

/// Maximum `rows + cols` for the exact AVX2 `i16x16` DP kernels (provably overflow-free:
/// reachable scores stay in `[-15_014, +7_500]`, doubled keys/thresholds in `[-30_028, +15_060]`).
#[cfg(target_arch = "x86_64")]
pub(super) const NW_I16_MAX_LEN: usize = 7_500;

/// No live deletion run (below every key and threshold); also the `max` identity.
#[cfg(target_arch = "x86_64")]
const NO_RUN: i32 = i32::MIN;

/// Run all banded-NW rows with CPU dispatch hoisted once per read, returning final `dp[cols]`.
/// Avoids initializing the `i32` DP buffers when the AVX2 `i16x16` path runs.
pub(crate) fn run_rows_score(s: &mut NwScratch, band: usize, b_stride: usize) -> i32 {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") && s.qm.len() + s.tm.len() <= NW_I16_MAX_LEN {
        // SAFETY: `avx2` support was verified at runtime and `rows + cols <= NW_I16_MAX_LEN`.
        return unsafe { aligner_long_nw_simd_i16::run_rows_i16(s, band, b_stride) };
    }
    let cols = s.tm.len();
    s.prev_dp.clear();
    s.prev_dp.resize(cols + 1, NEG_INF);
    s.curr_dp.clear();
    s.curr_dp.resize(cols + 1, NEG_INF);
    s.prev_dp[0] = 0;
    for c in 1..=cols.min(band) {
        s.prev_dp[c] = -4 - 2 * i32::try_from(c).unwrap_or(0);
    }
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified at runtime just above.
        unsafe { avx2::run_rows(s, band, b_stride) };
        return s.prev_dp[cols];
    }
    run_nw_rows(s, band, b_stride, fill_row_scalar);
    s.prev_dp[cols]
}

/// Run all banded-NW rows and populate `s.prev_dp` (used by unit parity tests).
#[cfg(test)]
pub(crate) fn run_rows(s: &mut NwScratch, band: usize, b_stride: usize) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        if s.qm.len() + s.tm.len() <= NW_I16_MAX_LEN {
            // SAFETY: `avx2` support was verified at runtime and `rows + cols <= NW_I16_MAX_LEN`.
            return unsafe { aligner_long_nw_simd_i16::run_rows(s, band, b_stride) };
        }
        // SAFETY: `avx2` support was verified at runtime just above.
        return unsafe { avx2::run_rows(s, band, b_stride) };
    }
    run_nw_rows(s, band, b_stride, fill_row_scalar);
}

/// Reusable per-thread scratch for [`free_end_extension`] (avoids 3 heap allocations per end).
#[derive(Default)]
struct FreeEndScratch {
    q: Vec<u8>,
    t: Vec<u8>,
    prev_dp: Vec<i32>,
    curr_dp: Vec<i32>,
    prev_dp_i16: Vec<i16>,
    curr_dp_i16: Vec<i16>,
    was_ins: Vec<u8>,
}

thread_local! {
    static FREE_END_SCRATCH: RefCell<FreeEndScratch> = RefCell::new(FreeEndScratch::default());
}

/// Optimal `(read_len, ref_len)` prefix extension for 5'/3' long-read terminal refinement.
pub(crate) fn free_end_extension(q_slice: &[u8], t_slice: &[u8], rev: bool) -> (usize, usize) {
    if q_slice.is_empty() || t_slice.is_empty() {
        return (0, 0);
    }
    FREE_END_SCRATCH.with(|cell| {
        let mut s = cell.borrow_mut();
        free_end_with_scratch(q_slice, t_slice, rev, &mut s)
    })
}

fn prepare_free_end(q_slice: &[u8], t_slice: &[u8], rev: bool, s: &mut FreeEndScratch) {
    s.q.clear();
    s.t.clear();
    if rev {
        s.q.extend(q_slice.iter().rev().map(u8::to_ascii_uppercase));
        s.t.extend(t_slice.iter().rev().map(u8::to_ascii_uppercase));
    } else {
        s.q.extend(q_slice.iter().map(u8::to_ascii_uppercase));
        s.t.extend(t_slice.iter().map(u8::to_ascii_uppercase));
    }
}

fn free_end_with_scratch(
    q_slice: &[u8],
    t_slice: &[u8],
    rev: bool,
    s: &mut FreeEndScratch,
) -> (usize, usize) {
    prepare_free_end(q_slice, t_slice, rev, s);
    let (rows, cols) = (s.q.len(), s.t.len());
    // Every step scores at most +2 and any indel/mismatch loses >= 4, so an all-match prefix is
    // strictly the unique global optimum at `(rows, rows)`.
    if rows <= cols && s.q == s.t[..rows] {
        return (rows, rows);
    }
    let band = cols.saturating_sub(rows).max(28);
    #[cfg(target_arch = "x86_64")]
    if rows + cols <= NW_I16_MAX_LEN && std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified at runtime and `rows + cols <= NW_I16_MAX_LEN`.
        return unsafe { aligner_long_nw_simd_i16::free_end_rows(s, band) };
    }
    s.prev_dp.clear();
    s.prev_dp.resize(cols + 1, NEG_INF);
    s.curr_dp.clear();
    s.curr_dp.resize(cols + 1, NEG_INF);
    s.was_ins.clear();
    s.was_ins.resize(cols + 1, 0);
    s.prev_dp[0] = 0;
    for (c, slot) in s.prev_dp[..=cols.min(band)].iter_mut().enumerate().skip(1) {
        *slot = -4 - 2 * i32::try_from(c).unwrap_or(0);
    }
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified at runtime just above.
        return unsafe { avx2::free_end_rows(s, band) };
    }
    free_end_rows_scalar(s, band)
}

/// Scalar reference for the terminal free-end DP (fallback and AVX2 parity oracle).
fn free_end_rows_scalar(s: &mut FreeEndScratch, band: usize) -> (usize, usize) {
    let (rows, cols) = (s.q.len(), s.t.len());
    let mut best = (0i32, 0usize, 0usize);
    for r in 1..=rows {
        let (c_lo, c_hi) = (r.saturating_sub(band), (r + band).min(cols));
        if c_lo > c_hi {
            break;
        }
        s.curr_dp[c_lo.saturating_sub(1)] = NEG_INF;
        if c_lo == 0 {
            s.curr_dp[0] = -4 - 2 * i32::try_from(r).unwrap_or(0);
            s.was_ins[0] = 1;
        }
        let qb = s.q[r - 1];
        let mut was_del = false;
        for c in c_lo.max(1)..=c_hi {
            let sub = s.prev_dp[c - 1] + if qb == s.t[c - 1] { 2 } else { -4 };
            let ins = s.prev_dp[c] - if s.was_ins[c] != 0 { 2 } else { 6 };
            let del = s.curr_dp[c - 1] - if was_del { 2 } else { 6 };
            (s.curr_dp[c], s.was_ins[c], was_del) = if ins >= del && ins >= sub {
                (ins, 1, false)
            } else if sub >= del {
                (sub, 0, false)
            } else {
                (del, 0, true)
            };
        }
        update_free_end_best(&s.curr_dp, (c_lo, c_hi), (r, rows), &mut best);
        std::mem::swap(&mut s.prev_dp, &mut s.curr_dp);
    }
    (best.1, best.2)
}

#[inline]
fn update_free_end_best(
    curr_dp: &[i32],
    (c_lo, c_hi): (usize, usize),
    (r, rows): (usize, usize),
    best: &mut (i32, usize, usize),
) {
    if let Some(c_b) =
        (c_lo..=c_hi).max_by_key(|&c| (curr_dp[c], -i32::try_from(c.abs_diff(r)).unwrap_or(0)))
        && (curr_dp[c_b] >= best.0 || (r == rows && rows <= 16 && curr_dp[c_b] + 8 >= best.0))
    {
        *best = (curr_dp[c_b].max(best.0), r, c_b);
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::{
        FreeEndScratch, NEG_INF, NO_RUN, NwScratch, Row, apply_deletions, diag_or_ins, run_nw_rows,
        update_free_end_best,
    };
    use std::arch::x86_64::{
        __m256i, _mm_cvtsi128_si32, _mm_max_epi32, _mm_set1_epi64x, _mm_shuffle_epi32,
        _mm256_add_epi32, _mm256_and_si256, _mm256_andnot_si256, _mm256_blend_epi32,
        _mm256_blendv_epi8, _mm256_castsi256_si128, _mm256_cmpeq_epi32, _mm256_cmpgt_epi32,
        _mm256_cvtepu8_epi32, _mm256_extract_epi32, _mm256_extracti128_si256, _mm256_loadu_si256,
        _mm256_max_epi32, _mm256_or_si256, _mm256_packs_epi16, _mm256_packs_epi32,
        _mm256_packus_epi16, _mm256_packus_epi32, _mm256_permutevar8x32_epi32, _mm256_set1_epi32,
        _mm256_setr_epi32, _mm256_setzero_si256, _mm256_slli_epi32, _mm256_srai_epi32,
        _mm256_storeu_si256, _mm256_sub_epi32, _mm256_testz_si256,
    };

    #[target_feature(enable = "avx2")]
    pub(super) fn run_rows(s: &mut NwScratch, band: usize, b_stride: usize) {
        run_nw_rows(s, band, b_stride, |row, dp, tb, target| {
            fill_row_fused(row, dp, tb, target);
        });
    }

    /// Single-pass fused AVX2 row fill: computes `diag_or_ins` and the 8-lane deletion scan in
    /// registers without spilling/reloading `curr_dp` or `row_tb` between passes.
    #[target_feature(enable = "avx2")]
    fn fill_row_fused(
        row: &Row,
        (prev_dp, curr_dp): (&[i32], &mut [i32]),
        (prev_tb, row_tb): (&[u8], &mut [u8]),
        (tm, c_hi): (&[u8], usize),
    ) {
        let c0 = row.c_lo.max(1);
        let tb_end = (c_hi + 1)
            .min(row.prev_lo + prev_tb.len())
            .min(row.prev_hi + 1)
            .max(c0);
        let row_tb = &mut row_tb[..=c_hi - row.c_lo];
        let curr_dp = &mut curr_dp[..=c_hi];
        let q_v = _mm256_set1_epi32(i32::from(row.q));
        let prefer = _mm256_set1_epi32(if row.prefer_ins { -1 } else { 0 });
        let mut prev_rot = _mm256_set1_epi32(curr_dp[c0 - 1]);
        let (mut c, mut carry) = (c0, NO_RUN);
        while c + 8 <= tb_end && c >= row.prev_lo {
            let (ins_off, tb_off) = (c - row.prev_lo, c - row.c_lo);
            let (Some(diag), Some(up), Some(t), Some(ins_ops), Some(dst_dp), Some(dst_tb)) = (
                prev_dp
                    .get(c - 1..c + 7)
                    .and_then(|s| <&[i32; 8]>::try_from(s).ok()),
                prev_dp
                    .get(c..c + 8)
                    .and_then(|s| <&[i32; 8]>::try_from(s).ok()),
                tm.get(c - 1..c + 7)
                    .and_then(|s| <&[u8; 8]>::try_from(s).ok()),
                prev_tb
                    .get(ins_off..ins_off + 8)
                    .and_then(|s| <&[u8; 8]>::try_from(s).ok()),
                curr_dp
                    .get_mut(c..c + 8)
                    .and_then(|s| <&mut [i32; 8]>::try_from(s).ok()),
                row_tb
                    .get_mut(tb_off..tb_off + 8)
                    .and_then(|s| <&mut [u8; 8]>::try_from(s).ok()),
            ) else {
                break;
            };
            (carry, prev_rot) = fused_nw_chunk(
                (q_v, prefer),
                (diag, up, t, ins_ops),
                (dst_dp, dst_tb),
                (carry, prev_rot),
            );
            c += 8;
        }
        if c <= c_hi {
            let ins_slice = prev_tb
                .get(c.saturating_sub(row.prev_lo)..tb_end.saturating_sub(row.prev_lo))
                .unwrap_or(&[]);
            diag_or_ins(
                row,
                (prev_dp, curr_dp, row_tb),
                tm,
                (c..c_hi + 1, c - row.c_lo),
                ins_slice,
            );
            apply_deletions(curr_dp, row_tb, (c, row.c_lo), carry > NO_RUN);
        }
    }

    #[target_feature(enable = "avx2")]
    fn load8(a: &[i32; 8]) -> __m256i {
        // SAFETY: `a` holds 8 `i32` elements (32 bytes).
        unsafe { _mm256_loadu_si256(a.as_ptr().cast()) }
    }

    #[target_feature(enable = "avx2")]
    fn store8(dst: &mut [i32; 8], v: __m256i) {
        // SAFETY: `dst` holds 8 `i32` elements (32 bytes).
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), v) };
    }

    /// One 8-cell fused NW chunk: `(diag/ins)` + deletion scan; returns `(next_carry, w_rot)`.
    #[target_feature(enable = "avx2")]
    fn fused_nw_chunk(
        (q_v, prefer): (__m256i, __m256i),
        (diag, up, t, ins_ops): (&[i32; 8], &[i32; 8], &[u8; 8], &[u8; 8]),
        (dst_dp, dst_tb): (&mut [i32; 8], &mut [u8; 8]),
        (carry, prev_rot): (i32, __m256i),
    ) -> (i32, __m256i) {
        let (w, take_ins) = diag_or_ins_vec((q_v, prefer), (diag, up, t, ins_ops));
        let rotate = _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6);
        let w_rot = _mm256_permutevar8x32_epi32(w, rotate);
        let left = _mm256_blend_epi32::<0b1>(w_rot, prev_rot);
        let open = _mm256_sub_epi32(left, _mm256_set1_epi32(6));
        let opens = _mm256_cmpgt_epi32(open, w);
        if carry == NO_RUN && _mm256_testz_si256(opens, opens) != 0 {
            store8(dst_dp, w);
            *dst_tb = (byte_mask(take_ins) & 0x0101_0101_0101_0101).to_le_bytes();
            return (NO_RUN, w_rot);
        }
        let next_carry = nw_del_scan(w, (open, opens, take_ins), (dst_dp, dst_tb), carry);
        (next_carry, w_rot)
    }

    /// 8-lane `(w, take_ins)` for diagonal vs insertion (`prefer = -1` always prefers insertion on
    /// tie; `prefer = 0` prefers insertion only when extending `ins_ops == 1`).
    #[target_feature(enable = "avx2")]
    fn diag_or_ins_vec(
        (q_v, prefer): (__m256i, __m256i),
        (diag, up, t, ins_ops): (&[i32; 8], &[i32; 8], &[u8; 8], &[u8; 8]),
    ) -> (__m256i, __m256i) {
        let (d_v, u_v) = (load8(diag), load8(up));
        let t_v = _mm256_cvtepu8_epi32(_mm_set1_epi64x(i64::from_le_bytes(*t)));
        let op_v = _mm256_cvtepu8_epi32(_mm_set1_epi64x(i64::from_le_bytes(*ins_ops)));
        let eq = _mm256_cmpeq_epi32(t_v, q_v);
        let sub = _mm256_add_epi32(
            _mm256_add_epi32(d_v, _mm256_set1_epi32(-4)),
            _mm256_and_si256(eq, _mm256_set1_epi32(6)),
        );
        let was_ins = _mm256_cmpeq_epi32(op_v, _mm256_set1_epi32(1));
        let ins = _mm256_add_epi32(
            _mm256_add_epi32(u_v, _mm256_set1_epi32(-6)),
            _mm256_and_si256(was_ins, _mm256_set1_epi32(4)),
        );
        // `bias` is -1 where insertion wins ties, else 0; `ins > sub - 1` iff `ins >= sub`.
        let bias = _mm256_or_si256(was_ins, prefer);
        let take_ins = _mm256_cmpgt_epi32(ins, _mm256_add_epi32(sub, bias));
        (_mm256_blendv_epi8(sub, ins, take_ins), take_ins)
    }

    #[target_feature(enable = "avx2")]
    fn nw_del_scan(
        w: __m256i,
        (open, opens, take_ins): (__m256i, __m256i, __m256i),
        (dst_dp, dst_tb): (&mut [i32; 8], &mut [u8; 8]),
        carry: i32,
    ) -> i32 {
        let (lane2, none) = (
            _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14),
            _mm256_set1_epi32(NO_RUN),
        );
        let diag = _mm256_cmpeq_epi32(take_ins, _mm256_setzero_si256());
        let key = _mm256_slli_epi32::<1>(_mm256_add_epi32(open, lane2));
        let a = _mm256_blendv_epi8(none, key, opens);
        let t = _mm256_add_epi32(_mm256_slli_epi32::<1>(_mm256_add_epi32(w, lane2)), diag);
        let (a, t) = prefix_scan(a, t);
        let (a7, t7) = (_mm256_extract_epi32::<7>(a), _mm256_extract_epi32::<7>(t));
        let best = _mm256_max_epi32(a, kill(_mm256_set1_epi32(carry), t));
        let live = _mm256_cmpgt_epi32(best, none);
        let out = _mm256_blendv_epi8(
            w,
            _mm256_sub_epi32(_mm256_srai_epi32::<1>(best), lane2),
            live,
        );
        store8(dst_dp, out);
        let op_01 = _mm256_and_si256(take_ins, _mm256_set1_epi32(1));
        let op_vec = _mm256_blendv_epi8(op_01, _mm256_set1_epi32(2), live);
        *dst_tb = pack_u8_8(op_vec).to_le_bytes();
        let best7 = a7.max(if carry > t7 { carry } else { NO_RUN });
        if best7 > NO_RUN { best7 - 32 } else { NO_RUN }
    }

    /// AVX2 terminal free-end DP (`free_end_rows_scalar` twin), dispatched once per end.
    #[target_feature(enable = "avx2")]
    pub(super) fn free_end_rows(s: &mut FreeEndScratch, band: usize) -> (usize, usize) {
        let (rows, cols) = (s.q.len(), s.t.len());
        let mut best = (0i32, 0usize, 0usize);
        for r in 1..=rows {
            let (c_lo, c_hi) = (r.saturating_sub(band), (r + band).min(cols));
            if c_lo > c_hi {
                break;
            }
            s.curr_dp[c_lo.saturating_sub(1)] = NEG_INF;
            if c_lo == 0 {
                s.curr_dp[0] = -4 - 2 * i32::try_from(r).unwrap_or(0);
                s.was_ins[0] = 1;
            }
            let row_max = free_end_row_avx2(s, r, c_lo, c_hi);
            if row_max >= best.0 || (r == rows && rows <= 16 && row_max + 8 >= best.0) {
                update_free_end_best(&s.curr_dp, (c_lo, c_hi), (r, rows), &mut best);
            }
            std::mem::swap(&mut s.prev_dp, &mut s.curr_dp);
        }
        (best.1, best.2)
    }

    #[target_feature(enable = "avx2")]
    fn free_end_row_avx2(s: &mut FreeEndScratch, r: usize, c_lo: usize, c_hi: usize) -> i32 {
        let qb = s.q[r - 1];
        let q_v = _mm256_set1_epi32(i32::from(qb));
        let prefer = _mm256_set1_epi32(-1);
        let c0 = c_lo.max(1);
        let mut prev_rot = _mm256_set1_epi32(s.curr_dp[c0 - 1]);
        let mut row_max_v = _mm256_set1_epi32(if c_lo == 0 { s.curr_dp[0] } else { NEG_INF });
        let (mut c, mut carry) = (c0, NO_RUN);
        while c + 8 <= c_hi + 1 {
            let (Some(diag), Some(up), Some(t), Some(wi), Some(dst_dp)) = (
                s.prev_dp
                    .get(c - 1..c + 7)
                    .and_then(|x| <&[i32; 8]>::try_from(x).ok()),
                s.prev_dp
                    .get(c..c + 8)
                    .and_then(|x| <&[i32; 8]>::try_from(x).ok()),
                s.t.get(c - 1..c + 7)
                    .and_then(|x| <&[u8; 8]>::try_from(x).ok()),
                s.was_ins
                    .get_mut(c..c + 8)
                    .and_then(|x| <&mut [u8; 8]>::try_from(x).ok()),
                s.curr_dp
                    .get_mut(c..c + 8)
                    .and_then(|x| <&mut [i32; 8]>::try_from(x).ok()),
            ) else {
                break;
            };
            let out;
            (carry, prev_rot, out) = free_end_chunk(
                (q_v, prefer),
                (diag, up, t),
                (dst_dp, wi),
                (carry, prev_rot),
            );
            row_max_v = _mm256_max_epi32(row_max_v, out);
            c += 8;
        }
        let mut row_max = hmax_epi32(row_max_v);
        let mut was_del = carry > NO_RUN;
        for col in c..=c_hi {
            let sub = s.prev_dp[col - 1] + if qb == s.t[col - 1] { 2 } else { -4 };
            let ins = s.prev_dp[col] - if s.was_ins[col] != 0 { 2 } else { 6 };
            let del = s.curr_dp[col - 1] - if was_del { 2 } else { 6 };
            (s.curr_dp[col], s.was_ins[col], was_del) = if ins >= del && ins >= sub {
                (ins, 1, false)
            } else if sub >= del {
                (sub, 0, false)
            } else {
                (del, 0, true)
            };
            row_max = row_max.max(s.curr_dp[col]);
        }
        row_max
    }

    #[target_feature(enable = "avx2")]
    fn free_end_chunk(
        (q_v, prefer): (__m256i, __m256i),
        (diag, up, t): (&[i32; 8], &[i32; 8], &[u8; 8]),
        (dst_dp, wi): (&mut [i32; 8], &mut [u8; 8]),
        (carry, prev_rot): (i32, __m256i),
    ) -> (i32, __m256i, __m256i) {
        let (w, take_ins) = diag_or_ins_vec((q_v, prefer), (diag, up, t, wi));
        let rotate = _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6);
        let w_rot = _mm256_permutevar8x32_epi32(w, rotate);
        let left = _mm256_blend_epi32::<0b1>(w_rot, prev_rot);
        let open = _mm256_sub_epi32(left, _mm256_set1_epi32(6));
        let opens = _mm256_cmpgt_epi32(open, w);
        if carry == NO_RUN && _mm256_testz_si256(opens, opens) != 0 {
            store8(dst_dp, w);
            *wi = (byte_mask(take_ins) & 0x0101_0101_0101_0101).to_le_bytes();
            return (NO_RUN, w_rot, w);
        }
        let (lane2, none) = (
            _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14),
            _mm256_set1_epi32(NO_RUN),
        );
        let a = _mm256_blendv_epi8(none, _mm256_add_epi32(open, lane2), opens);
        let t_v = _mm256_add_epi32(w, lane2);
        let (a, t_v) = prefix_scan(a, t_v);
        let (a7, t7) = (_mm256_extract_epi32::<7>(a), _mm256_extract_epi32::<7>(t_v));
        let best = _mm256_max_epi32(a, kill(_mm256_set1_epi32(carry), t_v));
        let live = _mm256_cmpgt_epi32(best, none);
        let out = _mm256_blendv_epi8(w, _mm256_sub_epi32(best, lane2), live);
        store8(dst_dp, out);
        let wi_mask = _mm256_andnot_si256(live, take_ins);
        *wi = (byte_mask(wi_mask) & 0x0101_0101_0101_0101).to_le_bytes();
        let best7 = a7.max(if carry > t7 { carry } else { NO_RUN });
        (if best7 > NO_RUN { best7 - 16 } else { NO_RUN }, w_rot, out)
    }

    #[target_feature(enable = "avx2")]
    fn prefix_scan(mut a: __m256i, mut t: __m256i) -> (__m256i, __m256i) {
        for (idx, fill) in [
            (_mm256_setr_epi32(0, 0, 1, 2, 3, 4, 5, 6), 0b1),
            (_mm256_setr_epi32(0, 0, 0, 1, 2, 3, 4, 5), 0b11),
            (_mm256_setr_epi32(0, 0, 0, 0, 0, 1, 2, 3), 0b1111),
        ] {
            let (sa, st) = (shift(a, idx, fill), shift(t, idx, fill));
            a = _mm256_max_epi32(a, kill(sa, t));
            t = _mm256_max_epi32(t, st);
        }
        (a, t)
    }

    #[target_feature(enable = "avx2")]
    fn shift(x: __m256i, idx: __m256i, fill: i32) -> __m256i {
        let (moved, none) = (
            _mm256_permutevar8x32_epi32(x, idx),
            _mm256_set1_epi32(NO_RUN),
        );
        match fill {
            0b1 => _mm256_blend_epi32::<0b1>(moved, none),
            0b11 => _mm256_blend_epi32::<0b11>(moved, none),
            _ => _mm256_blend_epi32::<0b1111>(moved, none),
        }
    }

    #[target_feature(enable = "avx2")]
    fn kill(x: __m256i, t: __m256i) -> __m256i {
        _mm256_blendv_epi8(_mm256_set1_epi32(NO_RUN), x, _mm256_cmpgt_epi32(x, t))
    }

    #[target_feature(enable = "avx2")]
    fn byte_mask(mask: __m256i) -> u64 {
        let words = _mm256_packs_epi32(mask, mask);
        let bytes = _mm256_packs_epi16(words, words);
        let lo = _mm_cvtsi128_si32(_mm256_castsi256_si128(bytes)).cast_unsigned();
        let hi = _mm_cvtsi128_si32(_mm256_extracti128_si256::<1>(bytes)).cast_unsigned();
        u64::from(lo) | (u64::from(hi) << 32)
    }

    #[target_feature(enable = "avx2")]
    fn pack_u8_8(v: __m256i) -> u64 {
        let words = _mm256_packus_epi32(v, v);
        let bytes = _mm256_packus_epi16(words, words);
        let lo = _mm_cvtsi128_si32(_mm256_castsi256_si128(bytes)).cast_unsigned();
        let hi = _mm_cvtsi128_si32(_mm256_extracti128_si256::<1>(bytes)).cast_unsigned();
        u64::from(lo) | (u64::from(hi) << 32)
    }

    #[target_feature(enable = "avx2")]
    fn hmax_epi32(v: __m256i) -> i32 {
        let m4 = _mm_max_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
        let m2 = _mm_max_epi32(m4, _mm_shuffle_epi32::<0b01_00_11_10>(m4));
        let m1 = _mm_max_epi32(m2, _mm_shuffle_epi32::<0b00_00_00_01>(m2));
        _mm_cvtsi128_si32(m1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// Reference scalar `free_end_extension_len` (pre-SIMD implementation): parity oracle.
    pub(super) fn free_end_oracle(q_slice: &[u8], t_slice: &[u8], rev: bool) -> (usize, usize) {
        let (rows, cols) = (q_slice.len(), t_slice.len());
        if rows == 0 || cols == 0 {
            return (0, 0);
        }
        let mut s = FreeEndScratch::default();
        prepare_free_end(q_slice, t_slice, rev, &mut s);
        let band = cols.saturating_sub(rows).max(28);
        s.prev_dp.resize(cols + 1, NEG_INF);
        s.curr_dp.resize(cols + 1, NEG_INF);
        s.was_ins.resize(cols + 1, 0);
        s.prev_dp[0] = 0;
        for (c, slot) in s.prev_dp[..=cols.min(band)].iter_mut().enumerate().skip(1) {
            *slot = -4 - 2 * i32::try_from(c).unwrap_or(0);
        }
        free_end_rows_scalar(&mut s, band)
    }

    #[test]
    fn avx2_nw_rows_match_scalar_reference() {
        let mut rng = ChaCha8Rng::seed_from_u64(5);
        for i in 0..400 {
            let (rows, cols) = (rng.gen_range(1..120usize), rng.gen_range(1..140usize));
            let alpha: &[u8] = if i % 3 == 0 { b"AC" } else { b"ACGTN" };
            let qm: Vec<u8> = (0..rows)
                .map(|_| alpha[rng.gen_range(0..alpha.len())])
                .collect();
            let tm: Vec<u8> = (0..cols)
                .map(|_| alpha[rng.gen_range(0..alpha.len())])
                .collect();
            let band = (rows.abs_diff(cols) + 64).max(128).min(cols + 1);
            let b_stride = (2 * band + 3).min(cols + 3);
            let init = || {
                let mut s = NwScratch {
                    qm: qm.clone(),
                    tm: tm.clone(),
                    prev_dp: vec![NEG_INF; cols + 1],
                    curr_dp: vec![NEG_INF; cols + 1],
                    tb: vec![0; (rows + 1) * b_stride],
                    c_los: vec![0; rows + 1],
                    ..Default::default()
                };
                s.prev_dp[0] = 0;
                for c in 1..=cols.min(band) {
                    (s.prev_dp[c], s.tb[c]) = (-4 - 2 * i32::try_from(c).unwrap_or(0), 2);
                }
                s
            };
            let (mut s_simd, mut s_ref) = (init(), init());
            run_rows(&mut s_simd, band, b_stride);
            run_nw_rows(&mut s_ref, band, b_stride, fill_row_scalar);
            assert_eq!(
                (s_simd.prev_dp, s_simd.tb),
                (s_ref.prev_dp, s_ref.tb),
                "case {i}"
            );
        }
    }

    #[test]
    fn avx2_free_end_extension_matches_scalar_oracle() {
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        assert_eq!(free_end_extension(b"", b"ACGT", false), (0, 0));
        assert_eq!(free_end_extension(b"ACGT", b"", true), (0, 0));
        for i in 0..8_000 {
            let rows = match i % 5 {
                0 => rng.gen_range(1..=16usize),
                1 => rng.gen_range(17..=64usize),
                _ => rng.gen_range(1..=240usize),
            };
            let cols = rng.gen_range(1..=(rows + 80).min(300));
            let alpha: &[u8] = if i % 4 == 0 { b"ACac" } else { b"ACGTacgtN" };
            let t: Vec<u8> = (0..cols)
                .map(|_| alpha[rng.gen_range(0..alpha.len())])
                .collect();
            let q: Vec<u8> = if i % 7 == 0 && rows <= cols {
                if i % 14 == 0 {
                    t[cols - rows..].to_vec()
                } else {
                    t[..rows].to_vec()
                }
            } else {
                (0..rows)
                    .map(|j| {
                        if j < cols && rng.gen_bool(0.75) {
                            t[j]
                        } else {
                            alpha[rng.gen_range(0..alpha.len())]
                        }
                    })
                    .collect()
            };
            for rev in [false, true] {
                let got = free_end_extension(&q, &t, rev);
                let want = free_end_oracle(&q, &t, rev);
                assert_eq!(got, want, "case {i} rows={rows} cols={cols} rev={rev}");
            }
        }
    }
}
