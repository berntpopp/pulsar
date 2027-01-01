//! AVX2 16-lane `i16x16` kernels for banded long-read NW (`run_rows`) and terminal free-end
//! extension (`free_end_rows`), dispatched when `rows + cols <= 7_500`.
//!
//! Range proof (`rows + cols <= 7_500`):
//! - Every reachable cell `(r, c)` has a valid in-band monotone path of score `>= -4 - 2(r + c)`
//!   and at most `2 * min(r, c) <= r + c`, so in-band scores stay in `[-15_008, +7_500]`.
//! - Doubled deletion keys/thresholds stay in `[-30_028, +15_060]`, strictly inside `i16`.
//! - Remapped `NEG_INF_I16 = -24_000` stays safe from `i16::MIN` under `-6` (`-24_006`), stays
//!   far below every reachable cell under `+2` (`-23_998 < -15_014`), and saturates cleanly to
//!   `NO_RUN = i16::MIN` under `_mm256_adds_epi16` doubling and diagonal tie adjustment.
#![allow(
    unsafe_code,
    reason = "AVX2 16-lane i16 fused banded-NW and free-end extension DP kernels"
)]

use std::arch::x86_64::{
    __m128i, __m256i, _mm_cvtsi128_si32, _mm_loadu_si128, _mm_max_epi16, _mm_shuffle_epi32,
    _mm_shufflelo_epi16, _mm_storeu_si128, _mm256_add_epi16, _mm256_adds_epi16, _mm256_alignr_epi8,
    _mm256_and_si256, _mm256_andnot_si256, _mm256_blendv_epi8, _mm256_castsi256_si128,
    _mm256_cmpeq_epi16, _mm256_cmpgt_epi16, _mm256_cvtepu8_epi16, _mm256_extract_epi16,
    _mm256_extracti128_si256, _mm256_loadu_si256, _mm256_max_epi16, _mm256_or_si256,
    _mm256_packus_epi16, _mm256_permute2x128_si256, _mm256_permute4x64_epi64, _mm256_set1_epi16,
    _mm256_setr_epi16, _mm256_setzero_si256, _mm256_shuffle_epi32, _mm256_shufflehi_epi16,
    _mm256_srai_epi16, _mm256_srli_epi16, _mm256_storeu_si256, _mm256_sub_epi16,
    _mm256_testz_si256,
};

use super::FreeEndScratch;
use crate::aligner_long_nw::{NEG_INF, NwScratch, Row, lost_cause};

/// Band-edge sentinel in `i16` (safe from `-6` underflow, far below `-15_014`, saturates to
/// `NO_RUN` when doubled with `_mm256_adds_epi16`).
const NEG_INF_I16: i16 = -24_000;

/// No live deletion run (below every reachable key/threshold); also the `max` identity.
const NO_RUN: i16 = i16::MIN;

/// Run all banded-NW rows in AVX2 `i16x16` and return `dp[cols]` without touching `i32` buffers.
#[target_feature(enable = "avx2")]
pub(super) fn run_rows_i16(s: &mut NwScratch, band: usize, b_stride: usize) -> i32 {
    let (rows, cols) = (s.qm.len(), s.tm.len());
    s.prev_dp_i16.clear();
    s.prev_dp_i16.resize(cols + 1, NEG_INF_I16);
    s.curr_dp_i16.clear();
    s.curr_dp_i16.resize(cols + 1, NEG_INF_I16);
    s.prev_dp_i16[0] = 0;
    for c in 1..=cols.min(band) {
        s.prev_dp_i16[c] = -4 - 2 * i16::try_from(c).unwrap_or(0);
    }
    let mut prev_hi = cols.min(band);
    for r in 1..=rows {
        #[expect(clippy::integer_division, reason = "band center interpolation")]
        let center = (r * cols) / rows;
        let (c_lo, c_hi) = (center.saturating_sub(band), (center + band).min(cols));
        if c_lo > c_hi {
            break;
        }
        s.c_los[r] = c_lo;
        s.curr_dp_i16[c_lo.saturating_sub(1)] = NEG_INF_I16;
        let (prev_rows, row_tb) = s.tb.split_at_mut(r * b_stride);
        let (prev_tb, row_tb) = (&prev_rows[(r - 1) * b_stride..], &mut row_tb[..b_stride]);
        if c_lo == 0 {
            (s.curr_dp_i16[0], row_tb[0]) = (-4 - 2 * i16::try_from(r).unwrap_or(0), 1);
        }
        let row = Row {
            q: s.qm[r - 1],
            prefer_ins: r < 3 || s.qm[r - 1] != s.qm[r - 3],
            prev_lo: s.c_los[r - 1],
            prev_hi,
            c_lo,
        };
        fill_row_fused(
            &row,
            (&s.prev_dp_i16, &mut s.curr_dp_i16),
            (prev_tb, row_tb),
            (&s.tm, c_hi),
        );
        let row_max = || s.curr_dp_i16[c_lo..=c_hi].iter().max().map(|&m| m.into());
        if let Some(score) = lost_cause(s.floor, (r, rows), row_max) {
            return score;
        }
        prev_hi = c_hi;
        std::mem::swap(&mut s.prev_dp_i16, &mut s.curr_dp_i16);
    }
    let end = s.prev_dp_i16[cols];
    if end == NEG_INF_I16 {
        NEG_INF
    } else {
        i32::from(end)
    }
}

/// Test-only wrapper that also mirrors the final row back to `s.prev_dp`.
#[cfg(test)]
#[target_feature(enable = "avx2")]
pub(super) fn run_rows(s: &mut NwScratch, band: usize, b_stride: usize) {
    let _ = run_rows_i16(s, band, b_stride);
    for (dst, &src) in s.prev_dp.iter_mut().zip(&s.prev_dp_i16) {
        *dst = if src == NEG_INF_I16 {
            NEG_INF
        } else {
            i32::from(src)
        };
    }
}

/// Single-pass fused AVX2 `i16x16` row fill: computes `diag_or_ins` and 16-lane deletion scan
/// in registers without spilling `curr_dp` or `row_tb` between passes.
#[target_feature(enable = "avx2")]
fn fill_row_fused(
    row: &Row,
    (prev_dp, curr_dp): (&[i16], &mut [i16]),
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
    let q_v = _mm256_set1_epi16(i16::from(row.q));
    let prefer = _mm256_set1_epi16(if row.prefer_ins { -1 } else { 0 });
    let mut prev_w = _mm256_set1_epi16(curr_dp[c0 - 1]);
    let (mut c, mut carry) = (c0, NO_RUN);
    while c + 16 <= tb_end && c >= row.prev_lo {
        let (ins_off, tb_off) = (c - row.prev_lo, c - row.c_lo);
        let (Some(diag), Some(up), Some(t), Some(ins_ops), Some(dst_dp), Some(dst_tb)) = (
            arr16(prev_dp, c - 1),
            arr16(prev_dp, c),
            arr16(tm, c - 1),
            arr16(prev_tb, ins_off),
            arr16_mut(curr_dp, c),
            arr16_mut(row_tb, tb_off),
        ) else {
            break;
        };
        (carry, prev_w) = fused_nw_chunk(
            (q_v, prefer),
            (diag, up, t, ins_ops),
            (dst_dp, dst_tb),
            (carry, prev_w),
        );
        c += 16;
    }
    if c <= c_hi {
        let ins_slice = prev_tb
            .get(c.saturating_sub(row.prev_lo)..tb_end.saturating_sub(row.prev_lo))
            .unwrap_or(&[]);
        fill_tail_i16(
            row,
            (prev_dp, curr_dp, row_tb),
            tm,
            (c, c_hi),
            (ins_slice, carry > NO_RUN),
        );
    }
}

#[inline]
fn arr16<T>(s: &[T], start: usize) -> Option<&[T; 16]> {
    s.get(start..start + 16)
        .and_then(|x| <&[T; 16]>::try_from(x).ok())
}

#[inline]
fn arr16_mut<T>(s: &mut [T], start: usize) -> Option<&mut [T; 16]> {
    s.get_mut(start..start + 16)
        .and_then(|x| <&mut [T; 16]>::try_from(x).ok())
}

#[target_feature(enable = "avx2")]
fn load16(a: &[i16; 16]) -> __m256i {
    // SAFETY: `a` holds 16 `i16` elements (32 bytes).
    unsafe { _mm256_loadu_si256(a.as_ptr().cast()) }
}

#[target_feature(enable = "avx2")]
fn store16(dst: &mut [i16; 16], v: __m256i) {
    // SAFETY: `dst` holds 16 `i16` elements (32 bytes).
    unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), v) };
}

#[target_feature(enable = "avx2")]
fn load_u8_16(a: &[u8; 16]) -> __m128i {
    // SAFETY: `a` holds 16 `u8` elements (16 bytes).
    unsafe { _mm_loadu_si128(a.as_ptr().cast()) }
}

#[target_feature(enable = "avx2")]
fn store_u8_16(dst: &mut [u8; 16], v: __m128i) {
    // SAFETY: `dst` holds 16 `u8` elements (16 bytes).
    unsafe { _mm_storeu_si128(dst.as_mut_ptr().cast(), v) };
}

/// One 16-cell fused NW chunk: `(diag/ins)` + deletion scan; returns `(next_carry, w)`.
#[target_feature(enable = "avx2")]
fn fused_nw_chunk(
    (q_v, prefer): (__m256i, __m256i),
    (diag, up, t, ins_ops): (&[i16; 16], &[i16; 16], &[u8; 16], &[u8; 16]),
    (dst_dp, dst_tb): (&mut [i16; 16], &mut [u8; 16]),
    (carry, prev_w): (i16, __m256i),
) -> (i16, __m256i) {
    let (w, take_ins) = diag_or_ins_vec((q_v, prefer), (diag, up, t, ins_ops));
    let left = shift_in_left(prev_w, w);
    let open = _mm256_sub_epi16(left, _mm256_set1_epi16(6));
    let opens = _mm256_cmpgt_epi16(open, w);
    if carry == NO_RUN && _mm256_testz_si256(opens, opens) != 0 {
        store16(dst_dp, w);
        store_u8_16(dst_tb, pack_u8_16(_mm256_srli_epi16::<15>(take_ins)));
        return (NO_RUN, w);
    }
    let next_carry = nw_del_scan(w, (open, opens, take_ins), (dst_dp, dst_tb), carry);
    (next_carry, w)
}

/// 16-lane `(w, take_ins)` for diagonal vs insertion.
#[target_feature(enable = "avx2")]
fn diag_or_ins_vec(
    (q_v, prefer): (__m256i, __m256i),
    (diag, up, t, ins_ops): (&[i16; 16], &[i16; 16], &[u8; 16], &[u8; 16]),
) -> (__m256i, __m256i) {
    let (d_v, u_v) = (load16(diag), load16(up));
    let t_v = _mm256_cvtepu8_epi16(load_u8_16(t));
    let op_v = _mm256_cvtepu8_epi16(load_u8_16(ins_ops));
    let eq = _mm256_cmpeq_epi16(t_v, q_v);
    let sub = _mm256_add_epi16(
        _mm256_add_epi16(d_v, _mm256_set1_epi16(-4)),
        _mm256_and_si256(eq, _mm256_set1_epi16(6)),
    );
    let was_ins = _mm256_cmpeq_epi16(op_v, _mm256_set1_epi16(1));
    let ins = _mm256_add_epi16(
        _mm256_add_epi16(u_v, _mm256_set1_epi16(-6)),
        _mm256_and_si256(was_ins, _mm256_set1_epi16(4)),
    );
    let bias = _mm256_or_si256(was_ins, prefer);
    let take_ins = _mm256_cmpgt_epi16(ins, _mm256_add_epi16(sub, bias));
    // `max(sub, ins)` equals `blendv(sub, ins, take_ins)` even on ties, and breaks the
    // dependency of `w` on `take_ins` (saving 3 cycles on the loop-carried critical path).
    (_mm256_max_epi16(sub, ins), take_ins)
}

#[target_feature(enable = "avx2")]
fn nw_del_scan(
    w: __m256i,
    (open, opens, take_ins): (__m256i, __m256i, __m256i),
    (dst_dp, dst_tb): (&mut [i16; 16], &mut [u8; 16]),
    carry: i16,
) -> i16 {
    let lane2 = _mm256_setr_epi16(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
    let none = _mm256_set1_epi16(NO_RUN);
    let diag = _mm256_cmpeq_epi16(take_ins, _mm256_setzero_si256());
    let open_l = _mm256_add_epi16(open, lane2);
    let key = _mm256_adds_epi16(open_l, open_l);
    let a = _mm256_blendv_epi8(none, key, opens);
    let w_l = _mm256_add_epi16(w, lane2);
    let t = _mm256_adds_epi16(_mm256_adds_epi16(w_l, w_l), diag);
    let (a, t) = prefix_scan(a, t);
    let (a15, t15) = (extract_lane15(a), extract_lane15(t));
    let best = _mm256_max_epi16(a, kill(_mm256_set1_epi16(carry), t));
    let live = _mm256_cmpgt_epi16(best, none);
    let out = _mm256_blendv_epi8(
        w,
        _mm256_sub_epi16(_mm256_srai_epi16::<1>(best), lane2),
        live,
    );
    store16(dst_dp, out);
    let op_01 = _mm256_srli_epi16::<15>(take_ins);
    let op_vec = _mm256_blendv_epi8(op_01, _mm256_set1_epi16(2), live);
    store_u8_16(dst_tb, pack_u8_16(op_vec));
    let best15 = a15.max(if carry > t15 { carry } else { NO_RUN });
    if best15 > NO_RUN {
        best15.saturating_sub(64)
    } else {
        NO_RUN
    }
}

/// AVX2 `i16x16` terminal free-end DP (`free_end_rows_scalar` twin), dispatched once per end.
#[target_feature(enable = "avx2")]
pub(super) fn free_end_rows(s: &mut FreeEndScratch, band: usize) -> (usize, usize) {
    let (rows, cols) = (s.q.len(), s.t.len());
    s.prev_dp_i16.clear();
    s.prev_dp_i16.resize(cols + 1, NEG_INF_I16);
    s.curr_dp_i16.clear();
    s.curr_dp_i16.resize(cols + 1, NEG_INF_I16);
    s.was_ins.clear();
    s.was_ins.resize(cols + 1, 0);
    s.prev_dp_i16[0] = 0;
    for (c, slot) in s.prev_dp_i16[..=cols.min(band)]
        .iter_mut()
        .enumerate()
        .skip(1)
    {
        *slot = -4 - 2 * i16::try_from(c).unwrap_or(0);
    }
    let mut best = (0i32, 0usize, 0usize);
    for r in 1..=rows {
        let (c_lo, c_hi) = (r.saturating_sub(band), (r + band).min(cols));
        if c_lo > c_hi {
            break;
        }
        s.curr_dp_i16[c_lo.saturating_sub(1)] = NEG_INF_I16;
        if c_lo == 0 {
            s.curr_dp_i16[0] = -4 - 2 * i16::try_from(r).unwrap_or(0);
            s.was_ins[0] = 1;
        }
        let row_max = i32::from(free_end_row_avx2(s, r, c_lo, c_hi));
        if row_max >= best.0 || (r == rows && rows <= 16 && row_max + 8 >= best.0) {
            update_free_end_best_i16(&s.curr_dp_i16, (c_lo, c_hi), (r, rows), &mut best);
        }
        std::mem::swap(&mut s.prev_dp_i16, &mut s.curr_dp_i16);
    }
    (best.1, best.2)
}

#[target_feature(enable = "avx2")]
fn free_end_row_avx2(s: &mut FreeEndScratch, r: usize, c_lo: usize, c_hi: usize) -> i16 {
    let qb = s.q[r - 1];
    let q_v = _mm256_set1_epi16(i16::from(qb));
    let prefer = _mm256_set1_epi16(-1);
    let c0 = c_lo.max(1);
    let mut prev_w = _mm256_set1_epi16(s.curr_dp_i16[c0 - 1]);
    let mut row_max_v = _mm256_set1_epi16(if c_lo == 0 {
        s.curr_dp_i16[0]
    } else {
        NEG_INF_I16
    });
    let (mut c, mut carry) = (c0, NO_RUN);
    while c + 16 <= c_hi + 1 {
        let (Some(diag), Some(up), Some(t), Some(wi), Some(dst_dp)) = (
            arr16(&s.prev_dp_i16, c - 1),
            arr16(&s.prev_dp_i16, c),
            arr16(&s.t, c - 1),
            arr16_mut(&mut s.was_ins, c),
            arr16_mut(&mut s.curr_dp_i16, c),
        ) else {
            break;
        };
        let out;
        (carry, prev_w, out) =
            free_end_chunk((q_v, prefer), (diag, up, t), (dst_dp, wi), (carry, prev_w));
        row_max_v = _mm256_max_epi16(row_max_v, out);
        c += 16;
    }
    let mut row_max = hmax_epi16(row_max_v);
    let mut was_del = carry > NO_RUN;
    for col in c..=c_hi {
        let sub = s.prev_dp_i16[col - 1] + if qb == s.t[col - 1] { 2 } else { -4 };
        let ins = s.prev_dp_i16[col] - if s.was_ins[col] != 0 { 2 } else { 6 };
        let del = s.curr_dp_i16[col - 1] - if was_del { 2 } else { 6 };
        (s.curr_dp_i16[col], s.was_ins[col], was_del) = if ins >= del && ins >= sub {
            (ins, 1, false)
        } else if sub >= del {
            (sub, 0, false)
        } else {
            (del, 0, true)
        };
        row_max = row_max.max(s.curr_dp_i16[col]);
    }
    row_max
}

#[target_feature(enable = "avx2")]
fn free_end_chunk(
    (q_v, prefer): (__m256i, __m256i),
    (diag, up, t): (&[i16; 16], &[i16; 16], &[u8; 16]),
    (dst_dp, wi): (&mut [i16; 16], &mut [u8; 16]),
    (carry, prev_w): (i16, __m256i),
) -> (i16, __m256i, __m256i) {
    let (w, take_ins) = diag_or_ins_vec((q_v, prefer), (diag, up, t, wi));
    let left = shift_in_left(prev_w, w);
    let open = _mm256_sub_epi16(left, _mm256_set1_epi16(6));
    let opens = _mm256_cmpgt_epi16(open, w);
    if carry == NO_RUN && _mm256_testz_si256(opens, opens) != 0 {
        store16(dst_dp, w);
        store_u8_16(wi, pack_u8_16(_mm256_srli_epi16::<15>(take_ins)));
        return (NO_RUN, w, w);
    }
    let lane2 = _mm256_setr_epi16(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
    let none = _mm256_set1_epi16(NO_RUN);
    let a = _mm256_blendv_epi8(none, _mm256_add_epi16(open, lane2), opens);
    let t_v = _mm256_add_epi16(w, lane2);
    let (a, t_v) = prefix_scan(a, t_v);
    let (a15, t15) = (extract_lane15(a), extract_lane15(t_v));
    let best = _mm256_max_epi16(a, kill(_mm256_set1_epi16(carry), t_v));
    let live = _mm256_cmpgt_epi16(best, none);
    let out = _mm256_blendv_epi8(w, _mm256_sub_epi16(best, lane2), live);
    store16(dst_dp, out);
    let wi_mask = _mm256_andnot_si256(live, take_ins);
    store_u8_16(wi, pack_u8_16(_mm256_srli_epi16::<15>(wi_mask)));
    let best15 = a15.max(if carry > t15 { carry } else { NO_RUN });
    let next_carry = if best15 > NO_RUN {
        best15.saturating_sub(32)
    } else {
        NO_RUN
    };
    (next_carry, w, out)
}

/// Exact 16-lane Hillis-Steele / Kogge-Stone prefix scan: steps 1, 2, 4 run strictly in-lane
/// (`vpalignr` with `NO_RUN`, zero cross-lane shuffles), then step 4 broadcasts lane 7 across the
/// high 128-bit lane via `_mm256_permute2x128_si256` with `i16::MIN` (`NO_RUN`) fill in lanes 0..7.
#[target_feature(enable = "avx2")]
fn prefix_scan(mut a: __m256i, mut t: __m256i) -> (__m256i, __m256i) {
    let none = _mm256_set1_epi16(NO_RUN);
    for step in [14, 12, 8] {
        let (sa, st) = (shift_inlane(a, none, step), shift_inlane(t, none, step));
        a = _mm256_max_epi16(a, kill(sa, t));
        t = _mm256_max_epi16(t, st);
    }
    let (sa, st) = (broadcast_lane7_hi(a, none), broadcast_lane7_hi(t, none));
    a = _mm256_max_epi16(a, kill(sa, t));
    t = _mm256_max_epi16(t, st);
    (a, t)
}

/// `[prev[15], cur[0..=14]]` across the 128-bit lane boundary.
#[target_feature(enable = "avx2")]
fn shift_in_left(prev: __m256i, cur: __m256i) -> __m256i {
    _mm256_alignr_epi8::<14>(cur, _mm256_permute2x128_si256::<0x21>(prev, cur))
}

#[target_feature(enable = "avx2")]
fn shift_inlane(x: __m256i, none: __m256i, imm: i32) -> __m256i {
    match imm {
        14 => _mm256_alignr_epi8::<14>(x, none),
        12 => _mm256_alignr_epi8::<12>(x, none),
        _ => _mm256_alignr_epi8::<8>(x, none),
    }
}

/// `[NO_RUN x 8, x[7] x 8]` to combine the low 8-lane prefix aggregate into lanes 8..15.
#[target_feature(enable = "avx2")]
fn broadcast_lane7_hi(x: __m256i, none: __m256i) -> __m256i {
    let b7 = _mm256_shuffle_epi32::<0xFF>(_mm256_shufflehi_epi16::<0xFF>(x));
    _mm256_permute2x128_si256::<0x21>(none, b7)
}

#[target_feature(enable = "avx2")]
fn kill(x: __m256i, t: __m256i) -> __m256i {
    _mm256_blendv_epi8(_mm256_set1_epi16(NO_RUN), x, _mm256_cmpgt_epi16(x, t))
}

/// Pack 16 non-negative `i16` values (`0..=2`) into 16 `u8` bytes in lane order.
#[target_feature(enable = "avx2")]
fn pack_u8_16(v: __m256i) -> __m128i {
    let packed = _mm256_packus_epi16(v, v);
    _mm256_castsi256_si128(_mm256_permute4x64_epi64::<0xD8>(packed))
}

#[target_feature(enable = "avx2")]
fn extract_lane15(v: __m256i) -> i16 {
    #[expect(
        clippy::cast_possible_truncation,
        reason = "_mm256_extract_epi16 returns the 16-bit lane zero-extended to i32"
    )]
    {
        _mm256_extract_epi16::<15>(v) as i16
    }
}

#[target_feature(enable = "avx2")]
fn hmax_epi16(v: __m256i) -> i16 {
    let m8 = _mm_max_epi16(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
    let m4 = _mm_max_epi16(m8, _mm_shuffle_epi32::<0b01_00_11_10>(m8));
    let m2 = _mm_max_epi16(m4, _mm_shuffle_epi32::<0b00_00_00_01>(m4));
    let m1 = _mm_max_epi16(m2, _mm_shufflelo_epi16::<0b00_00_00_01>(m2));
    #[expect(
        clippy::cast_possible_truncation,
        reason = "low 16 bits of _mm_cvtsi128_si32 hold the horizontal max i16 lane"
    )]
    {
        _mm_cvtsi128_si32(m1) as i16
    }
}

#[inline]
fn fill_tail_i16(
    row: &Row,
    (prev_dp, curr_dp, row_tb): (&[i16], &mut [i16], &mut [u8]),
    tm: &[u8],
    (c0, c_hi): (usize, usize),
    (ins_ops, mut was_del): (&[u8], bool),
) {
    for c in c0..=c_hi {
        let sub = prev_dp[c - 1] + if row.q == tm[c - 1] { 2 } else { -4 };
        let was_ins = ins_ops.get(c - c0).copied() == Some(1);
        let ins = prev_dp[c] - if was_ins { 2 } else { 6 };
        let del = curr_dp[c - 1] - if was_del { 2 } else { 6 };
        let prefer_ins = was_ins || row.prefer_ins;
        let (v, op) = if ins >= del && (ins > sub || (ins == sub && prefer_ins)) {
            (ins, 1)
        } else if sub > del || (sub == del && !was_del) {
            (sub, 0)
        } else {
            (del, 2)
        };
        (curr_dp[c], row_tb[c - row.c_lo], was_del) = (v, op, op == 2);
    }
}

#[inline]
fn update_free_end_best_i16(
    curr_dp: &[i16],
    (c_lo, c_hi): (usize, usize),
    (r, rows): (usize, usize),
    best: &mut (i32, usize, usize),
) {
    if let Some(c_b) =
        (c_lo..=c_hi).max_by_key(|&c| (curr_dp[c], -i32::try_from(c.abs_diff(r)).unwrap_or(0)))
        && (i32::from(curr_dp[c_b]) >= best.0
            || (r == rows && rows <= 16 && i32::from(curr_dp[c_b]) + 8 >= best.0))
    {
        *best = (i32::from(curr_dp[c_b]).max(best.0), r, c_b);
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        NW_I16_MAX_LEN, free_end_extension, run_rows as dispatch_run_rows, tests::free_end_oracle,
    };
    use crate::aligner_long_nw::{
        NEG_INF, NwScratch, fill_row_scalar, run_nw_rows, trace_spliced_nw_ops,
    };
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn reset_nw(s: &mut NwScratch, qm: &[u8], tm: &[u8], band: usize, b_stride: usize) {
        let (rows, cols) = (qm.len(), tm.len());
        s.qm.clear();
        s.qm.extend_from_slice(qm);
        s.tm.clear();
        s.tm.extend_from_slice(tm);
        s.prev_dp.resize(cols + 1, NEG_INF);
        s.prev_dp.fill(NEG_INF);
        s.curr_dp.resize(cols + 1, NEG_INF);
        s.curr_dp.fill(NEG_INF);
        s.c_los.resize(rows + 1, 0);
        s.c_los.fill(0);
        if s.tb.len() < (rows + 1) * b_stride {
            s.tb.resize((rows + 1) * b_stride, 0);
        }
        s.tb[..b_stride].fill(0);
        s.prev_dp[0] = 0;
        for c in 1..=cols.min(band) {
            (s.prev_dp[c], s.tb[c]) = (-4 - 2 * i32::try_from(c).unwrap_or(0), 2);
        }
    }

    fn verify_nw_pair(
        s_simd: &mut NwScratch,
        s_ref: &mut NwScratch,
        qm: &[u8],
        tm: &[u8],
        label: &str,
    ) {
        let (rows, cols) = (qm.len(), tm.len());
        let band = (rows.abs_diff(cols) + 64).max(128).min(cols + 1);
        let b_stride = (2 * band + 3).min(cols + 3);
        reset_nw(s_simd, qm, tm, band, b_stride);
        reset_nw(s_ref, qm, tm, band, b_stride);
        dispatch_run_rows(s_simd, band, b_stride);
        run_nw_rows(s_ref, band, b_stride, fill_row_scalar);
        assert_eq!(s_simd.prev_dp[cols], s_ref.prev_dp[cols], "score: {label}");
        let ops_simd = trace_spliced_nw_ops((rows, cols), (&s_simd.tb, &s_simd.c_los, b_stride));
        let ops_ref = trace_spliced_nw_ops((rows, cols), (&s_ref.tb, &s_ref.c_los, b_stride));
        assert_eq!(ops_simd, ops_ref, "ops: {label}");
    }

    #[test]
    fn avx2_i16_nw_boundary_and_skewed_all_mismatch() {
        let (mut s_simd, mut s_ref) = (NwScratch::default(), NwScratch::default());
        for &(r, c, qb, tb) in &[
            (1, 1, b'A', b'C'),
            (16, 16, b'A', b'C'),
            (17, 33, b'A', b'C'),
            (100, 7_400, b'A', b'C'),
            (7_400, 100, b'A', b'C'),
            (2_000, 5_500, b'A', b'C'),
            (5_500, 2_000, b'A', b'C'),
            (3_750, 3_750, b'A', b'C'),
            (3_750, 3_751, b'A', b'C'),
            (2_000, 6_000, b'A', b'C'),
            (3_750, 3_750, b'A', b'A'),
        ] {
            verify_nw_pair(
                &mut s_simd,
                &mut s_ref,
                &vec![qb; r],
                &vec![tb; c],
                &format!("{r}x{c}"),
            );
        }
    }

    #[test]
    fn avx2_i16_free_end_boundary_and_skewed() {
        for &(r, c) in &[
            (1, 7_499),
            (16, 7_484),
            (500, 7_000),
            (3_750, 3_750),
            (3_750, 3_751),
        ] {
            let (q, t) = (vec![b'A'; r], vec![b'C'; c]);
            for rev in [false, true] {
                assert_eq!(
                    free_end_extension(&q, &t, rev),
                    free_end_oracle(&q, &t, rev)
                );
            }
        }
    }

    /// Full 200,000-pair seeded parity fuzz up to `rows + cols = 8,000` (including skewed
    /// `2,000 x 6,000`, `2,000 x 5,500` all-mismatch, and tie-heavy pairs):
    /// `cargo test --release -p pulsar-core --lib avx2_i16_parity_fuzz_200k -- --ignored --nocapture`
    #[test]
    #[ignore = "200k seeded parity fuzz; run in release mode"]
    fn avx2_i16_parity_fuzz_200k() {
        let mut rng = ChaCha8Rng::seed_from_u64(0x0002_8419);
        let (mut s_simd, mut s_ref) = (NwScratch::default(), NwScratch::default());
        let total = 200_000usize;
        for i in 0..total {
            let (qm, tm) = gen_fuzz_pair(&mut rng, i);
            let (rows, cols) = (qm.len(), tm.len());
            verify_nw_pair(
                &mut s_simd,
                &mut s_ref,
                &qm,
                &tm,
                &format!("i={i} {rows}x{cols}"),
            );
            if i < 20_000 && rows + cols <= NW_I16_MAX_LEN + 200 {
                let rev = i & 1 == 1;
                assert_eq!(
                    free_end_extension(&qm, &tm, rev),
                    free_end_oracle(&qm, &tm, rev),
                    "free_end mismatch at i={i} ({rows}x{cols}) rev={rev}"
                );
            }
        }
        println!("avx2_i16_parity_fuzz_200k: {total} NW pairs + 20000 free_end pairs, 0 diffs");
    }

    fn gen_fuzz_pair(rng: &mut ChaCha8Rng, i: usize) -> (Vec<u8>, Vec<u8>) {
        match i % 500 {
            0 => (vec![b'A'; 2_000], vec![b'C'; 6_000]),
            1 => (vec![b'A'; 2_000], vec![b'C'; 5_500]),
            2 => (vec![b'A'; 100], vec![b'C'; 7_400]),
            3 => {
                let r = rng.gen_range(3_700..=3_800usize);
                let c = 7_500usize.saturating_sub(r) + (i % 5).saturating_sub(2);
                let alpha = b"AC";
                (
                    (0..r).map(|_| alpha[rng.gen_range(0..2)]).collect(),
                    (0..c).map(|_| alpha[rng.gen_range(0..2)]).collect(),
                )
            }
            _ => {
                let max_n = match i % 20 {
                    0 => 800,
                    1..=3 => 200,
                    _ => 80,
                };
                let (rows, cols) = (rng.gen_range(1..=max_n), rng.gen_range(1..=max_n));
                let alpha: &[u8] = if i.is_multiple_of(3) { b"AC" } else { b"ACGTN" };
                let tm: Vec<u8> = (0..cols)
                    .map(|_| alpha[rng.gen_range(0..alpha.len())])
                    .collect();
                let qm: Vec<u8> = if i.is_multiple_of(7) {
                    vec![b'G'; rows]
                } else {
                    (0..rows)
                        .map(|j| {
                            if j < cols && rng.gen_bool(0.55) {
                                tm[j]
                            } else {
                                alpha[rng.gen_range(0..alpha.len())]
                            }
                        })
                        .collect()
                };
                (qm, tm)
            }
        }
    }
}
