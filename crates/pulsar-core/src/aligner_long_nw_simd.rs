//! AVX2 for the banded long-read NW: the row multiversioned for AVX2 (`fill_row`), and its
//! deletion pass as an 8-cell prefix scan over deletion runs, bit-identical to the scalar
//! `apply_deletions` (its oracle and fallback).
//!
//! A run opened at cell `s` (left cell not a deletion, `w[s-1] - 6 > w[s]`) has key
//! `K = w[s-1] - 6 + 2s` and scores `K - 2j` at cell `j`; it lives while `K - 2j > w[j]`, or
//! ties a diagonal pick (op `0`). A run opened inside a live one has a smaller key and dies no
//! later, so cell `j` is a deletion scoring the largest live key:
//! `m_j = max(a_j, kill_tj(m_j-1))`, with `a_j` the key opened at `j` (else none) and
//! `kill_t(x) = x if x > t else none`. These maps compose associatively,
//! `(a1, t1) then (a2, t2) = (max(a2, kill_t2(a1)), max(t1, t2))`, so a chunk is a log-step
//! scan. Keys and thresholds are doubled (`t = 2(w + 2j) - [op 0]`) to fold the tie rule into
//! `>`, and lane-relative (`j` = lane), the carry moving down by 8 cells per chunk.
#![allow(
    unsafe_code,
    reason = "AVX2 unaligned loads/stores of the 8-lane banded-NW deletion scan"
)]

use crate::aligner_long_nw::{Row, fill_row_body};

/// No live run (below every doubled key and threshold); also the `max` identity.
#[cfg(target_arch = "x86_64")]
const NO_RUN: i32 = i32::MIN;

/// One NW row (`fill_row_body`), compiled for AVX2 when the CPU has it: the same safe code,
/// auto-vectorised 8 lanes wide instead of SSE2's 4.
pub(crate) fn fill_row(
    row: &Row,
    dp: (&[i32], &mut [i32]),
    tb: (&[u8], &mut [u8]),
    target: (&[u8], usize),
) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was verified at runtime just above.
        return unsafe { avx2::fill_row(row, dp, tb, target) };
    }
    fill_row_body(row, dp, tb, target);
}

/// Deletion pass over whole 8-cell chunks from `c0`: returns the first unprocessed cell and
/// whether the cell before it is a deletion (`(c0, false)` without AVX2).
pub(crate) fn deletion_chunks(
    curr_dp: &mut [i32],
    row_tb: &mut [u8],
    (c0, c_lo): (usize, usize),
) -> (usize, bool) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support was verified at runtime just above.
        return unsafe { avx2::chunks(curr_dp, row_tb, (c0, c_lo)) };
    }
    let _ = (curr_dp, row_tb, c_lo);
    (c0, false)
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::{NO_RUN, Row, fill_row_body};
    use std::arch::x86_64::{
        __m256i, _mm_cvtsi128_si32, _mm_set1_epi64x, _mm256_add_epi32, _mm256_blend_epi32,
        _mm256_blendv_epi8, _mm256_castsi256_si128, _mm256_cmpeq_epi32, _mm256_cmpgt_epi32,
        _mm256_cvtepu8_epi32, _mm256_extract_epi32, _mm256_extracti128_si256, _mm256_loadu_si256,
        _mm256_max_epi32, _mm256_packs_epi16, _mm256_packs_epi32, _mm256_permutevar8x32_epi32,
        _mm256_set1_epi32, _mm256_setr_epi32, _mm256_setzero_si256, _mm256_slli_epi32,
        _mm256_srai_epi32, _mm256_storeu_si256, _mm256_sub_epi32, _mm256_testz_si256,
    };

    #[target_feature(enable = "avx2")]
    pub(super) fn fill_row(
        row: &Row,
        dp: (&[i32], &mut [i32]),
        tb: (&[u8], &mut [u8]),
        target: (&[u8], usize),
    ) {
        fill_row_body(row, dp, tb, target);
    }

    #[target_feature(enable = "avx2")]
    pub(super) fn chunks(
        curr_dp: &mut [i32],
        row_tb: &mut [u8],
        (c0, c_lo): (usize, usize),
    ) -> (usize, bool) {
        // Cell c0 - 1 is never a deletion. Openings read the left cell's pick before this pass
        // (kept in a register, which also avoids a store-forwarding stall): where that cell is
        // a deletion its own run already dominates the opening.
        let (mut c, mut carry) = (c0, NO_RUN);
        let mut prev_w = _mm256_set1_epi32(curr_dp[c0 - 1]);
        while let (Some(cells), Some(ops)) = (
            curr_dp
                .get_mut(c..c + 8)
                .and_then(|s| <&mut [i32; 8]>::try_from(s).ok()),
            row_tb
                .get_mut(c - c_lo..c - c_lo + 8)
                .and_then(|s| <&mut [u8; 8]>::try_from(s).ok()),
        ) {
            (carry, prev_w) = chunk(cells, ops, carry, prev_w);
            c += 8;
        }
        (c, carry > NO_RUN)
    }

    /// One chunk: `cells` the 8 picks, `ops` their ops, `carry` the live doubled key relative
    /// to this chunk, `prev_w` the previous chunk's picks; returns the next carry and the picks.
    #[target_feature(enable = "avx2")]
    fn chunk(
        cells: &mut [i32; 8],
        ops: &mut [u8; 8],
        carry: i32,
        prev_w: __m256i,
    ) -> (i32, __m256i) {
        // SAFETY: `cells` holds 8 i32.
        let w = unsafe { _mm256_loadu_si256(cells.as_ptr().cast()) };
        let rotate = _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6);
        let left = _mm256_blend_epi32::<0b1>(
            _mm256_permutevar8x32_epi32(w, rotate),
            _mm256_permutevar8x32_epi32(prev_w, rotate),
        );
        let open = _mm256_sub_epi32(left, _mm256_set1_epi32(6));
        let opens = _mm256_cmpgt_epi32(open, w);
        if carry == NO_RUN && _mm256_testz_si256(opens, opens) != 0 {
            return (NO_RUN, w);
        }
        let (lane2, none) = (
            _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14),
            _mm256_set1_epi32(NO_RUN),
        );
        let op_lanes = _mm256_cvtepu8_epi32(_mm_set1_epi64x(i64::from_le_bytes(*ops)));
        let diag = _mm256_cmpeq_epi32(op_lanes, _mm256_setzero_si256());
        let key = _mm256_slli_epi32::<1>(_mm256_add_epi32(open, lane2));
        let mut a = _mm256_blendv_epi8(none, key, opens);
        let mut t = _mm256_add_epi32(_mm256_slli_epi32::<1>(_mm256_add_epi32(w, lane2)), diag);
        for (idx, fill) in [
            (_mm256_setr_epi32(0, 0, 1, 2, 3, 4, 5, 6), 0b1),
            (_mm256_setr_epi32(0, 0, 0, 1, 2, 3, 4, 5), 0b11),
            (_mm256_setr_epi32(0, 0, 0, 0, 0, 1, 2, 3), 0b1111),
        ] {
            let (sa, st) = (shift(a, idx, fill), shift(t, idx, fill));
            a = _mm256_max_epi32(a, kill(sa, t));
            t = _mm256_max_epi32(t, st);
        }
        let (a7, t7) = (_mm256_extract_epi32::<7>(a), _mm256_extract_epi32::<7>(t));
        let best = _mm256_max_epi32(a, kill(_mm256_set1_epi32(carry), t));
        let live = _mm256_cmpgt_epi32(best, none);
        let out = _mm256_blendv_epi8(
            w,
            _mm256_sub_epi32(_mm256_srai_epi32::<1>(best), lane2),
            live,
        );
        // SAFETY: `cells` holds 8 i32.
        unsafe { _mm256_storeu_si256(cells.as_mut_ptr().cast(), out) };
        let (live_bytes, old) = (byte_mask(live), u64::from_le_bytes(*ops));
        *ops = ((old & !live_bytes) | (0x0202_0202_0202_0202 & live_bytes)).to_le_bytes();
        let best7 = a7.max(if carry > t7 { carry } else { NO_RUN });
        (if best7 > NO_RUN { best7 - 32 } else { NO_RUN }, w)
    }

    /// Lanes moved up as `idx` says; the low lanes (`fill` bits) get [`NO_RUN`].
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

    /// `x` where it beats threshold `t`, else [`NO_RUN`].
    #[target_feature(enable = "avx2")]
    fn kill(x: __m256i, t: __m256i) -> __m256i {
        _mm256_blendv_epi8(_mm256_set1_epi32(NO_RUN), x, _mm256_cmpgt_epi32(x, t))
    }

    /// The 8 lane masks (`0` / `-1` per i32) as 8 bytes `0x00` / `0xFF`.
    #[target_feature(enable = "avx2")]
    fn byte_mask(mask: __m256i) -> u64 {
        let words = _mm256_packs_epi32(mask, mask);
        let bytes = _mm256_packs_epi16(words, words);
        let lo = _mm_cvtsi128_si32(_mm256_castsi256_si128(bytes)).cast_unsigned();
        let hi = _mm_cvtsi128_si32(_mm256_extracti128_si256::<1>(bytes)).cast_unsigned();
        u64::from(lo) | (u64::from(hi) << 32)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_nw::apply_deletions;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// AVX2 chunks + scalar tail equal the scalar pass on random rows: narrow score ranges
    /// (ties everywhere), wide ones, `-2^29` band-edge cells, and mixed diagonal/insertion ops.
    #[test]
    fn avx2_deletion_scan_matches_scalar() {
        let mut rng = ChaCha8Rng::seed_from_u64(5);
        for i in 0..20_000 {
            let len = rng.gen_range(1..80);
            let spread = [3, 12, 40, 400][i % 4];
            let mut dp: Vec<i32> = (0..len)
                .map(|_| match rng.gen_range(0..20) {
                    0 => -1 << 29,
                    _ => rng.gen_range(-spread..=spread),
                })
                .collect();
            let c_lo = rng.gen_range(0..len);
            let c0 = c_lo.max(1);
            let mut tb: Vec<u8> = (0..len - c_lo)
                .map(|_| u8::from(rng.gen_bool(0.3)))
                .collect();
            let (mut dp_ref, mut tb_ref) = (dp.clone(), tb.clone());
            apply_deletions(&mut dp_ref, &mut tb_ref, (c0, c_lo), false);
            let (c, extend) = deletion_chunks(&mut dp, &mut tb, (c0, c_lo));
            apply_deletions(&mut dp, &mut tb, (c, c_lo), extend);
            assert_eq!((dp, tb), (dp_ref, tb_ref), "case {i}");
        }
    }
}
