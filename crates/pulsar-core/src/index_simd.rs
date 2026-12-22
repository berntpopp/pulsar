//! Hardware-accelerated AVX-512 probing of the dense seed table and `_mm_prefetch` hints.
#![allow(unsafe_code, reason = "AVX-512 tag comparison and _mm_prefetch hints")]

use crate::index::{FULL_TAG_MASK, ProbeQuery, PulsarHashRecord, SENTINEL_NIBBLE_MASK};
use crate::index_dense::DenseHashIndexView;

/// Scalar reference: lanes of `recs` (`<= 8`) whose full tag matches `q`.
#[inline]
#[must_use]
pub fn tag_match_mask_scalar(recs: &[PulsarHashRecord], q: &ProbeQuery) -> u8 {
    recs.iter().enumerate().fold(0u8, |m, (i, rec)| {
        let hit = !rec.is_control() && (rec.0 & FULL_TAG_MASK) == q.query_tag_word;
        m | (u8::from(hit) << i)
    })
}

/// AVX-512 twin of [`tag_match_mask_scalar`] over the `lanes` of `v` (8 records).
///
/// # Safety
/// The CPU must support `avx512f`.
#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
#[expect(
    clippy::cast_possible_wrap,
    reason = "bit-exact u64->i64 SIMD broadcasts"
)]
#[must_use]
pub fn tag_match_mask_avx512(v: core::arch::x86_64::__m512i, lanes: u8, q: &ProbeQuery) -> u8 {
    use core::arch::x86_64::{_mm512_and_si512, _mm512_cmpeq_epi64_mask, _mm512_set1_epi64};
    let sentinel = _mm512_set1_epi64(SENTINEL_NIBBLE_MASK as i64);
    let control = _mm512_cmpeq_epi64_mask(_mm512_and_si512(v, sentinel), sentinel);
    let tag = _mm512_and_si512(v, _mm512_set1_epi64(FULL_TAG_MASK as i64));
    let hit = _mm512_cmpeq_epi64_mask(tag, _mm512_set1_epi64(q.query_tag_word as i64));
    hit & lanes & !control
}

#[inline]
pub fn prefetch<T>(r: &T) {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
        let ptr = core::ptr::from_ref(r).cast::<i8>();
        // SAFETY: `_mm_prefetch` is a non-faulting architectural cache hint on any pointer.
        unsafe { _mm_prefetch(ptr, _MM_HINT_T0) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = r;
    }
}

/// Stage 1 of a dense probe: prefetch the `offsets[b]..=offsets[b + 1]` pair of bucket `b`.
#[inline]
pub fn prefetch_dense_offsets(view: DenseHashIndexView<'_>, b: usize) {
    prefetch(&view.offsets[b]);
    prefetch(&view.offsets[b + 1]);
}

/// Stage 2 of a dense probe: read bucket `b`'s offsets and prefetch its first and last record line.
#[inline]
pub fn prefetch_dense_run(view: DenseHashIndexView<'_>, b: usize) {
    let run = view.bucket(b);
    if let (Some(first), Some(last)) = (run.first(), run.last()) {
        prefetch(first);
        prefetch(last);
    }
}

/// Dense-table twin of the 64 B bucket probe (`probe_query_into`): the same hits in the same order
/// with the same `max_hits` cut-off, by walking the run in the 64 B layout's chunks (8 slots for a run of
/// `<= 8`, else 7 primary slots + chain record, then 7 per overflow bucket).
#[inline]
pub fn probe_dense_into(
    view: DenseHashIndexView<'_>,
    q: &ProbeQuery,
    max_hits: usize,
    out: &mut Vec<PulsarHashRecord>,
) -> usize {
    let start_len = out.len();
    let run = view.bucket(q.bucket_index(view.num_buckets()));
    let (head, mut tail) = run.split_at(if run.len() <= 8 { run.len() } else { 7 });
    append_chunk_hits(out, head, q);
    // Bloom gating in the bucket layout only skips chunks without a match, so scan every chunk.
    while !tail.is_empty() && out.len() - start_len <= max_hits {
        let (chunk, rest) = tail.split_at(tail.len().min(7));
        append_chunk_hits(out, chunk, q);
        tail = rest;
    }
    out.len() - start_len
}

#[inline]
fn append_chunk_hits(dst: &mut Vec<PulsarHashRecord>, chunk: &[PulsarHashRecord], q: &ProbeQuery) {
    let mut mask = chunk_match_mask(chunk, q);
    while mask != 0 {
        dst.push(chunk[mask.trailing_zeros() as usize]);
        mask &= mask - 1;
    }
}

/// Match mask of a `<= 8`-record dense chunk (AVX-512 masked load when available).
#[inline]
fn chunk_match_mask(chunk: &[PulsarHashRecord], q: &ProbeQuery) -> u8 {
    debug_assert!(chunk.len() <= 8);
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx512f") {
            // SAFETY: `avx512f` support was verified via `is_x86_feature_detected!`.
            return unsafe { chunk_match_mask_avx512(chunk, q) };
        }
    }
    tag_match_mask_scalar(chunk, q)
}

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
unsafe fn chunk_match_mask_avx512(chunk: &[PulsarHashRecord], q: &ProbeQuery) -> u8 {
    use core::arch::x86_64::_mm512_maskz_loadu_epi64;
    #[expect(clippy::cast_possible_truncation, reason = "chunk.len() <= 8")]
    let lanes = ((1u16 << chunk.len()) - 1) as u8;
    // SAFETY: lanes `0..chunk.len()` are in bounds of `chunk`; AVX-512 masked loads suppress
    // faults on masked-off lanes, which load as zero and are cleared from the result by `lanes`.
    let v = unsafe { _mm512_maskz_loadu_epi64(lanes, chunk.as_ptr().cast()) };
    tag_match_mask_avx512(v, lanes, q)
}

#[cfg(test)]
#[path = "index_simd_tests.rs"]
mod tests;
