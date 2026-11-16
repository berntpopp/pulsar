//! Hardware-accelerated AVX-512 64-byte bucket probing and coroutine `_mm_prefetch` ring.
#![allow(
    unsafe_code,
    reason = "AVX-512 64B cache-line tag comparison and _mm_prefetch LFB saturation ring"
)]

use crate::aligner::IndexLimitError;
use crate::index::{
    FULL_TAG_MASK, MCS_TAG_MASK, ProbeQuery, PulsarHashBucket, PulsarHashIndex,
    PulsarHashIndexView, PulsarHashRecord, SENTINEL_NIBBLE_MASK,
};
use crate::index_dense::DenseHashIndexView;

/// Probe `queries` synchronously (`MLP = 1` baseline for Smoke Test 2).
#[must_use]
pub fn probe_batch_sync(
    index: &PulsarHashIndex,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    probe_view_sync(index.as_view(), queries)
}

/// Probe `queries` using an `N`-slot coroutine `_mm_prefetch` state-machine ring + AVX-512 compare.
#[must_use]
pub fn probe_batch_coroutined<const RING: usize>(
    index: &PulsarHashIndex,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    probe_view_coroutined::<RING>(index.as_view(), queries)
}

/// STAR-style `MLP = 1` sorted suffix-array binary search baseline (14-30 serial DRAM hops/query).
#[must_use]
pub fn sa_binary_search_baseline_count(sorted_sa_keys: &[u64], query_hashes: &[u64]) -> usize {
    query_hashes
        .iter()
        .filter(|q| sorted_sa_keys.binary_search(q).is_ok())
        .count()
}

/// Result of probing a single 64B `PulsarHashBucket`: bitmask of matching slots (`0..8`) and optional next overflow bucket.
#[derive(Clone, Copy)]
pub(crate) struct BucketProbeStep {
    pub match_mask: u8,
    pub next_overflow: Option<usize>,
}

#[inline]
pub(crate) fn probe_single_bucket(bucket: &PulsarHashBucket, q: &ProbeQuery) -> BucketProbeStep {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx512f") {
            // SAFETY: `avx512f` support was verified via `is_x86_feature_detected!`, and `bucket`
            // is a valid 64-byte-aligned reference to 8 `u64` words.
            return unsafe { probe_single_bucket_avx512(bucket, q) };
        }
    }
    probe_single_bucket_scalar(bucket, q)
}

#[inline]
fn next_bloom_overflow(bucket: &PulsarHashBucket, bit: u8) -> Option<usize> {
    bucket.records[7]
        .as_chain_bloom()
        .and_then(|(bloom, idx)| (((bloom >> bit) & 1) != 0).then_some(idx))
}

#[inline]
pub(crate) fn probe_single_bucket_scalar(
    bucket: &PulsarHashBucket,
    q: &ProbeQuery,
) -> BucketProbeStep {
    BucketProbeStep {
        match_mask: tag_match_mask_scalar(&bucket.records, q),
        next_overflow: next_bloom_overflow(bucket, q.bloom_bit),
    }
}

/// Scalar reference: lanes of `recs` (`<= 8`) whose full tag matches `q`, else (only when `q`
/// carries a non-zero `strobe2`) whose MCS tag matches.
#[inline]
fn tag_match_mask_scalar(recs: &[PulsarHashRecord], q: &ProbeQuery) -> u8 {
    let lanes = |mask: u64| {
        let q_tag = q.query_tag_word & mask;
        recs.iter().enumerate().fold(0u8, |m, (i, rec)| {
            m | (u8::from(!rec.is_control() && (rec.0 & mask) == q_tag) << i)
        })
    };
    let full_mask = lanes(FULL_TAG_MASK);
    // shortcut: strobe2 is 0 for all current seeds; if non-zero strobe2 seeds are added, query strobe2=0 must still run the MCS_TAG_MASK fallback
    if full_mask == 0 && q.allow_mcs_fallback && (q.query_tag_word & !MCS_TAG_MASK) != 0 {
        lanes(MCS_TAG_MASK)
    } else {
        full_mask
    }
}

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
unsafe fn probe_single_bucket_avx512(bucket: &PulsarHashBucket, q: &ProbeQuery) -> BucketProbeStep {
    use core::arch::x86_64::_mm512_load_si512;
    let ptr = core::ptr::from_ref(bucket).cast();
    // SAFETY: `PulsarHashBucket` is `#[repr(C, align(64))]` and exactly 64 bytes wide.
    let v = unsafe { _mm512_load_si512(ptr) };
    BucketProbeStep {
        match_mask: tag_match_mask_avx512(v, 0xFF, q),
        next_overflow: next_bloom_overflow(bucket, q.bloom_bit),
    }
}

/// AVX-512 twin of [`tag_match_mask_scalar`] over the `lanes` of `v` (8 records).
#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
#[expect(
    clippy::cast_possible_wrap,
    reason = "bit-exact u64->i64 SIMD broadcasts"
)]
fn tag_match_mask_avx512(v: core::arch::x86_64::__m512i, lanes: u8, q: &ProbeQuery) -> u8 {
    use core::arch::x86_64::{_mm512_and_si512, _mm512_cmpeq_epi64_mask, _mm512_set1_epi64};
    let eq = |mask: u64| {
        let q_tag = _mm512_set1_epi64((q.query_tag_word & mask) as i64);
        _mm512_cmpeq_epi64_mask(_mm512_and_si512(v, _mm512_set1_epi64(mask as i64)), q_tag)
    };
    let sentinel = _mm512_set1_epi64(SENTINEL_NIBBLE_MASK as i64);
    let valid_lanes = lanes & !_mm512_cmpeq_epi64_mask(_mm512_and_si512(v, sentinel), sentinel);
    let full_eq = eq(FULL_TAG_MASK) & valid_lanes;
    // shortcut: strobe2 is 0 for all current seeds; if non-zero strobe2 seeds are added, query strobe2=0 must still run the MCS_TAG_MASK fallback
    if full_eq == 0 && q.allow_mcs_fallback && (q.query_tag_word & !MCS_TAG_MASK) != 0 {
        eq(MCS_TAG_MASK) & valid_lanes
    } else {
        full_eq
    }
}

#[inline]
fn prefetch<T>(r: &T) {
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

/// Dense-table twin of [`probe_query_into`]: the same hits in the same order with the same
/// `max_hits` cut-off, by walking the run in the 64 B layout's chunks (8 slots for a run of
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

/// Zero-allocation single-query probe appending up to `max_hits` into `out` (returns count found).
#[inline]
pub fn probe_query_into(
    view: PulsarHashIndexView<'_>,
    q: &ProbeQuery,
    max_hits: usize,
    out: &mut Vec<PulsarHashRecord>,
) -> usize {
    let start_len = out.len();
    let b0 = &view.primary[q.bucket_index(view.primary.len())];
    let mut step = probe_single_bucket(b0, q);
    append_hits(out, b0, step.match_mask);
    while let Some(ov_idx) = step.next_overflow {
        if out.len() - start_len > max_hits {
            break;
        }
        let b = &view.overflow[ov_idx];
        step = probe_single_bucket(b, q);
        append_hits(out, b, step.match_mask);
    }
    out.len() - start_len
}

/// Probe `view` for `q`, returning [`IndexLimitError::SeedOccurrenceCapExceeded`] if hits exceed `max_hits`.
#[inline]
pub fn probe_query_checked(
    view: PulsarHashIndexView<'_>,
    q: &ProbeQuery,
    max_hits: usize,
    out: &mut Vec<PulsarHashRecord>,
) -> Result<usize, IndexLimitError> {
    let hits = probe_query_into(view, q, max_hits, out);
    if hits > max_hits {
        return Err(IndexLimitError::SeedOccurrenceCapExceeded {
            hash: q.hash,
            hits,
            max: max_hits,
        });
    }
    Ok(hits)
}

pub(crate) fn probe_view_sync(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    let n_pri = view.primary.len();
    let mut out = vec![Vec::new(); queries.len()];
    for (qi, q) in queries.iter().enumerate() {
        let b0 = &view.primary[q.bucket_index(n_pri)];
        let mut step = probe_single_bucket(b0, q);
        append_hits(&mut out[qi], b0, step.match_mask);
        while let Some(ov_idx) = step.next_overflow {
            let b = &view.overflow[ov_idx];
            step = probe_single_bucket(b, q);
            append_hits(&mut out[qi], b, step.match_mask);
        }
    }
    out
}

/// Probe a borrowed `PulsarHashIndexView` synchronously (`MLP = 1`).
#[must_use]
pub fn probe_view_sync_count(view: PulsarHashIndexView<'_>, queries: &[ProbeQuery]) -> usize {
    let n_pri = view.primary.len();
    let mut total = 0usize;
    for q in queries {
        let mut step = probe_single_bucket(&view.primary[q.bucket_index(n_pri)], q);
        total += step.match_mask.count_ones() as usize;
        while let Some(ov_idx) = step.next_overflow {
            step = probe_single_bucket(&view.overflow[ov_idx], q);
            total += step.match_mask.count_ones() as usize;
        }
    }
    total
}

#[derive(Clone, Copy)]
struct CoroSlot {
    q_idx: u32,
    bucket_idx: u32,
    in_overflow: bool,
    active: bool,
}

const EMPTY_SLOT: CoroSlot = CoroSlot {
    q_idx: 0,
    bucket_idx: 0,
    in_overflow: false,
    active: false,
};

#[inline]
fn run_coro_ring<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
    mut on_step: impl FnMut(usize, &PulsarHashBucket, &ProbeQuery) -> BucketProbeStep,
) {
    assert!(RING > 0);
    let n_pri = view.primary.len();
    let mut slots = [EMPTY_SLOT; RING];
    let (mut next_q, mut active_cnt) = init_coro_ring(view, queries, &mut slots);
    let mut cursor = 0usize;
    while active_cnt > 0 {
        let s = &mut slots[cursor];
        if s.active {
            let qi = s.q_idx as usize;
            let bi = s.bucket_idx as usize;
            let bucket = if s.in_overflow {
                &view.overflow[bi]
            } else {
                &view.primary[bi]
            };
            let step = on_step(qi, bucket, &queries[qi]);
            advance_coro_slot(
                view,
                queries,
                n_pri,
                step.next_overflow,
                s,
                &mut next_q,
                &mut active_cnt,
            );
        }
        cursor = if cursor + 1 == RING { 0 } else { cursor + 1 };
    }
}

pub(crate) fn probe_view_coroutined<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    let mut out = vec![Vec::new(); queries.len()];
    run_coro_ring::<RING>(view, queries, |qi, bucket, q| {
        let step = probe_single_bucket(bucket, q);
        append_hits(&mut out[qi], bucket, step.match_mask);
        step
    });
    out
}

/// Probe a borrowed `PulsarHashIndexView` with an `N`-slot coroutine `_mm_prefetch` ring (`MLP = N`).
#[must_use]
pub fn probe_view_coroutined_count<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> usize {
    assert!(RING > 0);
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx512f") {
        // SAFETY: `avx512f` support was verified once before entering the batch loop.
        return unsafe { probe_view_coroutined_count_avx512::<RING>(view, queries) };
    }
    probe_view_coroutined_count_scalar::<RING>(view, queries)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn probe_view_coroutined_count_avx512<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> usize {
    if view.overflow.is_empty() {
        return probe_primary_pipeline_avx512::<RING>(view.primary, queries);
    }
    let mut total = 0usize;
    run_coro_ring::<RING>(view, queries, |_, b, q| {
        // SAFETY: `avx512f` is enabled for the enclosing function.
        let step = unsafe { probe_single_bucket_avx512(b, q) };
        total += step.match_mask.count_ones() as usize;
        step
    });
    total
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
fn probe_primary_pipeline_avx512<const RING: usize>(
    primary: &[PulsarHashBucket],
    queries: &[ProbeQuery],
) -> usize {
    let n_pri = primary.len();
    let n_q = queries.len();
    for q in queries.iter().take(RING.min(n_q)) {
        prefetch(&primary[q.bucket_index(n_pri)]);
    }
    let mut total = 0usize;
    for (i, q) in queries.iter().enumerate() {
        if i + RING < n_q {
            prefetch(&primary[queries[i + RING].bucket_index(n_pri)]);
        }
        // SAFETY: `avx512f` is enabled on this function and `bucket_index` is masked `< n_pri`.
        let step = unsafe { probe_single_bucket_avx512(&primary[q.bucket_index(n_pri)], q) };
        total += step.match_mask.count_ones() as usize;
    }
    total
}

fn probe_view_coroutined_count_scalar<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> usize {
    let mut total = 0usize;
    run_coro_ring::<RING>(view, queries, |_, bucket, q| {
        let step = probe_single_bucket_scalar(bucket, q);
        total += step.match_mask.count_ones() as usize;
        step
    });
    total
}

fn init_coro_ring<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
    slots: &mut [CoroSlot; RING],
) -> (usize, usize) {
    let n_pri = view.primary.len();
    let mut next_q = 0usize;
    let mut active_cnt = 0usize;
    for slot in slots.iter_mut() {
        if next_q < queries.len() {
            let b_idx = queries[next_q].bucket_index(n_pri);
            prefetch(&view.primary[b_idx]);
            #[expect(clippy::cast_possible_truncation, reason = "query & bucket < 2^32")]
            {
                *slot = CoroSlot {
                    q_idx: next_q as u32,
                    bucket_idx: b_idx as u32,
                    in_overflow: false,
                    active: true,
                };
            }
            next_q += 1;
            active_cnt += 1;
        }
    }
    (next_q, active_cnt)
}

#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "internal coroutine ring transition"
)]
fn advance_coro_slot(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
    n_pri: usize,
    next_ov: Option<usize>,
    s: &mut CoroSlot,
    next_q: &mut usize,
    active_cnt: &mut usize,
) {
    if let Some(ov_idx) = next_ov {
        prefetch(&view.overflow[ov_idx]);
        #[expect(clippy::cast_possible_truncation, reason = "overflow < 2^32")]
        {
            s.bucket_idx = ov_idx as u32;
        }
        s.in_overflow = true;
    } else if *next_q < queries.len() {
        let b_idx = queries[*next_q].bucket_index(n_pri);
        prefetch(&view.primary[b_idx]);
        #[expect(clippy::cast_possible_truncation, reason = "query & bucket < 2^32")]
        {
            *s = CoroSlot {
                q_idx: (*next_q) as u32,
                bucket_idx: b_idx as u32,
                in_overflow: false,
                active: true,
            };
        }
        *next_q += 1;
    } else {
        s.active = false;
        *active_cnt -= 1;
    }
}

#[inline]
fn append_hits(dst: &mut Vec<PulsarHashRecord>, bucket: &PulsarHashBucket, mut mask: u8) {
    while mask != 0 {
        let lane = mask.trailing_zeros() as usize;
        dst.push(bucket.records[lane]);
        mask &= mask - 1;
    }
}

#[cfg(test)]
#[path = "index_simd_tests.rs"]
mod tests;
