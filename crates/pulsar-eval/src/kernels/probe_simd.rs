//! Hardware-accelerated AVX-512 64-byte bucket probing and coroutine `_mm_prefetch` ring (`H2`).
#![allow(
    unsafe_code,
    reason = "AVX-512 64B cache-line tag comparison and _mm_prefetch LFB saturation ring"
)]

use crate::kernels::bucket_index::PulsarHashIndex;
use pulsar_core::aligner::IndexLimitError;
#[cfg(target_arch = "x86_64")]
use pulsar_core::index::tag_match_mask_avx512;
use pulsar_core::index::{
    ProbeQuery, PulsarHashBucket, PulsarHashIndexView, PulsarHashRecord, prefetch,
    tag_match_mask_scalar,
};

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
struct BucketProbeStep {
    pub match_mask: u8,
    pub next_overflow: Option<usize>,
}

#[inline]
fn probe_single_bucket(bucket: &PulsarHashBucket, q: &ProbeQuery) -> BucketProbeStep {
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
fn probe_single_bucket_scalar(bucket: &PulsarHashBucket, q: &ProbeQuery) -> BucketProbeStep {
    BucketProbeStep {
        match_mask: tag_match_mask_scalar(&bucket.records, q),
        next_overflow: next_bloom_overflow(bucket, q.bloom_bit),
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

/// Zero-allocation single-query probe appending up to `max_hits` into `out` (returns count found).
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

fn probe_view_sync(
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

fn probe_view_coroutined<const RING: usize>(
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
#[path = "probe_simd_tests.rs"]
mod tests;
