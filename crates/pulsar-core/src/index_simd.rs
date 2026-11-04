//! Hardware-accelerated AVX-512 64-byte bucket probing and coroutine `_mm_prefetch` ring.
#![allow(
    unsafe_code,
    reason = "AVX-512 64B cache-line tag comparison and _mm_prefetch LFB saturation ring"
)]

use crate::aligner::IndexLimitError;
use crate::index::{
    FULL_TAG_MASK, MCS_TAG_MASK, ProbeQuery, PulsarHashBucket, PulsarHashIndexView,
    PulsarHashRecord, SENTINEL_NIBBLE_MASK,
};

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
    let mut full_mask = 0u8;
    let q_full = q.query_tag_word & FULL_TAG_MASK;

    for (i, &rec) in bucket.records.iter().enumerate() {
        if !rec.is_control() && (rec.0 & FULL_TAG_MASK) == q_full {
            full_mask |= 1u8 << i;
        }
    }
    // shortcut: strobe2 is 0 for all current seeds; if non-zero strobe2 seeds are added, query strobe2=0 must still run the MCS_TAG_MASK fallback
    let match_mask =
        if full_mask == 0 && q.allow_mcs_fallback && (q.query_tag_word & !MCS_TAG_MASK) != 0 {
            let mut mcs_mask = 0u8;
            let q_mcs = q.query_tag_word & MCS_TAG_MASK;
            for (i, &rec) in bucket.records.iter().enumerate() {
                if !rec.is_control() && (rec.0 & MCS_TAG_MASK) == q_mcs {
                    mcs_mask |= 1u8 << i;
                }
            }
            mcs_mask
        } else {
            full_mask
        };

    BucketProbeStep {
        match_mask,
        next_overflow: next_bloom_overflow(bucket, q.bloom_bit),
    }
}

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
unsafe fn probe_single_bucket_avx512(bucket: &PulsarHashBucket, q: &ProbeQuery) -> BucketProbeStep {
    use core::arch::x86_64::{
        _mm512_and_si512, _mm512_cmpeq_epi64_mask, _mm512_load_si512, _mm512_set1_epi64,
    };

    let ptr = core::ptr::from_ref(bucket).cast();
    // SAFETY: `PulsarHashBucket` is `#[repr(C, align(64))]` and exactly 64 bytes wide.
    let v = unsafe { _mm512_load_si512(ptr) };
    #[expect(
        clippy::cast_possible_wrap,
        reason = "bit-exact u64->i64 SIMD broadcast"
    )]
    let sentinel = _mm512_set1_epi64(SENTINEL_NIBBLE_MASK as i64);
    let is_ctrl = _mm512_cmpeq_epi64_mask(_mm512_and_si512(v, sentinel), sentinel);
    let valid_lanes = !is_ctrl;

    #[expect(
        clippy::cast_possible_wrap,
        reason = "bit-exact u64->i64 SIMD broadcast"
    )]
    let full_mask_vec = _mm512_set1_epi64(FULL_TAG_MASK as i64);
    #[expect(
        clippy::cast_possible_wrap,
        reason = "bit-exact u64->i64 SIMD broadcast"
    )]
    let q_full = _mm512_set1_epi64((q.query_tag_word & FULL_TAG_MASK) as i64);
    let full_eq = _mm512_cmpeq_epi64_mask(_mm512_and_si512(v, full_mask_vec), q_full) & valid_lanes;

    // shortcut: strobe2 is 0 for all current seeds; if non-zero strobe2 seeds are added, query strobe2=0 must still run the MCS_TAG_MASK fallback
    let match_mask =
        if full_eq == 0 && q.allow_mcs_fallback && (q.query_tag_word & !MCS_TAG_MASK) != 0 {
            #[expect(
                clippy::cast_possible_wrap,
                reason = "bit-exact u64->i64 SIMD broadcast"
            )]
            let mcs_mask_vec = _mm512_set1_epi64(MCS_TAG_MASK as i64);
            #[expect(
                clippy::cast_possible_wrap,
                reason = "bit-exact u64->i64 SIMD broadcast"
            )]
            let q_mcs = _mm512_set1_epi64((q.query_tag_word & MCS_TAG_MASK) as i64);
            _mm512_cmpeq_epi64_mask(_mm512_and_si512(v, mcs_mask_vec), q_mcs) & valid_lanes
        } else {
            full_eq
        };

    BucketProbeStep {
        match_mask,
        next_overflow: next_bloom_overflow(bucket, q.bloom_bit),
    }
}

#[inline]
fn prefetch_bucket(bucket: &PulsarHashBucket) {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
        let ptr = core::ptr::from_ref(bucket).cast::<i8>();
        // SAFETY: `_mm_prefetch` is a non-faulting architectural cache hint on any pointer.
        unsafe { _mm_prefetch(ptr, _MM_HINT_T0) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = bucket;
    }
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
    let n_pri = view.primary.len();
    let mut total = 0usize;
    let mut slots = [EMPTY_SLOT; RING];
    let (mut next_q, mut active_cnt) = init_coro_ring(view, queries, &mut slots);
    let mut cursor = 0usize;
    while active_cnt > 0 {
        let s = &mut slots[cursor];
        if s.active {
            let bi = s.bucket_idx as usize;
            let bucket = if s.in_overflow {
                &view.overflow[bi]
            } else {
                &view.primary[bi]
            };
            // SAFETY: `avx512f` is enabled for this function.
            let step = unsafe { probe_single_bucket_avx512(bucket, &queries[s.q_idx as usize]) };
            total += step.match_mask.count_ones() as usize;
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
        prefetch_bucket(&primary[q.bucket_index(n_pri)]);
    }
    let mut total = 0usize;
    for (i, q) in queries.iter().enumerate() {
        if i + RING < n_q {
            prefetch_bucket(&primary[queries[i + RING].bucket_index(n_pri)]);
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
            prefetch_bucket(&view.primary[b_idx]);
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
        prefetch_bucket(&view.overflow[ov_idx]);
        #[expect(clippy::cast_possible_truncation, reason = "overflow < 2^32")]
        {
            s.bucket_idx = ov_idx as u32;
        }
        s.in_overflow = true;
    } else if *next_q < queries.len() {
        let b_idx = queries[*next_q].bucket_index(n_pri);
        prefetch_bucket(&view.primary[b_idx]);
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

pub(crate) const EXTRA_INDEL_TAG: u16 = 0x4944;

impl crate::aligner::MateAlignment {
    /// Record a second inline indel (`r_pos`, `delta`) in the spare tail slot of `spans`.
    #[inline]
    pub const fn set_extra_indel(&mut self, r_pos: u8, delta: i8) {
        use crate::aligner::MAX_MATE_SPANS;
        if delta != 0 && (self.span_cnt as usize) < MAX_MATE_SPANS {
            let tail = self.spans[MAX_MATE_SPANS - 1];
            let hi16 = if tail.matched_bases == EXTRA_INDEL_TAG {
                tail.start & 0xFFFF_0000
            } else {
                0
            };
            self.spans[MAX_MATE_SPANS - 1] = crate::splicing::AlignedSpan::new(
                hi16 | (r_pos as u32),
                delta.cast_unsigned() as u32,
                EXTRA_INDEL_TAG,
            );
        }
    }

    /// Return up to two inline indels `(r_pos_u16, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "u16/u8 bitfield unpacking")]
    pub const fn indels_u16(&self) -> ([(u16, i8); 2], usize) {
        use crate::aligner::MAX_MATE_SPANS;
        if self.indel_delta == 0 {
            return ([(0, 0); 2], 0);
        }
        let tail = self.spans[MAX_MATE_SPANS - 1];
        let has_tag =
            (self.span_cnt as usize) < MAX_MATE_SPANS && tail.matched_bases == EXTRA_INDEL_TAG;
        let r1 = if self.indel_r_pos == u8::MAX && has_tag && (tail.start >> 16) != 0 {
            (tail.start >> 16) as u16
        } else {
            self.indel_r_pos as u16
        };
        let first = (r1, self.indel_delta);
        if has_tag {
            let second = ((tail.start & 0xFFFF) as u16, (tail.end as u8).cast_signed());
            if second.1 != 0 {
                return if first.0 <= second.0 {
                    ([first, second], 2)
                } else {
                    ([second, first], 2)
                };
            }
        }
        ([first, (0, 0)], 1)
    }

    /// Return up to two inline indels `(r_pos, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "saturated <= 255")]
    pub const fn indels(&self) -> ([(u8, i8); 2], usize) {
        let (arr, n) = self.indels_u16();
        let r0 = if arr[0].0 > 255 { 255 } else { arr[0].0 as u8 };
        let r1 = if arr[1].0 > 255 { 255 } else { arr[1].0 as u8 };
        ([(r0, arr[0].1), (r1, arr[1].1)], n)
    }

    /// Base substitution edits excluding inline indel bases (`core_edits - total_indel_bp`).
    #[inline]
    #[must_use]
    pub const fn sub_edits(&self) -> u8 {
        let (arr, _) = self.indels_u16();
        let indel_bp = arr[0]
            .1
            .unsigned_abs()
            .saturating_add(arr[1].1.unsigned_abs());
        self.core_edits.saturating_sub(indel_bp)
    }
}

impl crate::realign::SplicedLocusTemplate {
    #[inline]
    pub(crate) fn has_snp_in(&self, start: usize, len: usize) -> bool {
        let mask = (1u64 << len) - 1;
        let dl = Self::extract_u64(&self.ref_lo, start) ^ Self::extract_u64(&self.alt_lo, start);
        let dh = Self::extract_u64(&self.ref_hi, start) ^ Self::extract_u64(&self.alt_hi, start);
        ((dl | dh) & mask) != 0
    }

    pub(crate) fn decode_chunk(
        &self,
        start: usize,
        len: usize,
        use_alt: bool,
    ) -> crate::seq::PackedRead2Bit {
        let (pl, ph) = if use_alt {
            (&self.alt_lo, &self.alt_hi)
        } else {
            (&self.ref_lo, &self.ref_hi)
        };
        let (mut seq_lo, mut seq_hi, mut hq_mask, mut n_mask) = ([0; 3], [0; 3], [0; 3], [0; 3]);
        for w in 0..len.div_ceil(64) {
            let valid = (len - w * 64).min(64);
            let (off, mask) = (start + w * 64, u64::MAX >> (64 - valid));
            (seq_lo[w], seq_hi[w]) = (
                Self::extract_u64(pl, off) & mask,
                Self::extract_u64(ph, off) & mask,
            );
            hq_mask[w] = Self::extract_u64(&self.valid_mask, off) & mask;
            n_mask[w] = (!hq_mask[w]) & mask;
        }
        #[expect(clippy::cast_possible_truncation, reason = "len <= 192 fits in u8")]
        crate::seq::PackedRead2Bit {
            seq_lo,
            seq_hi,
            hq_mask,
            n_mask,
            len: len as u8,
        }
    }
}

pub(crate) fn compute_template_diff_words(
    tpl: &crate::realign::SplicedLocusTemplate,
    read: &crate::seq::PackedRead2Bit,
    diag: i32,
) -> ([u64; 3], [u64; 3]) {
    use crate::realign::SplicedLocusTemplate;
    let (m, tpl_len) = (usize::from(read.len), tpl.valid_len());
    let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let base_i = w * 64;
        let valid = m.saturating_sub(base_i).min(64);
        if valid == 0 {
            break;
        }
        let valid_mask = if valid >= 64 {
            u64::MAX
        } else {
            (1u64 << valid) - 1
        };
        let t_w = diag + i32::try_from(base_i).unwrap_or(0);
        if let Ok(tu) = usize::try_from(t_w)
            && tu + valid <= tpl_len
        {
            let rl = SplicedLocusTemplate::extract_u64(&tpl.ref_lo, tu);
            let rh = SplicedLocusTemplate::extract_u64(&tpl.ref_hi, tu);
            let al = SplicedLocusTemplate::extract_u64(&tpl.alt_lo, tu);
            let ah = SplicedLocusTemplate::extract_u64(&tpl.alt_hi, tu);
            let tv = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, tu);
            let valid_both = (!read.n_mask[w]) & tv & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) = boundary_template_word(tpl, read, w, valid, t_w);
        }
    }
    (err_words, alt_words)
}

fn boundary_template_word(
    tpl: &crate::realign::SplicedLocusTemplate,
    read: &crate::seq::PackedRead2Bit,
    w: usize,
    valid: usize,
    t_w: i32,
) -> (u64, u64) {
    let (mut ew, mut aw) = (0u64, 0u64);
    let tpl_len_i = i32::try_from(tpl.valid_len()).unwrap_or(0);
    for b in 0..valid {
        let ti = t_w + i32::try_from(b).unwrap_or(0);
        let q_valid = ((read.n_mask[w] >> b) & 1) == 0;
        let Ok(tu) = usize::try_from(ti) else {
            ew |= 1u64 << b;
            continue;
        };
        if !q_valid || ti >= tpl_len_i || ((tpl.valid_mask[tu >> 6] >> (tu & 63)) & 1) == 0 {
            ew |= 1u64 << b;
            continue;
        }
        let (ql, qh) = ((read.seq_lo[w] >> b) & 1, (read.seq_hi[w] >> b) & 1);
        let r_eq = (((tpl.ref_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.ref_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        let a_eq = (((tpl.alt_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.alt_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        ew |= u64::from(!r_eq && !a_eq) << b;
        aw |= u64::from(!r_eq && a_eq) << b;
    }
    (ew, aw)
}
