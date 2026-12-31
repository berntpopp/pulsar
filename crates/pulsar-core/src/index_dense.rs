//! Dense CSR seed table (`.pidx` v3): the records of every bucket stored back to back, in the
//! chain order of the 64 B bucket layout, plus one `u32` start offset per bucket.
//!
//! The 64 B layout keeps 2^b buckets of 8 slots; at 3.3 seeds per bucket on `GRCh38` 59 % of its
//! 8 GiB is empty. The dense table holds the same records in about 3.8 GiB. A probe reads the
//! offset pair, then the run; [`probe_dense_into`] replays the bucket layout's chunking (8 or
//! 7 + chain slots, then 7 per overflow bucket) so hits, their order and the `max_hits` cut-off are
//! identical.

use rayon::prelude::*;
use zerocopy::FromZeros;

use crate::aligner::{IndexLimitError, validate_hash_index_view_chains};
use crate::index::{
    INDEX_SHARDS, INDEX_SHARDS_LOG2, MAX_TAG_REPEAT_COPIES, PulsarHashIndexView, PulsarHashRecord,
    SeedShardSlab, try_cap_high_copy_tag_repeats,
};
pub use crate::index_simd::{prefetch_dense_offsets, prefetch_dense_run, probe_dense_into};

/// Owned dense seed table: `offsets[b]..offsets[b + 1]` is bucket `b`'s run in `records`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DenseHashIndex {
    pub offsets: Vec<u32>,
    pub records: Vec<PulsarHashRecord>,
}

/// Borrowed view over a [`DenseHashIndex`] (owned vectors or a memory-mapped `.pidx` v3).
#[derive(Debug, Clone, Copy)]
pub struct DenseHashIndexView<'a> {
    pub offsets: &'a [u32],
    pub records: &'a [PulsarHashRecord],
}

impl DenseHashIndexView<'_> {
    /// Number of hash buckets (`offsets.len() - 1`).
    #[inline]
    #[must_use]
    pub const fn num_buckets(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Records of bucket `b`, in chain order.
    #[inline]
    #[must_use]
    pub fn bucket(&self, b: usize) -> &[PulsarHashRecord] {
        &self.records[self.offsets[b] as usize..self.offsets[b + 1] as usize]
    }
}

impl DenseHashIndex {
    /// Borrow as a [`DenseHashIndexView`].
    #[inline]
    #[must_use]
    pub fn as_view(&self) -> DenseHashIndexView<'_> {
        DenseHashIndexView {
            offsets: &self.offsets,
            records: &self.records,
        }
    }

    /// Number of hash buckets.
    #[inline]
    #[must_use]
    pub const fn num_buckets(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Convert a 64 B bucket table exactly: each bucket's hit records in chain order (primary
    /// slots, then each overflow bucket), control and empty slots dropped.
    pub fn try_from_buckets(view: PulsarHashIndexView<'_>) -> Result<Self, IndexLimitError> {
        const GROUP: usize = 4_096;
        validate_hash_index_view_chains(&view)?;
        let n = view.primary.len();
        let mut offsets = vec![0u32; n + 1];
        offsets[..n].par_iter_mut().enumerate().for_each(|(b, o)| {
            for_each_chain_record(view, b, |_| *o += 1);
        });
        let mut acc = 0u32;
        for o in &mut offsets {
            let c = *o;
            *o = acc;
            acc = acc
                .checked_add(c)
                .ok_or(IndexLimitError::OverflowChainExhausted {
                    index: u32::MAX,
                    max: u32::MAX,
                })?;
        }
        let mut records = vec![PulsarHashRecord::EMPTY; acc as usize];
        let mut groups = Vec::with_capacity(n.div_ceil(GROUP));
        let mut rest = records.as_mut_slice();
        for g in (0..n).step_by(GROUP) {
            let len = offsets[(g + GROUP).min(n)] - offsets[g];
            let (head, tail) = core::mem::take(&mut rest).split_at_mut(len as usize);
            groups.push(head);
            rest = tail;
        }
        groups.into_par_iter().enumerate().for_each(|(gi, dst)| {
            let mut i = 0;
            for b in gi * GROUP..((gi + 1) * GROUP).min(n) {
                for_each_chain_record(view, b, |r| {
                    dst[i] = r;
                    i += 1;
                });
            }
        });
        Ok(Self { offsets, records })
    }
}

/// Visit bucket `b`'s hit records in chain order; `view` must pass `validate_hash_index_view_chains`.
fn for_each_chain_record(
    view: PulsarHashIndexView<'_>,
    b: usize,
    mut f: impl FnMut(PulsarHashRecord),
) {
    let mut bucket = &view.primary[b];
    loop {
        bucket
            .records
            .iter()
            .filter(|r| !r.is_control())
            .for_each(|&r| f(r));
        match bucket.records[7].as_chain_bloom() {
            Some((_, next)) => bucket = &view.overflow[next],
            None => return,
        }
    }
}

/// Validate a dense table: a power-of-two bucket count `>= 64`, `offsets[0] == 0`, non-decreasing
/// offsets, and `offsets[last] == records.len()`, so every [`DenseHashIndexView::bucket`] is in bounds.
pub fn validate_dense_hash_index(view: &DenseHashIndexView<'_>) -> Result<(), IndexLimitError> {
    let n = view.num_buckets();
    let bad = |index: usize| IndexLimitError::OverflowChainExhausted {
        index: u32::try_from(index).unwrap_or(u32::MAX),
        max: u32::try_from(view.records.len()).unwrap_or(u32::MAX),
    };
    if n < 64 || !n.is_power_of_two() {
        return Err(bad(n));
    }
    if view.offsets[0] != 0 || view.offsets[n] as usize != view.records.len() {
        return Err(bad(view.offsets[n] as usize));
    }
    match view.offsets.par_windows(2).position_any(|w| w[0] > w[1]) {
        Some(b) => Err(bad(b)),
        None => Ok(()),
    }
}

/// Build a [`DenseHashIndex`] directly from scattered [`SeedShardSlab`]s without allocating an
/// intermediate 64 B bucket table (~8.4 GiB peak RAM saved on `GRCh38`). Whenever the bucket path
/// succeeds, `offsets` and `records` match the 64 B bucket builder
/// (`pulsar_eval::kernels::bucket_index`) + `DenseHashIndex::try_from_buckets` byte-for-byte
/// (without v2's per-bucket overflow-chain limit).
pub(crate) fn finish_dense_hash_index_from_slabs(
    mut slabs: Vec<SeedShardSlab>,
    bucket_bits: u32,
    sharded: bool,
) -> Result<DenseHashIndex, IndexLimitError> {
    let bucket_bits = bucket_bits.clamp(6, 28);
    let (n_shards, local_buckets) = if sharded {
        (INDEX_SHARDS, 1usize << (bucket_bits - INDEX_SHARDS_LOG2))
    } else {
        (1usize, 1usize << bucket_bits)
    };
    let raw_lens: Vec<usize> = (0..n_shards)
        .map(|s| slabs.iter().map(|sl| sl.counts[s] as usize).sum())
        .collect();
    let limit = || IndexLimitError::OverflowChainExhausted {
        index: u32::MAX,
        max: u32::MAX,
    };
    // One zeroed (untouched) table: every shard is sorted into its own slice of it, so the
    // records never exist twice.
    let mut records =
        PulsarHashRecord::new_vec_zeroed(raw_lens.iter().sum()).map_err(|_| limit())?;
    let mut offsets = vec![0u32; (1usize << bucket_bits) + 1];
    let mut slices = Vec::with_capacity(n_shards);
    let mut rest = records.as_mut_slice();
    for &len in &raw_lens {
        let (head, tail) = core::mem::take(&mut rest).split_at_mut(len);
        slices.push(head);
        rest = tail;
    }
    let mut shards: Vec<_> = offsets[..1usize << bucket_bits]
        .chunks_mut(local_buckets)
        .zip(slices)
        .enumerate()
        .collect();
    let mut kept_lens = vec![0usize; n_shards];
    // Last shards first: they are the tail of every slab, which is freed after each eighth, so the
    // slabs shrink while the table fills.
    while !shards.is_empty() {
        let first = shards.len().saturating_sub(n_shards.div_ceil(8));
        shards
            .split_off(first)
            .into_par_iter()
            .zip(&mut kept_lens[first..])
            .for_each(|((s, (counts, dst)), kept)| {
                *kept = fill_dense_shard(s, &slabs, counts, dst);
            });
        slabs
            .par_iter_mut()
            .for_each(|sl| sl.free_from_shard(first));
    }
    drop(slabs);
    // Close the gaps left by the repeat cap.
    let (mut src, mut dst) = (0usize, 0usize);
    for (raw, kept) in raw_lens.into_iter().zip(kept_lens) {
        if src != dst {
            records.copy_within(src..src + kept, dst);
        }
        (src, dst) = (src + raw, dst + kept);
    }
    records.truncate(dst);
    records.shrink_to_fit();
    let mut acc = 0u32;
    for o in &mut offsets {
        let c = core::mem::replace(o, acc);
        acc = acc.checked_add(c).ok_or_else(limit)?;
    }
    Ok(DenseHashIndex { offsets, records })
}

/// Counting-sort shard `s` of `slabs` by bucket into `dst` (stable, slab order), then apply the
/// repeat cap in place. `counts` (zeroed) receives the kept records per bucket; returns their sum.
fn fill_dense_shard(
    s: usize,
    slabs: &[SeedShardSlab],
    counts: &mut [u32],
    dst: &mut [PulsarHashRecord],
) -> usize {
    let runs = || {
        slabs.iter().map(move |sl| {
            let st = sl.offsets[s] as usize;
            let end = st + (sl.counts[s] as usize);
            (&sl.local_b[st..end], &sl.records[st..end])
        })
    };
    for &b in runs().flat_map(|(local_b, _)| local_b) {
        counts[usize::from(b)] += 1;
    }
    let mut cursor = Vec::with_capacity(counts.len());
    let mut acc = 0u32;
    for &c in counts.iter() {
        cursor.push(acc);
        acc += c;
    }
    for (local_b, recs) in runs() {
        for (&b, &rec) in local_b.iter().zip(recs) {
            let cur = &mut cursor[usize::from(b)];
            dst[*cur as usize] = rec;
            *cur += 1;
        }
    }
    if counts.iter().all(|&c| c as usize <= MAX_TAG_REPEAT_COPIES) {
        return dst.len();
    }
    let (mut read, mut write) = (0usize, 0usize);
    let mut capped = Vec::new();
    for count in counts {
        let run = read..read + *count as usize;
        read = run.end;
        if run.len() > MAX_TAG_REPEAT_COPIES {
            let _ = try_cap_high_copy_tag_repeats(&dst[run], &mut capped);
            dst[write..write + capped.len()].copy_from_slice(&capped);
            *count = u32::try_from(capped.len()).unwrap_or(u32::MAX);
        } else {
            dst.copy_within(run, write);
        }
        write += *count as usize;
    }
    write
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    use crate::index::{FULL_TAG_MASK, scatter_seed_chunk};

    #[test]
    fn finish_dense_from_slabs_matches_naive_table() {
        // Test both unsharded (bucket_bits = 8) and sharded (bucket_bits = 17) paths with
        // single hits, multi-hit collisions (> 8 per bucket), and repeat capping (> 34 copies).
        for (bucket_bits, sharded) in [(8u32, false), (17u32, true)] {
            let mask = (1usize << bucket_bits) - 1;
            let local_bits = if sharded {
                bucket_bits - INDEX_SHARDS_LOG2
            } else {
                bucket_bits
            };
            let mut seeds = Vec::new();
            // Spread normal hits across buckets and tags.
            for i in 0u32..500 {
                let h = (u64::from(i).wrapping_mul(0x9E37_79B9_7F4A_7C15)) ^ (u64::from(i) << 19);
                seeds.push((h, (i & 7) as u8, i * 3 + 1, (i & 1) != 0));
            }
            // Force a bucket collision > 8 entries (same low bits, distinct tags).
            for i in 0u32..14 {
                let h = (u64::from(i) << 20) | 7;
                seeds.push((h, (i & 7) as u8, 10_000 + i, false));
            }
            // Force repeat capping > MAX_TAG_REPEAT_COPIES (identical hash + tag) in several
            // buckets and shards, so later runs move down over the gaps the cap leaves.
            for i in 0u32..240 {
                let rep_h = ((u64::from(i & 3) * 0x5AA5) << 34) | (0x13 << 9);
                seeds.push((rep_h, 3, 20_000 + i, (i & 4) != 0));
            }
            let mid = seeds.len() >> 1;
            let make_slabs = || {
                vec![
                    scatter_seed_chunk(&seeds[..mid], mask, local_bits),
                    scatter_seed_chunk(&seeds[mid..], mask, local_bits),
                ]
            };
            // Per bucket the records in input order, at most `MAX_TAG_REPEAT_COPIES` of a tag.
            let mut naive: BTreeMap<usize, Vec<PulsarHashRecord>> = BTreeMap::new();
            for &(h, strobe2, coord, is_rc) in &seeds {
                let rec = PulsarHashRecord::new_hit((h >> 9) & 0x01FF_FFFF, strobe2, is_rc, coord);
                let run = naive.entry(((h >> 34) as usize) & mask).or_default();
                let same_tag = |r: &&PulsarHashRecord| (r.0 ^ rec.0) & FULL_TAG_MASK == 0;
                if run.iter().filter(same_tag).count() < MAX_TAG_REPEAT_COPIES {
                    run.push(rec);
                }
            }
            let direct = finish_dense_hash_index_from_slabs(make_slabs(), bucket_bits, sharded)
                .expect("direct dense index");
            assert_eq!(direct.records.len(), 500 + 14 + 4 * MAX_TAG_REPEAT_COPIES);
            assert_eq!(direct.num_buckets(), mask + 1);
            for b in 0..=mask {
                let want = naive.get(&b).map_or(&[][..], Vec::as_slice);
                assert_eq!(direct.as_view().bucket(b), want, "bucket {b}");
            }
        }
    }

    #[test]
    fn local_bucket_u16_and_virtual_coord_roundtrip() {
        use crate::aligner::{pack_virtual_coord, unpack_virtual_coord};
        use crate::index::compute_num_buckets_log2;
        for bucket_bits in [27u32, 28] {
            let (local_bits, mask) = (bucket_bits - INDEX_SHARDS_LOG2, (1usize << bucket_bits) - 1);
            let local_max = (1usize << local_bits) - 1;
            for (i, s_id, low) in [(1u32, 17usize, 9), (2, 99, 77), (3, 4095, 65_535)] {
                let b = (s_id << local_bits) | (low & local_max);
                let slab = scatter_seed_chunk(&[((b as u64) << 34, 0, i, false)], mask, local_bits);
                let pos = slab.offsets[s_id] as usize;
                assert_eq!((s_id << local_bits) | usize::from(slab.local_b[pos]), b);
                assert_eq!(slab.records[pos].flat_coord(), i);
            }
        }
        for win_id in [0u32, 262_143, 262_144, 300_000, 524_287, 1_310_719] {
            for offset in [0u16, 1, 160, 319, 511] {
                let packed = pack_virtual_coord(win_id, offset).unwrap();
                assert_eq!(unpack_virtual_coord(packed), (win_id, offset));
            }
        }
        // Pin GRCh38 bucket sizing: standard mode -> 2^27 (8 GiB), low_mem -> 2^26 (4 GiB)
        let grch38_bp = 3_088_286_401usize;
        let vwins = 611_826usize;
        assert_eq!(
            compute_num_buckets_log2(grch38_bp.div_ceil(7) + vwins * 6),
            27
        );
        assert_eq!(
            compute_num_buckets_log2(grch38_bp.div_ceil(14) + vwins * 6),
            26
        );
        let odd_hash = 1u64 << 63;
        let mut raw = vec![
            (odd_hash, 0u8, 100u32 + 79, false), // [79, 100) ends at exon start 100 -> dropped
            (odd_hash, 0u8, 100u32 + 80, false), // [80, 101) overlaps exon [100, 200) by 1bp -> kept
            (odd_hash, 0u8, 100u32 + 199, false), // [199, 220) overlaps exon [100, 200) by 1bp -> kept
            (odd_hash, 0u8, 100u32 + 200, false), // [200, 221) starts at exon end 200 -> dropped
        ];
        crate::index::thin_non_exonic_seeds(&mut raw, 0, 100, &[(100, 200)]);
        assert_eq!(raw.len(), 2);
        assert_eq!((raw[0].2, raw[1].2), (180, 299));
    }
}
