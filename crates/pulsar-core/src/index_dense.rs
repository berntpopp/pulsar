//! Dense CSR seed table (`.pidx` v3): the records of every bucket stored back to back, in the
//! chain order of the 64 B bucket layout, plus one `u32` start offset per bucket.
//!
//! The 64 B layout keeps 2^b buckets of 8 slots; at 3.3 seeds per bucket on `GRCh38` 59 % of its
//! 8 GiB is empty. The dense table holds the same records in about 3.8 GiB. A probe reads the
//! offset pair, then the run; [`probe_dense_into`] replays the bucket layout's chunking (8 or
//! 7 + chain slots, then 7 per overflow bucket) so hits, their order, the per-chunk MCS fallback
//! and the `max_hits` cut-off are identical.

use rayon::prelude::*;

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
/// succeeds, `offsets` and `records` match `finish_hash_index_from_slabs` +
/// `DenseHashIndex::try_from_buckets` byte-for-byte (without v2's per-bucket overflow-chain limit).
pub(crate) fn finish_dense_hash_index_from_slabs(
    slabs: Vec<SeedShardSlab>,
    bucket_bits: u32,
    sharded: bool,
) -> Result<DenseHashIndex, IndexLimitError> {
    let bucket_bits = bucket_bits.clamp(6, 28);
    let (n_shards, local_buckets) = if sharded {
        (INDEX_SHARDS, 1usize << (bucket_bits - INDEX_SHARDS_LOG2))
    } else {
        (1usize, 1usize << bucket_bits)
    };
    let shards: Vec<(Vec<u32>, Vec<PulsarHashRecord>)> = (0..n_shards)
        .into_par_iter()
        .map(|s| build_dense_shard(s, &slabs, local_buckets))
        .collect();
    drop(slabs);
    let num_primary = 1usize << bucket_bits;
    let mut offsets = Vec::with_capacity(num_primary + 1);
    let mut shard_lens = Vec::with_capacity(n_shards);
    let mut acc = 0u32;
    for (lens, recs) in &shards {
        for &c in lens {
            offsets.push(acc);
            acc = acc
                .checked_add(c)
                .ok_or(IndexLimitError::OverflowChainExhausted {
                    index: u32::MAX,
                    max: u32::MAX,
                })?;
        }
        shard_lens.push(recs.len());
    }
    offsets.push(acc);
    let mut records = vec![PulsarHashRecord::EMPTY; acc as usize];
    let mut slices = Vec::with_capacity(n_shards);
    let mut rest = records.as_mut_slice();
    for len in shard_lens {
        let (head, tail) = core::mem::take(&mut rest).split_at_mut(len);
        slices.push(head);
        rest = tail;
    }
    shards
        .into_par_iter()
        .zip(slices)
        .for_each(|((_, recs), dst)| dst.copy_from_slice(&recs));
    Ok(DenseHashIndex { offsets, records })
}

fn build_dense_shard(
    s: usize,
    slabs: &[SeedShardSlab],
    local_buckets: usize,
) -> (Vec<u32>, Vec<PulsarHashRecord>) {
    let tot: usize = slabs.iter().map(|sl| sl.counts[s] as usize).sum();
    if tot == 0 {
        return (vec![0u32; local_buckets], Vec::new());
    }
    let mut counts = vec![0u32; local_buckets];
    for sl in slabs {
        let st = sl.offsets[s] as usize;
        let end = st + (sl.counts[s] as usize);
        for &b in &sl.local_b[st..end] {
            counts[usize::from(b)] += 1;
        }
    }
    let mut csr_off = Vec::with_capacity(local_buckets + 1);
    let mut acc = 0usize;
    for &c in &counts {
        csr_off.push(acc);
        acc += c as usize;
    }
    csr_off.push(acc);
    let mut cursor = csr_off[..local_buckets].to_vec();
    let mut sorted = vec![PulsarHashRecord::EMPTY; acc];
    for sl in slabs {
        let st = sl.offsets[s] as usize;
        let end = st + (sl.counts[s] as usize);
        for (&b, &rec) in sl.local_b[st..end].iter().zip(&sl.records[st..end]) {
            let idx = usize::from(b);
            sorted[cursor[idx]] = rec;
            cursor[idx] += 1;
        }
    }
    let has_heavy = counts.iter().any(|&c| c as usize > MAX_TAG_REPEAT_COPIES);
    if !has_heavy {
        return (counts, sorted);
    }
    let mut out = Vec::with_capacity(acc);
    let mut capped = Vec::new();
    for (b, len_slot) in counts.iter_mut().enumerate() {
        let raw = &sorted[csr_off[b]..csr_off[b + 1]];
        if raw.len() > MAX_TAG_REPEAT_COPIES {
            let _ = try_cap_high_copy_tag_repeats(raw, &mut capped);
            *len_slot = u32::try_from(capped.len()).unwrap_or(u32::MAX);
            out.extend_from_slice(&capped);
        } else {
            out.extend_from_slice(raw);
        }
    }
    (counts, out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{finish_hash_index_from_slabs, scatter_seed_chunk};

    #[test]
    fn finish_dense_from_slabs_matches_bucket_roundtrip() {
        // Test both unsharded (bucket_bits = 8) and sharded (bucket_bits = 17) paths with
        // single hits, multi-hit collisions (> 8 per bucket), and repeat capping (> 12 copies).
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
            // Force repeat capping > MAX_TAG_REPEAT_COPIES (identical hash + tag).
            let rep_h = (0x55AAu64 << 20) | 0x13;
            for i in 0u32..20 {
                seeds.push((rep_h, 3, 20_000 + i, (i & 1) != 0));
            }
            let mid = seeds.len() >> 1;
            let make_slabs = || {
                vec![
                    scatter_seed_chunk(&seeds[..mid], mask, local_bits),
                    scatter_seed_chunk(&seeds[mid..], mask, local_bits),
                ]
            };
            let via_buckets = DenseHashIndex::try_from_buckets(
                finish_hash_index_from_slabs(make_slabs(), bucket_bits, sharded)
                    .expect("bucket index")
                    .as_view(),
            )
            .expect("dense from buckets");
            let direct = finish_dense_hash_index_from_slabs(make_slabs(), bucket_bits, sharded)
                .expect("direct dense index");
            assert_eq!(direct.offsets, via_buckets.offsets);
            assert_eq!(direct.records, via_buckets.records);
        }
    }
}
