//! Builder of the 64 B bucket index (chained overflow buckets, `.pidx` v2 layout): the table the `H2` probes walk and
//! the oracle of the dense seed table (`pulsar_core::index_dense`).

use pulsar_core::aligner::IndexLimitError;
use pulsar_core::index::{
    INDEX_SHARDS_LOG2, MAX_TAG_REPEAT_COPIES, PulsarHashBucket, PulsarHashIndexView,
    PulsarHashRecord, SeedShardSlab, hash_index_scatter_params, scatter_seed_chunk,
    try_cap_high_copy_tag_repeats,
};
use rayon::prelude::*;

/// Owned 64-byte cache-line hash index.
#[derive(Debug, Clone)]
pub struct PulsarHashIndex {
    pub primary: Vec<PulsarHashBucket>,
    pub overflow: Vec<PulsarHashBucket>,
}

impl PulsarHashIndex {
    /// Borrow as a zero-copy `PulsarHashIndexView`.
    #[inline]
    #[must_use]
    pub fn as_view(&self) -> PulsarHashIndexView<'_> {
        PulsarHashIndexView {
            primary: &self.primary,
            overflow: &self.overflow,
        }
    }
}

/// Fallibly build a 64B cache-line `PulsarHashIndex` from `(seed_hash, strobe2, flat_coord, is_rc)` tuples.
pub fn try_build_hash_index(
    seeds: &[(u64, u8, u32, bool)],
    bucket_bits: u32,
) -> Result<PulsarHashIndex, IndexLimitError> {
    let (mask, local_bits, sharded) = hash_index_scatter_params(seeds.len(), bucket_bits);
    finish_hash_index_from_slabs(
        scatter_slice_slabs(seeds, mask, local_bits),
        bucket_bits,
        sharded,
    )
}

/// Fallibly build a 64B cache-line `PulsarHashIndex` consuming per-contig seed chunks.
pub fn try_build_hash_index_from_seed_chunks(
    seed_chunks: Vec<Vec<(u64, u8, u32, bool)>>,
    bucket_bits: u32,
) -> Result<PulsarHashIndex, IndexLimitError> {
    let total: usize = seed_chunks.iter().map(Vec::len).sum();
    let (mask, local_bits, sharded) = hash_index_scatter_params(total, bucket_bits);
    let mut slabs = Vec::new();
    for chr_seeds in seed_chunks {
        slabs.extend(scatter_slice_slabs(&chr_seeds, mask, local_bits));
    }
    finish_hash_index_from_slabs(slabs, bucket_bits, sharded)
}

fn scatter_slice_slabs(
    seeds: &[(u64, u8, u32, bool)],
    mask: usize,
    local_bits: u32,
) -> Vec<SeedShardSlab> {
    if seeds.is_empty() {
        return Vec::new();
    }
    let chunk_len = seeds
        .len()
        .div_ceil(rayon::current_num_threads().max(1) * 2)
        .max(16_384);
    seeds
        .par_chunks(chunk_len)
        .map(|chunk| scatter_seed_chunk(chunk, mask, local_bits))
        .collect()
}

/// Build a 64B cache-line `PulsarHashIndex` consuming per-contig seed chunks.
#[must_use]
#[expect(
    clippy::expect_used,
    reason = "use try_build_hash_index_from_seed_chunks"
)]
pub fn build_hash_index_from_seed_chunks(
    seed_chunks: Vec<Vec<(u64, u8, u32, bool)>>,
    bucket_bits: u32,
) -> PulsarHashIndex {
    try_build_hash_index_from_seed_chunks(seed_chunks, bucket_bits).expect("index limit exceeded")
}

/// Build a 64B cache-line `PulsarHashIndex` from `(seed_hash, strobe2, flat_coord, is_rc)` tuples.
#[must_use]
#[expect(
    clippy::expect_used,
    reason = "infallible wrapper; use try_build_hash_index"
)]
pub fn build_hash_index_from_seeds(
    seeds: &[(u64, u8, u32, bool)],
    bucket_bits: u32,
) -> PulsarHashIndex {
    try_build_hash_index(seeds, bucket_bits).expect("index limit exceeded")
}

fn finish_hash_index_from_slabs(
    slabs: Vec<SeedShardSlab>,
    bucket_bits: u32,
    sharded: bool,
) -> Result<PulsarHashIndex, IndexLimitError> {
    let bucket_bits = bucket_bits.clamp(6, 28);
    let num_primary = 1usize << bucket_bits;
    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
    if !sharded {
        let overflow = populate_flat_csr_shard(0, &slabs, &mut primary)?;
        return Ok(PulsarHashIndex { primary, overflow });
    }
    let local_buckets = 1usize << (bucket_bits - INDEX_SHARDS_LOG2);
    let shard_overflows: Vec<Vec<PulsarHashBucket>> = primary
        .par_chunks_mut(local_buckets)
        .enumerate()
        .map(|(s, pri_slice)| populate_flat_csr_shard(s, &slabs, pri_slice))
        .collect::<Result<Vec<_>, _>>()?;
    drop(slabs);
    let overflow = stitch_shard_overflows(&mut primary, local_buckets, shard_overflows)?;
    Ok(PulsarHashIndex { primary, overflow })
}

fn populate_flat_csr_shard(
    s: usize,
    slabs: &[SeedShardSlab],
    primary_out: &mut [PulsarHashBucket],
) -> Result<Vec<PulsarHashBucket>, IndexLimitError> {
    let tot: usize = slabs.iter().map(|sl| sl.counts[s] as usize).sum();
    if tot == 0 {
        return Ok(Vec::new());
    }
    let mut counts = vec![0u32; primary_out.len()];
    for sl in slabs {
        let st = sl.offsets[s] as usize;
        let end = st + (sl.counts[s] as usize);
        for &b in &sl.local_b[st..end] {
            counts[usize::from(b)] += 1;
        }
    }
    let (offsets, mut cursor, mut sorted) = alloc_csr_buffers(&counts);
    for sl in slabs {
        let st = sl.offsets[s] as usize;
        let end = st + (sl.counts[s] as usize);
        for (&b, &rec) in sl.local_b[st..end].iter().zip(&sl.records[st..end]) {
            let idx = usize::from(b);
            sorted[cursor[idx]] = rec;
            cursor[idx] += 1;
        }
    }
    emit_csr_buckets(&sorted, &offsets, primary_out)
}

fn alloc_csr_buffers(counts: &[u32]) -> (Vec<usize>, Vec<usize>, Vec<PulsarHashRecord>) {
    let mut offsets = Vec::with_capacity(counts.len() + 1);
    let mut acc = 0usize;
    for &c in counts {
        offsets.push(acc);
        acc += c as usize;
    }
    offsets.push(acc);
    let cursor = offsets[..counts.len()].to_vec();
    let sorted = vec![PulsarHashRecord::EMPTY; acc];
    (offsets, cursor, sorted)
}

fn emit_csr_buckets(
    sorted: &[PulsarHashRecord],
    offsets: &[usize],
    primary_out: &mut [PulsarHashBucket],
) -> Result<Vec<PulsarHashBucket>, IndexLimitError> {
    let mut overflow = Vec::new();
    let mut capped = Vec::new();
    for (b, head) in primary_out.iter_mut().enumerate() {
        let raw_slice = &sorted[offsets[b]..offsets[b + 1]];
        let slice = if raw_slice.len() > MAX_TAG_REPEAT_COPIES {
            let _ = try_cap_high_copy_tag_repeats(raw_slice, &mut capped);
            capped.as_slice()
        } else {
            raw_slice
        };
        if slice.len() <= 8 {
            head.records[..slice.len()].copy_from_slice(slice);
        } else {
            populate_chained_bucket(head, &mut overflow, slice)?;
        }
    }
    Ok(overflow)
}

fn stitch_shard_overflows(
    primary: &mut [PulsarHashBucket],
    local_buckets: usize,
    shard_overflows: Vec<Vec<PulsarHashBucket>>,
) -> Result<Vec<PulsarHashBucket>, IndexLimitError> {
    let total_ov: usize = shard_overflows.iter().map(Vec::len).sum();
    let mut overflow = Vec::with_capacity(total_ov);
    for (s, mut local_ov) in shard_overflows.into_iter().enumerate() {
        if local_ov.is_empty() {
            continue;
        }
        let base_off = u32::try_from(overflow.len()).unwrap_or(u32::MAX);
        if base_off > 0 {
            for b in &mut primary[s * local_buckets..(s + 1) * local_buckets] {
                offset_chain_record(&mut b.records[7], base_off)?;
            }
            for b in &mut local_ov {
                offset_chain_record(&mut b.records[7], base_off)?;
            }
        }
        overflow.extend_from_slice(&local_ov);
    }
    Ok(overflow)
}

#[inline]
fn offset_chain_record(rec: &mut PulsarHashRecord, base_off: u32) -> Result<(), IndexLimitError> {
    if let Some((bloom, local_idx)) = rec.as_chain_bloom() {
        let idx = u32::try_from(local_idx)
            .unwrap_or(u32::MAX)
            .saturating_add(base_off);
        *rec = PulsarHashRecord::try_new_chain_bloom(bloom, idx)?;
    }
    Ok(())
}

fn populate_chained_bucket(
    head: &mut PulsarHashBucket,
    overflow: &mut Vec<PulsarHashBucket>,
    items: &[PulsarHashRecord],
) -> Result<(), IndexLimitError> {
    head.records[..7].copy_from_slice(&items[..7]);
    let tail = &items[7..];
    let n_chunks = tail.len().div_ceil(7);
    let base_idx = overflow.len();
    overflow.resize(base_idx + n_chunks, PulsarHashBucket::EMPTY);
    let mut rem_bloom = 0u32;
    for (ci, chunk) in tail.chunks(7).enumerate().rev() {
        let cur_idx = base_idx + ci;
        overflow[cur_idx].records[..chunk.len()].copy_from_slice(chunk);
        if ci + 1 < n_chunks {
            let next_u32 = u32::try_from(cur_idx + 1).unwrap_or(u32::MAX);
            overflow[cur_idx].records[7] =
                PulsarHashRecord::try_new_chain_bloom(rem_bloom, next_u32)?;
        }
        for &rec in chunk {
            rem_bloom |= 1u32 << rec.bloom_bit();
        }
    }
    let base_u32 = u32::try_from(base_idx).unwrap_or(u32::MAX);
    head.records[7] = PulsarHashRecord::try_new_chain_bloom(rem_bloom, base_u32)?;
    Ok(())
}
