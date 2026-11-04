//! 64-byte cache-line hash buckets and dual-bitplane VCF reference blocks (Pillar III).

#[doc(hidden)]
pub use rayon;
use rayon::prelude::*;
#[doc(hidden)]
pub use zerocopy;
use zerocopy::{FromBytes, Immutable, IntoBytes, KnownLayout};

pub use crate::aligner::IndexLimitError;
use crate::index_simd;

/// Magic bytes (`"PULSAR\x02\x00"`), 24-bit overflow index limit, and tag repeat cap (`34`).
pub const PIDX_MAGIC: [u8; 8] = *b"PULSAR\x02\x00";
pub const MAX_OVERFLOW_INDEX: u32 = 0x00FF_FFFF;
pub const MAX_TAG_REPEAT_COPIES: usize = 34;

/// 64-byte cache-line-aligned header for zero-copy `.pidx` memory-mapped index files.
#[repr(C, align(64))]
#[derive(Debug, Copy, Clone, PartialEq, Eq, FromBytes, IntoBytes, Immutable, KnownLayout)]
pub struct PidxHeader {
    pub magic: [u8; 8],
    pub num_primary: u64,
    pub num_overflow: u64,
    pub num_blocks: u64,
    pub total_seeds: u64,
    pub meta_len: u64,
    pub reserved: [u64; 2],
}

const _: () = assert!(size_of::<PidxHeader>() == 64);

/// Sentinel mask (`bits[31..28] == 0xF`), opcode masks, and tag masks.
pub const SENTINEL_NIBBLE_MASK: u64 = 0xF000_0000;
pub const OPCODE_MASK: u64 = 0xFF00_0000;
pub const OPCODE_EMPTY: u64 = 0xF000_0000;
pub const OPCODE_CHAIN_BLOOM32: u64 = 0xF400_0000;
pub const FULL_TAG_MASK: u64 = 0xFFFF_FFFC_0000_0000;
pub const MCS_TAG_MASK: u64 = 0xFFFF_FF80_0000_0000;

/// 64-bit multiplexed seed/control record inside a `PulsarHashBucket`.
#[repr(transparent)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, FromBytes, IntoBytes, Immutable, KnownLayout)]
pub struct PulsarHashRecord(pub u64);

impl PulsarHashRecord {
    /// Canonical empty slot sentinel (`0x0000_0000_F000_0000`).
    pub const EMPTY: Self = Self(OPCODE_EMPTY);

    /// Construct a direct seed hit record (`flat_coord < 0xF000_0000`).
    #[inline]
    #[must_use]
    pub const fn new_hit(tag25: u64, strobe2: u8, is_revcomp: bool, flat_coord: u32) -> Self {
        debug_assert!((flat_coord as u64) < SENTINEL_NIBBLE_MASK);
        let top = ((tag25 & 0x01FF_FFFF) << 39) | (((strobe2 & 31) as u64) << 34);
        Self(top | ((is_revcomp as u64) << 32) | (flat_coord as u64))
    }

    /// Construct an inline 32-bit Bloom-filtered overflow chain control record (`overflow_idx <= 0x00FF_FFFF`).
    #[inline]
    #[must_use]
    pub const fn new_chain_bloom(bloom32: u32, overflow_idx: u32) -> Self {
        assert!(
            overflow_idx <= MAX_OVERFLOW_INDEX,
            "overflow bucket index exceeds 24-bit limit (0x00FF_FFFF)"
        );
        Self(((bloom32 as u64) << 32) | OPCODE_CHAIN_BLOOM32 | (overflow_idx as u64))
    }

    /// Fallibly construct an inline 32-bit Bloom-filtered overflow chain control record.
    #[inline]
    pub const fn try_new_chain_bloom(
        bloom32: u32,
        overflow_idx: u32,
    ) -> Result<Self, IndexLimitError> {
        if overflow_idx > MAX_OVERFLOW_INDEX {
            return Err(IndexLimitError::OverflowChainExhausted {
                index: overflow_idx,
                max: MAX_OVERFLOW_INDEX,
            });
        }
        Ok(Self::new_chain_bloom(bloom32, overflow_idx))
    }

    /// Return `true` iff this record is a control/sentinel slot rather than a direct hit.
    #[inline]
    #[must_use]
    pub const fn is_control(self) -> bool {
        (self.0 & SENTINEL_NIBBLE_MASK) == SENTINEL_NIBBLE_MASK
    }

    /// Return `true` iff this slot is `EMPTY`.
    #[inline]
    #[must_use]
    pub const fn is_empty(self) -> bool {
        (self.0 & OPCODE_MASK) == OPCODE_EMPTY
    }

    /// Decode `(bloom32, overflow_bucket_idx)` if this record is `OPCODE_CHAIN_BLOOM32`.
    #[inline]
    #[must_use]
    pub const fn as_chain_bloom(self) -> Option<(u32, usize)> {
        if (self.0 & OPCODE_MASK) == OPCODE_CHAIN_BLOOM32 {
            Some(((self.0 >> 32) as u32, (self.0 & 0x00FF_FFFF) as usize))
        } else {
            None
        }
    }

    /// Return the 32-bit unified flat coordinate (`GRCh38` / `AltBubble` / `VirtualSJ`).
    #[inline]
    #[must_use]
    #[expect(
        clippy::cast_possible_truncation,
        reason = "low 32 bits encode flat_coord"
    )]
    pub const fn flat_coord(self) -> u32 {
        self.0 as u32
    }

    /// Return `true` iff the indexed seed was reverse-complemented.
    #[inline]
    #[must_use]
    pub const fn is_revcomp(self) -> bool {
        ((self.0 >> 32) & 1) != 0
    }

    #[inline]
    const fn bloom_bit(self) -> u32 {
        ((self.0 >> 39) & 31) as u32
    }
}

/// 64-byte hardware cache-line bucket (`8 x 64-bit` records = 1 AVX-512 `zmm` load).
#[repr(C, align(64))]
#[derive(Debug, Copy, Clone, PartialEq, Eq, FromBytes, IntoBytes, Immutable, KnownLayout)]
pub struct PulsarHashBucket {
    pub records: [PulsarHashRecord; 8],
}

const _: () = assert!(size_of::<PulsarHashBucket>() == 64 && align_of::<PulsarHashBucket>() == 64);

impl PulsarHashBucket {
    /// Bucket initialized with 8 `EMPTY` sentinel records.
    pub const EMPTY: Self = Self {
        records: [PulsarHashRecord::EMPTY; 8],
    };
}

/// 64-byte cache-line dual-allele reference block encoding 128 bp (`0.5 B/bp`).
#[repr(C, align(64))]
#[derive(Debug, Copy, Clone, PartialEq, Eq, FromBytes, IntoBytes, Immutable, KnownLayout)]
pub struct RefAltCacheBlock {
    pub ref_lo: [u64; 2],
    pub ref_hi: [u64; 2],
    pub alt_lo: [u64; 2],
    pub alt_hi: [u64; 2],
}

const _: () = assert!(size_of::<RefAltCacheBlock>() == 64);

impl RefAltCacheBlock {
    /// Zeroed 128-bp block (`128 x 'A'`).
    pub const ZERO: Self = Self {
        ref_lo: [0; 2],
        ref_hi: [0; 2],
        alt_lo: [0; 2],
        alt_hi: [0; 2],
    };

    /// Pack an ASCII reference chromosome and optional biallelic SNP minor alleles into 64B blocks.
    #[must_use]
    pub fn encode_reference_with_snps(ref_seq: &[u8], alt_snps: &[Option<u8>]) -> Vec<Self> {
        let mut out = vec![Self::ZERO; ref_seq.len().div_ceil(128)];
        for (pos, &r_base) in ref_seq.iter().enumerate() {
            let blk = &mut out[pos >> 7];
            let (w, b) = ((pos & 127) >> 6, pos & 63);
            let a_base = alt_snps.get(pos).copied().flatten().unwrap_or(r_base);
            let ((r_lo, r_hi), (a_lo, a_hi)) = (ascii_to_2bit(r_base), ascii_to_2bit(a_base));
            blk.ref_lo[w] |= r_lo << b;
            blk.ref_hi[w] |= r_hi << b;
            blk.alt_lo[w] |= a_lo << b;
            blk.alt_hi[w] |= a_hi << b;
        }
        out
    }

    /// Pack parallel Reference and VCF-ALT ASCII byte slices into 64B blocks across Rayon cores.
    #[must_use]
    pub fn encode_ref_alt_slices(ref_seq: &[u8], alt_seq: &[u8]) -> Vec<Self> {
        let len = ref_seq.len().min(alt_seq.len());
        let mut out = vec![Self::ZERO; len.div_ceil(128)];
        out.par_chunks_mut(1_024)
            .enumerate()
            .for_each(|(cid, chunk)| {
                for (off, dst) in chunk.iter_mut().enumerate() {
                    let start = (cid * 1_024 + off) * 128;
                    let end = (start + 128).min(len);
                    for (sub, (&rb, &ab)) in ref_seq[start..end]
                        .iter()
                        .zip(&alt_seq[start..end])
                        .enumerate()
                    {
                        let (w, b) = (sub >> 6, sub & 63);
                        let ((rl, rh), (al, ah)) = (ascii_to_2bit(rb), ascii_to_2bit(ab));
                        dst.ref_lo[w] |= rl << b;
                        dst.ref_hi[w] |= rh << b;
                        dst.alt_lo[w] |= al << b;
                        dst.alt_hi[w] |= ah << b;
                    }
                }
            });
        out
    }

    /// Extract 64-bit `(ref_lo, ref_hi, alt_lo, alt_hi)` bitplane words at arbitrary `bp_offset` in `O(1)`.
    #[inline]
    #[must_use]
    pub fn extract_u64_planes(blocks: &[Self], bp_offset: usize) -> (u64, u64, u64, u64) {
        let (gw, bit) = (bp_offset >> 6, bp_offset & 63);
        let (b0, w0) = (gw >> 1, gw & 1);
        if b0 >= blocks.len() {
            return (0, 0, 0, 0);
        }
        let b = &blocks[b0];
        let (mut rl, mut rh) = (b.ref_lo[w0] >> bit, b.ref_hi[w0] >> bit);
        let (mut al, mut ah) = (b.alt_lo[w0] >> bit, b.alt_hi[w0] >> bit);
        let (gw1, sh) = (gw + 1, 64 - bit);
        let (b1, w1) = (gw1 >> 1, gw1 & 1);
        if bit > 0 && b1 < blocks.len() {
            let n = &blocks[b1];
            (rl, rh) = (rl | (n.ref_lo[w1] << sh), rh | (n.ref_hi[w1] << sh));
            (al, ah) = (al | (n.alt_lo[w1] << sh), ah | (n.alt_hi[w1] << sh));
        }
        (rl, rh, al, ah)
    }

    /// Decode `(ref_ascii, alt_ascii)` at intra-block offset `offset_in_128` (`0..128`).
    #[must_use]
    pub const fn base_pair_at(&self, offset_in_128: usize) -> (u8, u8) {
        let (w, b) = ((offset_in_128 >> 6) & 1, offset_in_128 & 63);
        (
            bits_to_ascii((self.ref_lo[w] >> b) & 1, (self.ref_hi[w] >> b) & 1),
            bits_to_ascii((self.alt_lo[w] >> b) & 1, (self.alt_hi[w] >> b) & 1),
        )
    }
}

/// Borrowed slice view over primary + overflow 64B bucket arrays (supports `Vec` or `HugePageBuffer`).
#[derive(Debug, Clone, Copy)]
pub struct PulsarHashIndexView<'a> {
    pub primary: &'a [PulsarHashBucket],
    pub overflow: &'a [PulsarHashBucket],
}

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

/// Pre-decoded seed lookup query for synchronous or coroutine-prefetched probing.
#[derive(Debug, Clone, Copy)]
pub struct ProbeQuery {
    pub hash: u64,
    pub query_tag_word: u64,
    pub bloom_bit: u8,
    pub allow_mcs_fallback: bool,
}

impl ProbeQuery {
    /// Build a `ProbeQuery` from a 64-bit syncmer hash and 5-bit `strobe2` tag.
    #[inline]
    #[must_use]
    pub const fn new(hash: u64, strobe2: u8, allow_mcs_fallback: bool) -> Self {
        let tag25 = (hash >> 9) & 0x01FF_FFFF;
        Self {
            hash,
            query_tag_word: (tag25 << 39) | (((strobe2 & 31) as u64) << 34),
            bloom_bit: (tag25 & 31) as u8,
            allow_mcs_fallback,
        }
    }

    /// Compute primary bucket index for a power-of-two table of size `num_primary`.
    #[inline]
    #[must_use]
    pub const fn bucket_index(&self, num_primary: usize) -> usize {
        ((self.hash >> 34) as usize) & (num_primary - 1)
    }
}

/// Fallibly build a 64B cache-line `PulsarHashIndex` consuming per-contig seed chunks.
pub fn try_build_hash_index_from_seed_chunks(
    seed_chunks: Vec<Vec<(u64, u8, u32, bool)>>,
    bucket_bits: u32,
) -> Result<PulsarHashIndex, IndexLimitError> {
    let bucket_bits = bucket_bits.clamp(6, 28);
    debug_assert!(bucket_bits.saturating_sub(INDEX_SHARDS_LOG2) <= 16);
    let total: usize = seed_chunks.iter().map(Vec::len).sum();
    if bucket_bits > 16 || (bucket_bits > 14 && total >= 32_768) {
        return try_build_sharded_hash_index_chunks(seed_chunks, bucket_bits);
    }
    let flat: Vec<(u64, u8, u32, bool)> = seed_chunks.into_iter().flatten().collect();
    let num_primary = 1usize << bucket_bits;
    let slab = scatter_seed_chunk(&flat, num_primary - 1, bucket_bits);
    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
    let overflow = populate_flat_csr_shard(0, &[slab], &mut primary)?;
    Ok(PulsarHashIndex { primary, overflow })
}

/// Build a 64B cache-line `PulsarHashIndex` consuming per-contig seed chunks to minimize peak RSS.
///
/// # Panics
/// Panics if index limits are exceeded; use [`try_build_hash_index_from_seed_chunks`] for fallible builds.
#[must_use]
#[expect(
    clippy::expect_used,
    reason = "infallible convenience wrapper; use try_build_hash_index_from_seed_chunks for fallible builds"
)]
pub fn build_hash_index_from_seed_chunks(
    seed_chunks: Vec<Vec<(u64, u8, u32, bool)>>,
    bucket_bits: u32,
) -> PulsarHashIndex {
    try_build_hash_index_from_seed_chunks(seed_chunks, bucket_bits)
        .expect("build_hash_index_from_seed_chunks limit exceeded")
}

/// Build a 64B cache-line `PulsarHashIndex` from `(seed_hash, strobe2, flat_coord, is_rc)` tuples.
#[must_use]
pub fn build_hash_index_from_seeds(
    seeds: &[(u64, u8, u32, bool)],
    bucket_bits: u32,
) -> PulsarHashIndex {
    build_hash_index_from_seed_chunks(vec![seeds.to_vec()], bucket_bits)
}

const INDEX_SHARDS_LOG2: u32 = 12;
const INDEX_SHARDS: usize = 1 << INDEX_SHARDS_LOG2;

struct SeedShardSlab {
    local_b: Vec<u16>,
    records: Vec<PulsarHashRecord>,
    offsets: Vec<u32>,
    counts: Vec<u32>,
}

fn scatter_seed_chunk(
    chunk: &[(u64, u8, u32, bool)],
    mask: usize,
    local_bits: u32,
) -> SeedShardSlab {
    let local_mask = (1usize << local_bits) - 1;
    let mut counts = vec![0u32; INDEX_SHARDS];
    for &(hash, _, coord, _) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            let b_idx = ((hash >> 34) as usize) & mask;
            counts[b_idx >> local_bits] += 1;
        }
    }
    let mut offsets = vec![0u32; INDEX_SHARDS];
    let mut acc = 0u32;
    for s in 0..INDEX_SHARDS {
        offsets[s] = acc;
        acc += counts[s];
    }
    let mut local_b = vec![0u16; acc as usize];
    let mut records = vec![PulsarHashRecord::EMPTY; acc as usize];
    let mut cursor = offsets.clone();
    for &(hash, strobe2, coord, is_rc) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            let b_idx = ((hash >> 34) as usize) & mask;
            let s = b_idx >> local_bits;
            let tag25 = (hash >> 9) & 0x01FF_FFFF;
            let dst = cursor[s] as usize;
            #[expect(clippy::cast_possible_truncation, reason = "local_b < 2^16")]
            {
                local_b[dst] = (b_idx & local_mask) as u16;
            }
            records[dst] = PulsarHashRecord::new_hit(tag25, strobe2, is_rc, coord);
            cursor[s] += 1;
        }
    }
    SeedShardSlab {
        local_b,
        records,
        offsets,
        counts,
    }
}

fn try_build_sharded_hash_index_chunks(
    seed_chunks: Vec<Vec<(u64, u8, u32, bool)>>,
    bucket_bits: u32,
) -> Result<PulsarHashIndex, IndexLimitError> {
    let num_primary = 1usize << bucket_bits;
    let mask = num_primary - 1;
    let local_bits = bucket_bits - INDEX_SHARDS_LOG2;
    let local_buckets = 1usize << local_bits;
    let threads = rayon::current_num_threads().max(1);

    let mut slabs = Vec::new();
    for chr_seeds in seed_chunks {
        if chr_seeds.is_empty() {
            continue;
        }
        let chunk_len = chr_seeds.len().div_ceil(threads * 2).max(16_384);
        let chr_slabs: Vec<SeedShardSlab> = chr_seeds
            .par_chunks(chunk_len)
            .map(|chunk| scatter_seed_chunk(chunk, mask, local_bits))
            .collect();
        slabs.extend(chr_slabs);
    }

    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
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

/// Cap identical 30-bit `(tag25, strobe2)` records in a bucket at [`MAX_TAG_REPEAT_COPIES`],
/// returning [`IndexLimitError::TagRepeatCapExceeded`] if any tag exceeds the cap.
pub fn try_cap_high_copy_tag_repeats(
    items: &[PulsarHashRecord],
    out: &mut Vec<PulsarHashRecord>,
) -> Result<(), IndexLimitError> {
    out.clear();
    let mut tag_counts: rustc_hash::FxHashMap<u64, usize> = rustc_hash::FxHashMap::default();
    let mut exceeded: Option<(u64, usize)> = None;
    for &rec in items {
        let tag = rec.0 & FULL_TAG_MASK;
        let cnt = tag_counts.entry(tag).or_insert(0);
        *cnt += 1;
        if *cnt <= MAX_TAG_REPEAT_COPIES {
            out.push(rec);
        } else if exceeded.is_none_or(|(_, prev)| *cnt > prev) {
            exceeded = Some((tag, *cnt));
        }
    }
    exceeded.map_or(Ok(()), |(tag, count)| {
        Err(IndexLimitError::TagRepeatCapExceeded {
            tag,
            count,
            max: MAX_TAG_REPEAT_COPIES,
        })
    })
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
    let mut bloom = 0u32;
    for &rec in tail {
        bloom |= 1u32 << rec.bloom_bit();
    }
    let n_chunks = tail.len().div_ceil(7);
    let base_idx = overflow.len();
    overflow.resize(base_idx + n_chunks, PulsarHashBucket::EMPTY);
    let base_u32 = u32::try_from(base_idx).unwrap_or(u32::MAX);
    head.records[7] = PulsarHashRecord::try_new_chain_bloom(bloom, base_u32)?;
    for (ci, chunk) in tail.chunks(7).enumerate() {
        let cur_idx = base_idx + ci;
        overflow[cur_idx].records[..chunk.len()].copy_from_slice(chunk);
        if ci + 1 < n_chunks {
            let rem_bloom = tail[(ci + 1) * 7..]
                .iter()
                .fold(0u32, |acc, r| acc | (1u32 << r.bloom_bit()));
            let next_u32 = u32::try_from(cur_idx + 1).unwrap_or(u32::MAX);
            overflow[cur_idx].records[7] =
                PulsarHashRecord::try_new_chain_bloom(rem_bloom, next_u32)?;
        }
    }
    Ok(())
}

pub use index_simd::{
    probe_query_checked, probe_query_into, probe_view_coroutined_count, probe_view_sync_count,
};

/// Probe `queries` synchronously (`MLP = 1` baseline for Smoke Test 2).
#[must_use]
pub fn probe_batch_sync(
    index: &PulsarHashIndex,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    index_simd::probe_view_sync(index.as_view(), queries)
}

/// Probe `queries` using an `N`-slot coroutine `_mm_prefetch` state-machine ring + AVX-512 compare.
#[must_use]
pub fn probe_batch_coroutined<const RING: usize>(
    index: &PulsarHashIndex,
    queries: &[ProbeQuery],
) -> Vec<Vec<PulsarHashRecord>> {
    index_simd::probe_view_coroutined::<RING>(index.as_view(), queries)
}

/// STAR-style `MLP = 1` sorted suffix-array binary search baseline (14-30 serial DRAM hops/query).
#[must_use]
pub fn sa_binary_search_baseline_count(sorted_sa_keys: &[u64], query_hashes: &[u64]) -> usize {
    query_hashes
        .iter()
        .filter(|q| sorted_sa_keys.binary_search(q).is_ok())
        .count()
}

#[expect(clippy::cast_possible_truncation, reason = "2-bit index < 4")]
const fn bits_to_ascii(lo: u64, hi: u64) -> u8 {
    b"ACGT"[((hi << 1) | lo) as usize]
}
const fn ascii_to_2bit(b: u8) -> (u64, u64) {
    match b | 0x20 {
        b'c' => (1, 0),
        b'g' => (0, 1),
        b't' | b'u' => (1, 1),
        _ => (0, 0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{VariantSplicedIndex, pack_virtual_coord, unpack_virtual_coord};

    #[test]
    fn local_bucket_u16_roundtrips_at_bucket_bits_27_and_28() {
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
    }

    #[test]
    fn pack_and_unpack_virtual_coord_no_bit18_aliasing() {
        for win_id in [0u32, 262_143, 262_144, 300_000, 524_287, 1_310_719] {
            for offset in [0u16, 1, 160, 319, 511] {
                let packed = pack_virtual_coord(win_id, offset).unwrap();
                assert_eq!(unpack_virtual_coord(packed), (win_id, offset));
            }
        }
    }

    #[test]
    fn try_from_prebuilt_hash_rejects_oob_and_cyclic_overflow_chains() {
        let base = PulsarHashIndex {
            primary: vec![PulsarHashBucket::EMPTY; 64],
            overflow: vec![PulsarHashBucket::EMPTY; 2],
        };
        let mut bad_pri = base.clone();
        bad_pri.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 2);
        assert!(matches!(
            VariantSplicedIndex::try_from_prebuilt_hash(&[], &[], &[], bad_pri, 0),
            Err(IndexLimitError::OverflowChainExhausted { .. })
        ));
        let mut cyclic_ov = base;
        cyclic_ov.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 0);
        cyclic_ov.overflow[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
        cyclic_ov.overflow[1].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
        assert!(matches!(
            VariantSplicedIndex::try_from_prebuilt_hash(&[], &[], &[], cyclic_ov, 0),
            Err(IndexLimitError::OverflowChainExhausted { .. })
        ));
    }
}
