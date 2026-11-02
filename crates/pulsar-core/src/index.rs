//! 64-byte cache-line hash buckets, dual-bitplane VCF reference blocks, and CSR bubbles (Pillar III).

#[doc(hidden)]
pub use rayon;
use rayon::prelude::*;
#[doc(hidden)]
pub use zerocopy;
use zerocopy::{FromBytes, Immutable, IntoBytes, KnownLayout};

use crate::index_simd;

/// Magic bytes identifying a binary 64B-aligned `.pidx` index file (`"PULSAR\x01\x00"`).
pub const PIDX_MAGIC: [u8; 8] = *b"PULSAR\x01\x00";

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

/// Sentinel mask (`bits[31..28] == 0xF`) separating direct coordinates (`< 4.026 Gbp`) from control records.
pub const SENTINEL_NIBBLE_MASK: u64 = 0xF000_0000;
/// Opcode mask (`bits[31..24]`).
pub const OPCODE_MASK: u64 = 0xFF00_0000;
/// Empty slot opcode (`0xF0`).
pub const OPCODE_EMPTY: u64 = 0xF000_0000;
/// Overflow chain pointer + 32-bit inline Bloom filter (`0xF4`).
pub const OPCODE_CHAIN_BLOOM32: u64 = 0xF400_0000;
/// Full 30-bit `(home_thread_id, strobe1_tag, strobe2_tag)` mask (`bits[63..34]`).
pub const FULL_TAG_MASK: u64 = 0xFFFF_FFFC_0000_0000;
/// Single-syncmer Multi-Context Seed (MCS) 25-bit mask (`bits[63..39]`, ignoring `strobe2_tag`).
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
        let rc = if is_revcomp { 1u64 << 32 } else { 0 };
        Self(top | rc | (flat_coord as u64))
    }

    /// Construct an inline 32-bit Bloom-filtered overflow chain control record.
    #[inline]
    #[must_use]
    pub const fn new_chain_bloom(bloom32: u32, overflow_idx: u32) -> Self {
        Self(
            ((bloom32 as u64) << 32) | OPCODE_CHAIN_BLOOM32 | ((overflow_idx & 0x00FF_FFFF) as u64),
        )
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
            let bloom = (self.0 >> 32) as u32;
            let idx = (self.0 & 0x00FF_FFFF) as usize;
            Some((bloom, idx))
        } else {
            None
        }
    }

    /// Return the 32-bit unified flat coordinate (`GRCh38` / `AltBubble` / `VirtualSJ`).
    #[inline]
    #[must_use]
    pub const fn flat_coord(self) -> u32 {
        #[expect(
            clippy::cast_possible_truncation,
            reason = "low 32 bits encode flat_coord"
        )]
        let c = self.0 as u32;
        c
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
    /// Eight 64-bit records aligned to a single CPU cache line.
    pub records: [PulsarHashRecord; 8],
}

const _: () = assert!(size_of::<PulsarHashBucket>() == 64);
const _: () = assert!(align_of::<PulsarHashBucket>() == 64);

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
    /// Bit 0 of 2-bit `GRCh38` primary assembly (`128 bp`).
    pub ref_lo: [u64; 2],
    /// Bit 1 of 2-bit `GRCh38` primary assembly (`128 bp`).
    pub ref_hi: [u64; 2],
    /// Bit 0 of minor VCF allele (`equals ref_lo` at invariant sites).
    pub alt_lo: [u64; 2],
    /// Bit 1 of minor VCF allele (`equals ref_hi` at invariant sites).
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
        let num_blocks = ref_seq.len().div_ceil(128);
        let mut out = vec![Self::ZERO; num_blocks];
        for (pos, &r_base) in ref_seq.iter().enumerate() {
            let blk = &mut out[pos >> 7];
            let sub = pos & 127;
            let w = sub >> 6;
            let b = sub & 63;
            let (r_lo, r_hi) = ascii_to_2bit(r_base);
            let a_base = alt_snps.get(pos).copied().flatten().unwrap_or(r_base);
            let (a_lo, a_hi) = ascii_to_2bit(a_base);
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
        let num_blocks = len.div_ceil(128);
        let mut out = vec![Self::ZERO; num_blocks];
        let pack_one = |blk_idx: usize, dst: &mut Self| {
            let start = blk_idx * 128;
            let end = (start + 128).min(len);
            let rs = &ref_seq[start..end];
            let as_ = &alt_seq[start..end];
            let mut blk = Self::ZERO;
            for (sub, (&rb, &ab)) in rs.iter().zip(as_).enumerate() {
                let w = sub >> 6;
                let b = sub & 63;
                let (rl, rh) = ascii_to_2bit(rb);
                let (al, ah) = ascii_to_2bit(ab);
                blk.ref_lo[w] |= rl << b;
                blk.ref_hi[w] |= rh << b;
                blk.alt_lo[w] |= al << b;
                blk.alt_hi[w] |= ah << b;
            }
            *dst = blk;
        };
        if num_blocks >= 1_024 {
            out.par_chunks_mut(1_024)
                .enumerate()
                .for_each(|(cid, chunk)| {
                    let base = cid * 1_024;
                    for (off, dst) in chunk.iter_mut().enumerate() {
                        pack_one(base + off, dst);
                    }
                });
        } else {
            for (i, dst) in out.iter_mut().enumerate() {
                pack_one(i, dst);
            }
        }
        out
    }

    /// Extract 64-bit `(ref_lo, ref_hi, alt_lo, alt_hi)` bitplane words at arbitrary `bp_offset` in `O(1)`.
    #[inline]
    #[must_use]
    pub fn extract_u64_planes(blocks: &[Self], bp_offset: usize) -> (u64, u64, u64, u64) {
        let gw = bp_offset >> 6;
        let b0 = gw >> 1;
        if b0 >= blocks.len() {
            return (0, 0, 0, 0);
        }
        let w0 = gw & 1;
        let bit = bp_offset & 63;
        let blk0 = &blocks[b0];
        let (mut rl, mut rh, mut al, mut ah) = (
            blk0.ref_lo[w0] >> bit,
            blk0.ref_hi[w0] >> bit,
            blk0.alt_lo[w0] >> bit,
            blk0.alt_hi[w0] >> bit,
        );
        let gw1 = gw + 1;
        let b1 = gw1 >> 1;
        if bit > 0 && b1 < blocks.len() {
            let w1 = gw1 & 1;
            let blk1 = &blocks[b1];
            let sh = 64 - bit;
            rl |= blk1.ref_lo[w1] << sh;
            rh |= blk1.ref_hi[w1] << sh;
            al |= blk1.alt_lo[w1] << sh;
            ah |= blk1.alt_hi[w1] << sh;
        }
        (rl, rh, al, ah)
    }

    /// Decode `(ref_ascii, alt_ascii)` at intra-block offset `offset_in_128` (`0..128`).
    #[must_use]
    pub const fn base_pair_at(&self, offset_in_128: usize) -> (u8, u8) {
        let w = (offset_in_128 >> 6) & 1;
        let b = offset_in_128 & 63;
        let r = bits_to_ascii((self.ref_lo[w] >> b) & 1, (self.ref_hi[w] >> b) & 1);
        let a = bits_to_ascii((self.alt_lo[w] >> b) & 1, (self.alt_hi[w] >> b) & 1);
        (r, a)
    }
}

/// Flat pointer-free 16-byte CSR Bubble / Splice Node (zero heap allocations per node).
#[repr(C, align(16))]
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct CsrBubbleNode {
    /// Offset into packed 2-bit alt/indel sequence arena.
    pub alt_seq_offset: u32,
    /// Linear reference coordinate for `O(1)` CIGAR/VCF projection.
    pub ref_anchor_pos: u32,
    /// Start index into flat `CsrBubbleArc` array.
    pub out_arc_start: u32,
    /// Length in bp of this bubble branch sequence.
    pub seq_len: u16,
    /// Outgoing arc count.
    pub out_arc_count: u8,
    /// Bitflags (`INDEL | MNP | DONOR | ACCEPTOR | PHASED`).
    pub flags: u8,
}

const _: () = assert!(size_of::<CsrBubbleNode>() == 16);

/// Borrowed slice view over primary + overflow 64B bucket arrays (supports `Vec` or `HugePageBuffer`).
#[derive(Debug, Clone, Copy)]
pub struct PulsarHashIndexView<'a> {
    /// Power-of-two primary 64B cache-line buckets.
    pub primary: &'a [PulsarHashBucket],
    /// Secondary overflow chain buckets gated by `OPCODE_CHAIN_BLOOM32`.
    pub overflow: &'a [PulsarHashBucket],
}

/// Owned 64-byte cache-line hash index.
#[derive(Debug, Clone)]
pub struct PulsarHashIndex {
    /// Power-of-two primary 64B cache-line buckets.
    pub primary: Vec<PulsarHashBucket>,
    /// Secondary overflow chain buckets.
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
    /// Raw 64-bit canonical seed hash (`bucket_idx = (hash >> 34) & mask`).
    pub hash: u64,
    /// Pre-positioned tag word (`bits[63..34]` populated).
    pub query_tag_word: u64,
    /// Bloom bit index (`0..31`) derived from `tag25`.
    pub bloom_bit: u8,
    /// If `true`, fall back to 25-bit single-syncmer MCS match (`MCS_TAG_MASK`) on 0 full hits.
    pub allow_mcs_fallback: bool,
}

impl ProbeQuery {
    /// Build a `ProbeQuery` from a 64-bit syncmer hash and 5-bit `strobe2` tag.
    #[inline]
    #[must_use]
    pub const fn new(hash: u64, strobe2: u8, allow_mcs_fallback: bool) -> Self {
        let tag25 = (hash >> 9) & 0x01FF_FFFF;
        let query_tag_word = (tag25 << 39) | (((strobe2 & 31) as u64) << 34);
        let bloom_bit = (tag25 & 31) as u8;
        Self {
            hash,
            query_tag_word,
            bloom_bit,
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

/// Build a 64B cache-line `PulsarHashIndex` consuming an owned `seeds` vector to minimize peak RSS.
#[must_use]
pub fn build_hash_index_from_owned_seeds(
    seeds: Vec<(u64, u8, u32, bool)>,
    bucket_bits: u32,
) -> PulsarHashIndex {
    if bucket_bits > 14 && seeds.len() >= 32_768 {
        return build_sharded_hash_index_owned(seeds, bucket_bits);
    }
    build_hash_index_from_seeds(&seeds, bucket_bits)
}

/// Build a 64B cache-line `PulsarHashIndex` from `(seed_hash, strobe2, flat_coord, is_rc)` tuples.
///
/// Uses a zero-per-bucket-allocation flat CSR counting sort (parallel 64-shard radix CSR for
/// large tables `bucket_bits > 14`), producing deterministic input-order bucket chains.
#[must_use]
pub fn build_hash_index_from_seeds(
    seeds: &[(u64, u8, u32, bool)],
    bucket_bits: u32,
) -> PulsarHashIndex {
    let num_primary = 1usize << bucket_bits;
    if bucket_bits > 14 && seeds.len() >= 32_768 {
        return build_sharded_hash_index_owned(seeds.to_vec(), bucket_bits);
    }
    let mask = num_primary - 1;
    let mut items = Vec::with_capacity(seeds.len());
    for &(hash, strobe2, coord, is_rc) in seeds {
        if u64::from(coord) >= SENTINEL_NIBBLE_MASK {
            continue;
        }
        let tag25 = (hash >> 9) & 0x01FF_FFFF;
        #[expect(clippy::cast_possible_truncation, reason = "bucket_bits <= 30")]
        let b_idx = (((hash >> 34) as usize) & mask) as u32;
        items.push((
            b_idx,
            PulsarHashRecord::new_hit(tag25, strobe2, is_rc, coord),
        ));
    }
    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
    let overflow = populate_flat_csr_range(&items, &mut primary);
    PulsarHashIndex { primary, overflow }
}

const INDEX_SHARDS_LOG2: u32 = 6;
const INDEX_SHARDS: usize = 1 << INDEX_SHARDS_LOG2;

struct SeedShardSlab {
    data: Vec<(u32, PulsarHashRecord)>,
    offsets: [usize; INDEX_SHARDS],
    counts: [usize; INDEX_SHARDS],
}

fn scatter_seed_chunk(
    chunk: &[(u64, u8, u32, bool)],
    mask: usize,
    local_bits: u32,
) -> SeedShardSlab {
    let local_mask = (1usize << local_bits) - 1;
    let mut counts = [0usize; INDEX_SHARDS];
    for &(hash, _, coord, _) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            let b_idx = ((hash >> 34) as usize) & mask;
            counts[b_idx >> local_bits] += 1;
        }
    }
    let mut offsets = [0usize; INDEX_SHARDS];
    let mut acc = 0usize;
    for s in 0..INDEX_SHARDS {
        offsets[s] = acc;
        acc += counts[s];
    }
    let mut data = vec![(0u32, PulsarHashRecord::EMPTY); acc];
    let mut cursor = offsets;
    for &(hash, strobe2, coord, is_rc) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            let b_idx = ((hash >> 34) as usize) & mask;
            let s = b_idx >> local_bits;
            let tag25 = (hash >> 9) & 0x01FF_FFFF;
            #[expect(clippy::cast_possible_truncation, reason = "local_b < 2^24")]
            let local_b = (b_idx & local_mask) as u32;
            data[cursor[s]] = (
                local_b,
                PulsarHashRecord::new_hit(tag25, strobe2, is_rc, coord),
            );
            cursor[s] += 1;
        }
    }
    SeedShardSlab {
        data,
        offsets,
        counts,
    }
}

fn build_sharded_hash_index_owned(
    seeds: Vec<(u64, u8, u32, bool)>,
    bucket_bits: u32,
) -> PulsarHashIndex {
    let num_primary = 1usize << bucket_bits;
    let mask = num_primary - 1;
    let local_bits = bucket_bits - INDEX_SHARDS_LOG2;
    let local_buckets = 1usize << local_bits;
    let threads = rayon::current_num_threads().max(1);
    let chunk_len = seeds.len().div_ceil(threads * 2).max(16_384);

    let slabs: Vec<SeedShardSlab> = seeds
        .par_chunks(chunk_len)
        .map(|chunk| scatter_seed_chunk(chunk, mask, local_bits))
        .collect();
    drop(seeds);

    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
    let shard_overflows: Vec<Vec<PulsarHashBucket>> = primary
        .par_chunks_mut(local_buckets)
        .enumerate()
        .map(|(s, pri_slice)| {
            let tot: usize = slabs.iter().map(|sl| sl.counts[s]).sum();
            let mut items = Vec::with_capacity(tot);
            for sl in &slabs {
                let c = sl.counts[s];
                if c > 0 {
                    let st = sl.offsets[s];
                    items.extend_from_slice(&sl.data[st..st + c]);
                }
            }
            populate_flat_csr_range(&items, pri_slice)
        })
        .collect();
    drop(slabs);

    let overflow = stitch_shard_overflows(&mut primary, local_buckets, shard_overflows);
    PulsarHashIndex { primary, overflow }
}

fn populate_flat_csr_range(
    items: &[(u32, PulsarHashRecord)],
    primary_out: &mut [PulsarHashBucket],
) -> Vec<PulsarHashBucket> {
    let n_buckets = primary_out.len();
    if items.is_empty() {
        return Vec::new();
    }
    let mut counts = vec![0u32; n_buckets];
    for &(b, _) in items {
        counts[b as usize] += 1;
    }
    let mut offsets = Vec::with_capacity(n_buckets + 1);
    let mut acc = 0usize;
    for &c in &counts {
        offsets.push(acc);
        acc += c as usize;
    }
    offsets.push(acc);

    let mut sorted = vec![PulsarHashRecord::EMPTY; acc];
    let mut cursor = offsets[..n_buckets].to_vec();
    for &(b, rec) in items {
        let dst = cursor[b as usize];
        sorted[dst] = rec;
        cursor[b as usize] = dst + 1;
    }

    let mut overflow = Vec::new();
    let mut capped = Vec::new();
    for (b, head) in primary_out.iter_mut().enumerate() {
        let raw_slice = &sorted[offsets[b]..offsets[b + 1]];
        let slice = if raw_slice.len() > 34 {
            cap_high_copy_tag_repeats(raw_slice, &mut capped);
            capped.as_slice()
        } else {
            raw_slice
        };
        if slice.len() <= 8 {
            head.records[..slice.len()].copy_from_slice(slice);
        } else {
            populate_chained_bucket(head, &mut overflow, slice);
        }
    }
    overflow
}

fn cap_high_copy_tag_repeats(items: &[PulsarHashRecord], out: &mut Vec<PulsarHashRecord>) {
    out.clear();
    let mut tag_counts: rustc_hash::FxHashMap<u64, u8> = rustc_hash::FxHashMap::default();
    for &rec in items {
        let cnt = tag_counts.entry(rec.0 & FULL_TAG_MASK).or_insert(0);
        if *cnt < 34 {
            *cnt += 1;
            out.push(rec);
        }
    }
}

fn stitch_shard_overflows(
    primary: &mut [PulsarHashBucket],
    local_buckets: usize,
    shard_overflows: Vec<Vec<PulsarHashBucket>>,
) -> Vec<PulsarHashBucket> {
    let total_ov: usize = shard_overflows.iter().map(Vec::len).sum();
    let mut overflow = Vec::with_capacity(total_ov);
    for (s, mut local_ov) in shard_overflows.into_iter().enumerate() {
        if local_ov.is_empty() {
            continue;
        }
        #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
        let base_off = overflow.len() as u32;
        if base_off > 0 {
            let pri_slice = &mut primary[s * local_buckets..(s + 1) * local_buckets];
            for b in pri_slice {
                offset_chain_record(&mut b.records[7], base_off);
            }
            for b in &mut local_ov {
                offset_chain_record(&mut b.records[7], base_off);
            }
        }
        overflow.extend_from_slice(&local_ov);
    }
    overflow
}

#[inline]
fn offset_chain_record(rec: &mut PulsarHashRecord, base_off: u32) {
    if let Some((bloom, local_idx)) = rec.as_chain_bloom() {
        #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
        {
            *rec = PulsarHashRecord::new_chain_bloom(bloom, (local_idx as u32) + base_off);
        }
    }
}

fn populate_chained_bucket(
    head: &mut PulsarHashBucket,
    overflow: &mut Vec<PulsarHashBucket>,
    items: &[PulsarHashRecord],
) {
    head.records[..7].copy_from_slice(&items[..7]);
    let tail = &items[7..];
    let mut bloom = 0u32;
    for &rec in tail {
        bloom |= 1u32 << rec.bloom_bit();
    }
    let n_chunks = tail.len().div_ceil(7);
    let base_idx = overflow.len();
    overflow.resize(base_idx + n_chunks, PulsarHashBucket::EMPTY);
    #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
    {
        head.records[7] = PulsarHashRecord::new_chain_bloom(bloom, base_idx as u32);
    }
    for (ci, chunk) in tail.chunks(7).enumerate() {
        let cur_idx = base_idx + ci;
        overflow[cur_idx].records[..chunk.len()].copy_from_slice(chunk);
        if ci + 1 < n_chunks {
            #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
            {
                overflow[cur_idx].records[7] =
                    PulsarHashRecord::new_chain_bloom(bloom, (cur_idx + 1) as u32);
            }
        }
    }
}

/// Zero-allocation single-query probe appending up to `max_hits` matching records into `out`.
#[inline]
pub fn probe_query_into(
    view: PulsarHashIndexView<'_>,
    query: &ProbeQuery,
    max_hits: usize,
    out: &mut Vec<PulsarHashRecord>,
) -> usize {
    index_simd::probe_query_into(view, query, max_hits, out)
}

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

/// Probe a borrowed `PulsarHashIndexView` synchronously (`MLP = 1`).
#[must_use]
pub fn probe_view_sync_count(view: PulsarHashIndexView<'_>, queries: &[ProbeQuery]) -> usize {
    index_simd::probe_view_sync_count(view, queries)
}

/// Probe a borrowed `PulsarHashIndexView` with an `N`-slot coroutine `_mm_prefetch` ring (`MLP = N`).
#[must_use]
pub fn probe_view_coroutined_count<const RING: usize>(
    view: PulsarHashIndexView<'_>,
    queries: &[ProbeQuery],
) -> usize {
    index_simd::probe_view_coroutined_count::<RING>(view, queries)
}

/// STAR-style `MLP = 1` sorted suffix-array binary search baseline (14-30 serial DRAM hops/query).
#[must_use]
pub fn sa_binary_search_baseline_count(sorted_sa_keys: &[u64], query_hashes: &[u64]) -> usize {
    let mut hits = 0usize;
    for &q in query_hashes {
        if sorted_sa_keys.binary_search(&q).is_ok() {
            hits += 1;
        }
    }
    hits
}

const fn ascii_to_2bit(b: u8) -> (u64, u64) {
    match b | 0x20 {
        b'c' => (1, 0),
        b'g' => (0, 1),
        b't' => (1, 1),
        _ => (0, 0),
    }
}

const fn bits_to_ascii(lo: u64, hi: u64) -> u8 {
    match (lo, hi) {
        (0, 0) => b'A',
        (1, 0) => b'C',
        (0, 1) => b'G',
        _ => b'T',
    }
}
