//! 64-byte cache-line hash buckets and dual-bitplane VCF reference blocks (Pillar III).

#[doc(hidden)]
pub use rayon;
use rayon::prelude::*;
#[doc(hidden)]
pub use zerocopy;
use zerocopy::{FromBytes, Immutable, IntoBytes, KnownLayout};

pub use crate::aligner::{IndexLimitError, validate_hash_index_view_chains};
use crate::index_simd;

/// `.pidx` v3 magic (dense table), legacy v2 magic (64 B buckets), 24-bit overflow limit, tag cap.
pub const PIDX_MAGIC: [u8; 8] = *b"PULSAR\x03\x00";
pub const PIDX_MAGIC_V2: [u8; 8] = *b"PULSAR\x02\x00";
pub const MAX_OVERFLOW_INDEX: u32 = 0x00FF_FFFF;
pub const MAX_TAG_REPEAT_COPIES: usize = 34;

/// 64 B `.pidx` header; `num_overflow` counts overflow buckets (v2) or dense records (v3).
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

    /// Bit of `rec`'s tag in a chain record's Bloom word.
    #[inline]
    #[must_use]
    pub const fn bloom_bit(self) -> u32 {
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

    /// Overwrite the 2-bit `ref` plane at `bp_offset` (e.g. `ALT2` at multiallelic `1/2` sites).
    #[inline]
    pub fn set_ref_base(blocks: &mut [Self], bp_offset: usize, base: u8) {
        if let Some(dst) = blocks.get_mut(bp_offset >> 7) {
            let (w, bit, (rl, rh)) = ((bp_offset & 127) >> 6, bp_offset & 63, ascii_to_2bit(base));
            dst.ref_lo[w] = (dst.ref_lo[w] & !(1u64 << bit)) | (rl << bit);
            dst.ref_hi[w] = (dst.ref_hi[w] & !(1u64 << bit)) | (rh << bit);
        }
    }
}

/// Borrowed slice view over primary + overflow 64B bucket arrays (supports `Vec` or `HugePageBuffer`).
#[derive(Debug, Clone, Copy)]
pub struct PulsarHashIndexView<'a> {
    pub primary: &'a [PulsarHashBucket],
    pub overflow: &'a [PulsarHashBucket],
}

/// Pre-decoded seed lookup query for synchronous or coroutine-prefetched probing.
#[derive(Debug, Clone, Copy)]
pub struct ProbeQuery {
    pub hash: u64,
    pub query_tag_word: u64,
    pub bloom_bit: u8,
}

impl ProbeQuery {
    /// Build a `ProbeQuery` from a 64-bit syncmer hash and 5-bit `strobe2` tag (`0` in every
    /// seed the aligners write; the `.pidx` record layout keeps the field).
    #[inline]
    #[must_use]
    pub const fn new(hash: u64, strobe2: u8) -> Self {
        let tag25 = (hash >> 9) & 0x01FF_FFFF;
        Self {
            hash,
            query_tag_word: (tag25 << 39) | (((strobe2 & 31) as u64) << 34),
            bloom_bit: (tag25 & 31) as u8,
        }
    }

    /// Compute primary bucket index for a power-of-two table of size `num_primary`.
    #[inline]
    #[must_use]
    pub const fn bucket_index(&self, num_primary: usize) -> usize {
        ((self.hash >> 34) as usize) & (num_primary - 1)
    }
}

/// Compute primary hash table size `log2(num_primary)` (`6..=28`) targeting `<= 4` seeds per 64B bucket.
#[inline]
#[must_use]
pub fn compute_num_buckets_log2(total_seeds: usize) -> u32 {
    total_seeds
        .div_ceil(4)
        .next_power_of_two()
        .max(64)
        .trailing_zeros()
        .clamp(6, 28)
}

#[doc(hidden)]
pub const INDEX_SHARDS_LOG2: u32 = 12;
pub(crate) const INDEX_SHARDS: usize = 1 << INDEX_SHARDS_LOG2;

#[doc(hidden)]
#[derive(Debug)]
pub struct SeedShardSlab {
    pub local_b: Vec<u16>,
    pub records: Vec<PulsarHashRecord>,
    pub offsets: Vec<u32>,
    pub counts: Vec<u32>,
}

impl SeedShardSlab {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.records.len()
    }

    /// Drop the seeds of shard `first` and all later ones and free their memory.
    pub(crate) fn free_from_shard(&mut self, first: usize) {
        let left = self.offsets[first] as usize;
        self.local_b.truncate(left);
        self.local_b.shrink_to_fit();
        self.records.truncate(left);
        self.records.shrink_to_fit();
    }
}

#[doc(hidden)]
#[must_use]
pub fn hash_index_scatter_params(total_seeds: usize, bucket_bits: u32) -> (usize, u32, bool) {
    let b = bucket_bits.clamp(6, 28);
    let sharded = b > 16 || (b > 14 && total_seeds >= 32_768);
    let local_bits = if sharded { b - INDEX_SHARDS_LOG2 } else { b };
    ((1usize << b) - 1, local_bits, sharded)
}

#[doc(hidden)]
#[must_use]
pub fn scatter_seed_chunk(
    chunk: &[(u64, u8, u32, bool)],
    mask: usize,
    local_bits: u32,
) -> SeedShardSlab {
    let (local_mask, n_shards) = (
        (1usize << local_bits) - 1,
        if (mask >> local_bits) == 0 {
            1
        } else {
            INDEX_SHARDS
        },
    );
    let mut counts = vec![0u32; n_shards];
    for &(hash, _, coord, _) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            counts[(((hash >> 34) as usize) & mask) >> local_bits] += 1;
        }
    }
    let (mut offsets, mut acc) = (vec![0u32; n_shards], 0u32);
    for (off, &c) in offsets.iter_mut().zip(&counts) {
        (*off, acc) = (acc, acc + c);
    }
    let (mut local_b, mut records, mut cursor) = (
        vec![0u16; acc as usize],
        vec![PulsarHashRecord::EMPTY; acc as usize],
        offsets.clone(),
    );
    for &(hash, strobe2, coord, is_rc) in chunk {
        if u64::from(coord) < SENTINEL_NIBBLE_MASK {
            let b_idx = ((hash >> 34) as usize) & mask;
            let (s, dst) = (b_idx >> local_bits, cursor[b_idx >> local_bits] as usize);
            #[expect(clippy::cast_possible_truncation, reason = "local_b < 2^16")]
            {
                local_b[dst] = (b_idx & local_mask) as u16;
            }
            records[dst] =
                PulsarHashRecord::new_hit((hash >> 9) & 0x01FF_FFFF, strobe2, is_rc, coord);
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

#[doc(hidden)]
#[cfg(target_arch = "x86_64")]
pub use index_simd::tag_match_mask_avx512;
#[doc(hidden)]
pub use index_simd::{prefetch, tag_match_mask_scalar};

const fn ascii_to_2bit(b: u8) -> (u64, u64) {
    match b | 0x20 {
        b'c' => (1, 0),
        b'g' => (0, 1),
        b't' | b'u' => (1, 1),
        _ => (0, 0),
    }
}

pub(crate) fn build_merged_exons_by_chrom(
    num_chroms: usize,
    txs: &[crate::aligner::IndexTranscript],
    low_mem: bool,
) -> Vec<Vec<(u32, u32)>> {
    const LOW_MEM_EXON_PAD: u32 = 512;
    if !low_mem {
        return Vec::new();
    }
    let mut by_chr: Vec<Vec<(u32, u32)>> = vec![Vec::new(); num_chroms];
    for tx in txs {
        if let Some(v) = by_chr.get_mut(usize::from(tx.chrom_id)) {
            v.extend(tx.exons.iter().filter_map(|&(s, e)| {
                (s < e).then_some((
                    s.saturating_sub(LOW_MEM_EXON_PAD),
                    e.saturating_add(LOW_MEM_EXON_PAD),
                ))
            }));
        }
    }
    for v in &mut by_chr {
        v.sort_unstable();
        let mut out: Vec<(u32, u32)> = Vec::with_capacity(v.len());
        for (s, e) in v.drain(..) {
            if let Some(last) = out.last_mut()
                && s <= last.1
            {
                last.1 = last.1.max(e);
            } else {
                out.push((s, e));
            }
        }
        *v = out;
    }
    by_chr
}

pub(crate) fn thin_non_exonic_seeds(
    raw: &mut Vec<(u64, u8, u32, bool)>,
    start_idx: usize,
    flat_offset: u32,
    exons: &[(u32, u32)],
) {
    let k = u32::try_from(crate::seq::SYNCMER_K).unwrap_or(21);
    let mut write = start_idx;
    for read in start_idx..raw.len() {
        let item = raw[read];
        let pos = item.2.saturating_sub(flat_offset);
        let i = exons.partition_point(|&(s, _)| s < pos.saturating_add(k));
        if (item.0 >> 63) == 0 || (i > 0 && exons[i - 1].1 > pos) {
            raw[write] = item;
            write += 1;
        }
    }
    raw.truncate(write);
}
