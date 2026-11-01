//! 64-byte cache-line hash buckets, dual-bitplane VCF reference blocks, and CSR bubbles (Pillar III).

use crate::index_simd;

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
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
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
}

/// 64-byte hardware cache-line bucket (`8 x 64-bit` records = 1 AVX-512 `zmm` load).
#[repr(C, align(64))]
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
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
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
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
    /// Pack an ASCII reference chromosome and optional biallelic SNP minor alleles into 64B blocks.
    #[must_use]
    pub fn encode_reference_with_snps(ref_seq: &[u8], alt_snps: &[Option<u8>]) -> Vec<Self> {
        let num_blocks = ref_seq.len().div_ceil(128);
        let mut out = vec![
            Self {
                ref_lo: [0; 2],
                ref_hi: [0; 2],
                alt_lo: [0; 2],
                alt_hi: [0; 2],
            };
            num_blocks
        ];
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

/// Build a 64B cache-line `PulsarHashIndex` from `(seed_hash, strobe2, flat_coord, is_rc)` tuples.
#[must_use]
pub fn build_hash_index_from_seeds(
    seeds: &[(u64, u8, u32, bool)],
    bucket_bits: u32,
) -> PulsarHashIndex {
    let num_primary = 1usize << bucket_bits;
    let mut grouped: Vec<Vec<(u64, PulsarHashRecord)>> = vec![Vec::new(); num_primary];
    for &(hash, strobe2, coord, is_rc) in seeds {
        if u64::from(coord) >= SENTINEL_NIBBLE_MASK {
            continue;
        }
        let tag25 = (hash >> 9) & 0x01FF_FFFF;
        let b_idx = ((hash >> 34) as usize) & (num_primary - 1);
        grouped[b_idx].push((
            tag25,
            PulsarHashRecord::new_hit(tag25, strobe2, is_rc, coord),
        ));
    }

    let mut primary = vec![PulsarHashBucket::EMPTY; num_primary];
    let mut overflow = Vec::new();
    for (b_idx, items) in grouped.into_iter().enumerate() {
        if items.len() <= 8 {
            for (slot, (_, rec)) in items.into_iter().enumerate() {
                primary[b_idx].records[slot] = rec;
            }
        } else {
            populate_chained_bucket(&mut primary[b_idx], &mut overflow, &items);
        }
    }
    PulsarHashIndex { primary, overflow }
}

fn populate_chained_bucket(
    head: &mut PulsarHashBucket,
    overflow: &mut Vec<PulsarHashBucket>,
    items: &[(u64, PulsarHashRecord)],
) {
    for (slot, &(_, rec)) in items.iter().take(7).enumerate() {
        head.records[slot] = rec;
    }
    let tail = &items[7..];
    let mut bloom = 0u32;
    for &(tag25, _) in tail {
        bloom |= 1u32 << (tag25 & 31);
    }
    let chunks: Vec<&[(u64, PulsarHashRecord)]> = tail.chunks(7).collect();
    let base_idx = overflow.len();
    overflow.resize(base_idx + chunks.len(), PulsarHashBucket::EMPTY);
    #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
    {
        head.records[7] = PulsarHashRecord::new_chain_bloom(bloom, base_idx as u32);
    }
    for (ci, chunk) in chunks.iter().enumerate() {
        let cur_idx = base_idx + ci;
        for (slot, &(_, rec)) in chunk.iter().enumerate() {
            overflow[cur_idx].records[slot] = rec;
        }
        if ci + 1 < chunks.len() {
            #[expect(clippy::cast_possible_truncation, reason = "overflow < 16M buckets")]
            {
                overflow[cur_idx].records[7] =
                    PulsarHashRecord::new_chain_bloom(bloom, (cur_idx + 1) as u32);
            }
        }
    }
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
