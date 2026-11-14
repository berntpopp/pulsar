//! Dual-bitplane 2-bit + Purine/Pyrimidine (RY) sequence encoding and centered open syncmers.
//!
//! Base encoding (`A=00, C=01, G=10, T=11`):
//! - `seq_lo` (bit 0) is the 1-bit Purine (`A,G -> 0`) / Pyrimidine (`C,T -> 1`) projection,
//!   making `seq_lo` 100% invariant to `A <-> G` and `C <-> T` transition SNPs (~70% of human VCF).
//! - Watson-Crick complement is bitwise NOT on both planes: `(!seq_lo, !seq_hi)`.

pub use crate::aligner::IndexLimitError;

/// Maximum supported short-read mate length in `PackedRead2Bit` (`3 * 64 = 192` bp).
pub const MAX_PACKED_READ_LEN: usize = 192;

/// Syncmer length (`k = 21` bp; odd `k` prevents RY reverse-complement palindromes).
pub const SYNCMER_K: usize = 21;
const SYNCMER_S: usize = 15;
const SYNCMER_WIN: usize = SYNCMER_K - SYNCMER_S + 1; // 7 constituent 15-mers
const SYNCMER_CENTER: usize = (SYNCMER_K - SYNCMER_S) >> 1; // index 3 (1-based t = 4)
const PIVOT_BORDER: usize = 4;
const MIN_VALID_PHRED_ASCII: u8 = 33 + 3; // Phred >= 3 ('$', excludes 'N' and Q0..Q2 '#' B-tails)
const MASK_1S: u64 = (1u64 << SYNCMER_S) - 1;
const MASK_1K: u64 = (1u64 << SYNCMER_K) - 1;
const MASK_2S: u64 = (1u64 << (2 * SYNCMER_S)) - 1;
const MASK_2K: u64 = (1u64 << (2 * SYNCMER_K)) - 1;
const SHIFT_TOP_S: usize = 2 * (SYNCMER_S - 1);
const SHIFT_TOP_K: usize = 2 * (SYNCMER_K - 1);

/// Branch-free base lookup: `A/C/G/T/U` (either case) -> `4 | (hi << 1) | lo`, anything else -> `0` (`N`).
const BASE_CODE: [u8; 256] = {
    let mut t = [0u8; 256];
    let pairs: [(u8, u8); 5] = [(b'A', 4), (b'C', 5), (b'G', 6), (b'T', 7), (b'U', 7)];
    let mut k = 0;
    while k < pairs.len() {
        t[pairs[k].0 as usize] = pairs[k].1;
        t[(pairs[k].0 | 0x20) as usize] = pairs[k].1;
        k += 1;
    }
    t
};

/// 2-bit dual-bitplane packed short read (up to 192 bp in three `u64` words per plane).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PackedRead2Bit {
    /// Bit 0 of each base (`0` = Purine `A/G`, `1` = Pyrimidine `C/T`).
    pub seq_lo: [u64; 3],
    /// Bit 1 of each base (`0` = `A/C`, `1` = `G/T`).
    pub seq_hi: [u64; 3],
    /// `1` iff base is unambiguous `A/C/G/T` and `Phred >= 3` (excludes `N` and `Q2` `#` tails).
    pub hq_mask: [u64; 3],
    /// `1` iff base is ambiguous (`N` / non-`A/C/G/T/U`).
    pub n_mask: [u64; 3],
    /// Number of valid bases (`0..=192`).
    pub len: u8,
}

impl PackedRead2Bit {
    /// Sentinel empty mate used to mark an unpaired single-end fragment (`len == 0` and bit 191 of `n_mask` set).
    #[must_use]
    pub const fn unpaired_empty() -> Self {
        Self {
            seq_lo: [0; 3],
            seq_hi: [0; 3],
            hq_mask: [0; 3],
            n_mask: [0, 0, 1u64 << 63],
            len: 0,
        }
    }

    /// Return `true` iff this read is the unpaired single-end sentinel ([`Self::unpaired_empty`]).
    #[must_use]
    pub const fn is_unpaired(&self) -> bool {
        self.len == 0 && (self.n_mask[2] & (1u64 << 63)) != 0
    }

    /// Fallibly pack ASCII bases (`<= 192` bp), returning [`IndexLimitError::ReadTooLong`] on overflow.
    ///
    /// # Errors
    /// Returns [`IndexLimitError::ReadTooLong`] when `seq.len() > MAX_PACKED_READ_LEN`.
    pub fn try_from_ascii(seq: &[u8]) -> Result<Self, IndexLimitError> {
        Self::try_from_ascii_with_qual(seq, &[])
    }

    /// Fallibly pack ASCII bases and Phred+33 quality bytes (`<= 192` bp).
    ///
    /// # Errors
    /// Returns [`IndexLimitError::ReadTooLong`] when `seq.len() > MAX_PACKED_READ_LEN`.
    pub fn try_from_ascii_with_qual(seq: &[u8], qual: &[u8]) -> Result<Self, IndexLimitError> {
        if seq.len() > MAX_PACKED_READ_LEN {
            return Err(IndexLimitError::ReadTooLong {
                len: seq.len(),
                max: MAX_PACKED_READ_LEN,
            });
        }
        Ok(Self::from_ascii(seq, qual))
    }

    /// Pack ASCII bases and Phred+33 quality bytes into dual 2-bit bitplanes.
    ///
    /// # Examples
    /// ```
    /// use pulsar_core::seq::PackedRead2Bit;
    ///
    /// let read = PackedRead2Bit::from_ascii(b"ACGT", b"IIII");
    /// assert_eq!(read.len, 4);
    /// assert_eq!(read.to_ascii(), b"ACGT");
    /// assert_eq!(read.revcomp().to_ascii(), b"ACGT");
    /// ```
    #[must_use]
    pub fn from_ascii(seq: &[u8], qual: &[u8]) -> Self {
        let capped = seq.len().min(MAX_PACKED_READ_LEN);
        let mut seq_lo = [0u64; 3];
        let mut seq_hi = [0u64; 3];
        let mut hq_mask = [0u64; 3];
        let mut n_mask = [0u64; 3];

        for (i, &b) in seq.iter().take(capped).enumerate() {
            let (word, bit) = (i >> 6, i & 63);
            let code = u64::from(BASE_CODE[usize::from(b)]);
            let valid = code >> 2;
            let q_ok = u64::from(qual.get(i).copied().unwrap_or(b'I') >= MIN_VALID_PHRED_ASCII);
            seq_lo[word] |= (code & 1) << bit;
            seq_hi[word] |= ((code >> 1) & 1) << bit;
            hq_mask[word] |= (valid & q_ok) << bit;
            n_mask[word] |= (valid ^ 1) << bit;
        }
        #[expect(clippy::cast_possible_truncation, reason = "capped <= 192 fits in u8")]
        let len = capped as u8;
        Self {
            seq_lo,
            seq_hi,
            hq_mask,
            n_mask,
            len,
        }
    }

    /// Decode back into uppercase `A/C/G/T/N` ASCII bytes.
    #[must_use]
    pub fn to_ascii(self) -> Vec<u8> {
        let n = usize::from(self.len);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let word = i >> 6;
            let bit = i & 63;
            if ((self.n_mask[word] >> bit) & 1) != 0 {
                out.push(b'N');
                continue;
            }
            let lo = (self.seq_lo[word] >> bit) & 1;
            let hi = (self.seq_hi[word] >> bit) & 1;
            let base = match (lo, hi) {
                (0, 0) => b'A',
                (1, 0) => b'C',
                (0, 1) => b'G',
                _ => b'T',
            };
            out.push(base);
        }
        out
    }

    /// Compute exact Watson-Crick reverse complement in `O(1)` bit-parallel word operations.
    #[must_use]
    pub fn revcomp(&self) -> Self {
        let len = usize::from(self.len);
        Self {
            seq_lo: reverse_plane(self.seq_lo, len, true),
            seq_hi: reverse_plane(self.seq_hi, len, true),
            hq_mask: reverse_plane(self.hq_mask, len, false),
            n_mask: reverse_plane(self.n_mask, len, false),
            len: self.len,
        }
    }

    /// Extract a `width`-bit (`<= 64`) slice from a bitplane starting at base `pos`.
    #[inline]
    #[must_use]
    pub fn slice_plane(plane: &[u64; 3], pos: usize, width: usize) -> u64 {
        if width == 0 {
            return 0;
        }
        let word = pos >> 6;
        let bit = pos & 63;
        let mask = if width >= 64 {
            u64::MAX
        } else {
            (1u64 << width) - 1
        };
        let low = plane[word] >> bit;
        if bit + width <= 64 || word + 1 >= 3 {
            low & mask
        } else {
            (low | (plane[word + 1] << (64 - bit))) & mask
        }
    }
}

/// Compact 16-byte routing header sorted in L2 cache (4 descriptors per 64-byte cache line).
#[repr(C, align(16))]
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct BucketSortKey {
    /// `[63..18]`: 46-bit canonical RY-syncmer hash | `[17..10]`: `stagger_delta` | `[9..0]`: `lose_low10`.
    pub sort_key: u64,
    /// Deterministic input-order fragment index.
    pub frag_id: u32,
    /// `[15..2]`: `mate_pivot_low14` | `[1]`: `canonical_flip` | `[0]`: `anchor_mate_is_r2`.
    pub flags: u16,
    /// Length of R1.
    pub read_len_r1: u8,
    /// Length of R2.
    pub read_len_r2: u8,
}

const _: () = assert!(size_of::<BucketSortKey>() == 16);

impl BucketSortKey {
    /// Return the 46-bit canonical RY-syncmer bucket pivot hash (`bits[63..18]`).
    #[inline]
    #[must_use]
    pub const fn ry_pivot_hash(&self) -> u64 {
        self.sort_key >> 18
    }

    /// Return primary bucket index for `2^num_buckets_log2` radix partitioning.
    #[inline]
    #[must_use]
    pub const fn primary_bucket(&self, num_buckets_log2: u32) -> usize {
        if num_buckets_log2 == 0 {
            return 0;
        }
        #[expect(
            clippy::cast_possible_truncation,
            reason = "num_buckets_log2 <= 20 fits in usize"
        )]
        let idx = (self.sort_key >> (64 - num_buckets_log2)) as usize;
        idx
    }
}

/// Centered open 2-bit syncmer hit (`k = 21, s = 15, t = 4`) used for Layer 1/2 index seeding.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Syncmer2Bit {
    /// Canonical 42-bit 2-bit 21-mer mixed to 64 bits.
    pub canonical_hash: u64,
    /// 0-based position on the read.
    pub pos: u16,
    /// `true` iff reverse-complement 21-mer was smaller than forward 21-mer.
    pub is_revcomp: bool,
}

#[derive(Clone, Copy)]
struct RyPivotHit {
    hash46: u64,
    stagger_delta: u8,
    is_rc: bool,
}

/// Extract a strand-symmetric, transition-SNP-invariant `BucketSortKey` for a paired-end fragment.
#[must_use]
pub fn extract_fragment_sort_key(
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    frag_id: u32,
) -> BucketSortKey {
    let p1 = best_ry_syncmer_pivot(r1);
    let p2 = best_ry_syncmer_pivot(r2);
    let (win, lose_low14, is_r2) = if (p2.hash46, p2.stagger_delta) > (p1.hash46, p1.stagger_delta)
    {
        (p2, (p1.hash46 & 0x3FFF) as u16, 1u16)
    } else {
        (p1, (p2.hash46 & 0x3FFF) as u16, 0u16)
    };

    let sort_key =
        (win.hash46 << 18) | (u64::from(win.stagger_delta) << 10) | u64::from(lose_low14 & 0x3FF);
    let flags = (lose_low14 << 2) | (u16::from(win.is_rc) << 1) | is_r2;

    BucketSortKey {
        sort_key,
        frag_id,
        flags,
        read_len_r1: r1.len,
        read_len_r2: r2.len,
    }
}

/// Extract all quality-gated centered open 2-bit syncmers (`k = 21, s = 15, t = 4`) from a read.
#[must_use]
pub fn extract_2bit_syncmers(read: &PackedRead2Bit) -> Vec<Syncmer2Bit> {
    let len = usize::from(read.len);
    if len < SYNCMER_K {
        return Vec::new();
    }
    let mut out = Vec::with_capacity((len - SYNCMER_K + 1).div_ceil(3));
    extract_2bit_syncmers_into(read, &mut out);
    out
}

/// Zero-allocation rolling 2-bit open syncmer extractor appending into reusable `out`.
pub fn extract_2bit_syncmers_into(read: &PackedRead2Bit, out: &mut Vec<Syncmer2Bit>) {
    out.clear();
    let len = usize::from(read.len);
    if len < SYNCMER_K {
        return;
    }
    let mut s_ring = [u64::MAX; 8];
    let (mut fwd_s, mut rc_s, mut fwd_k, mut rc_k) = (0u64, 0u64, 0u64, 0u64);
    let mut valid_run = 0usize;

    for i in 0..len {
        let w = i >> 6;
        let b = i & 63;
        if ((read.hq_mask[w] >> b) & 1) != 0 {
            let b2 = (((read.seq_hi[w] >> b) & 1) << 1) | ((read.seq_lo[w] >> b) & 1);
            fwd_s = (fwd_s >> 2) | (b2 << SHIFT_TOP_S);
            rc_s = ((rc_s << 2) | (b2 ^ 3)) & MASK_2S;
            fwd_k = (fwd_k >> 2) | (b2 << SHIFT_TOP_K);
            rc_k = ((rc_k << 2) | (b2 ^ 3)) & MASK_2K;
            valid_run += 1;
        } else {
            valid_run = 0;
        }
        if i + 1 >= SYNCMER_S {
            let s_pos = i + 1 - SYNCMER_S;
            s_ring[s_pos & 7] = if valid_run >= SYNCMER_S {
                mix64(fwd_s.min(rc_s))
            } else {
                u64::MAX
            };
        }
        if valid_run >= SYNCMER_K {
            let k_pos = i + 1 - SYNCMER_K;
            let center = s_ring[(k_pos + SYNCMER_CENTER) & 7];
            if (0..SYNCMER_WIN).all(|u| s_ring[(k_pos + u) & 7] >= center) {
                #[expect(clippy::cast_possible_truncation, reason = "k_pos < 192 fits in u16")]
                out.push(Syncmer2Bit {
                    canonical_hash: mix64(fwd_k.min(rc_k)),
                    pos: k_pos as u16,
                    is_revcomp: rc_k < fwd_k,
                });
            }
        }
    }
}

/// Rolling single-pass ASCII reference syncmer scanner for `k_pos < emit_limit`.
pub fn scan_ascii_syncmers_into(
    seq: &[u8],
    emit_limit: usize,
    flat_base: u32,
    max_flat_coord: u32,
    out: &mut Vec<(u64, u8, u32, bool)>,
) {
    if seq.len() < SYNCMER_K || emit_limit == 0 {
        return;
    }
    let mut s_ring = [u64::MAX; 8];
    let (mut fwd_s, mut rc_s, mut fwd_k, mut rc_k) = (0u64, 0u64, 0u64, 0u64);
    let mut valid_run = 0usize;
    let max_i = (emit_limit + SYNCMER_K - 1).min(seq.len());

    for (i, &ch) in seq[..max_i].iter().enumerate() {
        let b2 = match ch | 0x20 {
            b'a' => Some(0u64),
            b'c' => Some(1u64),
            b'g' => Some(2u64),
            b't' | b'u' => Some(3u64),
            _ => None,
        };
        if let Some(v) = b2 {
            fwd_s = (fwd_s >> 2) | (v << SHIFT_TOP_S);
            rc_s = ((rc_s << 2) | (v ^ 3)) & MASK_2S;
            fwd_k = (fwd_k >> 2) | (v << SHIFT_TOP_K);
            rc_k = ((rc_k << 2) | (v ^ 3)) & MASK_2K;
            valid_run += 1;
        } else {
            valid_run = 0;
        }
        if i + 1 >= SYNCMER_S {
            let s_pos = i + 1 - SYNCMER_S;
            s_ring[s_pos & 7] = if valid_run >= SYNCMER_S {
                mix64(fwd_s.min(rc_s))
            } else {
                u64::MAX
            };
        }
        if valid_run >= SYNCMER_K {
            let k_pos = i + 1 - SYNCMER_K;
            let center = s_ring[(k_pos + SYNCMER_CENTER) & 7];
            if (0..SYNCMER_WIN).all(|u| s_ring[(k_pos + u) & 7] >= center)
                && let Ok(rel) = u32::try_from(k_pos)
            {
                let flat = flat_base.saturating_add(rel);
                if flat < max_flat_coord {
                    out.push((mix64(fwd_k.min(rc_k)), 0, flat, rc_k < fwd_k));
                }
            }
        }
    }
}

fn best_ry_syncmer_pivot(read: &PackedRead2Bit) -> RyPivotHit {
    let len = usize::from(read.len);
    if len < SYNCMER_K {
        return fallback_ry_pivot(read);
    }
    let start = PIVOT_BORDER.min((len - SYNCMER_K) >> 1);
    let end_k = (len - SYNCMER_K + 1 - start).max(start + 1);
    let mut s_ring = [0u64; 8];
    let (mut fwd_s, mut rc_s, mut fwd_k, mut rc_k) = (0u64, 0u64, 0u64, 0u64);
    let mut hq_run = 0usize;
    let (mut best_hq, mut best_any): (Option<RyPivotHit>, Option<RyPivotHit>) = (None, None);

    for i in start..(end_k + SYNCMER_K - 1) {
        let (w, b) = (i >> 6, i & 63);
        let b1 = (read.seq_lo[w] >> b) & 1;
        fwd_s = (fwd_s >> 1) | (b1 << (SYNCMER_S - 1));
        rc_s = ((rc_s << 1) | (b1 ^ 1)) & MASK_1S;
        fwd_k = (fwd_k >> 1) | (b1 << (SYNCMER_K - 1));
        rc_k = ((rc_k << 1) | (b1 ^ 1)) & MASK_1K;
        hq_run = if ((read.hq_mask[w] >> b) & 1) != 0 {
            hq_run + 1
        } else {
            0
        };
        let rel = i - start + 1;
        if rel >= SYNCMER_S {
            s_ring[(i + 1 - SYNCMER_S) & 7] = mix64(fwd_s.min(rc_s));
        }
        if rel >= SYNCMER_K
            && let Some(cand) = eval_ry_syncmer_cand(i + 1 - SYNCMER_K, len, fwd_k, rc_k, &s_ring)
        {
            let slot = if hq_run >= SYNCMER_K {
                &mut best_hq
            } else {
                &mut best_any
            };
            if slot.is_none_or(|prev| {
                (cand.hash46, cand.stagger_delta) > (prev.hash46, prev.stagger_delta)
            }) {
                *slot = Some(cand);
            }
        }
    }
    best_hq
        .or(best_any)
        .unwrap_or_else(|| fallback_ry_pivot(read))
}

fn fallback_ry_pivot(read: &PackedRead2Bit) -> RyPivotHit {
    let len = usize::from(read.len);
    let canon = if len == 0 {
        0
    } else if len < SYNCMER_K {
        let f = PackedRead2Bit::slice_plane(&read.seq_lo, 0, len);
        f.min(revcomp_1bit_word(f, len))
    } else {
        let f0 = PackedRead2Bit::slice_plane(&read.seq_lo, 0, SYNCMER_K);
        let c0 = f0.min(revcomp_1bit_word(f0, SYNCMER_K));
        let f1 = PackedRead2Bit::slice_plane(&read.seq_lo, len - SYNCMER_K, SYNCMER_K);
        let c1 = f1.min(revcomp_1bit_word(f1, SYNCMER_K));
        c0.min(c1)
    };
    RyPivotHit {
        hash46: mix64(canon) & ((1u64 << 46) - 1),
        stagger_delta: 0,
        is_rc: false,
    }
}

#[inline]
fn eval_ry_syncmer_cand(
    pos: usize,
    len: usize,
    fwd_k: u64,
    rc_k: u64,
    s_ring: &[u64; 8],
) -> Option<RyPivotHit> {
    let c = s_ring[(pos + SYNCMER_CENTER) & 7];
    if !(0..SYNCMER_WIN).all(|u| s_ring[(pos + u) & 7] >= c) {
        return None;
    }
    let is_rc = rc_k < fwd_k;
    let canon = fwd_k.min(rc_k);
    if canon == 0 || canon == MASK_1K {
        return None;
    }
    let hash46 = mix64(canon) & ((1u64 << 46) - 1);
    let canon_pos = if is_rc { len - SYNCMER_K - pos } else { pos };
    #[expect(
        clippy::cast_possible_truncation,
        reason = "canon_pos < 192 fits in u8"
    )]
    Some(RyPivotHit {
        hash46,
        stagger_delta: canon_pos as u8,
        is_rc,
    })
}

fn reverse_plane(plane: [u64; 3], len: usize, invert: bool) -> [u64; 3] {
    if len == 0 {
        return [0; 3];
    }
    let r = [
        plane[2].reverse_bits(),
        plane[1].reverse_bits(),
        plane[0].reverse_bits(),
    ];
    let shift = MAX_PACKED_READ_LEN - len;
    let w_shift = shift >> 6;
    let b_shift = shift & 63;
    let mut out = [0u64; 3];
    for (dst_idx, slot) in out.iter_mut().enumerate() {
        let src = dst_idx + w_shift;
        if src < 3 {
            let mut val = r[src] >> b_shift;
            if b_shift > 0 && src + 1 < 3 {
                val |= r[src + 1] << (64 - b_shift);
            }
            if invert {
                val = !val;
            }
            *slot = val;
        }
    }
    let last_word = (len - 1) >> 6;
    let rem_bits = len & 63;
    if rem_bits != 0 {
        out[last_word] &= (1u64 << rem_bits) - 1;
    }
    for slot in out.iter_mut().skip(last_word + 1) {
        *slot = 0;
    }
    out
}

#[inline]
const fn revcomp_1bit_word(word: u64, width: usize) -> u64 {
    (!word).reverse_bits() >> (64 - width)
}

/// Bijective SplitMix64/Stafford13 finalizer (`0` collisions, uniform avalanche).
#[inline]
#[must_use]
pub const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_ry_pivot(read: &PackedRead2Bit) -> RyPivotHit {
        let len = usize::from(read.len);
        if len < SYNCMER_K {
            return fallback_ry_pivot(read);
        }
        let start = PIVOT_BORDER.min((len - SYNCMER_K) >> 1);
        let end_k = (len - SYNCMER_K + 1 - start).max(start + 1);
        let mut s_hashes = [0u64; MAX_PACKED_READ_LEN];
        for (i, slot) in s_hashes.iter_mut().enumerate().take(len - SYNCMER_S + 1) {
            let s_fwd = PackedRead2Bit::slice_plane(&read.seq_lo, i, SYNCMER_S);
            *slot = mix64(s_fwd.min(revcomp_1bit_word(s_fwd, SYNCMER_S)));
        }
        for allow_lq in [false, true] {
            let mut best: Option<RyPivotHit> = None;
            for pos in start..end_k {
                if !allow_lq
                    && PackedRead2Bit::slice_plane(&read.hq_mask, pos, SYNCMER_K) != MASK_1K
                {
                    continue;
                }
                let c = s_hashes[pos + SYNCMER_CENTER];
                if !(0..SYNCMER_WIN).all(|u| s_hashes[pos + u] >= c) {
                    continue;
                }
                let k_fwd = PackedRead2Bit::slice_plane(&read.seq_lo, pos, SYNCMER_K);
                let k_rc = revcomp_1bit_word(k_fwd, SYNCMER_K);
                let is_rc = k_rc < k_fwd;
                let canon = k_fwd.min(k_rc);
                if canon == 0 || canon == MASK_1K {
                    continue;
                }
                let hash46 = mix64(canon) & ((1u64 << 46) - 1);
                let canon_pos = if is_rc { len - SYNCMER_K - pos } else { pos };
                #[expect(clippy::cast_possible_truncation, reason = "canon_pos < 192")]
                let cand = RyPivotHit {
                    hash46,
                    stagger_delta: canon_pos as u8,
                    is_rc,
                };
                if best
                    .is_none_or(|b| (cand.hash46, cand.stagger_delta) > (b.hash46, b.stagger_delta))
                {
                    best = Some(cand);
                }
            }
            if let Some(hit) = best {
                return hit;
            }
        }
        fallback_ry_pivot(read)
    }

    #[test]
    fn rolling_ry_syncmer_pivot_is_bit_exact() {
        let bases = *b"ACGT";
        for seed in 0..128usize {
            let len = 15 + ((seed * 17) % 175);
            let mut seq = Vec::with_capacity(len);
            let mut qual = Vec::with_capacity(len);
            let mut s = mix64((seed as u64) ^ 0xA5A5_5A5A);
            for i in 0..len {
                s = mix64(s.wrapping_add(i as u64));
                seq.push(bases[(s & 3) as usize]);
                qual.push(if s.trailing_zeros() >= 5 && (seed & 1) == 1 {
                    b'#'
                } else {
                    b'I'
                });
            }
            let r1 = PackedRead2Bit::from_ascii(&seq, &qual);
            let r2 = r1.revcomp();
            for r in [&r1, &r2] {
                let got = best_ry_syncmer_pivot(r);
                let exp = reference_ry_pivot(r);
                assert_eq!(
                    (got.hash46, got.stagger_delta, got.is_rc),
                    (exp.hash46, exp.stagger_delta, exp.is_rc)
                );
            }
            let p1 = best_ry_syncmer_pivot(&r1);
            let p2 = best_ry_syncmer_pivot(&r2);
            assert_eq!((p1.hash46, p1.stagger_delta), (p2.hash46, p2.stagger_delta));
            let k_fwd = extract_fragment_sort_key(&r1, &r2, 42);
            let k_rev = extract_fragment_sort_key(&r2, &r1, 42);
            assert_eq!(k_fwd.sort_key, k_rev.sort_key);
        }

        let mut homopoly = [b'A'; 80];
        homopoly[0] = b'C';
        homopoly[79] = b'G';
        let hp_fwd = PackedRead2Bit::from_ascii(&homopoly, &[b'I'; 80]);
        let hp_rc = hp_fwd.revcomp();
        assert_eq!(
            best_ry_syncmer_pivot(&hp_fwd).hash46,
            best_ry_syncmer_pivot(&hp_rc).hash46
        );
    }

    #[test]
    fn partially_overlapping_mates_preserve_swap_symmetry() {
        let tpl: Vec<u8> = (0..160u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x55AA_1234) & 3) as usize])
            .collect();
        let r1 = PackedRead2Bit::from_ascii(&tpl[0..120], &[b'I'; 120]);
        let r2 = PackedRead2Bit::from_ascii(&tpl[16..136], &[b'I'; 120]).revcomp();
        let (p1, p2) = (best_ry_syncmer_pivot(&r1), best_ry_syncmer_pivot(&r2));
        assert_eq!(p1.hash46, p2.hash46);
        assert_ne!(p1.stagger_delta, p2.stagger_delta);
        assert_eq!(
            extract_fragment_sort_key(&r1, &r2, 7).sort_key,
            extract_fragment_sort_key(&r2, &r1, 7).sort_key
        );
    }

    #[test]
    fn from_ascii_lookup_matches_per_base_match_for_every_byte() {
        let seq: Vec<u8> = (0..=255u8).collect();
        for q in *b"#$I" {
            for chunk in seq.chunks(MAX_PACKED_READ_LEN) {
                let r = PackedRead2Bit::from_ascii(chunk, &vec![q; chunk.len()]);
                for (i, &b) in chunk.iter().enumerate() {
                    let (w, bit) = (i >> 6, i & 63);
                    let (lo, hi, ok) = match b | 0x20 {
                        b'a' => (0, 0, true),
                        b'c' => (1, 0, true),
                        b'g' => (0, 1, true),
                        b't' | b'u' => (1, 1, true),
                        _ => (0, 0, false),
                    };
                    let got = |p: [u64; 3]| (p[w] >> bit) & 1;
                    assert_eq!((got(r.seq_lo), got(r.seq_hi)), (lo, hi), "byte {b}");
                    assert_eq!(got(r.n_mask), u64::from(!ok), "byte {b}");
                    assert_eq!(got(r.hq_mask), u64::from(ok && q >= MIN_VALID_PHRED_ASCII));
                }
            }
        }
    }
}
