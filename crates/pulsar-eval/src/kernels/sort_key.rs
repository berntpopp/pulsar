//! Strand-symmetric, transition-SNP-invariant fragment sort key (RY-syncmer pivot) of the `H1` binning kernel.

use pulsar_core::seq::{PackedRead2Bit, SYNCMER_CENTER, SYNCMER_K, SYNCMER_S, SYNCMER_WIN, mix64};

const PIVOT_BORDER: usize = 4;
const MASK_1S: u64 = (1u64 << SYNCMER_S) - 1;
const MASK_1K: u64 = (1u64 << SYNCMER_K) - 1;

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

#[inline]
const fn revcomp_1bit_word(word: u64, width: usize) -> u64 {
    (!word).reverse_bits() >> (64 - width)
}

#[cfg(test)]
mod tests {
    use pulsar_core::seq::MAX_PACKED_READ_LEN;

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
}
