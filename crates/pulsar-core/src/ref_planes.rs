//! Per-chromosome 2-bit `REF` bitplanes, plus `ALT` bitplanes only when some `ALT` base differs.
//!
//! Same values as a `Vec<RefAltCacheBlock>`, but a chromosome without VCF ALT bases stores 32 B
//! instead of 64 B per 128 bp (`0.78 GB` instead of `1.55 GB` for `GRCh38`).

use crate::index::RefAltCacheBlock;

/// 2-bit bitplanes (`lo`, `hi`) of one allele over 128 bp.
#[repr(C, align(32))]
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq)]
pub struct Planes128 {
    pub lo: [u64; 2],
    pub hi: [u64; 2],
}

/// `REF` bitplanes of one chromosome; `alts` is empty iff every `ALT` base equals `REF`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ChromPlanes {
    refs: Vec<Planes128>,
    alts: Vec<Planes128>,
}

impl ChromPlanes {
    /// Empty planes with room for `n_blocks` 128-bp blocks.
    #[must_use]
    pub fn with_capacity(n_blocks: usize) -> Self {
        Self {
            refs: Vec::with_capacity(n_blocks),
            alts: Vec::new(),
        }
    }

    /// Split 64 B [`RefAltCacheBlock`]s into `REF` planes and (only if needed) `ALT` planes.
    #[must_use]
    pub fn from_blocks(blocks: &[RefAltCacheBlock]) -> Self {
        let mut p = Self::with_capacity(blocks.len());
        p.extend_from_blocks(blocks);
        p
    }

    /// Append `blocks` (lets a loader stream a chromosome in pieces without a full 64 B copy).
    pub fn extend_from_blocks(&mut self, blocks: &[RefAltCacheBlock]) {
        for b in blocks {
            let r = Planes128 {
                lo: b.ref_lo,
                hi: b.ref_hi,
            };
            let a = Planes128 {
                lo: b.alt_lo,
                hi: b.alt_hi,
            };
            let differs = r != a;
            if differs && !self.has_alt() {
                self.alts.reserve_exact(self.refs.capacity());
                self.alts.extend_from_slice(&self.refs); // every earlier ALT equals its REF
            }
            if differs || self.has_alt() {
                self.alts.push(a);
            }
            self.refs.push(r);
        }
    }

    /// Encode `REF`/`ALT` ASCII sequences (as [`RefAltCacheBlock::encode_ref_alt_slices`]).
    #[must_use]
    pub fn encode(ref_seq: &[u8], alt_seq: &[u8]) -> Self {
        Self::from_blocks(&RefAltCacheBlock::encode_ref_alt_slices(ref_seq, alt_seq))
    }

    #[inline]
    const fn has_alt(&self) -> bool {
        !self.alts.is_empty()
    }

    /// Number of 128-bp blocks.
    #[inline]
    #[must_use]
    pub const fn len(&self) -> usize {
        self.refs.len()
    }

    /// `true` iff there are no blocks.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.refs.is_empty()
    }

    /// Heap bytes held (for `PULSAR_MEM_REPORT`).
    #[must_use]
    pub const fn heap_bytes(&self) -> usize {
        (self.refs.len() + self.alts.len()) * size_of::<Planes128>()
    }

    /// The equivalent 64 B blocks (for writing a `.pidx`).
    #[must_use]
    pub fn to_blocks(&self) -> Vec<RefAltCacheBlock> {
        let alts = if self.has_alt() {
            &self.alts
        } else {
            &self.refs
        };
        self.refs
            .iter()
            .zip(alts)
            .map(|(r, a)| RefAltCacheBlock {
                ref_lo: r.lo,
                ref_hi: r.hi,
                alt_lo: a.lo,
                alt_hi: a.hi,
            })
            .collect()
    }

    /// 64-bit `(ref_lo, ref_hi, alt_lo, alt_hi)` words at `bp_offset`, as [`RefAltCacheBlock::extract_u64_planes`].
    #[inline]
    #[must_use]
    pub fn extract_u64_planes(&self, bp_offset: usize) -> (u64, u64, u64, u64) {
        let (rl, rh) = extract_pair(&self.refs, bp_offset);
        if !self.has_alt() {
            return (rl, rh, rl, rh);
        }
        let (al, ah) = extract_pair(&self.alts, bp_offset);
        (rl, rh, al, ah)
    }

    /// Overwrite the 2-bit `REF` base at `bp_offset` (as [`RefAltCacheBlock::set_ref_base`]).
    pub fn set_ref_base(&mut self, bp_offset: usize, base: u8) {
        let Some(dst) = self.refs.get_mut(bp_offset >> 7) else {
            return;
        };
        let mut b = RefAltCacheBlock::ZERO;
        (b.ref_lo, b.ref_hi) = (dst.lo, dst.hi);
        RefAltCacheBlock::set_ref_base(std::slice::from_mut(&mut b), bp_offset & 127, base);
        (dst.lo, dst.hi) = (b.ref_lo, b.ref_hi);
    }
}

#[inline]
fn extract_pair(planes: &[Planes128], bp_offset: usize) -> (u64, u64) {
    let (gw, bit) = (bp_offset >> 6, bp_offset & 63);
    let (b0, w0) = (gw >> 1, gw & 1);
    let Some(p) = planes.get(b0) else {
        return (0, 0);
    };
    let (mut lo, mut hi) = (p.lo[w0] >> bit, p.hi[w0] >> bit);
    let (gw1, sh) = (gw + 1, 64 - bit);
    if bit > 0
        && let Some(n) = planes.get(gw1 >> 1)
    {
        (lo, hi) = (lo | (n.lo[gw1 & 1] << sh), hi | (n.hi[gw1 & 1] << sh));
    }
    (lo, hi)
}

#[cfg(test)]
mod tests {
    use super::{ChromPlanes, RefAltCacheBlock};

    fn seqs() -> (Vec<u8>, Vec<u8>) {
        let r: Vec<u8> = (0..1_000u32)
            .map(|i| b"ACGTNacgtR"[(i * 7 % 10) as usize])
            .collect();
        let mut a = r.clone();
        (a[300], a[777]) = (b'T', b'G');
        (r, a)
    }

    #[test]
    fn alt_in_first_block_is_kept() {
        let (r, mut a) = seqs();
        a.clone_from(&r);
        a[0] = b'C';
        let blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, &a);
        assert_eq!(ChromPlanes::from_blocks(&blocks).to_blocks(), blocks);
    }

    #[test]
    fn planes_match_blocks_with_and_without_alt() {
        let (r, a) = seqs();
        for alt in [&r, &a] {
            let blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, alt);
            let mut streamed = ChromPlanes::default();
            for piece in blocks.chunks(3) {
                streamed.extend_from_blocks(piece);
            }
            let p = ChromPlanes::from_blocks(&blocks);
            assert_eq!(p, streamed);
            assert_eq!((p.len(), p.to_blocks()), (blocks.len(), blocks.clone()));
            assert_eq!(p.has_alt(), alt != &r);
            for pos in (0..1_100).chain([usize::MAX >> 8]) {
                let want = RefAltCacheBlock::extract_u64_planes(&blocks, pos);
                assert_eq!(p.extract_u64_planes(pos), want, "pos {pos}");
            }
        }
    }

    #[test]
    fn set_ref_base_matches_blocks() {
        let (r, a) = seqs();
        let mut blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, &a);
        let mut p = ChromPlanes::from_blocks(&blocks);
        for (pos, b) in [(5, b'G'), (300, b'C'), (999, b'T'), (5_000, b'A')] {
            RefAltCacheBlock::set_ref_base(&mut blocks, pos, b);
            p.set_ref_base(pos, b);
        }
        assert_eq!(p.to_blocks(), blocks);
    }
}
