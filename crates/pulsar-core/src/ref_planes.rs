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

/// One chromosome's 2-bit bitplanes: `REF` only while every `ALT` base equals `REF`, else the
/// 64 B dual blocks (`REF` and `ALT` in one cache line, exactly as before).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ChromPlanes {
    RefOnly(Vec<Planes128>),
    Dual(Vec<RefAltCacheBlock>),
}

impl Default for ChromPlanes {
    fn default() -> Self {
        Self::RefOnly(Vec::new())
    }
}

const fn ref_of(b: &RefAltCacheBlock) -> Planes128 {
    Planes128 {
        lo: b.ref_lo,
        hi: b.ref_hi,
    }
}

const fn dual_of(r: &Planes128) -> RefAltCacheBlock {
    RefAltCacheBlock {
        ref_lo: r.lo,
        ref_hi: r.hi,
        alt_lo: r.lo,
        alt_hi: r.hi,
    }
}

fn is_alt_free(b: &RefAltCacheBlock) -> bool {
    (b.ref_lo, b.ref_hi) == (b.alt_lo, b.alt_hi)
}

impl ChromPlanes {
    /// Empty `REF`-only planes with room for `n_blocks` 128-bp blocks.
    #[must_use]
    pub fn with_capacity(n_blocks: usize) -> Self {
        Self::RefOnly(Vec::with_capacity(n_blocks))
    }

    /// Planes of 64 B [`RefAltCacheBlock`]s, `REF`-only if no `ALT` plane differs.
    #[must_use]
    pub fn from_blocks(blocks: &[RefAltCacheBlock]) -> Self {
        let mut p = Self::with_capacity(blocks.len());
        p.extend_from_blocks(blocks);
        p
    }

    /// Append `blocks` (lets a loader stream a chromosome in pieces without a full 64 B copy).
    pub fn extend_from_blocks(&mut self, blocks: &[RefAltCacheBlock]) {
        let mut rest = blocks;
        if let Self::RefOnly(refs) = self {
            let n = blocks.iter().take_while(|b| is_alt_free(b)).count();
            refs.extend(blocks[..n].iter().map(ref_of));
            rest = &blocks[n..];
        }
        if !rest.is_empty() {
            self.make_dual();
            if let Self::Dual(v) = self {
                v.extend_from_slice(rest);
            }
        }
    }

    /// Encode `REF`/`ALT` ASCII sequences (as [`RefAltCacheBlock::encode_ref_alt_slices`]).
    #[must_use]
    pub fn encode(ref_seq: &[u8], alt_seq: &[u8]) -> Self {
        let blocks = RefAltCacheBlock::encode_ref_alt_slices(ref_seq, alt_seq);
        if blocks.iter().all(is_alt_free) {
            Self::from_blocks(&blocks)
        } else {
            Self::Dual(blocks)
        }
    }

    /// Switch to the dual 64 B representation (`ALT = REF` for the existing blocks).
    fn make_dual(&mut self) {
        if let Self::RefOnly(refs) = self {
            let mut dual = Vec::with_capacity(refs.capacity());
            dual.extend(refs.iter().map(dual_of));
            *self = Self::Dual(dual);
        }
    }

    /// Number of 128-bp blocks.
    #[inline]
    #[must_use]
    pub const fn len(&self) -> usize {
        match self {
            Self::RefOnly(v) => v.len(),
            Self::Dual(v) => v.len(),
        }
    }

    /// `true` iff there are no blocks.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Heap bytes held (for `PULSAR_MEM_REPORT`).
    #[must_use]
    pub const fn heap_bytes(&self) -> usize {
        match self {
            Self::RefOnly(v) => v.capacity() * size_of::<Planes128>(),
            Self::Dual(v) => v.capacity() * size_of::<RefAltCacheBlock>(),
        }
    }

    /// The equivalent 64 B blocks (for writing a `.pidx`).
    #[must_use]
    pub fn to_blocks(&self) -> Vec<RefAltCacheBlock> {
        match self {
            Self::RefOnly(refs) => refs.iter().map(dual_of).collect(),
            Self::Dual(v) => v.clone(),
        }
    }

    /// 64-bit `(ref_lo, ref_hi, alt_lo, alt_hi)` words at `bp_offset`, as [`RefAltCacheBlock::extract_u64_planes`].
    #[inline]
    #[must_use]
    pub fn extract_u64_planes(&self, bp_offset: usize) -> (u64, u64, u64, u64) {
        match self {
            Self::RefOnly(refs) => {
                let (rl, rh) = extract_pair(refs, bp_offset);
                (rl, rh, rl, rh)
            }
            Self::Dual(v) => RefAltCacheBlock::extract_u64_planes(v, bp_offset),
        }
    }

    /// Overwrite the 2-bit `REF` base at `bp_offset` and keep `ALT` (as
    /// [`RefAltCacheBlock::set_ref_base`]); a `REF`-only chromosome becomes dual first.
    pub fn set_ref_base(&mut self, bp_offset: usize, base: u8) {
        if bp_offset >> 7 < self.len() {
            self.make_dual();
        }
        if let Self::Dual(v) = self {
            RefAltCacheBlock::set_ref_base(v, bp_offset, base);
        }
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
            assert_eq!(matches!(p, ChromPlanes::Dual(_)), alt != &r);
            for pos in (0..1_100).chain([usize::MAX >> 8]) {
                let want = RefAltCacheBlock::extract_u64_planes(&blocks, pos);
                assert_eq!(p.extract_u64_planes(pos), want, "pos {pos}");
            }
        }
    }

    #[test]
    fn set_ref_base_matches_blocks_and_keeps_alt() {
        let (r, a) = seqs();
        for alt in [&a, &r] {
            let mut blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, alt);
            let mut p = ChromPlanes::encode(&r, alt);
            for (pos, b) in [(5, b'G'), (300, b'C'), (999, b'T'), (5_000, b'A')] {
                RefAltCacheBlock::set_ref_base(&mut blocks, pos, b);
                p.set_ref_base(pos, b);
            }
            assert_eq!(p.to_blocks(), blocks);
        }
    }
}
