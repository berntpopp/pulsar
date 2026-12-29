//! Per-chromosome 2-bit `REF` bitplanes, plus `ALT` bitplanes only when some `ALT` base differs.
//!
//! Same values as a `Vec<RefAltCacheBlock>`, but a chromosome without VCF ALT bases stores 32 B
//! instead of 64 B per 128 bp (`0.78 GB` instead of `1.55 GB` for `GRCh38`).

use rayon::prelude::*;

use crate::index::RefAltCacheBlock;

#[inline]
const fn ascii_to_2bit(b: u8) -> (u64, u64) {
    match b | 0x20 {
        b'c' => (1, 0),
        b'g' => (0, 1),
        b't' | b'u' => (1, 1),
        _ => (0, 0),
    }
}

#[inline]
fn encode_planes128(chunk: &[u8]) -> Planes128 {
    let mut p = Planes128::default();
    for (sub, &rb) in chunk.iter().enumerate() {
        let ((rl, rh), w, bit) = (ascii_to_2bit(rb), sub >> 6, sub & 63);
        (p.lo[w], p.hi[w]) = (p.lo[w] | (rl << bit), p.hi[w] | (rh << bit));
    }
    p
}

fn fill_planes_par<T: Send>(
    ref_seq: &[u8],
    start_blk: usize,
    dst: &mut [T],
    to: impl Fn(Planes128) -> T + Sync,
) {
    dst.par_chunks_mut(1_024).enumerate().for_each(|(cid, ch)| {
        for (off, slot) in ch.iter_mut().enumerate() {
            let bp = (start_blk + cid * 1_024 + off) * 128;
            let end = (bp + 128).min(ref_seq.len());
            *slot = to(encode_planes128(ref_seq.get(bp..end).unwrap_or_default()));
        }
    });
}

#[inline]
fn set_alt_base_slice(blocks: &mut [RefAltCacheBlock], bp_offset: usize, base: u8) {
    if let Some(dst) = blocks.get_mut(bp_offset >> 7) {
        let ((al, ah), w, bit) = (ascii_to_2bit(base), (bp_offset & 127) >> 6, bp_offset & 63);
        dst.alt_lo[w] = (dst.alt_lo[w] & !(1u64 << bit)) | (al << bit);
        dst.alt_hi[w] = (dst.alt_hi[w] & !(1u64 << bit)) | (ah << bit);
    }
}

/// Encode `ref_seq` blocks `start_blk..start_blk + dst.len()` (128 bp/block) into `dst`, overlaying
/// sorted `[alt_bases, alt2_bases]` patches; bit-identical to `ChromPlanes::to_blocks`.
pub fn encode_blocks_range(
    ref_seq: &[u8],
    patches: [&[(u32, u8)]; 2],
    start_blk: usize,
    dst: &mut [RefAltCacheBlock],
) {
    fill_planes_par(ref_seq, start_blk, dst, Planes128::to_dual);
    let (lo, hi) = (start_blk * 128, (start_blk + dst.len()) * 128);
    let mut apply = |list: &[(u32, u8)], f: fn(&mut [RefAltCacheBlock], usize, u8)| {
        let i0 = list.partition_point(|&(p, _)| (p as usize) < lo);
        for &(p, b) in list[i0..].iter().take_while(|&&(p, _)| (p as usize) < hi) {
            f(dst, (p as usize) - lo, b);
        }
    };
    apply(patches[0], set_alt_base_slice);
    apply(patches[1], RefAltCacheBlock::set_ref_base);
}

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

impl Planes128 {
    /// Expand a `REF`-only 128-bp block into a dual-plane [`RefAltCacheBlock`] with `ALT = REF`.
    #[must_use]
    pub const fn to_dual(self) -> RefAltCacheBlock {
        RefAltCacheBlock {
            ref_lo: self.lo,
            ref_hi: self.hi,
            alt_lo: self.lo,
            alt_hi: self.hi,
        }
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

    /// Encode a `REF`-only ASCII sequence directly into 32 B [`Planes128`] blocks without a 64 B copy.
    #[must_use]
    pub fn encode_ref_only(ref_seq: &[u8]) -> Self {
        let mut out = vec![Planes128::default(); ref_seq.len().div_ceil(128)];
        fill_planes_par(ref_seq, 0, &mut out, |p| p);
        Self::RefOnly(out)
    }

    /// Encode a `REF` sequence directly into 64 B dual blocks (`ALT = REF`) for sparse ALT patching.
    #[must_use]
    pub fn encode_dual_from_ref(ref_seq: &[u8]) -> Self {
        let mut out = vec![RefAltCacheBlock::ZERO; ref_seq.len().div_ceil(128)];
        fill_planes_par(ref_seq, 0, &mut out, Planes128::to_dual);
        Self::Dual(out)
    }

    /// Switch to the dual 64 B representation (`ALT = REF` for the existing blocks).
    fn make_dual(&mut self) {
        if let Self::RefOnly(refs) = self {
            let mut dual = Vec::with_capacity(refs.capacity());
            dual.extend(refs.iter().map(|r| r.to_dual()));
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

    /// Return `true` iff `self` has no blocks.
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
            Self::RefOnly(refs) => refs.iter().map(|r| r.to_dual()).collect(),
            Self::Dual(v) => v.clone(),
        }
    }

    /// 64-bit `(ref_lo, ref_hi, alt_lo, alt_hi)` words at `bp_offset`, as [`RefAltCacheBlock::extract_u64_planes`].
    #[inline]
    #[must_use]
    pub fn extract_u64_planes(&self, bp_offset: usize) -> (u64, u64, u64, u64) {
        debug_assert!(
            !self.is_empty(),
            "extract_u64_planes called on empty/released ChromPlanes"
        );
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

    /// Overwrite the 2-bit `ALT` base at `bp_offset` and keep `REF` (`#376`); a `REF`-only
    /// chromosome becomes dual first so sparse ALT patching never materializes a dense `alt_seq`.
    pub fn set_alt_base(&mut self, bp_offset: usize, base: u8) {
        if bp_offset >> 7 < self.len() {
            self.make_dual();
        }
        if let Self::Dual(v) = self {
            set_alt_base_slice(v, bp_offset, base);
        }
    }

    /// Find up to `out.len()` exact dual-allele matches of `(pat_lo, pat_hi)` (`1..=64` bp) inside
    /// `s_lo..s_hi` by stepping aligned 64-bp bitplane words (eliminating per-step unaligned shifts).
    pub(crate) fn scan_pattern(
        &self,
        (s_lo, s_hi): (usize, usize),
        (pat_lo, pat_hi): (&[u64], &[u64]),
        out: &mut [usize],
    ) -> usize {
        let plen = pat_lo.len().min(pat_hi.len());
        if self.is_empty()
            || plen == 0
            || plen > 64
            || s_hi.saturating_sub(s_lo) < plen
            || out.is_empty()
        {
            return 0;
        }
        let last_start = s_hi - plen;
        let pat = (&pat_lo[..plen], &pat_hi[..plen]);
        match self {
            Self::RefOnly(planes) => scan_ref_only(planes, (s_lo, last_start), pat, out),
            Self::Dual(dual) => scan_dual(dual, (s_lo, last_start), pat, out),
        }
    }

    /// Preload 5 consecutive aligned 64-bp words (320 bp) starting at `g_lo & !63` onto the stack
    /// so banded gapped realignment (`s in -20..=20`, `m <= 192`) evaluates every shift via register
    /// shifts without repeated slice lookups or `overlaps_n_run` searches.
    #[inline]
    pub(crate) fn load_window(&self, g_lo: usize) -> PlanesWindow {
        let gw0 = g_lo >> 6;
        let (mut r_lo, mut r_hi, mut a_lo, mut a_hi) = ([0u64; 5], [0u64; 5], [0u64; 5], [0u64; 5]);
        let mut dual = false;
        match self {
            Self::RefOnly(planes) => {
                for i in 0..5 {
                    let gw = gw0 + i;
                    if let Some(p) = planes.get(gw >> 1) {
                        (r_lo[i], r_hi[i]) = (p.lo[gw & 1], p.hi[gw & 1]);
                    }
                }
            }
            Self::Dual(blocks) => {
                for i in 0..5 {
                    let gw = gw0 + i;
                    if let Some(b) = blocks.get(gw >> 1) {
                        let w = gw & 1;
                        (r_lo[i], r_hi[i]) = (b.ref_lo[w], b.ref_hi[w]);
                        (a_lo[i], a_hi[i]) = (b.alt_lo[w], b.alt_hi[w]);
                        dual |= (r_lo[i] != a_lo[i]) || (r_hi[i] != a_hi[i]);
                    }
                }
            }
        }
        PlanesWindow {
            base_bp: gw0 << 6,
            dual,
            r_lo,
            r_hi,
            a_lo,
            a_hi,
        }
    }
}

/// Stack-cached 320-bp slice of a [`ChromPlanes`] for shift-sweep gapped realignment.
pub(crate) struct PlanesWindow {
    base_bp: usize,
    dual: bool,
    r_lo: [u64; 5],
    r_hi: [u64; 5],
    a_lo: [u64; 5],
    a_hi: [u64; 5],
}

impl PlanesWindow {
    /// Compute `(err_words, alt_words)` at genomic position `gu` for a read inside an N-free window
    /// (`self.base_bp <= gu` and `gu + read.len <= self.base_bp + 320`).
    #[inline]
    pub(crate) fn diff_words(
        &self,
        read: &crate::seq::PackedRead2Bit,
        gu: usize,
    ) -> ([u64; 3], [u64; 3]) {
        let m = usize::from(read.len);
        let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
        let off0 = gu - self.base_bp;
        for w in 0..3 {
            let valid = m.saturating_sub(w * 64).min(64);
            if valid == 0 {
                break;
            }
            let valid_mask = crate::aligner_mate::valid_bitmask(valid);
            let off = off0 + w * 64;
            let (wi, bit) = (off >> 6, off & 63);
            let rl = shrd64(self.r_lo[wi], self.r_lo[wi + 1], bit);
            let rh = shrd64(self.r_hi[wi], self.r_hi[wi + 1], bit);
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            if self.dual {
                let al = shrd64(self.a_lo[wi], self.a_lo[wi + 1], bit);
                let ah = shrd64(self.a_hi[wi], self.a_hi[wi + 1], bit);
                let valid_both = !read.n_mask[w] & valid_mask;
                let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
                err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
                alt_words[w] = (ref_diff & !alt_diff) & valid_both;
            } else {
                err_words[w] = (ref_diff | read.n_mask[w]) & valid_mask;
            }
        }
        (err_words, alt_words)
    }
}

#[inline]
const fn shrd64(w0: u64, w1: u64, k: usize) -> u64 {
    if k == 0 {
        w0
    } else {
        (w0 >> k) | (w1 << (64 - k))
    }
}

#[inline]
fn match_ref_k(r0: (u64, u64), r1: (u64, u64), pat: (&[u64], &[u64]), k: usize) -> u64 {
    !(shrd64(r0.0, r1.0, k) ^ pat.0[k]) & !(shrd64(r0.1, r1.1, k) ^ pat.1[k])
}

#[inline]
fn word_cand_mask(word_base: usize, s_lo: usize, last_start: usize) -> u64 {
    let lo_bit = s_lo.saturating_sub(word_base);
    let hi_bit = (last_start - word_base).min(63);
    (u64::MAX >> (63 - (hi_bit - lo_bit))) << lo_bit
}

#[inline]
fn match_ref_word(r0: (u64, u64), r1: (u64, u64), pat: (&[u64], &[u64]), mut cand: u64) -> u64 {
    let plen = pat.0.len();
    let mut k = if plen >= 4 {
        cand &= match_ref_k(r0, r1, pat, 0)
            & match_ref_k(r0, r1, pat, 1)
            & match_ref_k(r0, r1, pat, 2)
            & match_ref_k(r0, r1, pat, 3);
        4
    } else {
        0
    };
    while cand != 0 && k < plen {
        cand &= match_ref_k(r0, r1, pat, k);
        k += 1;
    }
    cand
}

#[inline]
fn emit_cand_hits(mut cand: u64, word_base: usize, out: &mut [usize], found: &mut usize) -> bool {
    while cand != 0 {
        out[*found] = word_base + (cand.trailing_zeros() as usize);
        *found += 1;
        if *found == out.len() {
            return true;
        }
        cand &= cand - 1;
    }
    false
}

fn scan_ref_only(
    planes: &[Planes128],
    (s_lo, last_start): (usize, usize),
    pat: (&[u64], &[u64]),
    out: &mut [usize],
) -> usize {
    let word = |gw: usize| {
        planes
            .get(gw >> 1)
            .map_or((0, 0), |p| (p.lo[gw & 1], p.hi[gw & 1]))
    };
    let (gw_start, gw_end, mut found) = (s_lo >> 6, last_start >> 6, 0usize);
    let mut cur_w = word(gw_start);
    for gw in gw_start..=gw_end {
        let nxt_w = word(gw + 1);
        let cand = match_ref_word(cur_w, nxt_w, pat, word_cand_mask(gw << 6, s_lo, last_start));
        cur_w = nxt_w;
        if emit_cand_hits(cand, gw << 6, out, &mut found) {
            return found;
        }
    }
    found
}

fn scan_dual(
    dual: &[RefAltCacheBlock],
    (s_lo, last_start): (usize, usize),
    pat: (&[u64], &[u64]),
    out: &mut [usize],
) -> usize {
    let word = |gw: usize| {
        dual.get(gw >> 1).map_or(((0, 0), (0, 0)), |b| {
            let w = gw & 1;
            ((b.ref_lo[w], b.ref_hi[w]), (b.alt_lo[w], b.alt_hi[w]))
        })
    };
    let (gw_start, gw_end, mut found) = (s_lo >> 6, last_start >> 6, 0usize);
    let mut cur_w = word(gw_start);
    for gw in gw_start..=gw_end {
        let nxt_w = word(gw + 1);
        let mut cand = word_cand_mask(gw << 6, s_lo, last_start);
        if cur_w.0 == cur_w.1 && nxt_w.0 == nxt_w.1 {
            cand = match_ref_word(cur_w.0, nxt_w.0, pat, cand);
        } else {
            for k in 0..pat.0.len() {
                cand &=
                    match_ref_k(cur_w.0, nxt_w.0, pat, k) | match_ref_k(cur_w.1, nxt_w.1, pat, k);
                if cand == 0 {
                    break;
                }
            }
        }
        cur_w = nxt_w;
        if emit_cand_hits(cand, gw << 6, out, &mut found) {
            return found;
        }
    }
    found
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
    fn direct_encoders_and_range_match_encode_across_lengths_and_alleles() {
        let (r, _) = seqs();
        for len in [0usize, 1, 63, 64, 65, 127, 128, 129, 1_000] {
            let s = &r[..len];
            let ro = ChromPlanes::encode_ref_only(s);
            let du = ChromPlanes::encode_dual_from_ref(s);
            assert!(matches!(ro, ChromPlanes::RefOnly(_)) && matches!(du, ChromPlanes::Dual(_)));
            assert_eq!(ro, ChromPlanes::encode(s, s));
            assert_eq!(du.to_blocks(), ro.to_blocks());
        }
        let alt = [(0u32, b'C'), (127, b'T'), (128, b'G'), (777, b'A')];
        let alt2 = [(127u32, b'G'), (300, b'C'), (999, b'T')];
        let mut want = ChromPlanes::encode(&r, &r);
        for &(p, b) in &alt {
            want.set_alt_base(p as usize, b);
        }
        for &(p, b) in &alt2 {
            want.set_ref_base(p as usize, b);
        }
        let want = want.to_blocks();
        for step in [1usize, 3, want.len()] {
            let mut got = vec![RefAltCacheBlock::ZERO; want.len()];
            for start in (0..want.len()).step_by(step) {
                let end = (start + step).min(want.len());
                super::encode_blocks_range(&r, [&alt, &alt2], start, &mut got[start..end]);
            }
            assert_eq!(got, want, "step {step}");
        }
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

    #[test]
    fn scan_pattern_matches_scalar_oracle_across_word_and_snp_boundaries() {
        let (r, a) = seqs();
        for alt in [&r, &a] {
            let planes = ChromPlanes::encode(&r, alt);
            let mut pat_lo = [0u64; 12];
            let mut pat_hi = [0u64; 12];
            for &(s_lo, s_hi, src_pos, k) in &[
                (0usize, 1000, 60, 10),
                (55, 200, 62, 12),
                (290, 320, 295, 8),
                (63, 65, 63, 2),
                (770, 790, 773, 10),
                (0, 1000, 0, 1),
            ] {
                for i in 0..k {
                    let (rl, rh, _, _) = planes.extract_u64_planes(src_pos + i);
                    pat_lo[i] = 0u64.wrapping_sub(rl & 1);
                    pat_hi[i] = 0u64.wrapping_sub(rh & 1);
                }
                let mut got = [0usize; 32];
                let n = planes.scan_pattern((s_lo, s_hi), (&pat_lo[..k], &pat_hi[..k]), &mut got);
                let want: Vec<usize> = (s_lo..=s_hi.saturating_sub(k))
                    .filter(|&pos| {
                        (0..k).all(|i| {
                            let (rl, rh, al, ah) = planes.extract_u64_planes(pos + i);
                            let m_r =
                                ((rl & 1) == (pat_lo[i] & 1)) && ((rh & 1) == (pat_hi[i] & 1));
                            let m_a =
                                ((al & 1) == (pat_lo[i] & 1)) && ((ah & 1) == (pat_hi[i] & 1));
                            m_r || m_a
                        })
                    })
                    .take(got.len())
                    .collect();
                assert_eq!(&got[..n], &want[..], "range=({s_lo},{s_hi}) k={k}");
            }
        }
        // Edge cases: empty/released planes, plen > 64 (would overflow shrd64), overflow s_lo.
        let mut out = [0usize; 8];
        assert_eq!(
            ChromPlanes::default().scan_pattern((0, 20), (&[0; 10], &[0; 10]), &mut out),
            0
        );
        let planes = ChromPlanes::encode(&r, &r);
        assert_eq!(
            planes.scan_pattern((0, 200), (&[0; 65], &[0; 65]), &mut out),
            0
        );
        assert_eq!(
            planes.scan_pattern((usize::MAX - 3, usize::MAX), (&[0; 8], &[0; 8]), &mut out),
            0
        );
    }

    #[test]
    fn planes_window_diff_words_matches_genomic_diff_across_shifts_and_snps() {
        use crate::aligner::{IndexContig, IndexSnp, VariantSplicedIndex};
        use crate::aligner_verify::compute_genomic_diff_words;
        use crate::seq::PackedRead2Bit;

        let r: Vec<u8> = (0..1_000u32)
            .map(|i| b"ACGTacgt"[(i * 7 % 8) as usize])
            .collect();
        let mut a = r.clone();
        (a[100], a[300], a[777]) = (b'G', b'T', b'C');
        let snps: Vec<IndexSnp> = (0..r.len())
            .filter(|&i| !a[i].eq_ignore_ascii_case(&r[i]))
            .map(|i| IndexSnp {
                chrom_id: 0,
                pos_0b: u32::try_from(i).unwrap_or(0),
                alt_base: a[i],
            })
            .collect();
        for with_snps in [false, true] {
            let idx = VariantSplicedIndex::build(
                &[IndexContig {
                    name: "c1".into(),
                    seq: r.clone(),
                }],
                if with_snps { &snps } else { &[] },
                &[],
            );
            let chr = &idx.chroms[0];
            assert_eq!(chr.n_runs, []);
            for (diag, m) in [
                (60usize, 150usize),
                (63, 192),
                (83, 192),
                (295, 76),
                (700, 100),
            ] {
                let mut qseq = a[diag..diag + m].to_vec();
                qseq[5] = b'N';
                qseq[m - 7] = b'N';
                let qual = vec![b'I'; m];
                let read = PackedRead2Bit::from_ascii(&qseq, &qual);
                let win = chr.blocks.load_window(diag - 20);
                for s in -20i8..=20 {
                    let gu = diag.checked_add_signed(isize::from(s)).unwrap_or(0);
                    let d = i64::try_from(diag).unwrap_or(0) + i64::from(s);
                    let got = win.diff_words(&read, gu);
                    let want = compute_genomic_diff_words(chr, &read, d);
                    assert_eq!(got, want, "snps={with_snps} diag={diag} m={m} s={s}");
                }
            }
        }
    }
}
