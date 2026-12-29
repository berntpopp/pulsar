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
        if USE_VEC4_SCAN && plen >= 6 && (last_start >> 6) >= (s_lo >> 6) + 5 {
            self.scan_vec4((s_lo, last_start), pat, out)
        } else {
            self.scan_scalar((s_lo, last_start), pat, out)
        }
    }

    fn scan_scalar(&self, r: (usize, usize), pat: (&[u64], &[u64]), out: &mut [usize]) -> usize {
        let (mut found, wr) = (0usize, (r.0 >> 6, r.1 >> 6));
        match self {
            Self::RefOnly(p) => scan_words_range(p, wr, r, pat, (out, &mut found)),
            Self::Dual(d) => scan_words_range(d, wr, r, pat, (out, &mut found)),
        };
        found
    }

    fn scan_vec4(&self, r: (usize, usize), pat: (&[u64], &[u64]), out: &mut [usize]) -> usize {
        match self {
            Self::RefOnly(p) => scan_vec4_blocks(p, r, pat, out),
            Self::Dual(d) => scan_vec4_blocks(d, r, pat, out),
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

const USE_VEC4_SCAN: bool = cfg!(target_feature = "avx2");

#[inline]
const fn shrd64(w0: u64, w1: u64, k: usize) -> u64 {
    if k == 0 {
        w0
    } else {
        (w0 >> k) | (w1 << (64 - k))
    }
}

#[inline]
const fn shrd_const<const K: u32>(w0: u64, w1: u64) -> u64 {
    (w0 >> K) | (w1 << (64 - K))
}

#[inline]
const fn base_masks(lo: u64, hi: u64) -> [u64; 4] {
    let (nl, nh) = (!lo, !hi);
    [nl & nh, lo & nh, nl & hi, lo & hi]
}

#[inline]
const fn dual_masks(r: (u64, u64), a: (u64, u64)) -> [u64; 4] {
    let rm = base_masks(r.0, r.1);
    if r.0 == a.0 && r.1 == a.1 {
        return rm;
    }
    let am = base_masks(a.0, a.1);
    [rm[0] | am[0], rm[1] | am[1], rm[2] | am[2], rm[3] | am[3]]
}

#[inline]
fn pat_base(pat: (&[u64], &[u64]), k: usize) -> usize {
    (usize::from((pat.1[k] & 1) != 0) << 1) | usize::from((pat.0[k] & 1) != 0)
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
fn match_masks_k6(cur: &[u64; 4], nxt: &[u64; 4], b: [usize; 6]) -> u64 {
    cur[b[0]]
        & shrd_const::<1>(cur[b[1]], nxt[b[1]])
        & shrd_const::<2>(cur[b[2]], nxt[b[2]])
        & shrd_const::<3>(cur[b[3]], nxt[b[3]])
        & shrd_const::<4>(cur[b[4]], nxt[b[4]])
        & shrd_const::<5>(cur[b[5]], nxt[b[5]])
}

#[cold]
#[inline(never)]
fn verify_masks_tail(
    cur: &[u64; 4],
    nxt: &[u64; 4],
    pat: (&[u64], &[u64]),
    start_k: usize,
    mut cand: u64,
) -> u64 {
    for k in start_k..pat.0.len() {
        let idx = pat_base(pat, k);
        cand &= shrd64(cur[idx], nxt[idx], k);
        if cand == 0 {
            return 0;
        }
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

/// 4-word (`256 bp`) straight-line 6-mer filter; auto-vectorizes cleanly to 256-bit AVX2 with
/// zero YMM register spills (`4` data + `12` pattern constants = `16` YMM regs).
#[inline]
fn match4_k6(
    (lo, nlo): ([u64; 4], [u64; 4]),
    (hi, nhi): ([u64; 4], [u64; 4]),
    (pl, ph): ([u64; 6], [u64; 6]),
) -> [u64; 4] {
    let mut out = [0u64; 4];
    for i in 0..4 {
        let m = (lo[i] ^ pl[0])
            | (hi[i] ^ ph[0])
            | (shrd_const::<1>(lo[i], nlo[i]) ^ pl[1])
            | (shrd_const::<1>(hi[i], nhi[i]) ^ ph[1])
            | (shrd_const::<2>(lo[i], nlo[i]) ^ pl[2])
            | (shrd_const::<2>(hi[i], nhi[i]) ^ ph[2])
            | (shrd_const::<3>(lo[i], nlo[i]) ^ pl[3])
            | (shrd_const::<3>(hi[i], nhi[i]) ^ ph[3])
            | (shrd_const::<4>(lo[i], nlo[i]) ^ pl[4])
            | (shrd_const::<4>(hi[i], nhi[i]) ^ ph[4])
            | (shrd_const::<5>(lo[i], nlo[i]) ^ pl[5])
            | (shrd_const::<5>(hi[i], nhi[i]) ^ ph[5]);
        out[i] = !m;
    }
    out
}

#[cold]
#[inline(never)]
fn finish_ref_lanes(
    c: [u64; 4],
    (lo, nlo, hi, nhi): ([u64; 4], [u64; 4], [u64; 4], [u64; 4]),
    pat: (&[u64], &[u64]),
    base_gw: usize,
    (out, found): (&mut [usize], &mut usize),
) -> bool {
    for lane in 0..4 {
        let mut cand = c[lane];
        if cand != 0 {
            let (cur, nxt) = ((lo[lane], hi[lane]), (nlo[lane], nhi[lane]));
            for k in 6..pat.0.len() {
                cand &= match_ref_k(cur, nxt, pat, k);
                if cand == 0 {
                    break;
                }
            }
            if cand != 0 && emit_cand_hits(cand, (base_gw + lane) << 6, out, found) {
                return true;
            }
        }
    }
    false
}

type Words4 = ([u64; 4], [u64; 4], [u64; 4], [u64; 4]);

trait ScanBlock: Copy {
    fn word_masks(blocks: &[Self], gw: usize) -> [u64; 4];
    fn ref_words4(t: [Self; 3]) -> Option<Words4>;
}

#[inline]
const fn pack_words4(p0: ([u64; 2], [u64; 2]), p1: ([u64; 2], [u64; 2]), p2: (u64, u64)) -> Words4 {
    (
        [p0.0[0], p0.0[1], p1.0[0], p1.0[1]],
        [p0.0[1], p1.0[0], p1.0[1], p2.0],
        [p0.1[0], p0.1[1], p1.1[0], p1.1[1]],
        [p0.1[1], p1.1[0], p1.1[1], p2.1],
    )
}

impl ScanBlock for Planes128 {
    #[inline]
    fn word_masks(blocks: &[Self], gw: usize) -> [u64; 4] {
        blocks
            .get(gw >> 1)
            .map_or(base_masks(0, 0), |p| base_masks(p.lo[gw & 1], p.hi[gw & 1]))
    }
    #[inline]
    fn ref_words4([a, b, c]: [Self; 3]) -> Option<Words4> {
        Some(pack_words4((a.lo, a.hi), (b.lo, b.hi), (c.lo[0], c.hi[0])))
    }
}

impl ScanBlock for RefAltCacheBlock {
    #[inline]
    fn word_masks(blocks: &[Self], gw: usize) -> [u64; 4] {
        blocks.get(gw >> 1).map_or(base_masks(0, 0), |b| {
            let w = gw & 1;
            dual_masks((b.ref_lo[w], b.ref_hi[w]), (b.alt_lo[w], b.alt_hi[w]))
        })
    }
    #[inline]
    fn ref_words4([a, b, c]: [Self; 3]) -> Option<Words4> {
        let ok = is_alt_free(&a)
            && is_alt_free(&b)
            && c.ref_lo[0] == c.alt_lo[0]
            && c.ref_hi[0] == c.alt_hi[0];
        ok.then(|| {
            pack_words4(
                (a.ref_lo, a.ref_hi),
                (b.ref_lo, b.ref_hi),
                (c.ref_lo[0], c.ref_hi[0]),
            )
        })
    }
}

fn scan_words_range<B: ScanBlock>(
    blocks: &[B],
    (gw_lo, gw_hi): (usize, usize),
    (s_lo, last_start): (usize, usize),
    pat: (&[u64], &[u64]),
    (out, found): (&mut [usize], &mut usize),
) -> bool {
    let (gw_start, gw_end) = (s_lo >> 6, last_start >> 6);
    let mut cur = B::word_masks(blocks, gw_lo);
    let b = (pat.0.len() >= 6).then(|| std::array::from_fn(|k| pat_base(pat, k)));
    for gw in gw_lo..=gw_hi {
        let nxt = B::word_masks(blocks, gw + 1);
        let mut cand = match b {
            Some(b6) => match_masks_k6(&cur, &nxt, b6),
            None => verify_masks_tail(&cur, &nxt, pat, 0, u64::MAX),
        };
        if gw == gw_start || gw == gw_end {
            cand &= word_cand_mask(gw << 6, s_lo, last_start);
        }
        if cand != 0 {
            if b.is_some() && pat.0.len() > 6 {
                cand = verify_masks_tail(&cur, &nxt, pat, 6, cand);
            }
            if cand != 0 && emit_cand_hits(cand, gw << 6, out, found) {
                return true;
            }
        }
        cur = nxt;
    }
    false
}

fn scan_vec4_blocks<B: ScanBlock>(
    blocks: &[B],
    range: (usize, usize),
    pat: (&[u64], &[u64]),
    out: &mut [usize],
) -> usize {
    let (gw_start, gw_end, mut found) = (range.0 >> 6, range.1 >> 6, 0usize);
    let pre_end = (gw_start + 1 + ((gw_start + 1) & 1))
        .saturating_sub(1)
        .min(gw_end);
    if scan_words_range(blocks, (gw_start, pre_end), range, pat, (out, &mut found)) {
        return found;
    }
    let (mut gw, mut blk) = (pre_end + 1, (pre_end + 1) >> 1);
    let blk_lim = (gw_end >> 1).min(blocks.len().saturating_sub(1));
    if blk + 2 <= blk_lim {
        let pat6 = (
            std::array::from_fn(|k| pat.0[k]),
            std::array::from_fn(|k| pat.1[k]),
        );
        let mut p0 = blocks[blk];
        while blk + 2 <= blk_lim {
            let (p1, p2) = (blocks[blk + 1], blocks[blk + 2]);
            let base_gw = blk << 1;
            let full = if let Some(w) = B::ref_words4([p0, p1, p2]) {
                let c = match4_k6((w.0, w.1), (w.2, w.3), pat6);
                (c[0] | c[1] | c[2] | c[3]) != 0
                    && finish_ref_lanes(c, w, pat, base_gw, (out, &mut found))
            } else {
                scan_words_range(
                    blocks,
                    (base_gw, base_gw + 3),
                    range,
                    pat,
                    (out, &mut found),
                )
            };
            if full {
                return found;
            }
            (p0, blk) = (p2, blk + 2);
        }
        gw = blk << 1;
    }
    if gw <= gw_end {
        scan_words_range(blocks, (gw, gw_end), range, pat, (out, &mut found));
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
#[path = "ref_planes_tests.rs"]
mod tests;
