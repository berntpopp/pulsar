//! 4-word bitplane pattern scan, compiled for AVX2 and chosen at runtime.
#![allow(
    unsafe_code,
    reason = "calls a `target_feature(avx2)` function after detection"
)]

use super::{ScanBlock, finish_ref_lanes, scan_words_range, shrd_const};

/// [`scan_vec4_blocks`] compiled for AVX2; `None` if the CPU lacks it.
#[inline]
pub(super) fn scan_vec4_avx2<B: ScanBlock>(
    blocks: &[B],
    range: (usize, usize),
    pat: (&[u64], &[u64]),
    out: &mut [usize],
) -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified at runtime just above.
        return Some(unsafe { avx2(blocks, range, pat, out) });
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (blocks, range, pat, out);
    None
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn avx2<B: ScanBlock>(
    blocks: &[B],
    range: (usize, usize),
    pat: (&[u64], &[u64]),
    out: &mut [usize],
) -> usize {
    scan_vec4_blocks(blocks, range, pat, out)
}

/// 4-word (`256 bp`) straight-line 6-mer filter; auto-vectorizes cleanly to 256-bit AVX2 with
/// zero YMM register spills (`4` data + `12` pattern constants = `16` YMM regs).
#[expect(
    clippy::inline_always,
    reason = "must inline into the `avx2` caller to be compiled for AVX2"
)]
#[inline(always)]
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

#[expect(
    clippy::inline_always,
    reason = "must inline into the `avx2` caller to be compiled for AVX2"
)]
#[inline(always)]
pub(super) fn scan_vec4_blocks<B: ScanBlock>(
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
