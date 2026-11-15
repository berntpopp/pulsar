//! Abridged alignment: `SplicedLocusTemplate`, cryptic VCF splice masks, and horizontal AVX-512 cascade.
#![allow(
    clippy::similar_names,
    reason = "canonical lo/hi dual-bitplane and donor/acceptor dinucleotide variable names"
)]

use crate::aligner::{MAX_MATE_SPANS, MateAlignment};
use crate::index::RefAltCacheBlock;
pub use crate::realign_myers::{GappedIndelHit, PlanePair, realign_abridged_gapped};
pub use crate::realign_split::best_range_indel_split;
pub use crate::realign_tiled::{
    align_tiled_short_read, merge_tiled_mate_alignments, split_into_packed_tiles,
};
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::AlignedSpan;
use crate::{realign_myers, realign_tier0};

/// Maximum concatenated exonic bases stored in an L1d-resident `SplicedLocusTemplate` (`5 * 64 = 320` bp).
pub const MAX_TEMPLATE_LEN: usize = 320;

/// Tier of the abridged realignment cascade that resolved a bucketed read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RealignTier {
    /// Tier 0: 8-read horizontal AVX-512 `u64x8` funnel-shift (`_mm512_shrdv_epi64` + `_mm512_popcnt_epi64`) + dual-bitplane VCF Hamming (`0` indels).
    Tier0HammingVcf,
    /// Tier 1A: Bit-parallel `XOR + tzcnt` Micro-WFA (`s <= 3` indels/edits).
    Tier1AMicroWfa,
    /// Tier 1B: 8-read horizontal AVX-512 `u64x8` 192-bit semi-global Myers (`vpternlogq`).
    Tier1BHorizontalMyers,
    /// Tier 2: Residual divergent tail (`edit_distance > max_band_edits`), requiring split/cryptic rescue.
    Tier2DivergentTail,
}

/// Compact L1d-resident dual-allele spliced exonic template (`200 bytes` of dual 2-bit bitplanes + valid mask).
#[repr(C, align(64))]
#[derive(Debug, Clone)]
pub struct SplicedLocusTemplate {
    /// Bit 0 of major/reference exonic allele (`5 * 64 = 320` bp).
    pub ref_lo: [u64; 5],
    /// Bit 1 of major/reference exonic allele.
    pub ref_hi: [u64; 5],
    /// Bit 0 of minor/VCF-ALT exonic allele (`equals ref_lo` at non-SNP bases).
    pub alt_lo: [u64; 5],
    /// Bit 1 of minor/VCF-ALT exonic allele (`equals ref_hi` at non-SNP bases).
    pub alt_hi: [u64; 5],
    /// `1` iff template base is unambiguous `A/C/G/T` (`0` over reference `N` runs).
    pub valid_mask: [u64; 5],
    /// Valid template length in bp (`<= 320`).
    pub len: u16,
}

impl SplicedLocusTemplate {
    /// Construct a dual-bitplane `SplicedLocusTemplate` from Reference and VCF-ALT ASCII sequences.
    #[must_use]
    pub fn from_ref_alt_ascii(ref_seq: &[u8], alt_seq: &[u8]) -> Self {
        let n = ref_seq.len().min(alt_seq.len()).min(MAX_TEMPLATE_LEN);
        let mut ref_lo = [0u64; 5];
        let mut ref_hi = [0u64; 5];
        let mut alt_lo = [0u64; 5];
        let mut alt_hi = [0u64; 5];
        let mut valid_mask = [0u64; 5];

        for i in 0..n {
            let w = i >> 6;
            let b = i & 63;
            let (r0, r1, r_ok) = base_to_bits(ref_seq[i]);
            let (a0, a1, a_ok) = base_to_bits(alt_seq[i]);
            ref_lo[w] |= r0 << b;
            ref_hi[w] |= r1 << b;
            alt_lo[w] |= a0 << b;
            alt_hi[w] |= a1 << b;
            if r_ok && a_ok {
                valid_mask[w] |= 1u64 << b;
            }
        }
        #[expect(clippy::cast_possible_truncation, reason = "n <= 320 fits in u16")]
        let len = n as u16;
        Self {
            ref_lo,
            ref_hi,
            alt_lo,
            alt_hi,
            valid_mask,
            len,
        }
    }

    /// Return template length clamped to [`MAX_TEMPLATE_LEN`] (`<= 320` bp).
    #[inline]
    #[must_use]
    pub const fn valid_len(&self) -> usize {
        if (self.len as usize) < MAX_TEMPLATE_LEN {
            self.len as usize
        } else {
            MAX_TEMPLATE_LEN
        }
    }

    /// Extract a 64-bit window from a 5-word template plane at base offset `offset` (`0..320`).
    #[inline]
    #[must_use]
    pub const fn extract_u64(plane: &[u64; 5], offset: usize) -> u64 {
        let w = offset >> 6;
        if w >= 5 {
            return 0;
        }
        let b = offset & 63;
        let low = plane[w] >> b;
        if b == 0 || w + 1 >= 5 {
            low
        } else {
            low | (plane[w + 1] << (64 - b))
        }
    }

    /// Return `true` iff `base_2bit` (`lo, hi`) matches either `Ref` or `VCF Alt` at template `pos`.
    #[inline]
    #[must_use]
    pub const fn matches_at(&self, pos: usize, q_lo: u64, q_hi: u64) -> bool {
        if pos >= MAX_TEMPLATE_LEN {
            return false;
        }
        let w = pos >> 6;
        let b = pos & 63;
        if ((self.valid_mask[w] >> b) & 1) == 0 {
            return false;
        }
        let r_eq = (((self.ref_lo[w] >> b) & 1) == q_lo) && (((self.ref_hi[w] >> b) & 1) == q_hi);
        let a_eq = (((self.alt_lo[w] >> b) & 1) == q_lo) && (((self.alt_hi[w] >> b) & 1) == q_hi);
        r_eq || a_eq
    }
}

/// Bucketed read paired with its anchor-derived 5' stagger offset on `SplicedLocusTemplate`.
#[derive(Debug, Clone, Copy)]
pub struct BucketReadQuery {
    /// Dual-bitplane packed query read (`<= 192` bp).
    pub read: PackedRead2Bit,
    /// Expected 0-based start offset on `SplicedLocusTemplate`.
    pub stagger_offset: u16,
}

/// Verification outcome for a single bucketed read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BucketVerifyResult {
    /// Non-VCF edit distance (`0` at both Ref and known VCF SNP alleles).
    pub edit_distance: u8,
    /// Count of known VCF ALT-allele bases observed (recorded on Tier-0 direct hits).
    pub vcf_alt_matches: u8,
    /// Cascade tier that solved this read.
    pub tier: RealignTier,
}

/// Bitmasks of canonical `GT` donors and `AG` acceptors across a 128-bp `RefAltCacheBlock`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CrypticSpliceMasks {
    /// Canonical `GT` donor start bits present in primary `GRCh38` reference.
    pub ref_donor_gt: [u64; 2],
    /// Novel canonical `GT` donor start bits created exclusively by a patient VCF ALT allele.
    pub novel_vcf_donor_gt: [u64; 2],
    /// Canonical `AG` acceptor start bits present in primary `GRCh38` reference.
    pub ref_acceptor_ag: [u64; 2],
    /// Novel canonical `AG` acceptor start bits created exclusively by a patient VCF ALT allele.
    pub novel_vcf_acceptor_ag: [u64; 2],
}

/// Discover canonical `GT` donors and `AG` acceptors across both Reference and VCF-ALT bitplanes in `O(1)`.
#[must_use]
pub const fn discover_vcf_cryptic_splice_masks(block: &RefAltCacheBlock) -> CrypticSpliceMasks {
    let (mut r_d, mut n_d, mut r_a, mut n_a) = ([0u64; 2], [0u64; 2], [0u64; 2], [0u64; 2]);
    let mut w = 0usize;
    while w < 2 {
        let (rl, rh, al, ah) = (
            block.ref_lo[w],
            block.ref_hi[w],
            block.alt_lo[w],
            block.alt_hi[w],
        );
        let (is_g_ref, is_t_ref, is_a_ref) = (!rl & rh, rl & rh, !rl & !rh);
        let (is_g_any, is_t_any, is_a_any) = (
            is_g_ref | (!al & ah),
            is_t_ref | (al & ah),
            is_a_ref | (!al & !ah),
        );
        let (rl1, rh1, al1, ah1) = (
            block.ref_lo[1],
            block.ref_hi[1],
            block.alt_lo[1],
            block.alt_hi[1],
        );
        let next_t_ref = if w == 0 { (rl1 & rh1) << 63 } else { 0 };
        let next_t_any = if w == 0 {
            ((rl1 & rh1) | (al1 & ah1)) << 63
        } else {
            0
        };
        let next_g_ref = if w == 0 { (!rl1 & rh1) << 63 } else { 0 };
        let next_g_any = if w == 0 {
            ((!rl1 & rh1) | (!al1 & ah1)) << 63
        } else {
            0
        };
        let (d_ref, d_any) = (
            is_g_ref & ((is_t_ref >> 1) | next_t_ref),
            is_g_any & ((is_t_any >> 1) | next_t_any),
        );
        let (a_ref, a_any) = (
            is_a_ref & ((is_g_ref >> 1) | next_g_ref),
            is_a_any & ((is_g_any >> 1) | next_g_any),
        );
        (r_d[w], n_d[w], r_a[w], n_a[w]) = (d_ref, d_any & !d_ref, a_ref, a_any & !a_ref);
        w += 1;
    }
    CrypticSpliceMasks {
        ref_donor_gt: r_d,
        novel_vcf_donor_gt: n_d,
        ref_acceptor_ag: r_a,
        novel_vcf_acceptor_ag: n_a,
    }
}

/// Run PULSAR's 3-tier horizontal Zen 5 AVX-512 abridged verification cascade over a bucket.
#[must_use]
pub fn verify_bucket_cascade(
    tpl: &SplicedLocusTemplate,
    queries: &[BucketReadQuery],
    max_tier0_subs: u8,
    band: u8,
) -> Vec<BucketVerifyResult> {
    let mut out = vec![
        BucketVerifyResult {
            edit_distance: u8::MAX,
            vcf_alt_matches: 0,
            tier: RealignTier::Tier2DivergentTail,
        };
        queries.len()
    ];
    realign_tier0::run_tier0_batches(tpl, queries, max_tier0_subs, &mut out);
    let pending = realign_tier0::run_tier1a_pending(tpl, queries, band, &mut out);
    realign_myers::run_tier1b_batches(tpl, queries, &pending, band, &mut out);
    out
}

/// Zero-allocation stack verification of a single candidate [`BucketReadQuery`].
#[inline]
#[must_use]
pub fn verify_single_query(
    tpl: &SplicedLocusTemplate,
    query: &BucketReadQuery,
    max_tier0_subs: u8,
    band: u8,
) -> BucketVerifyResult {
    let mut res = BucketVerifyResult {
        edit_distance: u8::MAX,
        vcf_alt_matches: 0,
        tier: RealignTier::Tier2DivergentTail,
    };
    realign_tier0::tier0_scalar_one(tpl, query, max_tier0_subs, &mut res);
    if res.edit_distance != u8::MAX {
        return res;
    }
    if let Some(d) = realign_tier0::try_tier1a_microwfa_k3(tpl, query, band) {
        res.edit_distance = d;
        res.tier = RealignTier::Tier1AMicroWfa;
        return res;
    }
    realign_myers::solve_tier1b_scalar(tpl, query, band, &mut res);
    res
}

/// Exact scalar semi-global dual-allele DP oracle over `tpl[delta - band .. delta + m + band)` (Smoke Test 3).
#[must_use]
pub fn verify_read_banded_edit_oracle(
    tpl: &SplicedLocusTemplate,
    query: &BucketReadQuery,
    band: u8,
) -> u8 {
    let m = usize::from(query.read.len);
    if m == 0 {
        return 0;
    }
    let delta = usize::from(query.stagger_offset);
    let b = usize::from(band);
    let t_start = delta.saturating_sub(b);
    let t_end = (delta + m + b).min(tpl.valid_len());
    if t_start >= t_end {
        #[expect(clippy::cast_possible_truncation, reason = "m <= 192 fits in u8")]
        return m as u8;
    }

    let mut prev: Vec<u16> = (0..=u16::from(query.read.len)).collect();
    let mut curr = vec![0u16; m + 1];
    let mut best = prev[m];

    for t_pos in t_start..t_end {
        curr[0] = 0; // Free leading gap inside `[delta - band .. delta + m + band)`
        for i in 1..=m {
            let qi = i - 1;
            let q_valid = ((query.read.n_mask[qi >> 6] >> (qi & 63)) & 1) == 0;
            let q_lo = (query.read.seq_lo[qi >> 6] >> (qi & 63)) & 1;
            let q_hi = (query.read.seq_hi[qi >> 6] >> (qi & 63)) & 1;
            let sub_cost = u16::from(!q_valid || !tpl.matches_at(t_pos, q_lo, q_hi));
            let diag = prev[i - 1] + sub_cost;
            let up = curr[i - 1] + 1;
            let left = prev[i] + 1;
            curr[i] = diag.min(up).min(left);
        }
        best = best.min(curr[m]);
        core::mem::swap(&mut prev, &mut curr);
    }
    #[expect(
        clippy::cast_possible_truncation,
        reason = "best <= m <= 192 fits in u8"
    )]
    let out = best as u8;
    out
}

const fn base_to_bits(b: u8) -> (u64, u64, bool) {
    match b | 0x20 {
        b'a' => (0, 0, true),
        b'c' => (1, 0, true),
        b'g' => (0, 1, true),
        b't' | b'u' => (1, 1, true),
        _ => (0, 0, false),
    }
}

impl MateAlignment {
    /// Clear inline indel slots (both primary and spare `spans` slot).
    #[inline]
    pub const fn clear_indels(&mut self) {
        (self.indel_r_pos, self.indel_delta) = (0, 0);
        if (self.span_cnt as usize) < MAX_MATE_SPANS {
            self.spans[MAX_MATE_SPANS - 1].matched_bases = 0;
        }
    }

    /// Append an inline indel `(r_pos_u16, delta)` into primary or extra indel slot (`<= 65535` bp).
    #[inline]
    #[expect(clippy::cast_possible_truncation, reason = "r_pos < 255 fits in u8")]
    pub const fn push_indel_u16(&mut self, r_pos: u16, delta: i8) {
        use crate::aligner_mate::EXTRA_INDEL_TAG;
        if delta == 0 {
            return;
        }
        if self.indel_delta == 0 {
            if r_pos < 255 {
                (self.indel_r_pos, self.indel_delta) = (r_pos as u8, delta);
            } else {
                self.ensure_spare_span_slot();
                (self.indel_r_pos, self.indel_delta) = (u8::MAX, delta);
                self.spans[MAX_MATE_SPANS - 1] =
                    AlignedSpan::new((r_pos as u32) << 16, 0, EXTRA_INDEL_TAG);
            }
        } else {
            self.set_extra_indel(r_pos, delta);
        }
    }

    /// Append an inline indel `(r_pos, delta)` into primary or extra indel slot.
    #[inline]
    pub const fn push_indel(&mut self, r_pos: u8, delta: i8) {
        self.push_indel_u16(r_pos as u16, delta);
    }

    /// Compute the 3' aligned read position from `r_start`, exonic spans, and inline indels.
    #[inline]
    #[must_use]
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped >= 0"
    )]
    pub const fn span_read_end(&self) -> u16 {
        if self.span_cnt == 0 {
            return self.r_end as u16;
        }
        let (mut bp, mut i, n) = (0i32, 0usize, self.span_cnt as usize);
        while i < n && i < MAX_MATE_SPANS {
            bp += self.spans[i]
                .end
                .saturating_sub(self.spans[i].start)
                .cast_signed();
            i += 1;
        }
        let (arr, n_ind) = self.indels_u16();
        let mut j = 0usize;
        while j < n_ind {
            bp -= arr[j].1 as i32;
            j += 1;
        }
        let end = (self.r_start as i32) + bp;
        if end > 0 { end as u16 } else { 0 }
    }

    /// Map a gap-free read offset (`r_start` + genomic span bases walked) past the inline indels;
    /// `None` when that genomic base is deleted from the read.
    pub(crate) fn read_offset_past_indels(&self, mut q: usize) -> Option<usize> {
        let (inds, n) = self.indels_u16();
        for &(rp, d) in &inds[..n] {
            let (rp, len) = (usize::from(rp), usize::from(d.unsigned_abs()));
            if rp > q {
                break;
            }
            if d > 0 && q < rp + len {
                return None;
            } else if d > 0 {
                q -= len;
            } else {
                q += len;
            }
        }
        Some(q)
    }

    /// Return the 3' aligned read position in bp (`> 255` supported via span + indel sum).
    #[inline]
    #[must_use]
    pub const fn r_end_u16(&self) -> u16 {
        if self.r_end < u8::MAX || self.span_cnt == 0 {
            return self.r_end as u16;
        }
        let end = self.span_read_end();
        if end > (self.r_end as u16) {
            end
        } else {
            self.r_end as u16
        }
    }
}

const VWIN_CHUNK_LEN: usize = 192;
const VWIN_CHUNK_STRIDE: usize = VWIN_CHUNK_LEN - SYNCMER_K;

pub(crate) fn collect_single_window_seeds(
    win: &crate::aligner::VirtualTranscriptWindow,
    win_id: u32,
    sync_buf: &mut Vec<crate::seq::Syncmer2Bit>,
    seeds: &mut Vec<(u64, u8, u32, bool)>,
) {
    let tpl_len = usize::from(win.template.len);
    if tpl_len < SYNCMER_K {
        return;
    }
    let has_alt =
        win.template.alt_lo != win.template.ref_lo || win.template.alt_hi != win.template.ref_hi;
    let n_chunks = (tpl_len - SYNCMER_K + 1).div_ceil(VWIN_CHUNK_STRIDE);
    for ci in 0..n_chunks {
        let (start, is_last) = (ci * VWIN_CHUNK_STRIDE, ci + 1 == n_chunks);
        let len = (tpl_len - start).min(VWIN_CHUNK_LEN);
        append_vwin_chunk_seeds(win, win_id, (start, len, is_last, false), sync_buf, seeds);
        if has_alt {
            append_vwin_chunk_seeds(win, win_id, (start, len, is_last, true), sync_buf, seeds);
        }
    }
}

fn append_vwin_chunk_seeds(
    win: &crate::aligner::VirtualTranscriptWindow,
    win_id: u32,
    (start, len, is_last, use_alt): (usize, usize, bool, bool),
    sync_buf: &mut Vec<crate::seq::Syncmer2Bit>,
    seeds: &mut Vec<(u64, u8, u32, bool)>,
) {
    crate::seq::extract_2bit_syncmers_into(
        &win.template.decode_chunk(start, len, use_alt),
        sync_buf,
    );
    for &sm in &*sync_buf {
        let r = usize::from(sm.pos);
        if (r < VWIN_CHUNK_STRIDE || is_last)
            && crate::aligner_mate::spans_virtual_junction(&win.segments, start + r, SYNCMER_K)
            && (!use_alt || win.template.has_snp_in(start + r, SYNCMER_K))
            && let Ok(tp_u16) = u16::try_from(start + r)
            && let Some(coord) = crate::aligner::pack_virtual_coord(win_id, tp_u16)
        {
            seeds.push((sm.canonical_hash, 0, coord, sm.is_revcomp));
        }
    }
}
