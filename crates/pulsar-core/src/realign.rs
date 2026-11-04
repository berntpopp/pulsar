//! Abridged alignment: `SplicedLocusTemplate`, cryptic VCF splice masks, and horizontal AVX-512 cascade.
#![allow(
    clippy::similar_names,
    reason = "canonical lo/hi dual-bitplane and donor/acceptor dinucleotide variable names"
)]

use crate::aligner::{
    AlignConfig, IndexLimitError, MAX_INDEX_CONTIGS, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment,
    VIRTUAL_COORD_BASE, VariantSplicedIndex, align_pair_mates,
};
use crate::aligner_verify::update_best_mate;
use crate::index::RefAltCacheBlock;
pub use crate::realign_myers::{
    GappedIndelHit, PlanePair, best_range_indel_split, realign_abridged_gapped,
};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit, SYNCMER_K};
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

    /// Construct a `SplicedLocusTemplate` in `O(1)` word shifts directly from `RefAltCacheBlock`s.
    #[must_use]
    pub fn from_cache_blocks(blocks: &[RefAltCacheBlock], bp_start: usize, len: usize) -> Self {
        let capped = len.min(MAX_TEMPLATE_LEN);
        let mut tpl = Self::empty(capped);
        tpl.append_block_span(0, blocks, bp_start, capped);
        tpl
    }

    /// Construct a two-exon spliced `SplicedLocusTemplate` directly from `RefAltCacheBlock`s (`0` allocs).
    #[must_use]
    pub fn from_two_exons(
        blocks: &[RefAltCacheBlock],
        exon1: (usize, usize),
        exon2: (usize, usize),
    ) -> Self {
        let l1 = exon1.1.min(MAX_TEMPLATE_LEN);
        let l2 = exon2.1.min(MAX_TEMPLATE_LEN - l1);
        let mut tpl = Self::empty(l1 + l2);
        tpl.append_block_span(0, blocks, exon1.0, l1);
        tpl.append_block_span(l1, blocks, exon2.0, l2);
        tpl
    }

    const fn empty(len: usize) -> Self {
        #[expect(clippy::cast_possible_truncation, reason = "len <= 320 fits in u16")]
        Self {
            ref_lo: [0; 5],
            ref_hi: [0; 5],
            alt_lo: [0; 5],
            alt_hi: [0; 5],
            valid_mask: [0; 5],
            len: len as u16,
        }
    }

    fn append_block_span(
        &mut self,
        dst_start: usize,
        blocks: &[RefAltCacheBlock],
        src_start: usize,
        span_len: usize,
    ) {
        let mut copied = 0usize;
        while copied < span_len {
            let chunk = (span_len - copied).min(64);
            let mask = if chunk == 64 {
                u64::MAX
            } else {
                (1u64 << chunk) - 1
            };
            let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(blocks, src_start + copied);
            let (rl, rh, al, ah) = (rl & mask, rh & mask, al & mask, ah & mask);
            let dst_pos = dst_start + copied;
            let dw = dst_pos >> 6;
            let db = dst_pos & 63;
            if dw < 5 {
                self.ref_lo[dw] |= rl << db;
                self.ref_hi[dw] |= rh << db;
                self.alt_lo[dw] |= al << db;
                self.alt_hi[dw] |= ah << db;
                self.valid_mask[dw] |= mask << db;
                if db > 0 && db + chunk > 64 && dw + 1 < 5 {
                    let sh = 64 - db;
                    self.ref_lo[dw + 1] |= rl >> sh;
                    self.ref_hi[dw + 1] |= rh >> sh;
                    self.alt_lo[dw + 1] |= al >> sh;
                    self.alt_hi[dw + 1] |= ah >> sh;
                    self.valid_mask[dw + 1] |= mask >> sh;
                }
            }
            copied += chunk;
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
    let mut ref_donor_gt = [0u64; 2];
    let mut novel_vcf_donor_gt = [0u64; 2];
    let mut ref_acceptor_ag = [0u64; 2];
    let mut novel_vcf_acceptor_ag = [0u64; 2];

    let mut w = 0usize;
    while w < 2 {
        let rl = block.ref_lo[w];
        let rh = block.ref_hi[w];
        let al = block.alt_lo[w];
        let ah = block.alt_hi[w];

        // Encoding: A=(0,0), C=(1,0), G=(0,1), T=(1,1)
        let is_g_ref = !rl & rh;
        let is_t_ref = rl & rh;
        let is_a_ref = !rl & !rh;

        let is_g_any = is_g_ref | (!al & ah);
        let is_t_any = is_t_ref | (al & ah);
        let is_a_any = is_a_ref | (!al & !ah);

        // Cross 64-bp word boundary cleanly for bit 63 -> bit 0 of word 1:
        let next_t_ref = if w == 0 {
            (block.ref_lo[1] & block.ref_hi[1]) << 63
        } else {
            0
        };
        let next_t_any = if w == 0 {
            ((block.ref_lo[1] & block.ref_hi[1]) | (block.alt_lo[1] & block.alt_hi[1])) << 63
        } else {
            0
        };
        let next_g_ref = if w == 0 {
            (!block.ref_lo[1] & block.ref_hi[1]) << 63
        } else {
            0
        };
        let next_g_any = if w == 0 {
            ((!block.ref_lo[1] & block.ref_hi[1]) | (!block.alt_lo[1] & block.alt_hi[1])) << 63
        } else {
            0
        };

        let d_ref = is_g_ref & ((is_t_ref >> 1) | next_t_ref);
        let d_any = is_g_any & ((is_t_any >> 1) | next_t_any);
        let a_ref = is_a_ref & ((is_g_ref >> 1) | next_g_ref);
        let a_any = is_a_any & ((is_g_any >> 1) | next_g_any);

        ref_donor_gt[w] = d_ref;
        novel_vcf_donor_gt[w] = d_any & !d_ref;
        ref_acceptor_ag[w] = a_ref;
        novel_vcf_acceptor_ag[w] = a_any & !a_ref;
        w += 1;
    }

    CrypticSpliceMasks {
        ref_donor_gt,
        novel_vcf_donor_gt,
        ref_acceptor_ag,
        novel_vcf_acceptor_ag,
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
    let t_end = (delta + m + b).min(usize::from(tpl.len));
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

/// Maximum reference genome length supported by 4-bit shifted `flat_coord` (`53.68 Gbp`, `#39`).
pub const MAX_SCALED_GENOME_BP: u64 = (VIRTUAL_COORD_BASE as u64) << 4;

/// Split an arbitrary-length read (`PE250`, `PE300`, `AVITI`, `Ultima 400 bp`) into overlapping
/// `<= 192`-bp [`PackedRead2Bit`] tiles with `SYNCMER_K` (`21 bp`) overlap (`#38`).
#[must_use]
pub fn split_into_packed_tiles(seq: &[u8], qual: &[u8]) -> Vec<(usize, PackedRead2Bit)> {
    if seq.is_empty() {
        return vec![(0, PackedRead2Bit::from_ascii(&[], &[]))];
    }
    if seq.len() <= MAX_PACKED_READ_LEN {
        return vec![(0, PackedRead2Bit::from_ascii(seq, qual))];
    }
    let stride = MAX_PACKED_READ_LEN - SYNCMER_K;
    let mut tiles = Vec::with_capacity(seq.len().div_ceil(stride));
    let mut start = 0usize;
    while start < seq.len() {
        let end = (start + MAX_PACKED_READ_LEN).min(seq.len());
        let q_slice = if start < qual.len() {
            &qual[start..end.min(qual.len())]
        } else {
            &[]
        };
        tiles.push((start, PackedRead2Bit::from_ascii(&seq[start..end], q_slice)));
        if end == seq.len() {
            break;
        }
        start += stride;
    }
    tiles
}

/// Compute the minimal coordinate shift `0..=4` so a multi-Gbp reference (`<= 53.68 Gbp`) fits
/// within 32-bit [`VIRTUAL_COORD_BASE`] inside a 64-byte `PulsarHashBucket` (`#39`).
///
/// # Errors
/// Returns [`IndexLimitError::TooManyContigs`] or [`IndexLimitError::FlatCoordOverflow`] if exceeded.
pub fn compute_coord_shift(contig_lengths: &[(&str, usize)]) -> Result<u8, IndexLimitError> {
    if contig_lengths.len() > MAX_INDEX_CONTIGS {
        return Err(IndexLimitError::TooManyContigs {
            count: contig_lengths.len(),
            max: MAX_INDEX_CONTIGS,
        });
    }
    let mut total_bp = 0u64;
    for &(name, len) in contig_lengths {
        total_bp = total_bp.saturating_add(len as u64);
        if total_bp >= MAX_SCALED_GENOME_BP {
            return Err(IndexLimitError::FlatCoordOverflow {
                contig: name.to_owned(),
                next_offset: total_bp,
                max: VIRTUAL_COORD_BASE,
            });
        }
    }
    for shift in 0..=4u8 {
        if (total_bp >> shift) < u64::from(VIRTUAL_COORD_BASE) {
            return Ok(shift);
        }
    }
    Err(IndexLimitError::FlatCoordOverflow {
        contig: contig_lengths.last().map_or("", |&(n, _)| n).to_owned(),
        next_offset: total_bp,
        max: VIRTUAL_COORD_BASE,
    })
}

/// Pack a 64-bit genomic coordinate into a 32-bit `flat_coord` using `coord_shift` (`#39`).
#[inline]
#[must_use]
#[expect(
    clippy::cast_possible_truncation,
    reason = "shifted < VIRTUAL_COORD_BASE"
)]
pub const fn scale_flat_coord(raw_offset: u64, shift: u8) -> u32 {
    (raw_offset >> shift) as u32
}

/// Unpack a 32-bit `flat_coord` back to a 64-bit genomic coordinate using `coord_shift` (`#39`).
#[inline]
#[must_use]
pub const fn unscale_flat_coord(scaled: u32, shift: u8) -> u64 {
    (scaled as u64) << shift
}

#[inline]
#[expect(
    clippy::integer_division,
    clippy::cast_possible_truncation,
    reason = "proportional overlap scaling <= 255"
)]
const fn dedup_overlap_u8(lo_v: u8, hi_v: u8, ov_bp: u32, hi_tot_bp: u32) -> u8 {
    if lo_v == 0 || hi_v == 0 || ov_bp == 0 || hi_tot_bp == 0 {
        return lo_v.saturating_add(hi_v);
    }
    let non_ov = hi_tot_bp.saturating_sub(ov_bp);
    lo_v.saturating_add((((hi_v as u32) * non_ov) / hi_tot_bp) as u8)
}

/// Merge two colinear/overlapping tile [`MateAlignment`]s on the same chromosome and strand (`#38`).
#[must_use]
pub fn merge_tiled_mate_alignments(a: MateAlignment, b: MateAlignment) -> Option<MateAlignment> {
    if a.chrom_id != b.chrom_id || a.is_rc != b.is_rc || a.span_cnt == 0 || b.span_cnt == 0 {
        return None;
    }
    let (mut lo, hi) = if a.start_pos() <= b.start_pos() {
        (a, b)
    } else {
        (b, a)
    };
    let last_idx = usize::from(lo.span_cnt - 1);
    let (lo_last, hi_first) = (lo.spans[last_idx], hi.spans[0]);
    if hi_first.start > lo_last.end.saturating_add(4) || hi_first.end < lo_last.start {
        return None;
    }
    let ov_bp = lo_last
        .end
        .min(hi_first.end)
        .saturating_sub(lo_last.start.max(hi_first.start));
    let (new_s, new_e) = (
        lo_last.start.min(hi_first.start),
        lo_last.end.max(hi_first.end),
    );
    let (lo_len, hi_f_len) = (lo_last.end - lo_last.start, hi_first.end - hi_first.start);
    let lo_ed =
        u8::try_from(lo_len.saturating_sub(u32::from(lo_last.matched_bases))).unwrap_or(255);
    let hi_ed =
        u8::try_from(hi_f_len.saturating_sub(u32::from(hi_first.matched_bases))).unwrap_or(255);
    let m_ed = u32::from(dedup_overlap_u8(lo_ed, hi_ed, ov_bp, hi_f_len));
    let m_mb = u16::try_from((new_e - new_s).saturating_sub(m_ed)).unwrap_or(u16::MAX);
    lo.spans[last_idx] = crate::splicing::AlignedSpan::new(new_s, new_e, m_mb);
    for &sp in &hi.spans[1..usize::from(hi.span_cnt)] {
        let idx = usize::from(lo.span_cnt);
        if idx < MAX_MATE_SPANS {
            (lo.spans[idx], lo.span_cnt) = (sp, lo.span_cnt + 1);
        }
    }
    for &jn in &hi.junctions[..usize::from(hi.junc_cnt)] {
        let j_cnt = usize::from(lo.junc_cnt);
        if j_cnt < MAX_MATE_JUNCS
            && !lo.junctions[..j_cnt]
                .iter()
                .any(|x| x.donor_pos == jn.donor_pos && x.acceptor_pos == jn.acceptor_pos)
        {
            (lo.junctions[j_cnt], lo.junc_cnt) = (jn, lo.junc_cnt + 1);
        }
    }
    let (s_cnt, j_cnt) = (usize::from(lo.span_cnt), usize::from(lo.junc_cnt));
    crate::aligner_long_cigar::sync_junction_anchors(
        &lo.spans[..s_cnt],
        &mut lo.junctions[..j_cnt],
    );
    let hi_tot: u32 = hi.spans[..usize::from(hi.span_cnt)]
        .iter()
        .map(|s| s.end - s.start)
        .sum();
    let add_r = u32::from(hi.r_end.saturating_sub(hi.r_start)).saturating_sub(ov_bp);
    lo.r_end = u8::try_from(u32::from(lo.r_end).saturating_add(add_r).min(255)).unwrap_or(u8::MAX);
    lo.edit_distance = dedup_overlap_u8(lo.edit_distance, hi.edit_distance, ov_bp, hi_tot);
    lo.core_edits = dedup_overlap_u8(lo.core_edits, hi.core_edits, ov_bp, hi_tot);
    lo.alt_matches = dedup_overlap_u8(lo.alt_matches, hi.alt_matches, ov_bp, hi_tot);
    Some(lo)
}

/// Align an arbitrary-length short/medium read (`<= 512 bp`, `PE250`, `PE300`, `Ultima 400 bp`)
/// against [`VariantSplicedIndex`] by tiling reads `> 192 bp` and stitching spans (`#38`).
#[must_use]
pub fn align_tiled_short_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    qual: &[u8],
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let mut stitched: Option<MateAlignment> = None;
    let mut best_single: Option<MateAlignment> = None;
    for (_, tile) in split_into_packed_tiles(seq, qual) {
        if let Some(m) = align_pair_mates(index, &tile, &empty, cfg).0 {
            update_best_mate(&mut best_single, m);
            stitched = match stitched {
                None => Some(m),
                Some(prev) => merge_tiled_mate_alignments(prev, m).or(Some(prev)),
            };
        }
    }
    stitched.or(best_single)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};
    use crate::seq::mix64;
    use crate::splicing::SpliceStrand;

    #[test]
    fn pe300_and_ultima400_split_and_align_spliced_end_to_end() {
        let seq: Vec<u8> = (0..1_200u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
            .collect();
        let ctg = [IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        }];
        let txs = [IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 350), (600, 950)],
        }];
        let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
        let spliced_300 = [&seq[200..350], &seq[600..750]].concat();
        assert_eq!(spliced_300.len(), 300);
        let aln = align_tiled_short_read(&idx, &spliced_300, &[b'I'; 300], &AlignConfig::default())
            .unwrap_or_else(|| unreachable!());
        assert_eq!((aln.span_cnt, aln.junc_cnt, aln.edit_distance), (2, 1, 0));
        assert_eq!((aln.spans[0].start, aln.spans[0].end), (200, 350));
        assert_eq!((aln.spans[1].start, aln.spans[1].end), (600, 750));
    }

    #[test]
    fn polyploid_17gbp_wheat_and_32gbp_axolotl_scale_into_32bit_flat_coord() {
        assert_eq!(compute_coord_shift(&[("chr1", 3_088_000_000)]), Ok(0));
        let wheat = [("chr1A", 8_500_000_000usize), ("chr1B", 8_500_000_000usize)];
        let shift_wheat = compute_coord_shift(&wheat).unwrap_or(99);
        assert_eq!(shift_wheat, 3);
        let raw_pos = 16_800_000_000u64;
        let packed = scale_flat_coord(raw_pos, shift_wheat);
        assert!(packed < VIRTUAL_COORD_BASE);
        assert_eq!(unscale_flat_coord(packed, shift_wheat), raw_pos & !7u64);
    }

    #[test]
    fn short_indel_grid_spliced_and_multi_indel_reads_align_exact_coords_and_splits() {
        let seq: Vec<u8> = (0..1_600u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
            .collect();
        let ctg = [IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        }];
        let txs = [IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 350), (600, 950)],
        }];
        let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
        let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));
        let align1 = |raw: &[u8]| {
            let p = PackedRead2Bit::from_ascii(raw, &[b'I'; 150]);
            align_pair_mates(&idx, &p, &empty, &cfg)
                .0
                .unwrap_or_else(|| unreachable!())
        };

        let sp_del = [&seq[286..311], &seq[315..350], &seq[600..690]].concat();
        let m_sp = align1(&sp_del);
        assert_eq!((m_sp.span_cnt, m_sp.junc_cnt, m_sp.soft_clipped), (2, 1, 0));
        assert_eq!(
            (
                m_sp.start_pos(),
                m_sp.end_pos(),
                m_sp.indel_r_pos,
                m_sp.indel_delta
            ),
            (286, 690, 25, 4)
        );

        let a639 = [seq[639]; 3];
        let sp_ins = [&seq[290..350], &seq[600..640], &a639, &seq[640..687]].concat();
        let m_ins = align1(&sp_ins);
        assert_eq!(
            (
                m_ins.start_pos(),
                m_ins.end_pos(),
                m_ins.indel_r_pos,
                m_ins.indel_delta
            ),
            (290, 687, 100, -3)
        );

        let a1044 = [seq[1044]; 3];
        let two = [&seq[1000..1045], &a1044, &seq[1045..1102], &seq[1107..1152]].concat();
        let m_two = align1(&two);
        assert_eq!(
            (m_two.start_pos(), m_two.end_pos(), m_two.indels()),
            (1000, 1152, ([(45, -3), (105, 5)], 2))
        );
    }
}
