//! Stack mate alignment representation, dual-allele template projection, and N-run helpers.

use crate::aligner::{IndexedChrom, TemplateExonSeg, is_acgt};
use crate::index::RefAltCacheBlock;
use crate::realign::{MAX_TEMPLATE_LEN, RealignTier, SplicedLocusTemplate};
use crate::seq::PackedRead2Bit;
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

/// Maximum number of spliced exon spans stored inline per [`MateAlignment`].
pub const MAX_MATE_SPANS: usize = 6;
/// Maximum number of splice junctions stored inline per [`MateAlignment`].
pub const MAX_MATE_JUNCS: usize = 5;
pub(crate) const EXTRA_INDEL_TAG: u16 = 0x4944;

/// Zero-allocation stack alignment record for a single oriented mate.
#[derive(Debug, Copy, Clone)]
pub struct MateAlignment {
    pub chrom_id: u8,
    pub is_rc: bool,
    pub nh: u8,
    pub edit_distance: u8,
    pub core_edits: u8,
    pub alt_matches: u8,
    pub soft_clipped: u8,
    pub r_start: u8,
    pub r_end: u8,
    pub indel_r_pos: u8,
    pub indel_delta: i8,
    pub tier: RealignTier,
    pub span_cnt: u8,
    pub spans: [AlignedSpan; MAX_MATE_SPANS],
    pub junc_cnt: u8,
    pub junctions: [CandidateJunction; MAX_MATE_JUNCS],
}

impl MateAlignment {
    #[inline]
    pub(crate) const fn empty_spans() -> [AlignedSpan; MAX_MATE_SPANS] {
        [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS]
    }

    #[inline]
    pub(crate) const fn empty_juncs() -> [CandidateJunction; MAX_MATE_JUNCS] {
        [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS]
    }

    #[inline]
    #[must_use]
    pub const fn single_span(
        meta: (u8, bool, RealignTier),
        scores: (u8, u8, u8, u8),
        r_range: (u8, u8),
        span: AlignedSpan,
    ) -> Self {
        let mut spans = Self::empty_spans();
        spans[0] = span;
        Self {
            chrom_id: meta.0,
            is_rc: meta.1,
            nh: 1,
            edit_distance: scores.0,
            core_edits: scores.1,
            alt_matches: scores.2,
            soft_clipped: scores.3,
            r_start: r_range.0,
            r_end: r_range.1,
            indel_r_pos: 0,
            indel_delta: 0,
            tier: meta.2,
            span_cnt: 1,
            spans,
            junc_cnt: 0,
            junctions: Self::empty_juncs(),
        }
    }

    /// `STAR`-compatible `MAPQ` derived from best-tie multiplicity `NH` and alignment score margin.
    #[inline]
    #[must_use]
    pub const fn mapq(&self) -> u8 {
        match self.nh {
            0 | 1 => {
                if self.edit_distance <= 10 {
                    60
                } else {
                    let pen = self.edit_distance.saturating_sub(10).saturating_mul(3);
                    if pen >= 50 { 10 } else { 60 - pen }
                }
            }
            2 => 3,
            3 | 4 => 1,
            _ => 0,
        }
    }

    /// Exact `SAM` `NM` edit distance against the linear reference (`core_edits + alt_matches`).
    #[inline]
    #[must_use]
    pub const fn nm(&self) -> u8 {
        self.core_edits.saturating_add(self.alt_matches & 0x7F)
    }

    /// Alignment score (`AS:i`) for `SAM`/`BAM` output.
    #[inline]
    #[must_use]
    pub const fn as_score(&self) -> u16 {
        let span = self.r_end_u16().saturating_sub(self.r_start as u16);
        span.saturating_sub((self.edit_distance as u16).saturating_mul(2))
    }

    /// Check inward `FR` proper-pair orientation (allowing `<= 4`-bp 5' dovetails) and span (`<= max_intron_len + 4_000`).
    #[inline]
    #[must_use]
    pub const fn is_proper_pair_with_max(&self, other: &Self, max_intron_len: usize) -> bool {
        if self.chrom_id != other.chrom_id || self.is_rc == other.is_rc {
            return false;
        }
        let (fwd, rev) = if self.is_rc {
            (other, self)
        } else {
            (self, other)
        };
        let max_span = max_intron_len.saturating_add(4_000);
        let (fs, fe, rs, re) = (
            fwd.start_pos(),
            fwd.end_pos(),
            rev.start_pos(),
            rev.end_pos(),
        );
        let min_s = if fs < rs { fs } else { rs };
        let max_e = if re > fe { re } else { fe };
        fs <= rs.saturating_add(4) && fs <= re && (max_e.saturating_sub(min_s) as usize) <= max_span
    }

    /// Check inward `FR` proper-pair orientation and span (`<= 504_000` bp) on the same chromosome.
    #[inline]
    #[must_use]
    pub const fn is_proper_pair(&self, other: &Self) -> bool {
        self.is_proper_pair_with_max(other, 500_000)
    }

    /// Active exonic spans (`0..span_cnt`).
    #[inline]
    #[must_use]
    pub fn spans_slice(&self) -> &[AlignedSpan] {
        &self.spans[..usize::from(self.span_cnt)]
    }

    /// Active splice junctions (`0..junc_cnt`).
    #[inline]
    #[must_use]
    pub fn junctions_slice(&self) -> &[CandidateJunction] {
        &self.junctions[..usize::from(self.junc_cnt)]
    }

    /// `0`-based genomic start coordinate of the first aligned span.
    #[inline]
    #[must_use]
    pub const fn start_pos(&self) -> u32 {
        self.spans[0].start
    }

    /// `0`-based half-open genomic end coordinate of the last aligned span.
    #[inline]
    #[must_use]
    pub const fn end_pos(&self) -> u32 {
        if self.span_cnt == 0 {
            0
        } else {
            self.spans[(self.span_cnt - 1) as usize].end
        }
    }

    /// Ensure at least one spare slot exists at `spans[MAX_MATE_SPANS - 1]` for inline indel metadata.
    #[inline]
    #[expect(
        clippy::cast_possible_truncation,
        reason = "MAX_MATE_SPANS <= 6 and span len clamped <= 255"
    )]
    pub(crate) const fn ensure_spare_span_slot(&mut self) {
        if (self.span_cnt as usize) >= MAX_MATE_SPANS {
            let dropped = self.spans[MAX_MATE_SPANS - 1];
            let drop_bp = dropped.end.saturating_sub(dropped.start);
            let drop_u8 = if drop_bp > 255 { 255 } else { drop_bp as u8 };
            self.span_cnt = (MAX_MATE_SPANS - 1) as u8;
            if self.junc_cnt >= self.span_cnt {
                self.junc_cnt = self.span_cnt - 1;
            }
            self.r_end = self.r_end.saturating_sub(drop_u8);
            self.soft_clipped = self.soft_clipped.saturating_add(drop_u8);
            self.spans[MAX_MATE_SPANS - 1] = AlignedSpan::new(0, 0, 0);
        }
    }

    /// Record a second inline indel (`r_pos`, `delta`) in the spare tail slot of `spans`.
    #[inline]
    pub const fn set_extra_indel(&mut self, r_pos: u16, delta: i8) {
        if delta != 0 {
            self.ensure_spare_span_slot();
            let tail = self.spans[MAX_MATE_SPANS - 1];
            let hi16 = if tail.matched_bases == EXTRA_INDEL_TAG {
                tail.start & 0xFFFF_0000
            } else {
                0
            };
            self.spans[MAX_MATE_SPANS - 1] = AlignedSpan::new(
                hi16 | (r_pos as u32),
                delta.cast_unsigned() as u32,
                EXTRA_INDEL_TAG,
            );
        }
    }

    /// Return up to two inline indels `(r_pos_u16, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "u16/u8 bitfield unpacking")]
    pub const fn indels_u16(&self) -> ([(u16, i8); 2], usize) {
        if self.indel_delta == 0 {
            return ([(0, 0); 2], 0);
        }
        let tail = self.spans[MAX_MATE_SPANS - 1];
        let has_tag =
            (self.span_cnt as usize) < MAX_MATE_SPANS && tail.matched_bases == EXTRA_INDEL_TAG;
        let r1 = if self.indel_r_pos == u8::MAX && has_tag && (tail.start >> 16) != 0 {
            (tail.start >> 16) as u16
        } else {
            self.indel_r_pos as u16
        };
        let first = (r1, self.indel_delta);
        if has_tag {
            let second = ((tail.start & 0xFFFF) as u16, (tail.end as u8).cast_signed());
            if second.1 != 0 {
                return if first.0 <= second.0 {
                    ([first, second], 2)
                } else {
                    ([second, first], 2)
                };
            }
        }
        ([first, (0, 0)], 1)
    }

    /// Return up to two inline indels `(r_pos, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "saturated <= 255")]
    pub const fn indels(&self) -> ([(u8, i8); 2], usize) {
        let (arr, n) = self.indels_u16();
        let r0 = if arr[0].0 > 255 { 255 } else { arr[0].0 as u8 };
        let r1 = if arr[1].0 > 255 { 255 } else { arr[1].0 as u8 };
        ([(r0, arr[0].1), (r1, arr[1].1)], n)
    }

    /// Base substitution edits excluding inline indel bases (`core_edits - total_indel_bp`).
    #[inline]
    #[must_use]
    pub const fn sub_edits(&self) -> u8 {
        let (arr, _) = self.indels_u16();
        let indel_bp = arr[0]
            .1
            .unsigned_abs()
            .saturating_add(arr[1].1.unsigned_abs());
        self.core_edits.saturating_sub(indel_bp)
    }
}

#[inline]
pub(crate) const fn valid_bitmask(valid: usize) -> u64 {
    if valid >= 64 {
        u64::MAX
    } else {
        (1u64 << valid) - 1
    }
}

impl SplicedLocusTemplate {
    #[inline]
    pub(crate) fn has_snp_in(&self, start: usize, len: usize) -> bool {
        let mask = valid_bitmask(len);
        let dl = Self::extract_u64(&self.ref_lo, start) ^ Self::extract_u64(&self.alt_lo, start);
        let dh = Self::extract_u64(&self.ref_hi, start) ^ Self::extract_u64(&self.alt_hi, start);
        ((dl | dh) & mask) != 0
    }

    pub(crate) fn decode_chunk(&self, start: usize, len: usize, use_alt: bool) -> PackedRead2Bit {
        let (pl, ph) = if use_alt {
            (&self.alt_lo, &self.alt_hi)
        } else {
            (&self.ref_lo, &self.ref_hi)
        };
        let (mut seq_lo, mut seq_hi, mut hq_mask, mut n_mask) = ([0; 3], [0; 3], [0; 3], [0; 3]);
        for w in 0..len.div_ceil(64) {
            let valid = (len - w * 64).min(64);
            let (off, mask) = (start + w * 64, valid_bitmask(valid));
            (seq_lo[w], seq_hi[w]) = (
                Self::extract_u64(pl, off) & mask,
                Self::extract_u64(ph, off) & mask,
            );
            hq_mask[w] = Self::extract_u64(&self.valid_mask, off) & mask;
            n_mask[w] = (!hq_mask[w]) & mask;
        }
        #[expect(clippy::cast_possible_truncation, reason = "len <= 192 fits in u8")]
        PackedRead2Bit {
            seq_lo,
            seq_hi,
            hq_mask,
            n_mask,
            len: len as u8,
        }
    }
}

pub(crate) fn compute_template_diff_words(
    tpl: &SplicedLocusTemplate,
    read: &PackedRead2Bit,
    diag: i32,
) -> ([u64; 3], [u64; 3]) {
    let (m, tpl_len) = (usize::from(read.len), tpl.valid_len());
    let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let base_i = w * 64;
        let valid = m.saturating_sub(base_i).min(64);
        if valid == 0 {
            break;
        }
        let valid_mask = valid_bitmask(valid);
        let t_w = diag + i32::try_from(base_i).unwrap_or(0);
        if let Ok(tu) = usize::try_from(t_w)
            && tu + valid <= tpl_len
        {
            let rl = SplicedLocusTemplate::extract_u64(&tpl.ref_lo, tu);
            let rh = SplicedLocusTemplate::extract_u64(&tpl.ref_hi, tu);
            let al = SplicedLocusTemplate::extract_u64(&tpl.alt_lo, tu);
            let ah = SplicedLocusTemplate::extract_u64(&tpl.alt_hi, tu);
            let tv = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, tu);
            let valid_both = (!read.n_mask[w]) & tv & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) =
                boundary_diff_word(read, w, valid, i64::from(t_w), |tu| {
                    (tu < tpl_len && ((tpl.valid_mask[tu >> 6] >> (tu & 63)) & 1) != 0).then(|| {
                        let (tw, tb) = (tu >> 6, tu & 63);
                        (
                            tpl.ref_lo[tw] >> tb,
                            tpl.ref_hi[tw] >> tb,
                            tpl.alt_lo[tw] >> tb,
                            tpl.alt_hi[tw] >> tb,
                        )
                    })
                });
        }
    }
    (err_words, alt_words)
}

pub(crate) fn boundary_diff_word(
    read: &PackedRead2Bit,
    w: usize,
    valid: usize,
    base_pos: i64,
    mut base_at: impl FnMut(usize) -> Option<(u64, u64, u64, u64)>,
) -> (u64, u64) {
    let (mut ew, mut aw) = (0u64, 0u64);
    for b in 0..valid {
        let pos_i = base_pos + i64::try_from(b).unwrap_or(0);
        let q_valid = ((read.n_mask[w] >> b) & 1) == 0;
        let Some((rl, rh, al, ah)) = usize::try_from(pos_i)
            .ok()
            .filter(|_| q_valid)
            .and_then(&mut base_at)
        else {
            ew |= 1u64 << b;
            continue;
        };
        let (ql, qh) = ((read.seq_lo[w] >> b) & 1, (read.seq_hi[w] >> b) & 1);
        let r_eq = ((rl & 1) == ql) && ((rh & 1) == qh);
        let a_eq = ((al & 1) == ql) && ((ah & 1) == qh);
        ew |= u64::from(!r_eq && !a_eq) << b;
        aw |= u64::from(!r_eq && a_eq) << b;
    }
    (ew, aw)
}

pub(crate) fn build_n_runs(ref_seq: &[u8]) -> Vec<(u32, u32)> {
    let (mut runs, mut i) = (Vec::new(), 0usize);
    while i < ref_seq.len() {
        if is_acgt(ref_seq[i]) {
            i += 1;
            continue;
        }
        let start = i;
        while i < ref_seq.len() && !is_acgt(ref_seq[i]) {
            i += 1;
        }
        if let (Ok(s), Ok(e)) = (u32::try_from(start), u32::try_from(i)) {
            runs.push((s, e));
        }
    }
    runs
}

#[inline]
pub(crate) fn overlaps_n_run(n_runs: &[(u32, u32)], lo: usize, hi: usize) -> bool {
    if n_runs.is_empty() {
        return false;
    }
    let (lo_u, hi_u) = (
        u32::try_from(lo).unwrap_or(u32::MAX),
        u32::try_from(hi).unwrap_or(u32::MAX),
    );
    let idx = n_runs.partition_point(|&(_, end)| end <= lo_u);
    n_runs.get(idx).is_some_and(|&(start, _)| start < hi_u)
}

pub(crate) fn project_template_segments(
    segments: &[TemplateExonSeg],
    tpl_range: (u16, u16),
    strand: SpliceStrand,
) -> (
    [AlignedSpan; MAX_MATE_SPANS],
    u8,
    [CandidateJunction; MAX_MATE_JUNCS],
    u8,
) {
    let (q_s, q_e) = (u32::from(tpl_range.0), u32::from(tpl_range.0 + tpl_range.1));
    let (mut spans, mut junctions) = (MateAlignment::empty_spans(), MateAlignment::empty_juncs());
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    for seg in segments {
        let (s_s, s_e) = (
            u32::from(seg.tpl_offset),
            u32::from(seg.tpl_offset + seg.len),
        );
        let (ov_s, ov_e) = (q_s.max(s_s), q_e.min(s_e));
        if ov_e > ov_s && s_cnt < MAX_MATE_SPANS {
            let (g_s, len_u16) = (
                seg.genomic_start + (ov_s - s_s),
                u16::try_from(ov_e - ov_s).unwrap_or(0),
            );
            if s_cnt > 0 && g_s > spans[s_cnt - 1].end && j_cnt < MAX_MATE_JUNCS {
                let prev = spans[s_cnt - 1];
                junctions[j_cnt] =
                    CandidateJunction::new(prev.end, g_s, prev.matched_bases, len_u16, strand);
                j_cnt += 1;
            }
            (spans[s_cnt], s_cnt) = (
                AlignedSpan::new(g_s, g_s + u32::from(len_u16), len_u16),
                s_cnt + 1,
            );
        }
    }
    (
        spans,
        u8::try_from(s_cnt).unwrap_or(0),
        junctions,
        u8::try_from(j_cnt).unwrap_or(0),
    )
}

pub(crate) fn build_segments_template(
    chr: &IndexedChrom,
    segs: &[TemplateExonSeg],
) -> SplicedLocusTemplate {
    let mut mrna_ref = [0u8; MAX_TEMPLATE_LEN];
    let mut mrna_alt = [0u8; MAX_TEMPLATE_LEN];
    let mut cur = 0usize;
    for seg in segs {
        let su = seg.genomic_start as usize;
        let len = usize::from(seg.len).min(MAX_TEMPLATE_LEN.saturating_sub(cur));
        let eu = (su + len).min(chr.ref_seq.len());
        let copy_len = eu.saturating_sub(su);
        mrna_ref[cur..cur + copy_len].copy_from_slice(&chr.ref_seq[su..eu]);
        mrna_alt[cur..cur + copy_len].copy_from_slice(&chr.alt_bytes()[su..eu]);
        cur += copy_len;
    }
    SplicedLocusTemplate::from_ref_alt_ascii(&mrna_ref[..cur], &mrna_alt[..cur])
}

pub(crate) fn spans_virtual_junction(segs: &[TemplateExonSeg], pos: usize, k: usize) -> bool {
    let end = pos + k;
    segs.get(1..).is_some_and(|s| {
        s.iter()
            .any(|e| end + 96 >= usize::from(e.tpl_offset) && pos <= usize::from(e.tpl_offset) + 96)
    })
}

pub(crate) fn slice_window_segments_into(
    segs: &[(usize, u32, usize)],
    w_start: usize,
    w_end: usize,
    out: &mut Vec<TemplateExonSeg>,
) {
    out.clear();
    for &(seg_off, g_start, seg_len) in segs {
        let (ov_s, ov_e) = (seg_off.max(w_start), (seg_off + seg_len).min(w_end));
        if ov_e > ov_s {
            out.push(TemplateExonSeg {
                tpl_offset: u16::try_from(ov_s - w_start).unwrap_or(0),
                genomic_start: g_start + u32::try_from(ov_s - seg_off).unwrap_or(0),
                len: u16::try_from(ov_e - ov_s).unwrap_or(0),
            });
        }
    }
}

pub(crate) fn count_overlapped_hom_alt_sites(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    mate: &MateAlignment,
) -> u8 {
    let (chr_len, mut hom_hits) = (chr.ref_seq.len(), 0u8);
    let rd = if mate.is_rc { read.revcomp() } else { *read };
    let mut r_off = usize::from(mate.r_start);
    for sp in mate.spans_slice() {
        let (mut cur, end) = (
            (sp.start as usize).min(chr_len),
            (sp.end as usize).min(chr_len),
        );
        while cur < end {
            let chunk_len = (end - cur).min(64);
            let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, cur);
            let mut diff = ((rl ^ al) | (rh ^ ah)) & (u64::MAX >> (64 - chunk_len));
            while diff != 0 {
                let bit = diff.trailing_zeros() as usize;
                let pos = cur + bit;
                let gap_free = r_off + (pos - (sp.start as usize));
                if let Ok(p_u32) = u32::try_from(pos)
                    && chr.het_snps.binary_search(&p_u32).is_err()
                    && let Some(q_idx) = mate.read_offset_past_indels(gap_free)
                    && q_idx < usize::from(rd.len)
                {
                    let (qw, qb) = (q_idx >> 6, q_idx & 63);
                    let q_eq_alt = (((rd.seq_lo[qw] >> qb) ^ (al >> bit)) & 1) == 0
                        && (((rd.seq_hi[qw] >> qb) ^ (ah >> bit)) & 1) == 0;
                    hom_hits = hom_hits.saturating_add(u8::from(q_eq_alt));
                }
                diff &= diff - 1;
            }
            cur += chunk_len;
        }
        r_off += (sp.end.saturating_sub(sp.start)) as usize;
    }
    hom_hits
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{
        AlignConfig, IndexContig, IndexSnp, VariantSplicedIndex, align_pair_mates,
    };
    use crate::aligner_denovo::{
        classify_donor_dinuc, classify_dual_allele_motif, rescue_denovo_split_read,
        rescue_mate_near_anchor,
    };
    use crate::seq::{PackedRead2Bit, mix64};
    use crate::splicing::{AlignedSpan, SpliceStrand};

    #[test]
    fn rescue_mate_near_spliced_anchor_skips_intronic_decoy_10mers() {
        let mut seq: Vec<u8> = (0..25_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xA11C_E001) & 3) as usize])
            .collect();
        let mate_seq = seq[21_100..21_200].to_vec();
        for copy_idx in 0..4usize {
            let base = 3_000 + copy_idx * 2_000;
            for &off in &[12usize, 25, 45, 75, 85] {
                seq[base + off..base + off + 10].copy_from_slice(&mate_seq[off..off + 10]);
            }
        }
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq,
            }],
            &[],
            &[],
        );
        let mut anchor = MateAlignment::single_span(
            (0, false, RealignTier::Tier0HammingVcf),
            (0, 0, 0, 0),
            (0, 100),
            AlignedSpan::new(1_000, 1_050, 50),
        );
        anchor.spans[1] = AlignedSpan::new(21_000, 21_050, 50);
        (anchor.span_cnt, anchor.junc_cnt) = (2, 1);
        let r2 = PackedRead2Bit::from_ascii(&mate_seq, &[b'I'; 100]).revcomp();
        let res = rescue_mate_near_anchor(&idx, &anchor, &r2, &AlignConfig::default()).unwrap();
        assert_eq!(
            (res.start_pos(), res.end_pos(), res.edit_distance),
            (21_100, 21_200, 0)
        );
    }

    #[test]
    fn reanchors_multimapping_r1_on_unique_r2_across_100kb_paralog() {
        let mut seq: Vec<u8> = (0..110_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xB22D_F002) & 3) as usize])
            .collect();
        let paralog = seq[2_000..2_500].to_vec();
        seq[102_000..102_500].copy_from_slice(&paralog);
        let c = IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        };
        let idx = VariantSplicedIndex::build(&[c], &[], &[]);
        let r1 = PackedRead2Bit::from_ascii(&seq[102_100..102_200], &[b'I'; 100]);
        let r2 = PackedRead2Bit::from_ascii(&seq[102_550..102_650], &[b'I'; 100]).revcomp();
        let (m1, m2) = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default());
        let (a, b) = (m1.unwrap(), m2.unwrap());
        assert_eq!(
            (a.start_pos(), b.start_pos(), a.nh, b.nh),
            (102_100, 102_550, 1, 1)
        );
    }

    #[test]
    fn donor_dinuc_strand_mask_preserves_reverse_strand_under_het_snp_and_12_alt() {
        let mut seq: Vec<u8> = (0..4_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xC33E_1234) & 3) as usize])
            .collect();
        seq[1_200..1_202].copy_from_slice(b"CT");
        seq[2_198..2_200].copy_from_slice(b"AC");
        seq[500] = b'A';
        let snp = |pos_0b, alt_base| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base,
        };
        let snps = [snp(1_200, b'G'), snp(500, b'C'), snp(500, b'T')];
        let c = IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        };
        let idx = VariantSplicedIndex::build(&[c], &snps, &[]);
        let chr = &idx.chroms[0];
        assert_eq!(
            (chr.alt_seq[500], classify_donor_dinuc(chr, 1_200)),
            (b'C', 3)
        );
        assert_eq!(
            classify_dual_allele_motif(chr, 1_200, 2_200),
            Some(SpliceStrand::Reverse)
        );
        let r1_seq = [&seq[1_140..1_200], &seq[2_200..2_260]].concat();
        let r1 = PackedRead2Bit::from_ascii(&r1_seq, &[b'I'; 120]);
        let r2 = PackedRead2Bit::from_ascii(&seq[2_300..2_400], &[b'I'; 100]).revcomp();
        let m1 = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default())
            .0
            .unwrap();
        assert_eq!(
            (m1.junc_cnt, m1.junctions_slice()[0].strand),
            (1, SpliceStrand::Reverse)
        );
        let mut alt2_seq = seq[450..550].to_vec();
        alt2_seq[50] = b'T';
        let r1_alt2 = PackedRead2Bit::from_ascii(&alt2_seq, &[b'I'; 100]);
        let r2_alt2 = PackedRead2Bit::from_ascii(&seq[600..700], &[b'I'; 100]).revcomp();
        let m_alt2 = align_pair_mates(&idx, &r1_alt2, &r2_alt2, &AlignConfig::default())
            .0
            .unwrap();
        assert_eq!((m_alt2.start_pos(), m_alt2.edit_distance), (450, 0));
    }

    #[test]
    fn split_read_rescue_ranks_multi_vote_diagonals_above_24_single_vote_decoys() {
        let mut seq: Vec<u8> = (0..4_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xD44F_5678) & 3) as usize])
            .collect();
        seq[1_050..1_052].copy_from_slice(b"GT");
        seq[1_998..2_000].copy_from_slice(b"AG");
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: seq.clone(),
            }],
            &[],
            &[],
        );
        let raw = [&seq[1_000..1_050], &seq[2_000..2_060]].concat();
        let read = PackedRead2Bit::from_ascii(&raw, &[b'I'; 110]);
        let mut g_hits: Vec<(u8, u16, u32)> = (0..28u32).map(|i| (0, 0, 100 + i * 25)).collect();
        g_hits.extend([
            (0, 5, 1_005),
            (0, 20, 1_020),
            (0, 60, 2_010),
            (0, 80, 2_030),
        ]);
        let m = rescue_denovo_split_read(&idx, &read, false, &mut g_hits, &AlignConfig::default())
            .unwrap();
        assert_eq!(
            (m.span_cnt, m.junc_cnt, m.start_pos(), m.end_pos()),
            (2, 1, 1_000, 2_060)
        );
    }
}
