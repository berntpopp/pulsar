//! Zero-allocation two-exon de novo split rescue, local indel bridging, and mate rescue.

use crate::aligner::{IndexedChrom, TemplateExonSeg, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_rescue::{
    CoreContext, extend_exon_left, extend_exon_right, is_adapter_3p_at, is_adapter_5p_at,
};
use crate::aligner_verify::{
    GenomicCand, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, compute_genomic_diff_words,
    count_range_ones, find_xdrop_core, score_with_softclip, update_best_mate,
    verify_genomic_candidate,
};
use crate::index::RefAltCacheBlock;
use crate::realign::{RealignTier, best_range_indel_split, realign_abridged_gapped};
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

const MATE_RESCUE_WINDOW: u32 = 3_072;
pub(crate) const DE_NOVO_INTRON_PENALTY: u8 = 3;
/// Tag stored in `spans[MAX_MATE_SPANS - 1].matched_bases` when a second inline indel is present.
pub(crate) const EXTRA_INDEL_TAG: u16 = 0x4944;

impl MateAlignment {
    /// Record a second inline indel (`r_pos`, `delta`) in the spare tail slot of `spans`.
    #[inline]
    pub const fn set_extra_indel(&mut self, r_pos: u8, delta: i8) {
        if delta != 0 && (self.span_cnt as usize) < MAX_MATE_SPANS {
            self.spans[MAX_MATE_SPANS - 1] =
                AlignedSpan::new(r_pos as u32, delta.cast_unsigned() as u32, EXTRA_INDEL_TAG);
        }
    }

    /// Return up to two inline indels `(r_pos, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    pub const fn indels(&self) -> ([(u8, i8); 2], usize) {
        if self.indel_delta == 0 {
            return ([(0, 0); 2], 0);
        }
        let first = (self.indel_r_pos, self.indel_delta);
        let tail = self.spans[MAX_MATE_SPANS - 1];
        if (self.span_cnt as usize) < MAX_MATE_SPANS && tail.matched_bases == EXTRA_INDEL_TAG {
            #[expect(
                clippy::cast_possible_truncation,
                reason = "packed u8 r_pos and i8 delta in spare AlignedSpan"
            )]
            let second = (tail.start as u8, (tail.end as u8).cast_signed());
            if second.1 != 0 {
                if first.0 <= second.0 {
                    return ([first, second], 2);
                }
                return ([second, first], 2);
            }
        }
        ([first, (0, 0)], 1)
    }

    /// Base substitution edits excluding inline indel bases (`core_edits - total_indel_bp`).
    #[inline]
    #[must_use]
    pub const fn sub_edits(&self) -> u8 {
        let (arr, _) = self.indels();
        let indel_bp = arr[0]
            .1
            .unsigned_abs()
            .saturating_add(arr[1].1.unsigned_abs());
        self.core_edits.saturating_sub(indel_bp)
    }
}

pub(crate) struct BitPattern {
    pub(crate) lo: [u64; 12],
    pub(crate) hi: [u64; 12],
    pub(crate) len: usize,
}

/// Probe up to two disjoint 10-mers past an X-drop boundary (`1` `u64` word each) for a `1..22`-bp indel.
pub(crate) fn discover_local_indel_diag(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    diag1: i64,
    core: (usize, usize),
) -> Option<(i64, u16, bool)> {
    let (l1, r1) = core;
    let m = usize::from(read.len);
    if r1.saturating_sub(l1) < 18 {
        return None;
    }
    if !is_adapter_3p_at(read, r1) {
        for off in [4usize, 16] {
            let rp = r1 + off;
            if rp + 12 <= m
                && let Some(d2) = probe_shifted_10mer(chr, read, diag1, rp, (-12, 32))
                && let Ok(rp_u16) = u16::try_from(rp)
            {
                return Some((d2, rp_u16, true));
            }
        }
    }
    for off in [14usize, 26, 11] {
        if l1 >= off {
            let rp = l1 - off;
            if let Some(d0) = probe_shifted_10mer(chr, read, diag1, rp, (-32, 12))
                && let Ok(rp_u16) = u16::try_from(rp)
            {
                return Some((d0, rp_u16, false));
            }
        }
    }
    None
}

fn probe_shifted_10mer(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    diag1: i64,
    rp: usize,
    offsets: (i64, i64),
) -> Option<i64> {
    if !is_informative_10mer(read, rp) {
        return None;
    }
    let rp_i64 = i64::try_from(rp).ok()?;
    let g_exp = diag1 + rp_i64;
    let s_lo = usize::try_from((g_exp + offsets.0).max(0)).unwrap_or(0);
    let s_hi = usize::try_from((g_exp + offsets.1).max(0))
        .unwrap_or(0)
        .min(chr.ref_seq.len());
    let pat = build_10mer_pattern(read, rp);
    let mut hits = [0usize; 2];
    let n = scan_bitplane_pattern(&chr.blocks, (s_lo, s_hi), &pat, &mut hits);
    hits[..n]
        .iter()
        .filter_map(|&gh| i64::try_from(gh).ok().map(|gi| gi - rp_i64))
        .find(|&d| d != diag1)
}

/// Bridge two X-drop cores across a local `1..24`-bp indel while preserving terminal soft-clips.
pub(crate) fn try_bridged_indel_softclip(
    ctx: &CoreContext<'_>,
    alt: (i64, u16, bool),
    core1: (usize, usize),
    best: &mut Option<MateAlignment>,
) {
    let m = usize::from(ctx.read.len);
    let (err_b, alt_b) = compute_genomic_diff_words(ctx.chr, ctx.read, alt.0);
    let core2 = find_xdrop_core(&err_b, &ctx.read.hq_mask, m, usize::from(alt.1));
    let side_a = (ctx.diag, core1, &ctx.err_words, &ctx.alt_words);
    let side_b = (alt.0, core2, &err_b, &alt_b);
    let ((d_l, (l1, r1), ew_l, aw_l), (d_r, (l2, r2), ew_r, aw_r)) = if alt.2 {
        (side_a, side_b)
    } else {
        (side_b, side_a)
    };
    let delta = d_r - d_l;
    let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
    if r1 <= l1 + 6 || r2 <= l2 + 6 || r2 <= r1 + 6 || l2 > r1 + 24 || r2 <= l1 + ins + 12 {
        return;
    }
    let (aligned_len, non_lq) = (r2 - l1, count_range_ones(&ctx.read.hq_mask, 0, m));
    if aligned_len < 28 || aligned_len * 2 < non_lq {
        return;
    }
    let g_start = d_l + i64::try_from(l1).unwrap_or(0);
    let g_stop = d_r + i64::try_from(r2).unwrap_or(0);
    let chr_len_i = i64::try_from(ctx.chr.ref_seq.len()).unwrap_or(0);
    if g_start < 0 || g_stop <= g_start || g_stop > chr_len_i {
        return;
    }
    let Some((split, ed_sum)) = best_range_indel_split(ew_l, ew_r, (l1, r2), ins) else {
        return;
    };
    let indel_bp = usize::try_from(delta.unsigned_abs()).unwrap_or(16);
    let score_ed = u8::try_from(ed_sum + 1 + (indel_bp >> 3)).unwrap_or(u8::MAX);
    let core_ed = u8::try_from(ed_sum + indel_bp).unwrap_or(u8::MAX);
    let (score, clip) = score_with_softclip(ctx.read, l1, r2, score_ed);
    if score <= ctx.cfg.max_edits_for_len(ctx.read.len) && ed_sum * 8 <= aligned_len {
        let alts = count_range_ones(aw_l, l1, split) + count_range_ones(aw_r, split + ins, r2);
        let alt_cnt = u8::try_from(alts).unwrap_or(0);
        let Ok(start_u32) = u32::try_from(g_start) else {
            return;
        };
        let Ok(stop_u32) = u32::try_from(g_stop) else {
            return;
        };
        let (Ok(l_u8), Ok(r_u8)) = (u8::try_from(l1), u8::try_from(r2)) else {
            return;
        };
        let (Ok(b_u8), Ok(del_i8)) = (u8::try_from(split), i8::try_from(delta)) else {
            return;
        };
        let span = AlignedSpan::new(start_u32, stop_u32, u16::try_from(aligned_len).unwrap_or(0));
        let meta = (ctx.chrom_id, ctx.is_rc, RealignTier::Tier1BHorizontalMyers);
        let mut cand =
            MateAlignment::single_span(meta, (score, core_ed, alt_cnt, clip), (l_u8, r_u8), span);
        (cand.indel_r_pos, cand.indel_delta) = (b_u8, del_i8);
        update_best_mate(best, cand);
    }
}

pub(crate) fn rescue_mate_near_anchor(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_raw: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let want_rc = !anchor.is_rc;
    let mate = if want_rc {
        mate_raw.revcomp()
    } else {
        *mate_raw
    };
    let n = (usize::from(mate.len) >= 28)
        .then(|| index.chroms.get(usize::from(anchor.chrom_id)))
        .flatten()?
        .ref_seq
        .len();
    let (s, e, w) = (anchor.start_pos(), anchor.end_pos(), MATE_RESCUE_WINDOW);
    let (a_lo, a_hi) = (
        (s.saturating_sub(4) as usize).min(n),
        (e.saturating_add(4) as usize).min(n),
    );
    let (w_lo, w_hi) = (
        (s.saturating_sub(w) as usize).min(n),
        (e.saturating_add(w) as usize).min(n),
    );
    let (pri, fb) = if anchor.is_rc {
        ((w_lo, a_hi), (a_lo, w_hi))
    } else {
        ((a_lo, w_hi), (w_lo, a_hi))
    };
    rescue_mate_in_window(index, (anchor.chrom_id, want_rc), &mate, pri, cfg)
        .or_else(|| rescue_mate_in_window(index, (anchor.chrom_id, want_rc), &mate, fb, cfg))
}

fn rescue_mate_in_window(
    index: &VariantSplicedIndex,
    meta: (u8, bool),
    mate: &PackedRead2Bit,
    win: (usize, usize),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let chr = index.chroms.get(usize::from(meta.0))?;
    let m = usize::from(mate.len);
    let mut best: Option<MateAlignment> = None;
    for rp in [
        12.min(m.saturating_sub(10)),
        m >> 2,
        (m >> 1).saturating_sub(5),
        (m * 3) >> 2,
        m.saturating_sub(15),
    ] {
        if !is_informative_10mer(mate, rp) {
            continue;
        }
        let pat = build_10mer_pattern(mate, rp);
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&chr.blocks, win, &pat, &mut hits);
        for &g_pos in &hits[..n_hits] {
            if let (Ok(g_i64), Ok(q_pos), Ok(p_u16)) =
                (i64::try_from(g_pos), i64::try_from(rp), u16::try_from(rp))
            {
                let d = g_i64 - q_pos;
                let gc = GenomicCand::new(meta.0, meta.1, (d, p_u16), (d, p_u16));
                if let Some(cand) = verify_genomic_candidate(index, mate, gc, cfg) {
                    let exact = cand.edit_distance == 0;
                    update_best_mate(&mut best, cand);
                    if exact {
                        return best;
                    }
                }
            }
        }
    }
    best
}

pub(crate) fn dedup_mate_ase_spans(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    ase_spans: &mut [AlignedSpan; MAX_MATE_SPANS * 2],
    s_cnt: usize,
) -> (usize, u16) {
    let (Some(m1), Some(m2)) = mates else {
        return (s_cnt, 0);
    };
    let (m1_s, m1_e) = (m1.start_pos(), m1.end_pos());
    if m1.chrom_id != m2.chrom_id || m2.start_pos() >= m1_e || m2.end_pos() <= m1_s {
        return (s_cnt, 0);
    }
    let m1_len = m1.spans_slice().len();
    let mut w = m1_len;
    for &sp in m2.spans_slice() {
        for (lo, hi) in [(sp.start, sp.end.min(m1_s)), (sp.start.max(m1_e), sp.end)] {
            if lo < hi && w < ase_spans.len() {
                let len = u16::try_from(hi - lo).unwrap_or(u16::MAX);
                (ase_spans[w], w) = (AlignedSpan::new(lo, hi, len), w + 1);
            }
        }
    }
    let (a1, a2) = (u16::from(m1.alt_matches), u16::from(m2.alt_matches));
    let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
        return (w, 0);
    };
    if a1 == 0 || a2 == 0 || chr.alt_seq.is_empty() {
        return (w, 0);
    }
    let snps_in = |list: &[AlignedSpan]| -> u16 {
        let mut n = 0u16;
        for s in list {
            for p in (s.start as usize)..(s.end as usize).min(chr.alt_seq.len()) {
                n += u16::from(chr.ref_seq[p] != chr.alt_seq[p]);
            }
        }
        n
    };
    let (s1, s2) = (snps_in(m1.spans_slice()), snps_in(m2.spans_slice()));
    let s2_rem = snps_in(&ase_spans[m1_len..w]);
    let ov = s2.saturating_sub(s2_rem);
    let min_ov_alt = a2
        .saturating_sub(s2_rem)
        .max(a1.saturating_sub(s1.saturating_sub(ov)));
    (w, min_ov_alt.min(ov).min(a1).min(a2))
}

pub(crate) fn rescue_denovo_split_read(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    is_rc: bool,
    g_hits: &mut [(u8, u16, u32)],
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if g_hits.len() < 2 {
        return None;
    }
    g_hits.sort_unstable_by_key(|h| (h.0, h.1, h.2));

    let mut diags = [(0u8, 0i64, 0u16, 0u16, 0u16); 24];
    let mut n_d = 0usize;
    for &(cid, rp, gp) in g_hits.iter() {
        let d = i64::from(gp) - i64::from(rp);
        if let Some(slot) = diags[..n_d]
            .iter_mut()
            .find(|s| s.0 == cid && (s.1 - d).abs() <= 4)
        {
            slot.2 = slot.2.min(rp);
            slot.3 = slot.3.max(rp);
            slot.4 = slot.4.saturating_add(1);
        } else if n_d < diags.len() {
            diags[n_d] = (cid, d, rp, rp, 1);
            n_d += 1;
        }
    }
    if n_d < 2 {
        return None;
    }
    diags[..n_d].sort_unstable_by_key(|s| core::cmp::Reverse((s.4, s.3.saturating_sub(s.2))));

    let mut best: Option<MateAlignment> = None;
    let mut checked = 0usize;
    for i in 0..n_d {
        let (c1, d1, p1_min, p1_max, _) = diags[i];
        for &(c2, d2, p2_min, p2_max, _) in &diags[..n_d] {
            if c1 != c2 || p2_max <= p1_min + 8 || d2 <= d1 + 40 {
                continue;
            }
            if (d2 - d1) > i64::from(cfg.max_intron_len) {
                continue;
            }
            checked += 1;
            if checked > 16 {
                return best;
            }
            let b_left = p1_max.min(p2_min);
            let b_right = p2_min.max(p1_max);
            if let Some(chr) = index.chroms.get(usize::from(c1))
                && let Some(cand) =
                    scan_split_breakpoint(chr, (c1, is_rc), read, (b_left, b_right, d1, d2), cfg)
            {
                update_best_mate(&mut best, cand);
            }
        }
    }
    best
}

fn scan_split_breakpoint(
    chr: &IndexedChrom,
    meta: (u8, bool),
    read: &PackedRead2Bit,
    pair: (u16, u16, i64, i64),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (p1, p2, d1, d2) = pair;
    let m = usize::from(read.len);
    let min_a = usize::from(cfg.min_splice_anchor).max(5);
    let (b_lo, b_hi) = (
        (usize::from(p1) + 5).max(min_a),
        (usize::from(p2) + SYNCMER_K).min(m.saturating_sub(min_a)),
    );
    if b_lo > b_hi {
        return None;
    }
    let min_a_i64 = i64::try_from(min_a).unwrap_or(5);
    let mut best: Option<MateAlignment> = None;
    for b in b_lo..=b_hi {
        let Ok(b_i64) = i64::try_from(b) else {
            continue;
        };
        let (d_i, a_i) = (d1 + b_i64, d2 + b_i64);
        if d_i >= min_a_i64
            && a_i > d_i
            && let (Ok(du), Ok(au)) = (usize::try_from(d_i), usize::try_from(a_i))
            && let Some(strand) = classify_dual_allele_motif(chr, du, au)
            && let Some(cand) = evaluate_denovo_junction(chr, meta, read, (du, au, b, strand), cfg)
        {
            update_best_mate(&mut best, cand);
        }
    }
    best
}

fn evaluate_denovo_junction(
    chr: &IndexedChrom,
    meta: (u8, bool),
    read: &PackedRead2Bit,
    junc: (usize, usize, usize, SpliceStrand),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (chrom_id, is_rc) = meta;
    let (du, au, b, strand) = junc;
    let min_a = usize::from(cfg.min_splice_anchor).max(5);
    let (r_start, ed1, alt1) = extend_exon_left(chr, read, b, du);
    let (r_end, ed2, alt2) = extend_exon_right(chr, read, b, au);
    let (left_len, right_len) = (b.saturating_sub(r_start), r_end.saturating_sub(b));
    let non_lq = count_range_ones(&read.hq_mask, 0, usize::from(read.len));
    if left_len >= min_a && right_len >= min_a && (r_end - r_start) * 2 >= non_lq {
        let raw_ed = ed1.saturating_add(ed2);
        let (score, clip) = score_with_softclip(
            read,
            r_start,
            r_end,
            raw_ed.saturating_add(DE_NOVO_INTRON_PENALTY),
        );
        if score <= cfg.max_edits_for_len(read.len) {
            return build_two_exon_mate(
                (chrom_id, is_rc),
                (du, au, left_len, right_len, strand),
                (r_start, r_end),
                (score, raw_ed, alt1.saturating_add(alt2), clip),
                RealignTier::Tier0HammingVcf,
            );
        }
    }
    None
}

fn build_two_exon_mate(
    meta: (u8, bool),
    exons: (usize, usize, usize, usize, SpliceStrand),
    r_range: (usize, usize),
    scores: (u8, u8, u8, u8),
    tier: RealignTier,
) -> Option<MateAlignment> {
    let (du, au, left_len, right_len, strand) = exons;
    let (d_u32, a_u32) = (u32::try_from(du).ok()?, u32::try_from(au).ok()?);
    let (l_u16, r_u16) = (
        u16::try_from(left_len).ok()?,
        u16::try_from(right_len).ok()?,
    );
    let sp0 = AlignedSpan::new(d_u32 - u32::from(l_u16), d_u32, l_u16);
    #[expect(clippy::cast_possible_truncation, reason = "r_range <= 192 fits in u8")]
    let r_u8 = (r_range.0 as u8, r_range.1 as u8);
    let mut m = MateAlignment::single_span((meta.0, meta.1, tier), scores, r_u8, sp0);
    (m.span_cnt, m.junc_cnt) = (2, 1);
    m.spans[1] = AlignedSpan::new(a_u32, a_u32 + u32::from(r_u16), r_u16);
    m.junctions[0] = CandidateJunction::new(d_u32, a_u32, l_u16, r_u16, strand);
    Some(m)
}

pub(crate) fn scan_bitplane_pattern(
    blocks: &[RefAltCacheBlock],
    range: (usize, usize),
    pat: &BitPattern,
    out: &mut [usize],
) -> usize {
    let (s_lo, s_hi) = range;
    if s_hi < s_lo + pat.len || out.is_empty() {
        return 0;
    }
    let (stride, mut cur, mut found) = (64 - pat.len + 1, s_lo, 0usize);
    while cur + pat.len <= s_hi {
        let mut cand = (1u64 << ((s_hi - cur).min(64) - pat.len + 1)) - 1;
        let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(blocks, cur);
        let has_snp = (rl != al) || (rh != ah);
        for k in 0..pat.len {
            let m_ref = !(rl ^ pat.lo[k]) & !(rh ^ pat.hi[k]);
            let m_both = if has_snp {
                m_ref | (!(al ^ pat.lo[k]) & !(ah ^ pat.hi[k]))
            } else {
                m_ref
            };
            cand &= m_both >> k;
            if cand == 0 {
                break;
            }
        }
        while cand != 0 {
            (out[found], found) = (cur + (cand.trailing_zeros() as usize), found + 1);
            if found == out.len() {
                return found;
            }
            cand &= cand - 1;
        }
        cur += stride;
    }
    found
}

pub(crate) fn is_informative_kmer(read: &PackedRead2Bit, start: usize, k: usize) -> bool {
    let mask = (1u64 << k) - 1;
    if start + k > usize::from(read.len)
        || PackedRead2Bit::slice_plane(&read.hq_mask, start, k) != mask
    {
        return false;
    }
    let lo = PackedRead2Bit::slice_plane(&read.seq_lo, start, k);
    let hi = PackedRead2Bit::slice_plane(&read.seq_hi, start, k);
    let mut counts = [0usize; 4];
    for i in 0..k {
        let idx = usize::try_from((((hi >> i) & 1) << 1) | ((lo >> i) & 1)).unwrap_or(0);
        counts[idx] += 1;
    }
    counts.into_iter().all(|c| c * 4 <= k * 3)
}

#[inline]
pub(crate) fn is_informative_10mer(read: &PackedRead2Bit, start: usize) -> bool {
    is_informative_kmer(read, start, 10)
}

#[inline]
pub(crate) const fn spread_bit(bit: u64) -> u64 {
    0u64.wrapping_sub(bit & 1)
}

pub(crate) fn build_10mer_pattern(read: &PackedRead2Bit, start: usize) -> BitPattern {
    build_kmer_pattern(read, start, 10)
}

pub(crate) fn build_kmer_pattern(read: &PackedRead2Bit, start: usize, k: usize) -> BitPattern {
    let (mut lo, mut hi) = ([0u64; 12], [0u64; 12]);
    let len = k.min(12);
    for i in 0..len {
        let rp = start + i;
        lo[i] = spread_bit((read.seq_lo[rp >> 6] >> (rp & 63)) & 1);
        hi[i] = spread_bit((read.seq_hi[rp >> 6] >> (rp & 63)) & 1);
    }
    BitPattern { lo, hi, len }
}

pub(crate) fn try_banded_single_indel_gapped(
    ctx: &CoreContext<'_>,
    core: (usize, usize),
    best: &mut Option<MateAlignment>,
) {
    let m = usize::from(ctx.read.len);
    if m < 16
        || is_adapter_3p_at(ctx.read, core.1)
        || (core.0 >= 9 && is_adapter_5p_at(ctx.read, core.0 - 9))
        || is_adapter_5p_at(ctx.read, 0)
    {
        return;
    }
    let max_ed = ctx.cfg.max_edits_for_len(ctx.read.len);
    let Some(hit) = realign_abridged_gapped(
        ctx.read,
        (&ctx.err_words, &ctx.alt_words),
        core,
        max_ed,
        |s| compute_genomic_diff_words(ctx.chr, ctx.read, ctx.diag + i64::from(s)),
    ) else {
        return;
    };
    let g_start = ctx.diag + i64::from(hit.left_shift);
    let g_stop = ctx.diag + i64::from(hit.right_shift) + i64::try_from(m).unwrap_or(0);
    let chr_len_i = i64::try_from(ctx.chr.ref_seq.len()).unwrap_or(0);
    if g_start >= 0
        && g_stop > g_start
        && g_stop <= chr_len_i
        && let (Ok(s_u32), Ok(e_u32)) = (u32::try_from(g_start), u32::try_from(g_stop))
    {
        let span = AlignedSpan::new(s_u32, e_u32, u16::from(ctx.read.len));
        let meta = (ctx.chrom_id, ctx.is_rc, RealignTier::Tier1AMicroWfa);
        let sc = (hit.score, hit.core_edits, hit.alt_matches, 0);
        let mut cand = MateAlignment::single_span(meta, sc, (0, ctx.read.len), span);
        (cand.indel_r_pos, cand.indel_delta) = hit.indel1;
        if let Some((r2, d2)) = hit.indel2 {
            cand.set_extra_indel(r2, d2);
        }
        update_best_mate(best, cand);
    }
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
            let g_s = seg.genomic_start + (ov_s - s_s);
            let len_u16 = u16::try_from(ov_e - ov_s).unwrap_or(0);
            if s_cnt > 0 && g_s > spans[s_cnt - 1].end && j_cnt < MAX_MATE_JUNCS {
                let prev = spans[s_cnt - 1];
                junctions[j_cnt] =
                    CandidateJunction::new(prev.end, g_s, prev.matched_bases, len_u16, strand);
                j_cnt += 1;
            }
            spans[s_cnt] = AlignedSpan::new(g_s, g_s + u32::from(len_u16), len_u16);
            s_cnt += 1;
        }
    }
    let sc = u8::try_from(s_cnt).unwrap_or(0);
    let jc = u8::try_from(j_cnt).unwrap_or(0);
    (spans, sc, junctions, jc)
}

#[inline]
fn matches_chr_at(chr: &IndexedChrom, pos: usize, target: u8) -> bool {
    (chr.ref_seq[pos] | 0x20) == (target | 0x20) || (chr.alt_bytes()[pos] | 0x20) == (target | 0x20)
}

pub(crate) fn classify_donor_dinuc(chr: &IndexedChrom, donor: usize) -> Option<SpliceStrand> {
    if donor + 2 > chr.ref_seq.len() {
        return None;
    }
    if matches_chr_at(chr, donor, b'G')
        && (matches_chr_at(chr, donor + 1, b'T') || matches_chr_at(chr, donor + 1, b'C'))
    {
        return Some(SpliceStrand::Forward);
    }
    (matches_chr_at(chr, donor, b'C') && matches_chr_at(chr, donor + 1, b'T'))
        .then_some(SpliceStrand::Reverse)
}

pub(crate) fn classify_acceptor_dinuc(chr: &IndexedChrom, acceptor: usize) -> Option<SpliceStrand> {
    if acceptor < 2 || acceptor > chr.ref_seq.len() {
        return None;
    }
    if matches_chr_at(chr, acceptor - 2, b'A') && matches_chr_at(chr, acceptor - 1, b'G') {
        return Some(SpliceStrand::Forward);
    }
    ((matches_chr_at(chr, acceptor - 2, b'A') || matches_chr_at(chr, acceptor - 2, b'G'))
        && matches_chr_at(chr, acceptor - 1, b'C'))
    .then_some(SpliceStrand::Reverse)
}

pub(crate) fn classify_dual_allele_motif(
    chr: &IndexedChrom,
    d: usize,
    a: usize,
) -> Option<SpliceStrand> {
    let d_st = classify_donor_dinuc(chr, d)?;
    (Some(d_st) == classify_acceptor_dinuc(chr, a)).then_some(d_st)
}

#[inline]
pub(crate) fn is_strict_canonical_gt_ag(
    chr: &IndexedChrom,
    d: usize,
    a: usize,
    st: SpliceStrand,
) -> bool {
    let (pos, ch) = if st == SpliceStrand::Forward {
        (d + 1, b'T')
    } else {
        (a - 2, b'A')
    };
    matches_chr_at(chr, pos, ch)
}
