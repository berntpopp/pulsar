//! Zero-allocation dual-allele bitplane X-drop, virtual-window, and genomic candidate verification.

use crate::aligner::{IndexedChrom, VariantSplicedIndex, is_acgt};
use crate::aligner_denovo::{
    discover_local_indel_diag, project_template_segments, try_banded_single_indel_gapped,
    try_bridged_indel_softclip,
};
use crate::aligner_exec::AlignConfig;
use crate::aligner_rescue::{CoreContext, build_core_or_spliced_candidate};
use crate::index::RefAltCacheBlock;
use crate::realign::{RealignTier, SplicedLocusTemplate};
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

/// Maximum number of spliced exon spans stored inline per [`MateAlignment`].
pub const MAX_MATE_SPANS: usize = 6;
/// Maximum number of splice junctions stored inline per [`MateAlignment`].
pub const MAX_MATE_JUNCS: usize = 5;
const XDROP_CUTOFF: i32 = 12;

#[derive(Debug, Copy, Clone)]
pub(crate) struct GenomicCand {
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) diag1: i64,
    pub(crate) anchor1: u16,
    pub(crate) diag2: i64,
    pub(crate) anchor2: u16,
}

impl GenomicCand {
    #[inline]
    pub(crate) const fn empty(is_rc: bool) -> Self {
        Self::new(0, is_rc, (0, 0), (0, 0))
    }

    #[inline]
    pub(crate) const fn new(chrom_id: u8, is_rc: bool, d1: (i64, u16), d2: (i64, u16)) -> Self {
        Self {
            chrom_id,
            is_rc,
            diag1: d1.0,
            anchor1: d1.1,
            diag2: d2.0,
            anchor2: d2.1,
        }
    }
}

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
        self.core_edits.saturating_add(self.alt_matches)
    }

    /// Alignment score (`AS:i`) for `SAM`/`BAM` output.
    #[inline]
    #[must_use]
    pub const fn as_score(&self) -> u8 {
        self.r_end
            .saturating_sub(self.r_start)
            .saturating_sub(self.edit_distance.saturating_mul(2))
    }

    /// Check inward `FR` proper-pair orientation and span (`<= 504_000` bp) on the same chromosome.
    #[inline]
    #[must_use]
    pub const fn is_proper_pair(&self, other: &Self) -> bool {
        if self.chrom_id != other.chrom_id || self.is_rc == other.is_rc {
            return false;
        }
        let (fwd, rev) = if self.is_rc {
            (other, self)
        } else {
            (self, other)
        };
        fwd.start_pos() <= rev.end_pos()
            && rev.start_pos() >= fwd.start_pos()
            && rev.end_pos().saturating_sub(fwd.start_pos()) <= 504_000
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
}

#[inline]
const fn valid_bitmask(width: usize) -> u64 {
    if width >= 64 {
        u64::MAX
    } else {
        (1u64 << width) - 1
    }
}

#[inline]
pub(crate) fn update_best_mate(best: &mut Option<MateAlignment>, mut cand: MateAlignment) {
    cand.nh = cand.nh.max(1);
    let Some(cur) = best else {
        *best = Some(cand);
        return;
    };
    let cmp = cand
        .edit_distance
        .cmp(&cur.edit_distance)
        .then_with(|| cand.soft_clipped.cmp(&cur.soft_clipped))
        .then_with(|| (cur.junc_cnt > 0).cmp(&(cand.junc_cnt > 0)))
        .then_with(|| cur.alt_matches.cmp(&cand.alt_matches));
    if cmp.is_lt() {
        *best = Some(cand);
    } else if cmp.is_eq()
        && (cand.chrom_id != cur.chrom_id
            || cand.is_rc != cur.is_rc
            || cand.start_pos().abs_diff(cur.start_pos()) > 16
            || cand.end_pos().abs_diff(cur.end_pos()) > 16)
    {
        cur.nh = cur.nh.max(1).saturating_add(cand.nh);
    }
}

#[inline]
pub(crate) fn score_with_softclip(
    read: &PackedRead2Bit,
    r_start: usize,
    r_end: usize,
    core_edits: u8,
) -> (u8, u8) {
    let m = usize::from(read.len);
    let clip_total = r_start + m.saturating_sub(r_end);
    if clip_total == 0 {
        return (core_edits, 0);
    }
    let clip_hq =
        count_range_ones(&read.hq_mask, 0, r_start) + count_range_ones(&read.hq_mask, r_end, m);
    let pen = 1 + (clip_hq >> 2);
    let pen_u8 = u8::try_from(pen).unwrap_or(u8::MAX);
    let clip_u8 = u8::try_from(clip_total).unwrap_or(u8::MAX);
    (core_edits.saturating_add(pen_u8), clip_u8)
}

#[inline]
pub(crate) fn count_range_ones(words: &[u64; 3], start: usize, end: usize) -> usize {
    if end <= start {
        return 0;
    }
    let mut sum = 0usize;
    for (w, &word) in words.iter().enumerate() {
        let ws = w * 64;
        let lo = start.max(ws);
        let hi = end.min(ws + 64);
        if lo < hi {
            let mask = valid_bitmask(hi - lo) << (lo - ws);
            sum += (word & mask).count_ones() as usize;
        }
    }
    sum
}

#[inline]
pub(crate) const fn bit_at(words: &[u64; 3], pos: usize) -> bool {
    ((words[pos >> 6] >> (pos & 63)) & 1) != 0
}

pub(crate) fn find_xdrop_core(
    err_words: &[u64; 3],
    hq_mask: &[u64; 3],
    len: usize,
    anchor_r: usize,
) -> (usize, usize) {
    if len == 0 {
        return (0, 0);
    }
    let scan_end = (anchor_r + SYNCMER_K).min(len);
    let pivot = (anchor_r..scan_end)
        .find(|&i| !bit_at(err_words, i))
        .unwrap_or_else(|| anchor_r.min(len - 1));

    let best_r = if count_range_ones(err_words, pivot, len) == 0 {
        len
    } else {
        let (mut score, mut peak_right, mut r) = (0i32, 0i32, pivot);
        for i in pivot..len {
            score += step_xdrop_delta(err_words, hq_mask, i);
            if score >= peak_right {
                peak_right = score;
                r = i + 1;
            } else if peak_right - score >= XDROP_CUTOFF {
                break;
            }
        }
        r
    };

    let best_l = if count_range_ones(err_words, 0, pivot) == 0 {
        0
    } else {
        let (mut l_score, mut peak_left, mut l) = (0i32, 0i32, pivot);
        for i in (0..pivot).rev() {
            l_score += step_xdrop_delta(err_words, hq_mask, i);
            if l_score >= peak_left {
                peak_left = l_score;
                l = i;
            } else if peak_left - l_score >= XDROP_CUTOFF {
                break;
            }
        }
        l
    };
    (best_l, best_r)
}

#[inline]
const fn step_xdrop_delta(err_words: &[u64; 3], hq_mask: &[u64; 3], pos: usize) -> i32 {
    if !bit_at(err_words, pos) {
        1
    } else if !bit_at(hq_mask, pos) {
        -2
    } else {
        -3
    }
}

pub(crate) fn verify_virtual_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: (u32, i32, u16, bool),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (win_id, diag, anchor_r, is_rc) = cand;
    let win = index.virtual_windows.get(win_id as usize)?;
    let m = usize::from(read.len);
    let tpl_len = usize::from(win.template.len);
    let (err_words, alt_words) = compute_template_diff_words(&win.template, read, diag);
    let total_errs = count_range_ones(&err_words, 0, m);
    let in_bounds = usize::try_from(diag).is_ok_and(|du| du + m <= tpl_len);

    if in_bounds && is_fast_tier0_hit(&err_words, total_errs, m, cfg.max_subs_tier0) {
        let ed = u8::try_from(total_errs).unwrap_or(0);
        let alts = u8::try_from(count_range_ones(&alt_words, 0, m)).unwrap_or(0);
        let sc = (ed, ed, alts, 0);
        return build_virtual_mate(win, is_rc, (diag, 0, m), sc, RealignTier::Tier0HammingVcf);
    }

    let mut best: Option<MateAlignment> = None;
    let non_lq = count_range_ones(&read.hq_mask, 0, m);
    let (l, r) = find_xdrop_core(&err_words, &read.hq_mask, m, usize::from(anchor_r));
    if r > l && (r - l) >= 28 && (r - l) * 2 >= non_lq {
        let core_ed = u8::try_from(count_range_ones(&err_words, l, r)).unwrap_or(u8::MAX);
        let (score, clip) = score_with_softclip(read, l, r, core_ed);
        if score <= cfg.max_edits_for_len(read.len)
            && (clip == 0 || usize::from(core_ed) * 8 <= (r - l))
        {
            let alts = u8::try_from(count_range_ones(&alt_words, l, r)).unwrap_or(0);
            let sc = (score, core_ed, alts, clip);
            if let Some(c) =
                build_virtual_mate(win, is_rc, (diag, l, r), sc, RealignTier::Tier0HammingVcf)
            {
                update_best_mate(&mut best, c);
            }
        }
    }

    if in_bounds {
        let info = (diag, is_rc, total_errs, non_lq == m);
        try_full_virtual_gapped(win, read, info, (&alt_words, cfg), &mut best);
    }
    best
}

fn try_full_virtual_gapped(
    win: &crate::aligner::VirtualTranscriptWindow,
    read: &PackedRead2Bit,
    info: (i32, bool, usize, bool),
    ctx: (&[u64; 3], &AlignConfig),
    best: &mut Option<MateAlignment>,
) {
    let (diag, is_rc, total_errs, all_hq) = info;
    let (alt_words, cfg) = ctx;
    let m = usize::from(read.len);
    if all_hq && total_errs <= usize::from(cfg.max_edits) {
        let ed = u8::try_from(total_errs).unwrap_or(u8::MAX);
        let alts = u8::try_from(count_range_ones(alt_words, 0, m)).unwrap_or(0);
        let sc = (ed, ed, alts, 0);
        if let Some(c) =
            build_virtual_mate(win, is_rc, (diag, 0, m), sc, RealignTier::Tier0HammingVcf)
        {
            update_best_mate(best, c);
        }
    }
    if best.as_ref().is_some_and(|b| b.edit_distance <= 1) {
        return;
    }
    let tpl_len = i32::from(win.template.len);
    let m_i32 = i32::try_from(m).unwrap_or(0);
    for shift in [-1i32, 1, -2, 2, -3, 3, -4, 4, -5, 5] {
        let d_s = diag + shift;
        if d_s < 0 || d_s + m_i32 > tpl_len {
            continue;
        }
        let (ew, aw) = compute_template_diff_words(&win.template, read, d_s);
        let errs = count_range_ones(&ew, 0, m);
        if errs <= usize::from(cfg.max_edits) {
            let (ed, alts) = (
                u8::try_from(errs).unwrap_or(u8::MAX),
                u8::try_from(count_range_ones(&aw, 0, m)).unwrap_or(0),
            );
            let tier = RealignTier::Tier1AMicroWfa;
            if let Some(c) = build_virtual_mate(win, is_rc, (d_s, 0, m), (ed, ed, alts, 0), tier) {
                update_best_mate(best, c);
            }
        }
    }
}

fn build_virtual_mate(
    win: &crate::aligner::VirtualTranscriptWindow,
    is_rc: bool,
    coords: (i32, usize, usize),
    scores: (u8, u8, u8, u8),
    tier: RealignTier,
) -> Option<MateAlignment> {
    let (diag, l, r) = coords;
    let tpl_start = diag + i32::try_from(l).ok()?;
    let tpl_stop = diag + i32::try_from(r).ok()?;
    if tpl_start < 0 || tpl_stop <= tpl_start || tpl_stop > i32::from(win.template.len) {
        return None;
    }
    let tpl_s = u16::try_from(tpl_start).ok()?;
    let span_len = u16::try_from(tpl_stop - tpl_start).ok()?;
    let (spans, span_cnt, junctions, junc_cnt) =
        project_template_segments(&win.segments, (tpl_s, span_len), win.strand);
    if span_cnt == 0 {
        return None;
    }
    Some(MateAlignment {
        chrom_id: win.chrom_id,
        is_rc,
        nh: 1,
        edit_distance: scores.0,
        core_edits: scores.1,
        alt_matches: scores.2,
        soft_clipped: scores.3,
        r_start: u8::try_from(l).unwrap_or(0),
        r_end: u8::try_from(r).unwrap_or(0),
        indel_r_pos: 0,
        indel_delta: 0,
        tier,
        span_cnt,
        spans,
        junc_cnt,
        junctions,
    })
}

pub(crate) fn verify_genomic_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: GenomicCand,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (chrom_id, diag, anchor_r, is_rc) = (cand.chrom_id, cand.diag1, cand.anchor1, cand.is_rc);
    let chr = index.chroms.get(usize::from(chrom_id))?;
    let m = usize::from(read.len);
    let chr_len = chr.ref_seq.len();
    let (err_words, alt_words) = compute_genomic_diff_words(chr, read, diag);
    let total_errs = count_range_ones(&err_words, 0, m);
    let in_bounds = usize::try_from(diag).is_ok_and(|du| du + m <= chr_len);

    if in_bounds && is_fast_tier0_hit(&err_words, total_errs, m, cfg.max_subs_tier0) {
        let ed = u8::try_from(total_errs).unwrap_or(0);
        let alts = u8::try_from(count_range_ones(&alt_words, 0, m)).unwrap_or(0);
        #[expect(
            clippy::cast_sign_loss,
            clippy::cast_possible_truncation,
            reason = "in_bounds <= 4Gbp"
        )]
        let g_pos = diag as u32;
        let len_u16 = u16::from(read.len);
        return Some(MateAlignment::single_span(
            (chrom_id, is_rc, RealignTier::Tier0HammingVcf),
            (ed, ed, alts, 0),
            (0, read.len),
            AlignedSpan::new(g_pos, g_pos + u32::from(len_u16), len_u16),
        ));
    }

    let core = find_xdrop_core(&err_words, &read.hq_mask, m, usize::from(anchor_r));
    let ctx = CoreContext {
        chr,
        read,
        cfg,
        chrom_id,
        is_rc,
        diag,
        err_words,
        alt_words,
    };
    let mut best = build_core_or_spliced_candidate(&ctx, core);
    if !best
        .as_ref()
        .is_some_and(|b| b.junc_cnt > 0 && b.soft_clipped == 0)
    {
        if cand.diag2 != cand.diag1 {
            let is_right = cand.anchor2 > cand.anchor1;
            try_bridged_indel_softclip(&ctx, (cand.diag2, cand.anchor2, is_right), core, &mut best);
        }
        if best.as_ref().is_none_or(|b| b.indel_delta == 0)
            && (core.0 >= 11 || m.saturating_sub(core.1) >= 10)
            && let Some(alt) = discover_local_indel_diag(chr, read, diag, core)
        {
            try_bridged_indel_softclip(&ctx, alt, core, &mut best);
        }
    }
    try_full_genomic_gapped(&ctx, (total_errs, in_bounds), core, &mut best);
    best
}

#[inline]
fn is_fast_tier0_hit(err_words: &[u64; 3], total_errs: usize, m: usize, max_subs: u8) -> bool {
    total_errs == 0
        || (total_errs <= usize::from(max_subs)
            && m >= 24
            && count_range_ones(err_words, 0, 12) == 0
            && count_range_ones(err_words, m - 12, m) == 0)
}

fn try_full_genomic_gapped(
    ctx: &CoreContext<'_>,
    info: (usize, bool),
    core: (usize, usize),
    best: &mut Option<MateAlignment>,
) {
    let (total_errs, in_bounds) = info;
    let (m, len_u16) = (usize::from(ctx.read.len), u16::from(ctx.read.len));
    if in_bounds
        && best.as_ref().is_none_or(|b| b.indel_delta == 0)
        && total_errs <= usize::from(ctx.cfg.max_edits_for_len(ctx.read.len))
        && let Ok(g_pos) = u32::try_from(ctx.diag)
    {
        let ed = u8::try_from(total_errs).unwrap_or(u8::MAX);
        let alts = u8::try_from(count_range_ones(&ctx.alt_words, 0, m)).unwrap_or(0);
        let meta = (ctx.chrom_id, ctx.is_rc, RealignTier::Tier0HammingVcf);
        let span = AlignedSpan::new(g_pos, g_pos + u32::from(len_u16), len_u16);
        update_best_mate(
            best,
            MateAlignment::single_span(meta, (ed, ed, alts, 0), (0, ctx.read.len), span),
        );
    }
    if total_errs > 0
        && !best
            .as_ref()
            .is_some_and(|b| b.junc_cnt > 0 || (b.indel_delta != 0 && b.soft_clipped == 0))
    {
        try_banded_single_indel_gapped(ctx, core, best);
    }
}

pub(crate) fn compute_genomic_diff_words(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    diag: i64,
) -> ([u64; 3], [u64; 3]) {
    let (m, chr_len) = (usize::from(read.len), chr.ref_seq.len());
    let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let base_i = w * 64;
        let valid = m.saturating_sub(base_i).min(64);
        if valid == 0 {
            break;
        }
        let valid_mask = valid_bitmask(valid);
        let g_w = diag + i64::try_from(base_i).unwrap_or(0);
        if let Ok(gu) = usize::try_from(g_w)
            && gu + valid <= chr_len
        {
            let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, gu);
            let mut r_ok = valid_mask;
            for (b, &ch) in chr.ref_seq[gu..gu + valid].iter().enumerate() {
                if !is_acgt(ch) {
                    r_ok &= !(1u64 << b);
                }
            }
            let valid_both = (!read.n_mask[w]) & r_ok & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) = boundary_genomic_word(chr, read, w, valid, g_w);
        }
    }
    (err_words, alt_words)
}

fn boundary_genomic_word(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    w: usize,
    valid: usize,
    g_w: i64,
) -> (u64, u64) {
    let (mut ew, mut aw) = (0u64, 0u64);
    let chr_len_i = i64::try_from(chr.ref_seq.len()).unwrap_or(0);
    for b in 0..valid {
        let gi = g_w + i64::try_from(b).unwrap_or(0);
        let q_valid = ((read.n_mask[w] >> b) & 1) == 0;
        let Ok(gu) = usize::try_from(gi) else {
            ew |= 1u64 << b;
            continue;
        };
        if !q_valid || gi >= chr_len_i || !is_acgt(chr.ref_seq[gu]) {
            ew |= 1u64 << b;
            continue;
        }
        let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, gu);
        let (ql, qh) = ((read.seq_lo[w] >> b) & 1, (read.seq_hi[w] >> b) & 1);
        let r_eq = ((rl & 1) == ql) && ((rh & 1) == qh);
        let a_eq = ((al & 1) == ql) && ((ah & 1) == qh);
        ew |= u64::from(!r_eq && !a_eq) << b;
        aw |= u64::from(!r_eq && a_eq) << b;
    }
    (ew, aw)
}

fn compute_template_diff_words(
    tpl: &SplicedLocusTemplate,
    read: &PackedRead2Bit,
    diag: i32,
) -> ([u64; 3], [u64; 3]) {
    let (m, tpl_len) = (usize::from(read.len), usize::from(tpl.len));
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
            (err_words[w], alt_words[w]) = boundary_template_word(tpl, read, w, valid, t_w);
        }
    }
    (err_words, alt_words)
}

fn boundary_template_word(
    tpl: &SplicedLocusTemplate,
    read: &PackedRead2Bit,
    w: usize,
    valid: usize,
    t_w: i32,
) -> (u64, u64) {
    let (mut ew, mut aw) = (0u64, 0u64);
    let tpl_len_i = i32::from(tpl.len);
    for b in 0..valid {
        let ti = t_w + i32::try_from(b).unwrap_or(0);
        let q_valid = ((read.n_mask[w] >> b) & 1) == 0;
        let Ok(tu) = usize::try_from(ti) else {
            ew |= 1u64 << b;
            continue;
        };
        if !q_valid || ti >= tpl_len_i || ((tpl.valid_mask[tu >> 6] >> (tu & 63)) & 1) == 0 {
            ew |= 1u64 << b;
            continue;
        }
        let (ql, qh) = ((read.seq_lo[w] >> b) & 1, (read.seq_hi[w] >> b) & 1);
        let r_eq = (((tpl.ref_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.ref_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        let a_eq = (((tpl.alt_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.alt_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        ew |= u64::from(!r_eq && !a_eq) << b;
        aw |= u64::from(!r_eq && a_eq) << b;
    }
    (ew, aw)
}
