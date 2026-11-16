//! Zero-allocation dual-allele bitplane X-drop, virtual-window, and genomic candidate verification.

use crate::aligner::{IndexedChrom, VariantSplicedIndex, is_acgt};
use crate::aligner_denovo::{
    discover_local_indel_diag, try_banded_single_indel_gapped, try_bridged_indel_softclip,
};
use crate::aligner_exec::AlignConfig;
pub use crate::aligner_mate::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use crate::aligner_mate::{boundary_diff_word, overlaps_n_run, project_template_segments};
pub(crate) use crate::aligner_mate::{compute_template_diff_words, valid_bitmask};
use crate::aligner_rescue::{CoreContext, build_core_or_spliced_candidate};
use crate::realign::{RealignTier, best_range_indel_split};
use crate::realign_tier0::try_full_virtual_gapped;
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::AlignedSpan;

pub(crate) use crate::aligner_exec::MAX_SEED_OCCURRENCES;
const XDROP_CUTOFF: i32 = 12;

#[derive(Debug, Copy, Clone)]
pub(crate) struct GenomicCand {
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) diag1: i64,
    pub(crate) anchor1: u16,
    pub(crate) diag2: i64,
    pub(crate) anchor2: u16,
    /// Seeds were complete enough to pair far annotated sites (`aligner_site_pair`).
    pub(crate) pair_sites: bool,
    /// `(min donor, max acceptor)` for de novo overhang partners (`mate_partner_bound`).
    pub(crate) partner_bound: (usize, usize),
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
            pair_sites: true,
            partner_bound: (0, usize::MAX),
        }
    }
}

#[inline]
pub(crate) fn cmp_mate_quality(a: &MateAlignment, b: &MateAlignment) -> core::cmp::Ordering {
    a.edit_distance
        .cmp(&b.edit_distance)
        .then_with(|| a.soft_clipped.cmp(&b.soft_clipped))
        .then_with(|| (b.junc_cnt > 0).cmp(&(a.junc_cnt > 0)))
        .then_with(|| (b.alt_matches & 0x7F).cmp(&(a.alt_matches & 0x7F)))
        .then_with(|| a.sub_edits().cmp(&b.sub_edits()))
}

#[inline]
pub(crate) fn update_best_mate(best: &mut Option<MateAlignment>, mut cand: MateAlignment) {
    cand.nh = cand.nh.max(1);
    let Some(cur) = best else {
        *best = Some(cand);
        return;
    };
    let cmp = cmp_mate_quality(&cand, cur);
    if cmp.is_lt() {
        *best = Some(cand);
    } else if cmp.is_eq() && !same_locus(locus_key(&cand), locus_key(cur)) {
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
    cand: (u32, i32, i32, u16, bool),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (win_id, diag, diag2, anchor_r, is_rc) = cand;
    let win = index.virtual_windows.get(win_id as usize)?;
    let m = usize::from(read.len);
    let tpl_len = win.template.valid_len();
    let (err_words, alt_words) = compute_template_diff_words(&win.template, read, diag);
    let total_errs = count_range_ones(&err_words, 0, m);
    let in_bounds = usize::try_from(diag).is_ok_and(|du| du + m <= tpl_len);
    if in_bounds && is_fast_tier0_hit(&err_words, total_errs, m, cfg.max_subs_tier0) {
        let (ed, alts) = (
            u8::try_from(total_errs).unwrap_or(0),
            u8::try_from(count_range_ones(&alt_words, 0, m)).unwrap_or(0),
        );
        return build_virtual_mate(
            win,
            is_rc,
            (diag, diag, 0, m),
            (ed, ed, alts, 0),
            RealignTier::Tier0HammingVcf,
        );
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
            let tier = RealignTier::Tier0HammingVcf;
            if let Some(c) = build_virtual_mate(win, is_rc, (diag, diag, l, r), sc, tier) {
                update_best_mate(&mut best, c);
            }
        }
    }

    try_virtual_single_indel(
        win,
        read,
        (diag, diag2, is_rc),
        (&err_words, &alt_words, (l, r)),
        (cfg, &mut best),
    );
    let tpl_len_i = i32::try_from(tpl_len).unwrap_or(0);
    if diag >= -12 && diag + i32::try_from(m).unwrap_or(0) <= tpl_len_i + 12 {
        let info = (diag, is_rc, total_errs, in_bounds);
        try_full_virtual_gapped(
            win,
            read,
            info,
            ((&err_words, &alt_words), (l, r), cfg),
            &mut best,
        );
    }
    best
}

fn try_virtual_single_indel(
    win: &crate::aligner::VirtualTranscriptWindow,
    read: &PackedRead2Bit,
    (diag1, diag2, is_rc): (i32, i32, bool),
    (ew1, aw1, (l1, r1)): (&[u64; 3], &[u64; 3], (usize, usize)),
    (cfg, best): (&AlignConfig, &mut Option<MateAlignment>),
) {
    if diag2 == diag1
        || (diag2 - diag1).abs() > 12
        || best.as_ref().is_some_and(|b| b.core_edits < 2)
    {
        return;
    }
    let m = usize::from(read.len);
    let (ew2, aw2) = compute_template_diff_words(&win.template, read, diag2);
    let (l2, r2) = find_xdrop_core(&ew2, &read.hq_mask, m, m >> 1);
    let non_lq = count_range_ones(&read.hq_mask, 0, m);
    for ((d_l, ew_l, aw_l, ls), (d_r, ew_r, aw_r, re)) in [
        ((diag1, ew1, aw1, l1), (diag2, &ew2, &aw2, r2)),
        ((diag2, &ew2, &aw2, l2), (diag1, ew1, aw1, r1)),
    ] {
        let Ok(delta) = i8::try_from(d_r - d_l) else {
            continue;
        };
        let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
        for (rs, r_end) in [(0, m), (ls, re)] {
            if r_end <= rs + ins + 12 || (r_end - rs) < 28 || (r_end - rs) * 2 < non_lq {
                continue;
            }
            if let Some((split, ed_sum)) = best_range_indel_split(ew_l, ew_r, (rs, r_end), ins)
                && ed_sum * 8 <= (r_end - rs)
                && let Ok(b_u8) = u8::try_from(split)
            {
                let indel_bp = delta.unsigned_abs();
                let ed_u8 = u8::try_from(ed_sum).unwrap_or(u8::MAX);
                let (score, clip) =
                    score_with_softclip(read, rs, r_end, ed_u8.saturating_add(1 + (indel_bp >> 3)));
                if score <= cfg.max_edits_for_len(read.len) {
                    let alts = count_range_ones(aw_l, rs, split)
                        + count_range_ones(aw_r, split + ins, r_end);
                    let sc = (
                        score,
                        ed_u8.saturating_add(indel_bp),
                        u8::try_from(alts).unwrap_or(0),
                        clip,
                    );
                    let tier = RealignTier::Tier1AMicroWfa;
                    if let Some(mut c) =
                        build_virtual_mate(win, is_rc, (d_l, d_r, rs, r_end), sc, tier)
                    {
                        (c.indel_r_pos, c.indel_delta) = (b_u8, delta);
                        update_best_mate(best, c);
                    }
                }
            }
        }
    }
}

pub(crate) fn build_virtual_mate(
    win: &crate::aligner::VirtualTranscriptWindow,
    is_rc: bool,
    coords: (i32, i32, usize, usize),
    scores: (u8, u8, u8, u8),
    tier: RealignTier,
) -> Option<MateAlignment> {
    let (d_l, d_r, l, r) = coords;
    let (tpl_start, tpl_stop) = (d_l + i32::try_from(l).ok()?, d_r + i32::try_from(r).ok()?);
    let tpl_len_i = i32::try_from(win.template.valid_len()).unwrap_or(0);
    if tpl_start < 0 || tpl_stop <= tpl_start || tpl_stop > tpl_len_i {
        return None;
    }
    let (tpl_s, span_len) = (
        u16::try_from(tpl_start).ok()?,
        u16::try_from(tpl_stop - tpl_start).ok()?,
    );
    let (spans, span_cnt, junctions, junc_cnt) =
        project_template_segments(&win.segments, (tpl_s, span_len), win.strand);
    (span_cnt > 0).then(|| MateAlignment {
        chrom_id: win.chrom_id,
        is_rc,
        nh: 1,
        edit_distance: scores.0,
        core_edits: scores.1,
        alt_matches: scores.2,
        hp: 0,
        ps: 0,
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
    verify_genomic(index, read, cand, cfg, false)
}

/// [`verify_genomic_candidate`] with the far-intron overhang scan enabled.
pub(crate) fn verify_genomic(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: GenomicCand,
    cfg: &AlignConfig,
    far_scan: bool,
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
        min_denovo_core: 32,
        far_scan,
        pair_sites: cand.pair_sites,
        partner_bound: cand.partner_bound,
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
        && !best.as_ref().is_some_and(|b| {
            (b.junc_cnt > 0 && b.soft_clipped == 0)
                || (b.indel_delta != 0 && b.soft_clipped == 0 && b.sub_edits() == 0)
        })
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
            let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(gu);
            let mut r_ok = valid_mask;
            let mut cand_n =
                !(rl | rh | read.seq_lo[w] | read.seq_hi[w]) & !read.n_mask[w] & valid_mask;
            if cand_n != 0 && overlaps_n_run(&chr.n_runs, gu, gu + valid) {
                let slice = &chr.ref_seq[gu..gu + valid];
                while cand_n != 0 {
                    let b = cand_n.trailing_zeros() as usize;
                    if (slice[b] | 0x20) != b'a' {
                        r_ok &= !(1u64 << b);
                    }
                    cand_n &= cand_n - 1;
                }
            }
            let valid_both = (!read.n_mask[w]) & r_ok & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) = boundary_diff_word(read, w, valid, g_w, |gu| {
                chr.ref_seq
                    .get(gu)
                    .filter(|&&rb| is_acgt(rb))
                    .map(|_| chr.blocks.extract_u64_planes(gu))
            });
        }
    }
    (err_words, alt_words)
}

type LocusKey = (u8, bool, u32, u32);

#[derive(Default)]
pub(crate) struct BestMateTracker {
    pub(crate) best: Option<MateAlignment>,
    tied: [(LocusKey, u8); 4],
    tied_len: usize,
}

#[inline]
const fn locus_key(m: &MateAlignment) -> LocusKey {
    (m.chrom_id, m.is_rc, m.start_pos(), m.end_pos())
}

#[inline]
fn same_locus(a: LocusKey, b: LocusKey) -> bool {
    a.0 == b.0 && a.1 == b.1 && a.2.abs_diff(b.2) <= 16 && a.3.abs_diff(b.3) <= 16
}

#[inline]
const fn is_near_best_mate(cand: &MateAlignment, best: &MateAlignment) -> bool {
    cand.edit_distance <= best.edit_distance.saturating_add(1)
        && cand.soft_clipped <= best.soft_clipped.saturating_add(4)
}

#[expect(clippy::cast_possible_truncation, reason = "tied_len <= 4 fits in u8")]
pub(crate) fn observe_mate_cand(
    tr: &mut BestMateTracker,
    mut cand: MateAlignment,
    anchor: Option<&MateAlignment>,
    cfg: &AlignConfig,
) {
    cand.nh = cand.nh.max(1);
    let Some(cur) = &mut tr.best else {
        (tr.best, tr.tied_len) = (Some(cand), 0);
        return;
    };
    let (cmp, c_loc, b_loc) = (
        cmp_mate_quality(&cand, cur),
        locus_key(&cand),
        locus_key(cur),
    );
    if cmp.is_lt() {
        let max_ed = cand.edit_distance.saturating_add(1);
        let mut kept = 0usize;
        for i in 0..tr.tied_len {
            let (t_loc, t_ed) = tr.tied[i];
            if t_ed <= max_ed && !same_locus(c_loc, t_loc) {
                tr.tied[kept] = (t_loc, t_ed);
                kept += 1;
            }
        }
        if is_near_best_mate(cur, &cand) && !same_locus(c_loc, b_loc) && kept < tr.tied.len() {
            tr.tied[kept] = (b_loc, cur.edit_distance);
            kept += 1;
        }
        tr.tied_len = kept;
        cand.nh = 1 + (kept as u8);
        *cur = cand;
        return;
    }
    if (cmp.is_gt() && !is_near_best_mate(&cand, cur))
        || same_locus(c_loc, b_loc)
        || tr.tied[..tr.tied_len]
            .iter()
            .any(|&(t, _)| same_locus(c_loc, t))
    {
        return;
    }
    cur.nh = cur.nh.max(1).saturating_add(cand.nh);
    let max_intron = cfg.max_intron_len as usize;
    let swap = cmp.is_eq()
        && anchor.is_some_and(|a| {
            a.is_proper_pair_with_max(&cand, max_intron)
                && !a.is_proper_pair_with_max(cur, max_intron)
        });
    if tr.tied_len < tr.tied.len() {
        let entry = if swap {
            (b_loc, cur.edit_distance)
        } else {
            (c_loc, cand.edit_distance)
        };
        (tr.tied[tr.tied_len], tr.tied_len) = (entry, tr.tied_len + 1);
    }
    if swap {
        cand.nh = cur.nh;
        *cur = cand;
    }
}

#[inline]
pub(crate) fn is_redundant_exon_diag(best: Option<&MateAlignment>, gc: &GenomicCand) -> bool {
    let Some(b) = best else { return false };
    if b.junc_cnt == 0 || b.soft_clipped > 0 || b.edit_distance > 0 || gc.chrom_id != b.chrom_id {
        return false;
    }
    let diag_5p = i64::from(b.start_pos()) - i64::from(b.r_start);
    let diag_3p = i64::from(b.end_pos()) - i64::from(b.r_end);
    (gc.diag1 - diag_5p).abs() <= 2 || (gc.diag1 - diag_3p).abs() <= 2
}

#[inline]
pub(crate) const fn is_strong_genomic_cand(cand: &MateAlignment, votes: u16, read_len: u8) -> bool {
    votes >= 3
        && cand.core_edits <= 1
        && cand.soft_clipped < 8
        && (cand.edit_distance <= 3
            || (cand.r_end - cand.r_start) as usize * 3 >= read_len as usize * 2)
}

type DiagSlot<Id> = (Id, i64, u16, i64, u16, u16, u16);

fn insert_diag_hit<Id: Copy + Eq>(
    slots: &mut [DiagSlot<Id>; 32],
    (n, cur): &mut (usize, usize),
    id: Id,
    diag: i64,
    r_pos: u16,
) {
    if let Some(s) = slots[..*n]
        .iter_mut()
        .find(|s| s.0 == id && (s.1 - diag).abs() <= 12)
    {
        if r_pos > s.5 {
            (s.5, s.6) = (r_pos, s.6.saturating_add(1));
            if diag != s.1 {
                (s.3, s.4) = (diag, r_pos);
            }
        } else if r_pos < s.2 {
            if diag != s.1 && s.3 == s.1 {
                (s.3, s.4) = (s.1, s.2);
            }
            (s.1, s.2, s.6) = (diag, r_pos, s.6.saturating_add(1));
        } else if r_pos != s.2 && r_pos != s.5 {
            s.6 = s.6.saturating_add(1);
            if diag != s.1 && s.3 == s.1 {
                (s.3, s.4) = (diag, r_pos);
            }
        }
        return;
    }
    let idx = (0..32)
        .map(|off| (*cur + off) & 31)
        .min_by_key(|&i| if i < *n { slots[i].6 } else { 0 })
        .unwrap_or(0);
    (*n, *cur) = ((*n + 1).min(32), idx + 1);
    slots[idx] = (id, diag, r_pos, diag, r_pos, r_pos, 1);
}

pub(crate) fn top_virtual_diagonals(
    v_hits: &[(u32, i32, u16)],
) -> ([(u32, i32, i32, u16); 4], usize) {
    let (mut slots, mut state) = ([DiagSlot::<u32>::default(); 32], (0usize, 0usize));
    for &(wid, diag, r_pos) in v_hits {
        insert_diag_hit(&mut slots, &mut state, wid, i64::from(diag), r_pos);
    }
    slots[..state.0].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let take = state.0.min(4);
    let mut out = [(0u32, 0i32, 0i32, 0u16); 4];
    for (dst, s) in out.iter_mut().zip(&slots[..take]) {
        *dst = (
            s.0,
            i32::try_from(s.1).unwrap_or(0),
            i32::try_from(s.3).unwrap_or(0),
            s.2,
        );
    }
    (out, take)
}

pub(crate) fn top_genomic_diagonals(
    g_hits: &[(u8, u16, u32)],
    is_rc: bool,
) -> ([(GenomicCand, u16); 6], usize) {
    let (mut slots, mut state) = ([DiagSlot::<u8>::default(); 32], (0usize, 0usize));
    for &(cid, r_pos, g_pos) in g_hits {
        let d = i64::from(g_pos) - i64::from(r_pos);
        insert_diag_hit(&mut slots, &mut state, cid, d, r_pos);
    }
    slots[..state.0].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let take = state.0.min(6);
    let mut out = [(GenomicCand::empty(is_rc), 0u16); 6];
    for (dst, s) in out.iter_mut().zip(&slots[..take]) {
        *dst = (GenomicCand::new(s.0, is_rc, (s.1, s.2), (s.3, s.4)), s.6);
    }
    (out, take)
}
