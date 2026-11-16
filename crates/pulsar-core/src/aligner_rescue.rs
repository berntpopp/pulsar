//! Zero-allocation single-anchor GTF and canonical overhang splice rescue.

use crate::aligner::IndexedChrom;
use crate::aligner_exec::AlignConfig;
use crate::aligner_extend::extend_clipped_ends;
use crate::aligner_overhang_scan::{
    try_far_left_overhang, try_far_right_overhang, try_near_left_overhang, try_near_right_overhang,
};
use crate::aligner_site_pair::{try_paired_left_overhang, try_paired_right_overhang};
use crate::aligner_verify::{MateAlignment, count_range_ones};
use crate::junction_learn::{
    MIN_KNOWN_OVERHANG, learned_cost, learned_penalty, short_overhang_ok, sites_in,
};
use crate::realign::RealignTier;
use crate::realign_tier0::finalize_rescued_mate;
use crate::seq::PackedRead2Bit;
use crate::splice_motif::{denovo_overhang_penalty, noncanon_motif_cost};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

const OVERHANG_XDROP: i32 = 9;

pub(crate) struct CoreContext<'a> {
    pub(crate) chr: &'a IndexedChrom,
    pub(crate) read: &'a PackedRead2Bit,
    pub(crate) cfg: &'a AlignConfig,
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) diag: i64,
    pub(crate) err_words: [u64; 3],
    pub(crate) alt_words: [u64; 3],
    pub(crate) min_denovo_core: usize,
    /// Run the costly far-intron overhang scan (last-resort re-verification only).
    pub(crate) far_scan: bool,
    /// Pair far annotated sites; off when a seed of the read was dropped as a high-copy repeat.
    pub(crate) pair_sites: bool,
    /// `(min donor, max acceptor)` a de novo overhang partner may take (`mate_partner_bound`).
    pub(crate) partner_bound: (usize, usize),
}

#[derive(Copy, Clone)]
pub(crate) struct OverhangHit {
    pub(crate) r_inner: usize,
    pub(crate) r_outer: usize,
    pub(crate) junc: (u32, u32, SpliceStrand),
    pub(crate) span: AlignedSpan,
    pub(crate) chain: Option<(CandidateJunction, AlignedSpan)>,
    pub(crate) edits: u8,
    pub(crate) alt_matches: u8,
    pub(crate) penalty: u8,
}

pub(crate) fn build_core_or_spliced_candidate(
    ctx: &CoreContext<'_>,
    core: (usize, usize),
) -> Option<MateAlignment> {
    let (mut core_l, mut core_r) = core;
    if core_r <= core_l {
        return None;
    }
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let left_hit = ((core_l >= min_a || !ctx.chr.annotated_acceptors.is_empty())
        && (core_r - core_l) >= 16)
        .then(|| rescue_left_overhang(ctx, core_l, core_r))
        .flatten();
    if let Some(lh) = left_hit {
        core_l = lh.r_inner;
    }
    let right_hit = ((m.saturating_sub(core_r) >= min_a || !ctx.chr.annotated_donors.is_empty())
        && core_r >= core_l + min_a)
        .then(|| rescue_right_overhang(ctx, core_l, core_r))
        .flatten();
    if let Some(rh) = right_hit {
        core_r = rh.r_inner;
    }
    let r_start = left_hit.map_or(core_l, |lh| lh.r_outer);
    let r_end = right_hit.map_or(core_r, |rh| rh.r_outer);
    assemble_rescued_mate(ctx, (r_start, core_l, core_r, r_end), left_hit, right_hit)
}

fn assemble_rescued_mate(
    ctx: &CoreContext<'_>,
    bounds: (usize, usize, usize, usize),
    left_hit: Option<OverhangHit>,
    right_hit: Option<OverhangHit>,
) -> Option<MateAlignment> {
    let (r_start, core_l, core_r, r_end) = bounds;
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    if core_r < core_l + min_a || r_end < r_start + 28 {
        return None;
    }
    let (Ok(mid_start), Ok(mid_stop)) = (
        u32::try_from(ctx.diag + i64::try_from(core_l).ok()?),
        u32::try_from(ctx.diag + i64::try_from(core_r).ok()?),
    ) else {
        return None;
    };
    if mid_stop as usize > ctx.chr.ref_seq.len() {
        return None;
    }
    let mid_len = u16::try_from(core_r - core_l).unwrap_or(0);
    let mid_ed = u8::try_from(count_range_ones(&ctx.err_words, core_l, core_r)).unwrap_or(u8::MAX);
    let mid_alt = u8::try_from(count_range_ones(&ctx.alt_words, core_l, core_r)).unwrap_or(0);
    let mid_c = (mid_start, mid_stop, mid_len);
    let (spans, s_cnt, juncs, j_cnt, (core_edits, alt_matches, pen)) =
        pack_rescued_spans(mid_c, (mid_ed, mid_alt), left_hit, right_hit);
    let mut mate = MateAlignment {
        chrom_id: ctx.chrom_id,
        is_rc: ctx.is_rc,
        nh: 1,
        edit_distance: 0,
        core_edits,
        alt_matches,
        hp: 0,
        ps: 0,
        soft_clipped: 0,
        r_start: u8::try_from(r_start).unwrap_or(0),
        r_end: u8::try_from(r_end).unwrap_or(0),
        indel_r_pos: 0,
        indel_delta: 0,
        tier: RealignTier::Tier0HammingVcf,
        span_cnt: s_cnt,
        spans,
        junc_cnt: j_cnt,
        junctions: juncs,
    };
    let pen = pen.saturating_add(extend_clipped_ends(ctx, &mut mate));
    let max_ed = ctx.cfg.max_edits_for_len(ctx.read.len);
    finalize_rescued_mate(ctx.chr, ctx.read, max_ed, pen, mate)
}

type RescuedSpansLayout = (
    [AlignedSpan; 6],
    u8,
    [CandidateJunction; 5],
    u8,
    (u8, u8, u8),
);

fn pack_rescued_spans(
    mid: (u32, u32, u16),
    mid_scores: (u8, u8),
    left_hit: Option<OverhangHit>,
    right_hit: Option<OverhangHit>,
) -> RescuedSpansLayout {
    let mut spans = MateAlignment::empty_spans();
    let mut juncs = MateAlignment::empty_juncs();
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut core_edits, mut alt_matches, mut pen) = (mid_scores.0, mid_scores.1, 0u8);

    if let Some(lh) = left_hit {
        if let Some((j0, sp0)) = lh.chain {
            (spans[s_cnt], juncs[j_cnt]) = (sp0, j0);
            (s_cnt, j_cnt) = (s_cnt + 1, j_cnt + 1);
        }
        spans[s_cnt] = lh.span;
        s_cnt += 1;
        let (d, a, st) = lh.junc;
        juncs[j_cnt] = CandidateJunction::new(d, a, lh.span.matched_bases, mid.2, st);
        j_cnt += 1;
        core_edits = core_edits.saturating_add(lh.edits);
        alt_matches = alt_matches.saturating_add(lh.alt_matches);
        pen = pen.saturating_add(lh.penalty);
    }
    spans[s_cnt] = AlignedSpan::new(mid.0, mid.1, mid.2);
    s_cnt += 1;

    if let Some(rh) = right_hit {
        let (d, a, st) = rh.junc;
        juncs[j_cnt] = CandidateJunction::new(d, a, mid.2, rh.span.matched_bases, st);
        j_cnt += 1;
        spans[s_cnt] = rh.span;
        s_cnt += 1;
        if let Some((j2, sp2)) = rh.chain {
            (juncs[j_cnt], spans[s_cnt]) = (j2, sp2);
            (j_cnt, s_cnt) = (j_cnt + 1, s_cnt + 1);
        }
        core_edits = core_edits.saturating_add(rh.edits);
        alt_matches = alt_matches.saturating_add(rh.alt_matches);
        pen = pen.saturating_add(rh.penalty);
    }
    (
        spans,
        u8::try_from(s_cnt).unwrap_or(0),
        juncs,
        u8::try_from(j_cnt).unwrap_or(0),
        (core_edits, alt_matches, pen),
    )
}

#[inline]
fn overhang_qual(len: usize, edits: u8) -> i32 {
    i32::try_from(len).unwrap_or(0) - 4 * i32::from(edits)
}

/// Skip the de novo search if a GTF/learned hit explains the whole overhang (a partial one, e.g.
/// `5M` onto a far annotated acceptor + `5S`, must not hide a full-length novel junction) with `<= 1`
/// edit, or 0 under `junction.exact_annot` (`#365`: an exact novel site near an annotated one).
#[inline]
fn skip_denovo_overhang(
    ctx: &CoreContext<'_>,
    core: (usize, usize),
    rem: usize,
    best: Option<OverhangHit>,
) -> bool {
    let (core_len, m) = (core.1 - core.0, usize::from(ctx.read.len));
    let (lo, hi) = best.map_or((0, 0), |h| {
        if h.r_outer > h.r_inner {
            (h.r_outer, m)
        } else {
            (0, h.r_outer)
        }
    });
    let max_edits = u8::from(!ctx.cfg.junction.exact_annot);
    best.is_some_and(|h| h.edits <= max_edits && count_range_ones(&ctx.read.hq_mask, lo, hi) == 0)
        || rem < 5
        || core_len < ctx.min_denovo_core
        || count_range_ones(&ctx.err_words, core.0, core.1) > 2 + ((core_len * 3) >> 7)
}

pub(crate) fn rescue_right_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
) -> Option<OverhangHit> {
    let g_r = u32::try_from(ctx.diag + i64::try_from(core_r).ok()?).ok()?;
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_min = i64::try_from(core_l + min_a).unwrap_or(0);
    let b_max = i64::try_from(m.saturating_sub(MIN_KNOWN_OVERHANG)).unwrap_or(0);

    let mut best: Option<(i32, OverhangHit)> = None;
    let (lo, hi) = (g_r.saturating_sub(12), g_r.saturating_add(4));
    for ((d, a, strand), learned) in
        sites_in(&ctx.chr.annotated_donors, &ctx.chr.learned_donors, lo, hi)
    {
        let b_i = i64::from(d) - ctx.diag;
        if a <= d || a - d > ctx.cfg.max_intron_len || b_i < b_min || b_i > b_max {
            continue;
        }
        if let Ok(b) = usize::try_from(b_i)
            && let Some(hit) = eval_right_splice(ctx, b, (d, a, strand), (m - b).min(min_a), true)
            && short_overhang_ok(&hit, m, count_range_ones(&ctx.err_words, b, m), min_a)
            && let Some(hit) = learned_cost(hit, learned, min_a)
        {
            let qual = overhang_qual(hit.r_outer - b, hit.edits);
            if best.is_none_or(|(bq, _)| qual > bq) {
                best = Some((qual, hit));
            }
        }
    }
    if !skip_denovo_overhang(
        ctx,
        (core_l, core_r),
        m.saturating_sub(core_r),
        best.map(|(_, h)| h),
    ) {
        try_near_right_overhang(ctx, core_l, core_r, &mut best);
        try_paired_right_overhang(ctx, core_l, core_r, &mut best);
        try_far_right_overhang(ctx, (core_l, core_r), &mut best);
    }
    best.map(|(_, h)| h)
}

fn eval_right_splice(
    ctx: &CoreContext<'_>,
    b: usize,
    junc: (u32, u32, SpliceStrand),
    min_req: usize,
    allow_chain: bool,
) -> Option<OverhangHit> {
    let (_, a, _) = junc;
    let m = usize::from(ctx.read.len);
    let (mut r_outer, mut edits, mut alt_matches) =
        extend_exon_right(ctx.chr, ctx.read, b, a as usize);
    let len1 = r_outer.saturating_sub(b);
    if len1 < min_req || edits > 2 {
        return None;
    }
    let (mut m_len1, mut chain, mut penalty) = (u16::try_from(len1).unwrap_or(0), None, 0);
    if allow_chain
        && let Some((j2, sp2, ml1, r_end2, ed2, (alt2, pen2))) =
            try_chain_second_gtf_donor(ctx, r_outer, (a, m_len1), min_req)
    {
        (m_len1, r_outer, chain, penalty) = (ml1, r_end2, Some((j2, sp2)), pen2);
        (edits, alt_matches) = (edits.saturating_add(ed2), alt_matches.saturating_add(alt2));
    } else if count_range_ones(&ctx.read.hq_mask, r_outer, m) > 6 && !(len1 >= 18 && edits <= 1) {
        return None;
    }
    let span = AlignedSpan::new(a, a + u32::from(m_len1), m_len1);
    Some(OverhangHit {
        r_inner: b,
        r_outer,
        junc,
        span,
        chain,
        edits,
        alt_matches,
        penalty,
    })
}

/// A chained 2nd junction: junction, its span, first-span length, read end, edits, and
/// `(alt matches, learned penalty)`.
type ChainedJunction = (CandidateJunction, AlignedSpan, u16, usize, u8, (u8, u8));

fn try_chain_second_gtf_donor(
    ctx: &CoreContext<'_>,
    r_end1: usize,
    mid_exon: (u32, u16),
    min_req: usize,
) -> Option<ChainedJunction> {
    let (g_start1, prev_len) = mid_exon;
    let (g_end1, m) = (g_start1 + u32::from(prev_len), usize::from(ctx.read.len));
    let min_d2 = g_start1.saturating_add(8);
    if min_d2 > g_end1 {
        return None;
    }
    let (gtf, learned) = (&ctx.chr.annotated_donors, &ctx.chr.learned_donors);
    for ((d2, a2, st2), is_learned) in sites_in(gtf, learned, min_d2, g_end1) {
        if a2 <= d2 || a2 - d2 > ctx.cfg.max_intron_len {
            continue;
        }
        let trim = (g_end1 - d2) as usize;
        let m_len1 = u16::try_from(d2 - g_start1).unwrap_or(0);
        let r_pos2 = r_end1.saturating_sub(trim);
        if usize::from(m_len1) < min_req || m.saturating_sub(r_pos2) < min_req {
            continue;
        }
        let (r_end2, ed2, alt2) = extend_exon_right(ctx.chr, ctx.read, r_pos2, a2 as usize);
        let len2 = r_end2.saturating_sub(r_pos2);
        if let Some(pen2) = learned_penalty(is_learned, st2, ed2)
            && len2 >= min_req
            && ed2 <= 1
            && count_range_ones(&ctx.read.hq_mask, r_end2, m) <= 6
        {
            let len2_u16 = u16::try_from(len2).unwrap_or(0);
            let j2 = CandidateJunction::new(d2, a2, m_len1, len2_u16, st2);
            let sp2 = AlignedSpan::new(a2, a2 + u32::from(len2_u16), len2_u16);
            return Some((j2, sp2, m_len1, r_end2, ed2, (alt2, pen2)));
        }
    }
    None
}

fn commit_denovo_hit(
    ctx: &CoreContext<'_>,
    junc: (usize, usize, SpliceStrand),
    metrics: (usize, usize, usize),
    mut hit: OverhangHit,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let (du, au, strand) = junc;
    let (len, tail_hq, max_tail_hq) = metrics;
    let short_ok = au.saturating_sub(du) <= 2_500 && tail_hq <= max_tail_hq;
    if let Some(pen) = denovo_overhang_penalty(ctx.chr, junc, len, hit.edits, short_ok) {
        // Canonical hits outrank all non-canonical ones; among those each implied motif SNV costs
        // an edit, so a repeat-shifted copy (anchor longer by the shift) loses to the true site.
        let nc_rank = if strand == SpliceStrand::NonCanonical {
            1_000 + 4 * i32::from(noncanon_motif_cost(ctx.chr, du, au))
        } else {
            0
        };
        let qual = overhang_qual(len, hit.edits) - nc_rank;
        if best.is_none_or(|(bq, _)| qual > bq) {
            // `#365`: an exact strict-canonical overhang (penalty 2) ties a 1-mismatch annotated one
            // on edit distance and wins on substitutions.
            hit.penalty = pen - u8::from(ctx.cfg.junction.exact_annot && pen == 2);
            *best = Some((qual, hit));
        }
    }
}

pub(crate) fn eval_denovo_right_hit(
    ctx: &CoreContext<'_>,
    coords: (usize, usize, usize),
    strand: SpliceStrand,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let (b, du, au) = coords;
    if let (Ok(d), Ok(a)) = (u32::try_from(du), u32::try_from(au))
        && let Some(hit) = eval_right_splice(ctx, b, (d, a, strand), 8, false)
    {
        let tail_hq = count_range_ones(&ctx.read.hq_mask, hit.r_outer, usize::from(ctx.read.len));
        let m = (hit.r_outer - b, tail_hq, 2);
        commit_denovo_hit(ctx, (du, au, strand), m, hit, best);
    }
}

pub(crate) fn rescue_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
) -> Option<OverhangHit> {
    let g_l = (ctx.diag + i64::try_from(core_l).ok()?).max(0);
    let g_l_u32 = u32::try_from(g_l).unwrap_or(u32::MAX);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_min = i64::try_from(MIN_KNOWN_OVERHANG).unwrap_or(3);
    let b_max = i64::try_from(core_r.saturating_sub(min_a)).unwrap_or(0);

    let mut best: Option<(i32, OverhangHit)> = None;
    let (lo, hi) = (g_l_u32.saturating_sub(4), g_l_u32.saturating_add(12));
    let (gtf, learned_t) = (&ctx.chr.annotated_acceptors, &ctx.chr.learned_acceptors);
    for ((a, d, strand), learned) in sites_in(gtf, learned_t, lo, hi) {
        let b_i = i64::from(a) - ctx.diag;
        if a <= d || a - d > ctx.cfg.max_intron_len || b_i < b_min || b_i > b_max {
            continue;
        }
        if let Ok(b) = usize::try_from(b_i)
            && let Some(hit) = eval_left_splice(ctx, b, (d, a, strand), b.min(min_a), true)
            && short_overhang_ok(&hit, 0, count_range_ones(&ctx.err_words, 0, b), min_a)
            && let Some(hit) = learned_cost(hit, learned, min_a)
        {
            let qual = overhang_qual(b - hit.r_outer, hit.edits);
            if best.is_none_or(|(bq, _)| qual > bq) {
                best = Some((qual, hit));
            }
        }
    }
    if !skip_denovo_overhang(ctx, (core_l, core_r), core_l, best.map(|(_, h)| h)) {
        try_near_left_overhang(ctx, core_l, core_r, &mut best);
        try_paired_left_overhang(ctx, core_l, core_r, &mut best);
        try_far_left_overhang(ctx, (core_l, core_r), &mut best);
    }
    best.map(|(_, h)| h)
}

fn eval_left_splice(
    ctx: &CoreContext<'_>,
    b: usize,
    junc: (u32, u32, SpliceStrand),
    min_req: usize,
    allow_chain: bool,
) -> Option<OverhangHit> {
    let (d, _, _) = junc;
    let (mut r_outer, mut edits, mut alt_matches) =
        extend_exon_left(ctx.chr, ctx.read, b, d as usize);
    let len = b.saturating_sub(r_outer);
    if len < min_req || edits > 2 {
        return None;
    }
    let (mut m_len1, mut chain, mut penalty) = (u16::try_from(len).unwrap_or(0), None, 0);
    let g_start1 = d.saturating_sub(u32::from(m_len1));
    if allow_chain
        && let Some((j0, sp0, ml1, r_start0, ed0, (alt0, pen0))) =
            try_chain_second_gtf_acceptor(ctx, r_outer, (g_start1, m_len1), min_req)
    {
        (m_len1, r_outer, chain, penalty) = (ml1, r_start0, Some((j0, sp0)), pen0);
        (edits, alt_matches) = (edits.saturating_add(ed0), alt_matches.saturating_add(alt0));
    } else if left_lead_hq(ctx.read, r_outer) > 6 && !(len >= 18 && edits <= 1) {
        return None;
    }
    let span = AlignedSpan::new(d.saturating_sub(u32::from(m_len1)), d, m_len1);
    Some(OverhangHit {
        r_inner: b,
        r_outer,
        junc,
        span,
        chain,
        edits,
        alt_matches,
        penalty,
    })
}

fn try_chain_second_gtf_acceptor(
    ctx: &CoreContext<'_>,
    r_start1: usize,
    mid_exon: (u32, u16),
    min_req: usize,
) -> Option<ChainedJunction> {
    let (g_start1, prev_len) = mid_exon;
    let g_end1 = g_start1 + u32::from(prev_len);
    let max_a0 = g_end1.saturating_sub(8);
    if g_start1 > max_a0 {
        return None;
    }
    let (gtf, learned) = (&ctx.chr.annotated_acceptors, &ctx.chr.learned_acceptors);
    for ((a0, d0, st0), is_learned) in sites_in(gtf, learned, g_start1, max_a0) {
        if a0 <= d0 || a0 - d0 > ctx.cfg.max_intron_len {
            continue;
        }
        let trim = (a0 - g_start1) as usize;
        let m_len1 = u16::try_from(g_end1 - a0).unwrap_or(0);
        let r_pos2 = r_start1 + trim;
        if usize::from(m_len1) < min_req || r_pos2 < min_req {
            continue;
        }
        let (r_start0, ed0, alt0) = extend_exon_left(ctx.chr, ctx.read, r_pos2, d0 as usize);
        let len0 = r_pos2.saturating_sub(r_start0);
        if let Some(pen0) = learned_penalty(is_learned, st0, ed0)
            && len0 >= min_req
            && ed0 <= 1
            && left_lead_hq(ctx.read, r_start0) <= 6
        {
            let len0_u16 = u16::try_from(len0).unwrap_or(0);
            let sp0 = AlignedSpan::new(d0 - u32::from(len0_u16), d0, len0_u16);
            let j0 = CandidateJunction::new(d0, a0, len0_u16, m_len1, st0);
            return Some((j0, sp0, m_len1, r_start0, ed0, (alt0, pen0)));
        }
    }
    None
}

pub(crate) fn eval_denovo_left_hit(
    ctx: &CoreContext<'_>,
    coords: (usize, usize, usize),
    strand: SpliceStrand,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let (b, du, au) = coords;
    if let (Ok(d), Ok(a)) = (u32::try_from(du), u32::try_from(au))
        && let Some(hit) = eval_left_splice(ctx, b, (d, a, strand), 8, false)
    {
        let m = (b - hit.r_outer, left_lead_hq(ctx.read, hit.r_outer), 0);
        commit_denovo_hit(ctx, (du, au, strand), m, hit, best);
    }
}

#[inline]
fn left_lead_hq(read: &PackedRead2Bit, r_start: usize) -> usize {
    if (9..=11).contains(&r_start)
        && (is_adapter_5p_at(read, r_start - 9) || is_adapter_5p_at(read, 0))
    {
        0
    } else {
        count_range_ones(&read.hq_mask, 0, r_start)
    }
}

pub(crate) fn extend_exon_right(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    r_from: usize,
    g_from: usize,
) -> (usize, u8, u8) {
    let m = usize::from(read.len);
    let max_len = (m - r_from).min(chr.ref_seq.len().saturating_sub(g_from));
    let mut state = (0i32, 0u8, 0u8);
    let (mut best_score, mut best_r, mut best_ed, mut best_alt) = (0i32, r_from, 0u8, 0u8);

    for k in 0..max_len {
        step_overhang_base(chr, read, r_from + k, g_from + k, &mut state);
        if state.0 >= best_score {
            (best_score, best_r, best_ed, best_alt) = (state.0, r_from + k + 1, state.1, state.2);
        } else if best_score - state.0 >= OVERHANG_XDROP {
            break;
        }
    }
    (best_r, best_ed, best_alt)
}

pub(crate) fn extend_exon_left(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    r_until: usize,
    g_until: usize,
) -> (usize, u8, u8) {
    let max_len = r_until.min(g_until);
    let mut state = (0i32, 0u8, 0u8);
    let (mut best_score, mut best_l, mut best_ed, mut best_alt) = (0i32, r_until, 0u8, 0u8);

    for k in 1..=max_len {
        let (rp, gp) = (r_until - k, g_until - k);
        if gp >= chr.ref_seq.len() {
            break;
        }
        step_overhang_base(chr, read, rp, gp, &mut state);
        if state.0 >= best_score {
            (best_score, best_l, best_ed, best_alt) = (state.0, rp, state.1, state.2);
        } else if best_score - state.0 >= OVERHANG_XDROP {
            break;
        }
    }
    (best_l, best_ed, best_alt)
}

#[inline]
fn step_overhang_base(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
    state: &mut (i32, u8, u8),
) {
    let q_valid = ((read.n_mask[rp >> 6] >> (rp & 63)) & 1) == 0;
    let hq = ((read.hq_mask[rp >> 6] >> (rp & 63)) & 1) != 0;
    let (matched, is_alt) = if q_valid {
        base_matches_dual(chr, read, rp, gp)
    } else {
        (false, false)
    };
    if matched {
        state.0 += i32::from(hq);
        state.2 = state.2.saturating_add(u8::from(is_alt));
    } else {
        state.0 -= if hq { 3 } else { 2 };
        state.1 = state.1.saturating_add(1);
    }
}

#[inline]
pub(crate) fn base_matches_dual(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
) -> (bool, bool) {
    if !crate::aligner::is_acgt(chr.ref_seq[gp]) {
        return (false, false);
    }
    let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(gp);
    let ql = (read.seq_lo[rp >> 6] >> (rp & 63)) & 1;
    let qh = (read.seq_hi[rp >> 6] >> (rp & 63)) & 1;
    let r_eq = ((rl & 1) == ql) && ((rh & 1) == qh);
    let a_eq = ((al & 1) == ql) && ((ah & 1) == qh);
    (r_eq || a_eq, !r_eq && a_eq)
}

/// Detect 9-bp Illumina universal (`AGATCGGAA`) or Nextera (`CTGTCTCTT` / `CGAGATCTA`) 3' adapter overhang.
#[inline]
pub(crate) fn is_adapter_3p_at(read: &PackedRead2Bit, pos: usize) -> bool {
    if pos + 9 > usize::from(read.len) {
        return false;
    }
    let lo = PackedRead2Bit::slice_plane(&read.seq_lo, pos, 9);
    let hi = PackedRead2Bit::slice_plane(&read.seq_hi, pos, 9);
    (lo == 0x018 && hi == 0x06A) || (lo == 0x1FB && hi == 0x1AE) || (lo == 0x0E1 && hi == 0x0AA)
}

/// Detect 9-bp reverse-complement universal (`TTCCGATCT`) or Nextera (`ATAGATCTC` / `TAGATCTCG`) 5' leader.
#[inline]
pub(crate) fn is_adapter_5p_at(read: &PackedRead2Bit, pos: usize) -> bool {
    if pos + 9 > usize::from(read.len) {
        return false;
    }
    let lo = PackedRead2Bit::slice_plane(&read.seq_lo, pos, 9);
    let hi = PackedRead2Bit::slice_plane(&read.seq_hi, pos, 9);
    (lo == 0x1CF && hi == 0x153) || (lo == 0x1E2 && hi == 0x0AA) || (lo == 0x0F1 && hi == 0x155)
}

#[cfg(test)]
mod tests {
    use super::{CoreContext, rescue_right_overhang};
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::aligner_exec::AlignConfig;
    use crate::seq::PackedRead2Bit;
    use rand::{Rng, SeedableRng};

    /// `#365`: annotated intron `[20_000, 30_000)`; the read splices 6 bp downstream inside a 6-mer
    /// tandem repeat, so the annotated acceptor explains its 14 bp overhang with 1 mismatch.
    fn right_junction(cfg: &AlignConfig) -> Option<(u32, u32)> {
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x365);
        let mut s: Vec<u8> = (0..40_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        s[20_000..20_006].copy_from_slice(b"GTAAGT");
        s[29_994..30_000].copy_from_slice(b"TTTCAG");
        for k in 0..4 {
            s[30_000 + 6 * k..30_006 + 6 * k].copy_from_slice(b"TCCTAG");
        }
        s[30_001] = b'G';
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: crate::splicing::SpliceStrand::Forward,
            exons: vec![(19_000, 20_000), (30_000, 31_000)],
        };
        let ctg = IndexContig {
            name: "c1".into(),
            seq: s.clone(),
        };
        let index = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
        let seq = [&s[19_938..20_000], &s[30_006..30_020]].concat();
        let read = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
        let mut err_words = [0u64; 3];
        for i in (0..seq.len()).filter(|&i| seq[i] != s[19_938 + i]) {
            err_words[i >> 6] |= 1 << (i & 63);
        }
        let ctx = CoreContext {
            chr: index.chroms.first()?,
            read: &read,
            cfg,
            chrom_id: 0,
            is_rc: false,
            diag: 19_938,
            err_words,
            alt_words: [0; 3],
            min_denovo_core: 32,
            far_scan: false,
            pair_sites: true,
            partner_bound: (0, usize::MAX),
        };
        rescue_right_overhang(&ctx, 0, 62).map(|h| (h.junc.0, h.junc.1))
    }

    #[test]
    fn exact_annot_searches_de_novo_past_a_one_edit_annotated_hit() {
        let mut on = AlignConfig::default();
        assert_eq!(right_junction(&on), Some((20_000, 30_000)));
        on.junction.exact_annot = true;
        assert_eq!(right_junction(&on), Some((20_000, 30_006)));
    }
}
