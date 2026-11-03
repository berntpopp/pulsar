//! Zero-allocation single-anchor GTF and canonical overhang splice rescue.

use crate::aligner::IndexedChrom;
use crate::aligner_denovo::{
    DE_NOVO_INTRON_PENALTY, build_acceptor_overhang_pattern, build_donor_overhang_pattern,
    classify_acceptor_dinuc, classify_donor_dinuc, is_informative_kmer, is_strict_canonical_gt_ag,
    scan_bitplane_pattern,
};
use crate::aligner_exec::AlignConfig;
use crate::aligner_verify::{MateAlignment, count_range_ones, score_with_softclip};
use crate::index::RefAltCacheBlock;
use crate::realign::RealignTier;
use crate::seq::PackedRead2Bit;
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

const OVERHANG_XDROP: i32 = 9;
const DENOVO_SCAN_BP: usize = 12_288;

pub(crate) struct CoreContext<'a> {
    pub(crate) chr: &'a IndexedChrom,
    pub(crate) read: &'a PackedRead2Bit,
    pub(crate) cfg: &'a AlignConfig,
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) diag: i64,
    pub(crate) err_words: [u64; 3],
    pub(crate) alt_words: [u64; 3],
}

#[derive(Copy, Clone)]
struct LeftOverhangHit {
    split_b: usize,
    read_start: usize,
    span: AlignedSpan,
    donor: u32,
    acceptor: u32,
    strand: SpliceStrand,
    edits: u8,
    alts: u8,
    pen: u8,
}

#[derive(Copy, Clone)]
struct RightOverhangHit {
    split_b: usize,
    read_end: usize,
    donor: u32,
    acceptor: u32,
    strand: SpliceStrand,
    span1: AlignedSpan,
    second: Option<(CandidateJunction, AlignedSpan)>,
    edits: u8,
    alts: u8,
    pen: u8,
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
    let has_acc = !ctx.chr.annotated_acceptors.is_empty();
    let left_hit = if (core_l >= min_a || has_acc) && (core_r - core_l) >= 16 {
        rescue_left_overhang(ctx, core_l, core_r)
    } else {
        None
    };
    let r_start = if let Some(lh) = left_hit {
        core_l = lh.split_b;
        lh.read_start
    } else {
        core_l
    };

    let has_don = !ctx.chr.annotated_donors.is_empty();
    let right_hit = if (m.saturating_sub(core_r) >= min_a || has_don) && core_r >= core_l + min_a {
        rescue_right_overhang(ctx, core_l, core_r)
    } else {
        None
    };
    let r_end = if let Some(rh) = right_hit {
        core_r = rh.split_b;
        rh.read_end
    } else {
        core_r
    };

    assemble_rescued_mate(ctx, (r_start, core_l, core_r, r_end), left_hit, right_hit)
}

fn assemble_rescued_mate(
    ctx: &CoreContext<'_>,
    bounds: (usize, usize, usize, usize),
    left_hit: Option<LeftOverhangHit>,
    right_hit: Option<RightOverhangHit>,
) -> Option<MateAlignment> {
    let (r_start, core_l, core_r, r_end) = bounds;
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    if core_r < core_l + min_a || r_end <= r_start {
        return None;
    }
    let g_start_mid = ctx.diag + i64::try_from(core_l).ok()?;
    let g_stop_mid = ctx.diag + i64::try_from(core_r).ok()?;
    if g_start_mid < 0 || g_stop_mid > i64::try_from(ctx.chr.ref_seq.len()).unwrap_or(0) {
        return None;
    }
    let aligned_len = r_end - r_start;
    if aligned_len < 28 || aligned_len * 2 < count_range_ones(&ctx.read.hq_mask, 0, m) {
        return None;
    }

    let (Ok(mid_start), Ok(mid_stop)) = (u32::try_from(g_start_mid), u32::try_from(g_stop_mid))
    else {
        return None;
    };
    let mid_len = u16::try_from(core_r - core_l).unwrap_or(0);
    let mid_ed = u8::try_from(count_range_ones(&ctx.err_words, core_l, core_r)).unwrap_or(u8::MAX);
    let mid_alt = u8::try_from(count_range_ones(&ctx.alt_words, core_l, core_r)).unwrap_or(0);
    let mid_c = (mid_start, mid_stop, mid_len);
    let (spans, s_cnt, juncs, j_cnt, (core_edits, alt_matches, pen)) =
        pack_rescued_spans(mid_c, (mid_ed, mid_alt), left_hit, right_hit);

    let (score, soft_clipped) =
        score_with_softclip(ctx.read, r_start, r_end, core_edits.saturating_add(pen));
    if score > ctx.cfg.max_edits_for_len(ctx.read.len)
        || (soft_clipped > 0 && j_cnt == 0 && usize::from(core_edits) * 8 > aligned_len)
    {
        return None;
    }
    Some(MateAlignment {
        chrom_id: ctx.chrom_id,
        is_rc: ctx.is_rc,
        nh: 1,
        edit_distance: score,
        core_edits,
        alt_matches,
        soft_clipped,
        r_start: u8::try_from(r_start).unwrap_or(0),
        r_end: u8::try_from(r_end).unwrap_or(0),
        indel_r_pos: 0,
        indel_delta: 0,
        tier: RealignTier::Tier0HammingVcf,
        span_cnt: s_cnt,
        spans,
        junc_cnt: j_cnt,
        junctions: juncs,
    })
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
    left_hit: Option<LeftOverhangHit>,
    right_hit: Option<RightOverhangHit>,
) -> RescuedSpansLayout {
    let mut spans = MateAlignment::empty_spans();
    let mut juncs = MateAlignment::empty_juncs();
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut core_edits, mut alt_matches, mut pen) = (mid_scores.0, mid_scores.1, 0u8);

    if let Some(lh) = left_hit {
        spans[s_cnt] = lh.span;
        s_cnt += 1;
        let l_mb = lh.span.matched_bases;
        juncs[j_cnt] = CandidateJunction::new(lh.donor, lh.acceptor, l_mb, mid.2, lh.strand);
        j_cnt += 1;
        core_edits = core_edits.saturating_add(lh.edits);
        alt_matches = alt_matches.saturating_add(lh.alts);
        pen = pen.saturating_add(lh.pen);
    }
    spans[s_cnt] = AlignedSpan::new(mid.0, mid.1, mid.2);
    s_cnt += 1;

    if let Some(rh) = right_hit {
        let r_mb = rh.span1.matched_bases;
        juncs[j_cnt] = CandidateJunction::new(rh.donor, rh.acceptor, mid.2, r_mb, rh.strand);
        j_cnt += 1;
        spans[s_cnt] = rh.span1;
        s_cnt += 1;
        if let Some((j2, sp2)) = rh.second {
            juncs[j_cnt] = j2;
            j_cnt += 1;
            spans[s_cnt] = sp2;
            s_cnt += 1;
        }
        core_edits = core_edits.saturating_add(rh.edits);
        alt_matches = alt_matches.saturating_add(rh.alts);
        pen = pen.saturating_add(rh.pen);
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

fn rescue_right_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
) -> Option<RightOverhangHit> {
    let g_r = u32::try_from(ctx.diag + i64::try_from(core_r).ok()?).ok()?;
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_min = i64::try_from(core_l + min_a).unwrap_or(0);
    let b_max = i64::try_from(m.saturating_sub(min_a)).unwrap_or(0);

    let mut best: Option<(i32, RightOverhangHit)> = None;
    let idx0 = ctx
        .chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g_r.saturating_sub(12));
    for &(d, a, strand) in &ctx.chr.annotated_donors[idx0..] {
        if d > g_r.saturating_add(4) {
            break;
        }
        if a <= d || a - d > ctx.cfg.max_intron_len {
            continue;
        }
        let b_i = i64::from(d) - ctx.diag;
        if b_i < b_min || b_i > b_max {
            continue;
        }
        let Ok(b) = usize::try_from(b_i) else {
            continue;
        };
        if let Some(hit) = eval_right_splice(ctx, b, (d, a, strand), min_a, true) {
            let qual = overhang_qual(hit.read_end - b, hit.edits);
            if best.is_none_or(|(bq, _)| qual > bq) {
                best = Some((qual, hit));
            }
        }
    }
    let core_len = core_r - core_l;
    if best.is_some_and(|(_, h)| h.edits <= 1)
        || m.saturating_sub(core_r) < 5
        || core_len * 2 < m
        || count_range_ones(&ctx.err_words, core_l, core_r) > 2 + ((core_len * 3) >> 7)
    {
        return best.map(|(_, h)| h);
    }
    try_denovo_right_overhang(ctx, core_l, core_r, &mut best);
    best.map(|(_, h)| h)
}

fn eval_right_splice(
    ctx: &CoreContext<'_>,
    b: usize,
    junc: (u32, u32, SpliceStrand),
    min_req: usize,
    allow_chain: bool,
) -> Option<RightOverhangHit> {
    let (d, a, strand) = junc;
    let m = usize::from(ctx.read.len);
    let (r_end1, ed1, alt1) = extend_exon_right(ctx.chr, ctx.read, b, a as usize);
    let len1 = r_end1.saturating_sub(b);
    if len1 < min_req || ed1 > 2 {
        return None;
    }
    let len1_u16 = u16::try_from(len1).unwrap_or(0);
    let span1 = AlignedSpan::new(a, a + u32::from(len1_u16), len1_u16);

    if allow_chain
        && m.saturating_sub(r_end1) >= min_req
        && let Some((j2, sp2, r_end2, ed2, alt2)) =
            try_chain_second_gtf_donor(ctx, r_end1, a + u32::from(len1_u16), len1_u16, min_req)
    {
        return Some(RightOverhangHit {
            split_b: b,
            read_end: r_end2,
            donor: d,
            acceptor: a,
            strand,
            span1,
            second: Some((j2, sp2)),
            edits: ed1.saturating_add(ed2),
            alts: alt1.saturating_add(alt2),
            pen: 0,
        });
    }

    let trail_hq = count_range_ones(&ctx.read.hq_mask, r_end1, m);
    if trail_hq > 6 && !(len1 >= 18 && ed1 <= 1) {
        return None;
    }
    Some(RightOverhangHit {
        split_b: b,
        read_end: r_end1,
        donor: d,
        acceptor: a,
        strand,
        span1,
        second: None,
        edits: ed1,
        alts: alt1,
        pen: 0,
    })
}

fn try_chain_second_gtf_donor(
    ctx: &CoreContext<'_>,
    r_pos: usize,
    g_end1: u32,
    prev_len: u16,
    min_req: usize,
) -> Option<(CandidateJunction, AlignedSpan, usize, u8, u8)> {
    let m = usize::from(ctx.read.len);
    let idx = ctx
        .chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g_end1.saturating_sub(4));
    for &(d2, a2, st2) in &ctx.chr.annotated_donors[idx..] {
        if d2 > g_end1.saturating_add(2) {
            break;
        }
        if d2 == g_end1 && a2 > d2 && a2 - d2 <= ctx.cfg.max_intron_len {
            let (r_end2, ed2, alt2) = extend_exon_right(ctx.chr, ctx.read, r_pos, a2 as usize);
            let len2 = r_end2.saturating_sub(r_pos);
            let trail_hq = count_range_ones(&ctx.read.hq_mask, r_end2, m);
            if len2 >= min_req && ed2 <= 1 && trail_hq <= 6 {
                let len2_u16 = u16::try_from(len2).unwrap_or(0);
                let j2 = CandidateJunction::new(d2, a2, prev_len, len2_u16, st2);
                let sp2 = AlignedSpan::new(a2, a2 + u32::from(len2_u16), len2_u16);
                return Some((j2, sp2, r_end2, ed2, alt2));
            }
        }
    }
    None
}

fn try_denovo_right_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, RightOverhangHit)>,
) {
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_r.saturating_sub(3).max(core_l + min_a);
    let b_hi = core_r.min(m.saturating_sub(8));
    if b_lo > b_hi || is_adapter_3p_at(ctx.read, core_r) {
        return;
    }
    for b in b_lo..=b_hi {
        let k = (m - b).min(10);
        if is_adapter_3p_at(ctx.read, b) || !is_informative_kmer(ctx.read, b, k) {
            continue;
        }
        let Ok(du) = usize::try_from(ctx.diag + i64::try_from(b).unwrap_or(0)) else {
            continue;
        };
        let Some(strand) = classify_donor_dinuc(ctx.chr, du) else {
            continue;
        };
        let pat = build_acceptor_overhang_pattern(ctx.read, b, k, strand);
        let scan_bp = if m - b < 12 { 2_500 } else { DENOVO_SCAN_BP };
        let s_hi = (du + scan_bp).min(ctx.chr.ref_seq.len());
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&ctx.chr.blocks, (du + 40, s_hi), &pat, &mut hits);
        for &h in &hits[..n_hits] {
            eval_denovo_right_hit(ctx, (b, du, h + 2), strand, best);
        }
    }
}

fn eval_denovo_right_hit(
    ctx: &CoreContext<'_>,
    coords: (usize, usize, usize),
    strand: SpliceStrand,
    best: &mut Option<(i32, RightOverhangHit)>,
) {
    let (b, du, au) = coords;
    let (Ok(d_u32), Ok(a_u32)) = (u32::try_from(du), u32::try_from(au)) else {
        return;
    };
    let Some(mut hit) = eval_right_splice(ctx, b, (d_u32, a_u32, strand), 8, false) else {
        return;
    };
    let len = hit.read_end - b;
    let m = usize::from(ctx.read.len);
    let tail_hq = count_range_ones(&ctx.read.hq_mask, hit.read_end, m);
    let ok = if len < 12 {
        hit.edits == 0
            && a_u32 - d_u32 <= 2_500
            && tail_hq <= 2
            && is_strict_canonical_gt_ag(ctx.chr, du, au, strand)
    } else {
        hit.edits <= 1
    };
    if ok {
        let qual = overhang_qual(len, hit.edits);
        let pen = if hit.edits == 0 && is_strict_canonical_gt_ag(ctx.chr, du, au, strand) {
            2
        } else {
            DE_NOVO_INTRON_PENALTY
        };
        hit.pen = pen;
        if best.is_none_or(|(bq, _)| qual > bq) {
            *best = Some((qual, hit));
        }
    }
}

fn rescue_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
) -> Option<LeftOverhangHit> {
    let g_l = (ctx.diag + i64::try_from(core_l).ok()?).max(0);
    let g_l_u32 = u32::try_from(g_l).unwrap_or(u32::MAX);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_min = i64::try_from(min_a).unwrap_or(5);
    let b_max = i64::try_from(core_r.saturating_sub(min_a)).unwrap_or(0);

    let mut best: Option<(i32, LeftOverhangHit)> = None;
    let idx0 = ctx
        .chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g_l_u32.saturating_sub(4));
    for &(a, d, strand) in &ctx.chr.annotated_acceptors[idx0..] {
        if a > g_l_u32.saturating_add(12) {
            break;
        }
        if a <= d || a - d > ctx.cfg.max_intron_len {
            continue;
        }
        let b_i = i64::from(a) - ctx.diag;
        if b_i < b_min || b_i > b_max {
            continue;
        }
        let Ok(b) = usize::try_from(b_i) else {
            continue;
        };
        if let Some(hit) = eval_left_splice(ctx, b, (d, a, strand), min_a) {
            let qual = overhang_qual(b - hit.read_start, hit.edits);
            if best.is_none_or(|(bq, _)| qual > bq) {
                best = Some((qual, hit));
            }
        }
    }
    let (m, core_len) = (usize::from(ctx.read.len), core_r - core_l);
    if best.is_some_and(|(_, h)| h.edits <= 1)
        || core_l < 5
        || core_len * 2 < m
        || count_range_ones(&ctx.err_words, core_l, core_r) > 2 + ((core_len * 3) >> 7)
    {
        return best.map(|(_, h)| h);
    }
    try_denovo_left_overhang(ctx, core_l, core_r, &mut best);
    best.map(|(_, h)| h)
}

fn eval_left_splice(
    ctx: &CoreContext<'_>,
    b: usize,
    junc: (u32, u32, SpliceStrand),
    min_req: usize,
) -> Option<LeftOverhangHit> {
    let (d, a, strand) = junc;
    let (r_start, ed, alt) = extend_exon_left(ctx.chr, ctx.read, b, d as usize);
    let len = b.saturating_sub(r_start);
    if len < min_req || ed > 2 {
        return None;
    }
    let lead_hq = left_lead_hq(ctx.read, r_start);
    if lead_hq > 6 && !(len >= 18 && ed <= 1) {
        return None;
    }
    let len_u16 = u16::try_from(len).unwrap_or(0);
    Some(LeftOverhangHit {
        split_b: b,
        read_start: r_start,
        span: AlignedSpan::new(d - u32::from(len_u16), d, len_u16),
        donor: d,
        acceptor: a,
        strand,
        edits: ed,
        alts: alt,
        pen: 0,
    })
}

fn try_denovo_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, LeftOverhangHit)>,
) {
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_l.max(8);
    let b_hi = (core_l + 3).min(core_r.saturating_sub(min_a));
    if b_lo > b_hi || ((9..=11).contains(&core_l) && is_adapter_5p_at(ctx.read, core_l - 9)) {
        return;
    }
    let has_5p = (0..=2).any(|p| is_adapter_5p_at(ctx.read, p));
    for b in b_lo..=b_hi {
        let k = if b < 12 || (has_5p && b < 22) { 8 } else { 10 };
        let a_i = ctx.diag + i64::try_from(b).unwrap_or(0);
        if a_i < 2 || !is_informative_kmer(ctx.read, b - k, k) {
            continue;
        }
        let Ok(au) = usize::try_from(a_i) else {
            continue;
        };
        let Some(strand) = classify_acceptor_dinuc(ctx.chr, au) else {
            continue;
        };
        let pat = build_donor_overhang_pattern(ctx.read, b - k, k, strand);
        let scan_bp = if k == 8 { 2_500 } else { DENOVO_SCAN_BP };
        let s_lo = au.saturating_sub(scan_bp);
        let s_hi = au.saturating_sub(38).min(ctx.chr.ref_seq.len());
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&ctx.chr.blocks, (s_lo, s_hi), &pat, &mut hits);
        for &h in &hits[..n_hits] {
            eval_denovo_left_hit(ctx, (b, h + k, au), strand, best);
        }
    }
}

fn eval_denovo_left_hit(
    ctx: &CoreContext<'_>,
    coords: (usize, usize, usize),
    strand: SpliceStrand,
    best: &mut Option<(i32, LeftOverhangHit)>,
) {
    let (b, du, au) = coords;
    let (Ok(d_u32), Ok(a_u32)) = (u32::try_from(du), u32::try_from(au)) else {
        return;
    };
    let Some(mut hit) = eval_left_splice(ctx, b, (d_u32, a_u32, strand), 8) else {
        return;
    };
    let len = b - hit.read_start;
    let ok = if len < 12 {
        hit.edits == 0
            && a_u32 - d_u32 <= 2_500
            && left_lead_hq(ctx.read, hit.read_start) == 0
            && is_strict_canonical_gt_ag(ctx.chr, du, au, strand)
    } else {
        hit.edits <= 1
    };
    if ok {
        let qual = overhang_qual(len, hit.edits);
        let pen = if hit.edits == 0 && is_strict_canonical_gt_ag(ctx.chr, du, au, strand) {
            2
        } else {
            DE_NOVO_INTRON_PENALTY
        };
        hit.pen = pen;
        if best.is_none_or(|(bq, _)| qual > bq) {
            *best = Some((qual, hit));
        }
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
fn base_matches_dual(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
) -> (bool, bool) {
    if !crate::aligner::is_acgt(chr.ref_seq[gp]) {
        return (false, false);
    }
    let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, gp);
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
