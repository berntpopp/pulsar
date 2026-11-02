//! Zero-allocation single-anchor GTF and canonical overhang splice rescue.

use crate::aligner::IndexedChrom;
use crate::aligner_denovo::{
    BitPattern, DE_NOVO_INTRON_PENALTY, build_10mer_pattern, classify_acceptor_dinuc,
    classify_donor_dinuc, is_informative_10mer, scan_bitplane_pattern, spread_bit,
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

    let left_hit = if core_l >= min_a && (core_r - core_l) >= 16 {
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

    let right_hit = if m.saturating_sub(core_r) >= min_a && core_r >= core_l + min_a {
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

    let (mid_start, mid_stop) = (
        u32::try_from(g_start_mid).ok()?,
        u32::try_from(g_stop_mid).ok()?,
    );
    let mid_len = u16::try_from(core_r - core_l).unwrap_or(0);
    let mid_ed = u8::try_from(count_range_ones(&ctx.err_words, core_l, core_r)).unwrap_or(u8::MAX);
    let mid_alt = u8::try_from(count_range_ones(&ctx.alt_words, core_l, core_r)).unwrap_or(0);
    let (spans, s_cnt, juncs, j_cnt, (core_edits, alt_matches)) = pack_rescued_spans(
        (mid_start, mid_stop, mid_len),
        (mid_ed, mid_alt),
        left_hit,
        right_hit,
    );

    let (score, soft_clipped) = score_with_softclip(ctx.read, r_start, r_end, core_edits);
    if score > ctx.cfg.max_edits_for_len(ctx.read.len)
        || (soft_clipped > 0 && j_cnt == 0 && usize::from(core_edits) * 8 > aligned_len)
    {
        return None;
    }
    Some(MateAlignment {
        chrom_id: ctx.chrom_id,
        is_rc: ctx.is_rc,
        edit_distance: score,
        core_edits,
        alt_matches,
        soft_clipped,
        r_start: u8::try_from(r_start).unwrap_or(0),
        r_end: u8::try_from(r_end).unwrap_or(0),
        tier: RealignTier::Tier0HammingVcf,
        span_cnt: s_cnt,
        spans,
        junc_cnt: j_cnt,
        junctions: juncs,
    })
}

fn pack_rescued_spans(
    mid: (u32, u32, u16),
    mid_scores: (u8, u8),
    left_hit: Option<LeftOverhangHit>,
    right_hit: Option<RightOverhangHit>,
) -> ([AlignedSpan; 6], u8, [CandidateJunction; 5], u8, (u8, u8)) {
    let mut spans = MateAlignment::empty_spans();
    let mut juncs = MateAlignment::empty_juncs();
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut core_edits, mut alt_matches) = mid_scores;

    if let Some(lh) = left_hit {
        spans[s_cnt] = lh.span;
        s_cnt += 1;
        juncs[j_cnt] = CandidateJunction::new(
            lh.donor,
            lh.acceptor,
            lh.span.matched_bases,
            mid.2,
            lh.strand,
        );
        j_cnt += 1;
        core_edits = core_edits.saturating_add(lh.edits);
        alt_matches = alt_matches.saturating_add(lh.alts);
    }
    spans[s_cnt] = AlignedSpan::new(mid.0, mid.1, mid.2);
    s_cnt += 1;

    if let Some(rh) = right_hit {
        juncs[j_cnt] = CandidateJunction::new(
            rh.donor,
            rh.acceptor,
            mid.2,
            rh.span1.matched_bases,
            rh.strand,
        );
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
    }
    (
        spans,
        u8::try_from(s_cnt).unwrap_or(0),
        juncs,
        u8::try_from(j_cnt).unwrap_or(0),
        (core_edits, alt_matches),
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
        .partition_point(|&(d, _, _)| d < g_r.saturating_sub(8));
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
    if best.is_some_and(|(_, h)| h.edits <= 1)
        || m.saturating_sub(core_r) < 10
        || (core_r - core_l) * 2 < m
        || count_range_ones(&ctx.err_words, core_l, core_r) > 2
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
    let b_hi = core_r.min(m.saturating_sub(10));
    if b_lo > b_hi || is_adapter_3p_at(ctx.read, core_r) {
        return;
    }
    for b in b_lo..=b_hi {
        let Ok(b_i64) = i64::try_from(b) else {
            continue;
        };
        let Ok(du) = usize::try_from(ctx.diag + b_i64) else {
            continue;
        };
        let Some(strand) = classify_donor_dinuc(ctx.chr, du) else {
            continue;
        };
        if !is_informative_10mer(ctx.read, b) {
            continue;
        }
        let pat = build_acceptor_overhang_pattern(ctx.read, b, strand);
        let s_lo = du + 40;
        let s_hi = (du + DENOVO_SCAN_BP).min(ctx.chr.ref_seq.len());
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&ctx.chr.blocks, (s_lo, s_hi), &pat, &mut hits);
        for &h in &hits[..n_hits] {
            let (Ok(d_u32), Ok(a_u32)) = (u32::try_from(du), u32::try_from(h + 2)) else {
                continue;
            };
            if let Some(mut hit) = eval_right_splice(ctx, b, (d_u32, a_u32, strand), 10, false)
                && hit.edits <= 1
            {
                let qual = overhang_qual(hit.read_end - b, hit.edits);
                hit.edits = hit.edits.saturating_add(DE_NOVO_INTRON_PENALTY);
                if best.is_none_or(|(bq, _)| qual > bq) {
                    *best = Some((qual, hit));
                }
            }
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
        if a > g_l_u32.saturating_add(8) {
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
    let m = usize::from(ctx.read.len);
    if best.is_some_and(|(_, h)| h.edits <= 1)
        || core_l < 10
        || (core_r - core_l) * 2 < m
        || count_range_ones(&ctx.err_words, core_l, core_r) > 2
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
    let lead_hq = count_range_ones(&ctx.read.hq_mask, 0, r_start);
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
    })
}

fn try_denovo_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, LeftOverhangHit)>,
) {
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_l.max(10);
    let b_hi = (core_l + 3).min(core_r.saturating_sub(min_a));
    if b_lo > b_hi || (core_l >= 9 && is_adapter_5p_at(ctx.read, core_l - 9)) {
        return;
    }
    for b in b_lo..=b_hi {
        let Ok(b_i64) = i64::try_from(b) else {
            continue;
        };
        let a_i = ctx.diag + b_i64;
        if a_i < 2 {
            continue;
        }
        let Ok(au) = usize::try_from(a_i) else {
            continue;
        };
        let Some(strand) = classify_acceptor_dinuc(ctx.chr, au) else {
            continue;
        };
        if !is_informative_10mer(ctx.read, b - 10) {
            continue;
        }
        let pat = build_donor_overhang_pattern(ctx.read, b - 10, strand);
        let s_lo = au.saturating_sub(DENOVO_SCAN_BP);
        let s_hi = au.saturating_sub(38).min(ctx.chr.ref_seq.len());
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&ctx.chr.blocks, (s_lo, s_hi), &pat, &mut hits);
        for &h in &hits[..n_hits] {
            let (Ok(d_u32), Ok(a_u32)) = (u32::try_from(h + 10), u32::try_from(au)) else {
                continue;
            };
            if let Some(mut hit) = eval_left_splice(ctx, b, (d_u32, a_u32, strand), 10)
                && hit.edits <= 1
            {
                let qual = overhang_qual(b - hit.read_start, hit.edits);
                hit.edits = hit.edits.saturating_add(DE_NOVO_INTRON_PENALTY);
                if best.is_none_or(|(bq, _)| qual > bq) {
                    *best = Some((qual, hit));
                }
            }
        }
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
    let (mut score, mut best_score, mut best_r) = (0i32, 0i32, r_from);
    let (mut cur_ed, mut cur_alt, mut best_ed, mut best_alt) = (0u8, 0u8, 0u8, 0u8);

    for k in 0..max_len {
        let (rp, gp) = (r_from + k, g_from + k);
        if ((read.hq_mask[rp >> 6] >> (rp & 63)) & 1) == 0 {
            score -= 2;
            cur_ed = cur_ed.saturating_add(1);
        } else {
            let (matched, is_alt) = base_matches_dual(chr, read, rp, gp);
            if matched {
                score += 1;
                cur_alt = cur_alt.saturating_add(u8::from(is_alt));
            } else {
                score -= 3;
                cur_ed = cur_ed.saturating_add(1);
            }
        }
        if score >= best_score {
            (best_score, best_r, best_ed, best_alt) = (score, rp + 1, cur_ed, cur_alt);
        } else if best_score - score >= OVERHANG_XDROP {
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
    let (mut score, mut best_score, mut best_l) = (0i32, 0i32, r_until);
    let (mut cur_ed, mut cur_alt, mut best_ed, mut best_alt) = (0u8, 0u8, 0u8, 0u8);

    for k in 1..=max_len {
        let (rp, gp) = (r_until - k, g_until - k);
        if gp >= chr.ref_seq.len() {
            break;
        }
        if ((read.hq_mask[rp >> 6] >> (rp & 63)) & 1) == 0 {
            score -= 2;
            cur_ed = cur_ed.saturating_add(1);
        } else {
            let (matched, is_alt) = base_matches_dual(chr, read, rp, gp);
            if matched {
                score += 1;
                cur_alt = cur_alt.saturating_add(u8::from(is_alt));
            } else {
                score -= 3;
                cur_ed = cur_ed.saturating_add(1);
            }
        }
        if score >= best_score {
            (best_score, best_l, best_ed, best_alt) = (score, rp, cur_ed, cur_alt);
        } else if best_score - score >= OVERHANG_XDROP {
            break;
        }
    }
    (best_l, best_ed, best_alt)
}

#[inline]
fn base_matches_dual(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
) -> (bool, bool) {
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

fn build_acceptor_overhang_pattern(
    read: &PackedRead2Bit,
    start: usize,
    strand: SpliceStrand,
) -> BitPattern {
    let (mut lo, mut hi) = ([0u64; 12], [0u64; 12]);
    if strand == SpliceStrand::Forward {
        hi[1] = u64::MAX;
    } else {
        lo[1] = u64::MAX;
    }
    for k in 0..10 {
        let rp = start + k;
        lo[k + 2] = spread_bit((read.seq_lo[rp >> 6] >> (rp & 63)) & 1);
        hi[k + 2] = spread_bit((read.seq_hi[rp >> 6] >> (rp & 63)) & 1);
    }
    BitPattern { lo, hi, len: 12 }
}

fn build_donor_overhang_pattern(
    read: &PackedRead2Bit,
    start: usize,
    strand: SpliceStrand,
) -> BitPattern {
    let mut pat = build_10mer_pattern(read, start);
    if strand == SpliceStrand::Forward {
        pat.hi[10] = u64::MAX;
    } else {
        pat.lo[10] = u64::MAX;
    }
    pat.lo[11] = u64::MAX;
    pat.hi[11] = u64::MAX;
    pat.len = 12;
    pat
}
