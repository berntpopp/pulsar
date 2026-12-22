//! Iterative soft-clip extension of a rescued mate.
//!
//! A read spanning a whole short (pseudo)exon (`exon-PE-exon`) needs two junctions, and a
//! germline indel inside the exon breaks its seed core further. After the first overhang rescue,
//! each clipped end is extended step by step from the outermost exon by either a further
//! annotated / de novo junction (same motif, anchor and penalty rules as the first rescue) or a
//! small indel, as long as every step strictly lowers the soft-clip-aware alignment score.

use crate::aligner_rescue::{
    CoreContext, OverhangHit, extend_exon_left, extend_exon_right, rescue_left_overhang,
    rescue_right_overhang,
};
use crate::aligner_verify::{
    MAX_MATE_SPANS, MateAlignment, compute_genomic_diff_words, count_range_ones, find_xdrop_core,
    score_with_softclip,
};
use crate::realign::best_range_indel_split;
use crate::realign_tier0::commit_bridged_indel;
use crate::splicing::{AlignedSpan, CandidateJunction};

/// Minimum soft-clipped (and newly covered) bases worth one extension step.
const MIN_STEP: usize = 8;
/// Shortest anchored exon a chained de novo junction may start from (first rescue: `32`).
const MIN_CHAIN_CORE: usize = 16;
const MAX_STEPS: usize = 3;
const MAX_INDEL: i8 = 10;

/// Extend both clipped ends of `mate`; returns the junction gap penalty the accepted steps add.
pub(crate) fn extend_clipped_ends(ctx: &CoreContext<'_>, mate: &mut MateAlignment) -> u8 {
    let mut pen = 0u8;
    for left in [true, false] {
        for _ in 0..MAX_STEPS {
            let Some(p) = extend_step(ctx, mate, left) else {
                break;
            };
            pen = pen.saturating_add(p);
        }
    }
    pen
}

fn clip_score(ctx: &CoreContext<'_>, mate: &MateAlignment) -> u8 {
    let (rs, re) = (usize::from(mate.r_start), usize::from(mate.r_end));
    score_with_softclip(ctx.read, rs, re, 0).0
}

/// One junction step (preferred) or indel step on one side; `Some(penalty)` if accepted.
fn extend_step(ctx: &CoreContext<'_>, mate: &mut MateAlignment, left: bool) -> Option<u8> {
    let m = usize::from(ctx.read.len);
    let clip = if left {
        usize::from(mate.r_start)
    } else {
        m.saturating_sub(usize::from(mate.r_end))
    };
    if clip < MIN_STEP || mate.span_cnt == 0 || mate.r_end <= mate.r_start {
        return None;
    }
    let mut cand = *mate;
    let (cost, pen) = junction_step(ctx, &mut cand, left).or_else(|| {
        cand = *mate;
        indel_step(ctx, &mut cand, left)
    })?;
    let after = clip_score(ctx, &cand).saturating_add(cost);
    (after < clip_score(ctx, mate)).then(|| {
        *mate = cand;
        pen
    })
}

/// Diagonal (`genomic - read` offset) of the outermost span at the clipped edge.
fn edge_diag(mate: &MateAlignment, left: bool) -> i64 {
    if left {
        i64::from(mate.spans[0].start) - i64::from(mate.r_start)
    } else {
        let last = mate.spans[usize::from(mate.span_cnt) - 1];
        i64::from(last.end) - i64::from(mate.r_end)
    }
}

fn junction_step(ctx: &CoreContext<'_>, mate: &mut MateAlignment, left: bool) -> Option<(u8, u8)> {
    let (rs, re) = (usize::from(mate.r_start), usize::from(mate.r_end));
    let diag = edge_diag(mate, left);
    let (err_words, alt_words) = compute_genomic_diff_words(ctx.chr, ctx.read, diag);
    let m = usize::from(ctx.read.len);
    let sub = CoreContext {
        diag,
        err_words,
        alt_words,
        min_denovo_core: MIN_CHAIN_CORE,
        far_scan: false,
        ..*ctx
    };
    let hit = if left {
        let (_, r) = find_xdrop_core(&err_words, &ctx.read.hq_mask, m, rs);
        rescue_left_overhang(&sub, rs, r.max(rs + 1))?
    } else {
        let (l, _) = find_xdrop_core(&err_words, &ctx.read.hq_mask, m, re - 1);
        rescue_right_overhang(&sub, l.min(re - 1), re)?
    };
    let applied = if left {
        prepend_hit(mate, &hit)
    } else {
        append_hit(mate, &hit)
    };
    // The bases the block was trimmed by belong to the new one now: `hit` counts them there.
    let (lo, hi) = if left {
        (rs, hit.r_inner)
    } else {
        (hit.r_inner, re)
    };
    let gone = |w: &[u64; 3]| u8::try_from(count_range_ones(w, lo, hi)).unwrap_or(u8::MAX);
    let (ed, alt) = (gone(&err_words), gone(&alt_words));
    applied.then(|| {
        mate.core_edits = mate.core_edits.saturating_sub(ed);
        mate.alt_matches = mate.alt_matches.saturating_sub(alt);
        let added = hit.edits.saturating_sub(ed);
        (added.saturating_add(hit.penalty), hit.penalty)
    })
}

/// `true` if an inline indel lies within 4 bp of (or beyond) the read offset being trimmed to.
fn indel_blocks(mate: &MateAlignment, r_inner: usize, left: bool) -> bool {
    let (inds, n) = mate.indels_u16();
    inds[..n].iter().any(|&(p, _)| {
        let p = usize::from(p);
        if left {
            p < r_inner + 4
        } else {
            p + 4 > r_inner
        }
    })
}

fn prepend_hit(mate: &mut MateAlignment, hit: &OverhangHit) -> bool {
    let (n, j) = (usize::from(mate.span_cnt), usize::from(mate.junc_cnt));
    let add = 1 + usize::from(hit.chain.is_some());
    let trim = hit.r_inner.checked_sub(usize::from(mate.r_start));
    let (Some(trim), Ok(r_outer)) = (trim, u16::try_from(hit.r_outer)) else {
        return false;
    };
    let sp0 = mate.spans[0];
    let Some(mb) = u16::try_from(trim)
        .ok()
        .and_then(|t| sp0.matched_bases.checked_sub(t))
    else {
        return false;
    };
    if n + add >= MAX_MATE_SPANS || mb == 0 || indel_blocks(mate, hit.r_inner, true) {
        return false;
    }
    let (d, a, st) = hit.junc;
    mate.spans.copy_within(0..n, add);
    mate.junctions.copy_within(0..j, add);
    mate.spans[add] = AlignedSpan::new(a, sp0.end, mb);
    if j > 0 {
        mate.junctions[add].left_anchor = mb;
    }
    mate.spans[add - 1] = hit.span;
    mate.junctions[add - 1] = CandidateJunction::new(d, a, hit.span.matched_bases, mb, st);
    if let Some((j0, s0)) = hit.chain {
        (mate.spans[0], mate.junctions[0]) = (s0, j0);
    }
    commit_hit(mate, hit, add);
    mate.r_start = r_outer;
    true
}

fn append_hit(mate: &mut MateAlignment, hit: &OverhangHit) -> bool {
    let (n, j) = (usize::from(mate.span_cnt), usize::from(mate.junc_cnt));
    let add = 1 + usize::from(hit.chain.is_some());
    let trim = usize::from(mate.r_end).checked_sub(hit.r_inner);
    let (Some(trim), Ok(r_outer)) = (trim, u16::try_from(hit.r_outer)) else {
        return false;
    };
    let last = mate.spans[n - 1];
    let Some(mb) = u16::try_from(trim)
        .ok()
        .and_then(|t| last.matched_bases.checked_sub(t))
    else {
        return false;
    };
    if n + add >= MAX_MATE_SPANS || mb == 0 || indel_blocks(mate, hit.r_inner, false) {
        return false;
    }
    let (d, a, st) = hit.junc;
    mate.spans[n - 1] = AlignedSpan::new(last.start, d, mb);
    if j > 0 {
        mate.junctions[j - 1].right_anchor = mb;
    }
    mate.spans[n] = hit.span;
    mate.junctions[j] = CandidateJunction::new(d, a, mb, hit.span.matched_bases, st);
    if let Some((j2, s2)) = hit.chain {
        (mate.spans[n + 1], mate.junctions[j + 1]) = (s2, j2);
    }
    commit_hit(mate, hit, add);
    mate.r_end = r_outer;
    true
}

fn commit_hit(mate: &mut MateAlignment, hit: &OverhangHit, add: usize) {
    #[expect(clippy::cast_possible_truncation, reason = "add <= 2")]
    let add_u8 = add as u8;
    mate.span_cnt += add_u8;
    mate.junc_cnt += add_u8;
    mate.core_edits = mate.core_edits.saturating_add(hit.edits);
    mate.alt_matches = mate.alt_matches.saturating_add(hit.alt_matches);
}

/// Best `(delta, outer read edge)` shifted diagonal continuing past the clipped edge (`<= 1` edit).
fn best_shift(ctx: &CoreContext<'_>, d0: i64, edge: usize, left: bool) -> Option<(i8, usize)> {
    let m = usize::from(ctx.read.len);
    let mut best: Option<(i64, i8, usize)> = None;
    for mag in 1..=MAX_INDEL {
        for delta in [-mag, mag] {
            let ins = usize::try_from(-delta).unwrap_or(0);
            let d = if left {
                d0 - i64::from(delta)
            } else {
                d0 + i64::from(delta)
            };
            let r = if left {
                edge.checked_sub(ins)
            } else {
                Some(edge + ins)
            };
            let Some(r) = r.filter(|&r| r >= MIN_STEP && r + MIN_STEP <= m) else {
                continue;
            };
            let Ok(g) = usize::try_from(d + i64::try_from(r).unwrap_or(0)) else {
                continue;
            };
            if g >= ctx.chr.ref_seq.len() {
                continue;
            }
            let (outer, ed, _) = if left {
                extend_exon_left(ctx.chr, ctx.read, r, g)
            } else {
                extend_exon_right(ctx.chr, ctx.read, r, g)
            };
            let progress = outer.abs_diff(r);
            let qual = i64::try_from(progress).unwrap_or(0) - 4 * i64::from(ed);
            if progress >= MIN_STEP && ed <= 1 && best.is_none_or(|(q, _, _)| qual > q) {
                best = Some((qual, delta, outer));
            }
        }
    }
    best.map(|(_, delta, outer)| (delta, outer))
}

fn indel_step(ctx: &CoreContext<'_>, mate: &mut MateAlignment, left: bool) -> Option<(u8, u8)> {
    if mate.indel_delta != 0 {
        return None;
    }
    let (rs, re) = (usize::from(mate.r_start), usize::from(mate.r_end));
    let d0 = edge_diag(mate, left);
    let (delta, outer) = best_shift(ctx, d0, if left { rs } else { re }, left)?;
    let ins = usize::try_from(-delta).unwrap_or(0);
    let d1 = if left {
        d0 - i64::from(delta)
    } else {
        d0 + i64::from(delta)
    };
    let (ew_0, aw_0) = compute_genomic_diff_words(ctx.chr, ctx.read, d0);
    let (ew_1, aw_1) = compute_genomic_diff_words(ctx.chr, ctx.read, d1);
    let n = usize::from(mate.span_cnt);
    let sp = mate.spans[if left { 0 } else { n - 1 }];
    let mb = usize::from(sp.matched_bases);
    // Read range of the edge span (inner end) plus the newly covered stretch (outer end).
    let (lo, hi) = if left {
        (outer, rs + mb)
    } else {
        (re.checked_sub(mb)?, outer)
    };
    let (old_lo, old_hi) = if left { (rs, hi) } else { (lo, re) };
    let (ew_l, ew_r) = if left { (&ew_1, &ew_0) } else { (&ew_0, &ew_1) };
    let (split, ed_sum) = best_range_indel_split(ew_l, ew_r, (lo, hi), ins)?;
    let old_ed = count_range_ones(&ew_0, old_lo, old_hi);
    let (aw_l, aw_r) = if left { (&aw_1, &aw_0) } else { (&aw_0, &aw_1) };
    let new_alt = count_range_ones(aw_l, lo, split) + count_range_ones(aw_r, split + ins, hi);
    let old_alt = count_range_ones(&aw_0, old_lo, old_hi);
    if ed_sum > old_ed + 1 {
        return None;
    }
    let split_u8 = u8::try_from(split).ok()?;
    let g_outer = u32::try_from(d1 + i64::try_from(outer).ok()?).ok()?;
    set_edge_span(mate, g_outer, left, u16::try_from(outer).ok()?)?;
    commit_bridged_indel(
        mate,
        (split_u8, delta),
        (old_ed, ed_sum),
        (old_alt, new_alt),
    );
    let cost = (ed_sum + 1 + usize::from(delta.unsigned_abs() >> 3)).saturating_sub(old_ed);
    Some((u8::try_from(cost).unwrap_or(u8::MAX), 0))
}

/// Move the clipped-side genomic edge of the outermost span to `g_edge` (read offset `r_edge`).
fn set_edge_span(mate: &mut MateAlignment, g_edge: u32, left: bool, r_edge: u16) -> Option<()> {
    let (n, j) = (usize::from(mate.span_cnt), usize::from(mate.junc_cnt));
    let i = if left { 0 } else { n - 1 };
    let sp = mate.spans[i];
    let (start, end) = if left {
        (g_edge, sp.end)
    } else {
        (sp.start, g_edge)
    };
    let mb = u16::try_from(end.checked_sub(start)?).ok()?;
    mate.spans[i] = AlignedSpan::new(start, end, mb);
    if left {
        mate.r_start = r_edge;
    } else {
        mate.r_end = r_edge;
    }
    if j > 0 {
        let jn = &mut mate.junctions[if left { 0 } else { j - 1 }];
        *if left {
            &mut jn.left_anchor
        } else {
            &mut jn.right_anchor
        } = mb;
    }
    Some(())
}
