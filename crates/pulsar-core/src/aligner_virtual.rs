//! Transcript-space candidates: a read verified on a pre-spliced [`VirtualTranscriptWindow`] and
//! projected back onto the genome.
//!
//! An indel found in transcript space need not be one on the genome. A deletion that removes
//! exactly one or more whole exons is the junction that skips them, and is scored as such: the de
//! novo penalty and overhang rules, never the cheaper `1 + bp / 8` of an indel (a skipped 3-7 bp
//! micro-exon used to be written as both inclusion junctions plus a deletion). Any other deletion
//! has to lie inside one exon; among equally good positions the rightmost such one is taken. Where
//! neither a junction nor a deletion can be written, the longer side of the gap is kept and the rest
//! of the read is clipped, because no single genomic deletion spans a junction.

use crate::aligner::{IndexedChrom, TemplateExonSeg, VariantSplicedIndex, VirtualTranscriptWindow};
use crate::aligner_denovo::DE_NOVO_INTRON_PENALTY;
use crate::aligner_exec::AlignConfig;
use crate::aligner_mate::{
    MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, compute_template_diff_words,
};
use crate::aligner_verify::{
    bit_at, count_range_ones, find_xdrop_core, is_fast_tier0_hit, score_with_softclip,
    update_best_mate,
};
use crate::realign::{RealignTier, best_range_indel_split, realign_abridged_gapped};
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splice_motif::{
    NONCANON_INTRON_PENALTY, classify_dual_allele_motif, denovo_overhang_penalty,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

/// Shortest exact overhang of a skip junction (the canonical de novo floor).
pub(crate) const MIN_SKIP_OVERHANG: usize = 8;

type DiffWords = ([u64; 3], [u64; 3]);

/// One read on one window.
struct VirtualCtx<'a> {
    chr: &'a IndexedChrom,
    win: &'a VirtualTranscriptWindow,
    read: &'a PackedRead2Bit,
    is_rc: bool,
    cfg: &'a AlignConfig,
}

/// Read range `[l, r)` on template diagonal `diag`, shifted by each inline indel `(read pos, delta)`.
struct VirtualHit {
    diag: i32,
    range: (usize, usize),
    indels: [(u8, i8); 2],
    n_ind: usize,
    tier: RealignTier,
}

/// A [`VirtualHit`] with every deletion settled: inside one exon, turned into a skip junction, or
/// clipped together with the shorter side of the read.
#[derive(Default)]
struct Placed {
    /// Aligned read range and its first diagonal.
    range: (usize, usize),
    diag: i32,
    indels: [(u8, i8); 2],
    n_ind: usize,
    /// Template ranges of skipped exons.
    cuts: [(u32, u32); 2],
    n_cuts: usize,
    subs: usize,
    alts: usize,
    indel_bp: u8,
    /// De novo penalty of the skip junctions.
    penalty: u8,
    /// Diagonal of the last read piece.
    diag_end: i32,
    /// Score of aligned bases that are clipped only because a mate holds [`MAX_MATE_SPANS`] blocks.
    forced_clip: u8,
}

pub(crate) fn verify_virtual_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: (u32, i32, i32, u16, bool),
    exact_only: bool,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (win_id, diag, diag2, anchor_r, is_rc) = cand;
    let win = index.virtual_windows.get(win_id as usize)?;
    let chr = index.chroms.get(usize::from(win.chrom_id))?;
    let ctx = VirtualCtx {
        chr,
        win,
        read,
        is_rc,
        cfg,
    };
    let m = usize::from(read.len);
    let tpl_len = win.template.valid_len();
    let words = compute_template_diff_words(&win.template, read, diag);
    let err_words = &words.0;
    let total_errs = count_range_ones(err_words, 0, m);
    let on_template = usize::try_from(diag).is_ok_and(|du| du + m <= tpl_len);
    // A read over more exons than a mate can hold is aligned on its best-covered stretch.
    let full_ok = on_template && cap_blocks(&win.segments, diag, (0, m)) == (0, m);
    if full_ok && is_fast_tier0_hit(err_words, total_errs, m, cfg.fast_subs_for_len(read.len)) {
        return build_ungapped(&ctx, diag, ((0, m), (0, m)), &words);
    }
    if exact_only {
        return None;
    }
    let mut best: Option<MateAlignment> = None;
    let non_lq = count_range_ones(&read.hq_mask, 0, m);
    let core = find_xdrop_core(err_words, &read.hq_mask, m, usize::from(anchor_r));
    let capped = cap_blocks(&win.segments, diag, core);
    let (l, r) = drop_clipped_stubs(&ctx, (diag, diag), capped);
    if r > l && (r - l) >= 28 && (r - l) * 2 >= non_lq {
        let core_ed = count_range_ones(err_words, l, r);
        if ((l, r) == (0, m) || core_ed * 8 <= (r - l))
            && let Some(c) = build_ungapped(&ctx, diag, ((l, r), core), &words)
        {
            update_best_mate(&mut best, c);
        }
    }

    try_virtual_single_indel(&ctx, (diag, diag2), (&words, core), &mut best);
    let tpl_len_i = i32::try_from(tpl_len).unwrap_or(0);
    if diag >= -15 && diag + i32::from(read.len) <= tpl_len_i + 15 {
        if full_ok
            && total_errs <= usize::from(cfg.max_edits_for_len(read.len))
            && let Some(c) = build_ungapped(&ctx, diag, ((0, m), (0, m)), &words)
        {
            update_best_mate(&mut best, c);
        }
        if total_errs >= 2 {
            try_full_virtual_gapped(&ctx, diag, (&words, core), &mut best);
        }
    }
    best
}

/// Largest stretch of `range` that touches at most [`MAX_MATE_SPANS`] exons of the window.
fn cap_blocks(segs: &[TemplateExonSeg], diag: i32, range: (usize, usize)) -> (usize, usize) {
    // Read range of a segment clipped to `range`; empty ones do not count.
    let read_range = |s: &TemplateExonSeg| {
        let at = |t: i32| {
            usize::try_from(t - diag)
                .unwrap_or(0)
                .clamp(range.0, range.1)
        };
        let t0 = i32::from(s.tpl_offset);
        (at(t0), at(t0 + i32::from(s.len)))
    };
    let first = segs.iter().position(|s| {
        let (a, b) = read_range(s);
        b > a
    });
    let Some(first) = first else { return range };
    let n = segs[first..]
        .iter()
        .take_while(|s| {
            let (a, b) = read_range(s);
            b > a
        })
        .count();
    if n <= MAX_MATE_SPANS {
        return range;
    }
    (first..=first + n - MAX_MATE_SPANS)
        .map(|i| {
            (
                read_range(&segs[i]).0,
                read_range(&segs[i + MAX_MATE_SPANS - 1]).1,
            )
        })
        .reduce(|a, b| if b.1 - b.0 > a.1 - a.0 { b } else { a })
        .unwrap_or(range)
}

/// Build the ungapped alignment of `range`, a part of the `aligned` range that a mate can hold and
/// without 1-4 bp stubs next to a clip. The aligned bases beyond it are clipped and scored as a clip, but they are no reason to reject the
/// read: against the edit budget only their mismatches count.
fn build_ungapped(
    ctx: &VirtualCtx<'_>,
    diag: i32,
    (range, aligned): ((usize, usize), (usize, usize)),
    words: &DiffWords,
) -> Option<MateAlignment> {
    let cost = |(l, r): (usize, usize)| {
        let subs = u8::try_from(count_range_ones(&words.0, l, r)).unwrap_or(u8::MAX);
        score_with_softclip(ctx.read, l, r, subs).0
    };
    let placed = Placed {
        range,
        diag,
        subs: count_range_ones(&words.0, range.0, range.1),
        alts: count_range_ones(&words.1, range.0, range.1),
        diag_end: diag,
        forced_clip: cost(range).saturating_sub(cost(aligned)),
        ..Placed::default()
    };
    project_placed(ctx, RealignTier::Tier0HammingVcf, &placed)
}

/// Move a clipped end of `range` (on the diagonals of its two ends) inwards past blocks shorter than
/// the minimum anchor: next to a clip, a few matching bases across a junction are no evidence for
/// it. As for every known junction, a shorter block has to reach the read end.
fn drop_clipped_stubs(
    ctx: &VirtualCtx<'_>,
    (d_l, d_r): (i32, i32),
    (mut l, mut r): (usize, usize),
) -> (usize, usize) {
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let edges = |s: &TemplateExonSeg, diag: i32| {
        let at = |t: i32| usize::try_from(t - diag).unwrap_or(0);
        let t0 = i32::from(s.tpl_offset);
        (at(t0), at(t0 + i32::from(s.len)))
    };
    if l > 0 {
        for s in &ctx.win.segments {
            let (a, b) = edges(s, d_l);
            if a <= l && l < b && b < r && b - l < min_a {
                l = b;
            }
        }
    }
    if r < usize::from(ctx.read.len) {
        for s in ctx.win.segments.iter().rev() {
            let (a, b) = edges(s, d_r);
            if a < r && r <= b && a > l && r - a < min_a {
                r = a;
            }
        }
    }
    (l, r)
}

fn try_virtual_single_indel(
    ctx: &VirtualCtx<'_>,
    (diag1, diag2): (i32, i32),
    (words1, (l1, r1)): (&DiffWords, (usize, usize)),
    best: &mut Option<MateAlignment>,
) {
    if diag2 == diag1
        || (diag2 - diag1).abs() > 15
        || best.as_ref().is_some_and(|b| b.core_edits < 2)
    {
        return;
    }
    let (read, m) = (ctx.read, usize::from(ctx.read.len));
    let words2 = compute_template_diff_words(&ctx.win.template, read, diag2);
    let (l2, r2) = find_xdrop_core(&words2.0, &read.hq_mask, m, m >> 1);
    let non_lq = count_range_ones(&read.hq_mask, 0, m);
    for ((d_l, ew_l, ls), (d_r, ew_r, re)) in [
        ((diag1, &words1.0, l1), (diag2, &words2.0, r2)),
        ((diag2, &words2.0, l2), (diag1, &words1.0, r1)),
    ] {
        let Ok(delta) = i8::try_from(d_r - d_l) else {
            continue;
        };
        let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
        let core = drop_clipped_stubs(ctx, (d_l, d_r), (ls, re));
        for (rs, r_end) in [(0, m), core] {
            if r_end <= rs + ins + 12 || (r_end - rs) < 28 || (r_end - rs) * 2 < non_lq {
                continue;
            }
            if let Some((split, ed_sum)) = best_range_indel_split(ew_l, ew_r, (rs, r_end), ins)
                && ed_sum * 8 <= (r_end - rs)
                && let Ok(b_u8) = u8::try_from(split)
            {
                let hit = VirtualHit {
                    diag: d_l,
                    range: (rs, r_end),
                    indels: [(b_u8, delta), (0, 0)],
                    n_ind: 1,
                    tier: RealignTier::Tier1AMicroWfa,
                };
                if let Some(c) = build_gapped(ctx, &hit) {
                    update_best_mate(best, c);
                }
            }
        }
    }
}

fn try_full_virtual_gapped(
    ctx: &VirtualCtx<'_>,
    diag: i32,
    (words, core): (&DiffWords, (usize, usize)),
    best: &mut Option<MateAlignment>,
) {
    let max_ed = ctx.cfg.max_edits_for_len(ctx.read.len);
    let shifted =
        |s: i8| compute_template_diff_words(&ctx.win.template, ctx.read, diag + i32::from(s));
    let Some(hit) = realign_abridged_gapped(ctx.read, (&words.0, &words.1), core, max_ed, shifted)
    else {
        return;
    };
    let hit = VirtualHit {
        diag: diag + i32::from(hit.left_shift),
        range: (0, usize::from(ctx.read.len)),
        indels: [hit.indel1, hit.indel2.unwrap_or((0, 0))],
        n_ind: 1 + usize::from(hit.indel2.is_some()),
        tier: RealignTier::Tier1AMicroWfa,
    };
    if let Some(c) = build_gapped(ctx, &hit) {
        update_best_mate(best, c);
    }
}

fn build_gapped(ctx: &VirtualCtx<'_>, hit: &VirtualHit) -> Option<MateAlignment> {
    let placed = place_indels(ctx, hit)?;
    let (l, r) = placed.range;
    if (l, r) != hit.range {
        let non_lq = count_range_ones(&ctx.read.hq_mask, 0, usize::from(ctx.read.len));
        if r < l + 28 || (r - l) * 2 < non_lq || placed.subs * 8 > r - l {
            return None;
        }
    }
    project_placed(ctx, hit.tier, &placed)
}

/// How one indel is written.
enum Settled {
    /// Exons skipped by a junction: template range, read split, penalty.
    Skip((u32, u32), usize, u8),
    /// An indel at this read offset.
    Indel(usize),
    /// Neither: one side of this read offset is clipped.
    Clip(usize),
}

fn settle_gap(ctx: &VirtualCtx<'_>, gap: &Gap<'_>, delta: i8, range: (usize, usize)) -> Settled {
    let (segs, b) = (&ctx.win.segments, gap.read.1);
    if delta <= 0 {
        return Settled::Indel(b);
    }
    if let Some((cut, split)) = gap.whole_exons(segs) {
        return skip_penalty(ctx, gap, (cut, split), range)
            .map_or(Settled::Clip(split), |pen| Settled::Skip(cut, split, pen));
    }
    gap.inside_one_exon(segs)
        .map_or(Settled::Clip(b), Settled::Indel)
}

/// Settle each indel of `hit` and recount its edits piece by piece.
fn place_indels(ctx: &VirtualCtx<'_>, hit: &VirtualHit) -> Option<Placed> {
    let start = |diag: i32, range: (usize, usize)| Placed {
        range,
        diag,
        diag_end: diag,
        ..Placed::default()
    };
    let mut out = start(hit.diag, hit.range);
    let words = |d: i32| compute_template_diff_words(&ctx.win.template, ctx.read, d);
    let (mut lo, mut w_l) = (hit.range.0, words(hit.diag));
    for i in 0..hit.n_ind {
        let (b, delta) = (usize::from(hit.indels[i].0), hit.indels[i].1);
        let hi = if i + 1 < hit.n_ind {
            usize::from(hit.indels[i + 1].0)
        } else {
            hit.range.1
        };
        let d_r = out.diag_end + i32::from(delta);
        let w_r = words(d_r);
        let gap = Gap {
            diag: out.diag_end,
            bp: u32::from(delta.unsigned_abs()),
            read: (lo, b, hi),
            planes: (&w_l, &w_r),
        };
        let split = match settle_gap(ctx, &gap, delta, out.range) {
            Settled::Skip(cut, split, penalty) => {
                (out.cuts[out.n_cuts], out.n_cuts) = (cut, out.n_cuts + 1);
                out.penalty += penalty;
                split
            }
            Settled::Indel(split) => {
                out.indels[out.n_ind] = (u8::try_from(split).ok()?, delta);
                out.n_ind += 1;
                out.indel_bp = out.indel_bp.saturating_add(delta.unsigned_abs());
                split
            }
            Settled::Clip(split) if split - out.range.0 >= out.range.1 - split => {
                out.range.1 = split;
                break;
            }
            Settled::Clip(split) => {
                out = start(d_r, (split, out.range.1));
                (lo, w_l) = (split, w_r);
                continue;
            }
        };
        out.add_piece(&w_l, (lo, split));
        out.diag_end = d_r;
        lo = split + usize::try_from((-delta).max(0)).unwrap_or(0);
        w_l = w_r;
    }
    let r = out.range.1;
    out.add_piece(&w_l, (lo, r));
    Some(out)
}

impl Placed {
    fn add_piece(&mut self, words: &DiffWords, (lo, hi): (usize, usize)) {
        self.subs += count_range_ones(&words.0, lo, hi);
        self.alts += count_range_ones(&words.1, lo, hi);
    }
}

/// One indel between two read pieces, with the difference planes of both diagonals.
struct Gap<'a> {
    /// Diagonal left of the gap.
    diag: i32,
    bp: u32,
    /// Start of the left piece, best split, end of the right piece.
    read: (usize, usize, usize),
    planes: (&'a DiffWords, &'a DiffWords),
}

impl Gap<'_> {
    fn edits_at(&self, split: usize) -> usize {
        let (lo, _, hi) = self.read;
        count_range_ones(&self.planes.0.0, lo, split)
            + count_range_ones(&self.planes.1.0, split, hi)
    }

    /// The deletion as skipped interior exons `(template range, read split)`, if removing them costs
    /// no more edits than the best deletion.
    fn whole_exons(&self, segs: &[TemplateExonSeg]) -> Option<((u32, u32), usize)> {
        let (lo, b, hi) = self.read;
        let max_ed = self.edits_at(b);
        let interior = segs.get(1..segs.len().checked_sub(1)?)?;
        let mut best: Option<(usize, (u32, u32), usize)> = None;
        for (i, first) in interior.iter().enumerate() {
            let start = u32::from(first.tpl_offset);
            let whole = interior[i..]
                .iter()
                .any(|s| u32::from(s.tpl_offset) + u32::from(s.len) == start + self.bp);
            let split = i32::try_from(start).ok().map(|t| t - self.diag);
            let Some(split) = split.and_then(|s| usize::try_from(s).ok()) else {
                continue;
            };
            if whole && split > lo && split < hi {
                let ed = self.edits_at(split);
                if ed <= max_ed && best.is_none_or(|(e, _, _)| ed < e) {
                    best = Some((ed, (start, start + self.bp), split));
                }
            }
        }
        best.map(|(_, cut, split)| (cut, split))
    }

    /// Rightmost split, sliding left over equal-edit bases (falling back to sliding right over
    /// equal-edit bases when sliding left leaves the exon boundary straddled), whose deleted bases
    /// all lie in one exon.
    fn inside_one_exon(&self, segs: &[TemplateExonSeg]) -> Option<usize> {
        let (lo, start_b, hi) = self.read;
        let ((ew_l, aw_l), (ew_r, aw_r)) = self.planes;
        let in_one = |pos: usize| {
            let Ok(bi) = i32::try_from(pos) else {
                return false;
            };
            let Ok(start) = u32::try_from(self.diag + bi) else {
                return false;
            };
            let end = start + self.bp;
            segs.iter().any(|s| {
                let s0 = u32::from(s.tpl_offset);
                s0 <= start && end <= s0 + u32::from(s.len)
            })
        };
        let tied =
            |p: usize| bit_at(ew_l, p) == bit_at(ew_r, p) && bit_at(aw_l, p) == bit_at(aw_r, p);
        let mut b = start_b;
        loop {
            if in_one(b) {
                return Some(b);
            }
            let Some(p) = b.checked_sub(1).filter(|&p| p > lo) else {
                break;
            };
            if !tied(p) {
                break;
            }
            b = p;
        }
        let (mut b, mut found) = (start_b, None);
        while b + 1 < hi && tied(b) {
            b += 1;
            if in_one(b) {
                found = Some(b);
            } else if found.is_some() {
                break;
            }
        }
        found
    }
}

/// De novo penalty of the junction that skips `cut`, under the de novo overhang rules. The partner
/// exon comes from the read's own transcript, not from a scan, so a short exact overhang needs no
/// intron length limit, and one long enough to hold a seed may carry the edits that a split read with
/// a seed on both sides may (`evaluate_denovo_junction`).
fn skip_penalty(
    ctx: &VirtualCtx<'_>,
    gap: &Gap<'_>,
    (cut, split): ((u32, u32), usize),
    range: (usize, usize),
) -> Option<u8> {
    let (du, au) = skip_sites(&ctx.win.segments, cut)?;
    let (left, right) = (split - range.0, range.1 - split);
    let ((ew_l, _), (ew_r, _)) = gap.planes;
    let (len, ed) = if left <= right {
        (left, count_range_ones(ew_l, gap.read.0, split))
    } else {
        (right, count_range_ones(ew_r, split, gap.read.2))
    };
    if len < MIN_SKIP_OVERHANG {
        return None;
    }
    let unclipped = range == (0, usize::from(ctx.read.len));
    let strand = skip_strand(ctx.chr, du, au);
    let nc = strand == SpliceStrand::NonCanonical;
    let split_read = len >= SYNCMER_K && ed * 8 <= len && (!nc || ed <= 1);
    let ed = u8::try_from(ed).ok()?;
    let pen = denovo_overhang_penalty(ctx.chr, (du, au, strand), len, ed, unclipped)
        .or(split_read
            .then_some([DE_NOVO_INTRON_PENALTY, NONCANON_INTRON_PENALTY][usize::from(nc)]))?;
    // As in `commit_denovo_hit` (`#365`).
    Some(pen - u8::from(ctx.cfg.junction.exact_annot && pen == 2))
}

/// The strand label the de novo search gives the same junction, so both share one splice key.
fn skip_strand(chr: &IndexedChrom, du: usize, au: usize) -> SpliceStrand {
    classify_dual_allele_motif(chr, du, au).unwrap_or(SpliceStrand::NonCanonical)
}

/// `(donor, acceptor)` of the junction joining the exons around the skipped template range.
fn skip_sites(segs: &[TemplateExonSeg], (c0, c1): (u32, u32)) -> Option<(usize, usize)> {
    let prev = segs
        .iter()
        .find(|s| u32::from(s.tpl_offset) + u32::from(s.len) == c0)?;
    let next = segs.iter().find(|s| u32::from(s.tpl_offset) == c1)?;
    Some((
        prev.genomic_start as usize + usize::from(prev.len),
        next.genomic_start as usize,
    ))
}

/// Project a placed hit onto the genome and score it.
fn project_placed(
    ctx: &VirtualCtx<'_>,
    tier: RealignTier,
    placed: &Placed,
) -> Option<MateAlignment> {
    let (diag, (l, r)) = (placed.diag, placed.range);
    let tpl_start = u32::try_from(diag + i32::try_from(l).ok()?).ok()?;
    let tpl_stop = u32::try_from(placed.diag_end + i32::try_from(r).ok()?).ok()?;
    let tpl_len = u32::try_from(ctx.win.template.valid_len()).ok()?;
    if tpl_stop <= tpl_start || tpl_stop > tpl_len {
        return None;
    }
    let mut mate = MateAlignment::single_span(
        (ctx.win.chrom_id, ctx.is_rc, tier),
        (0, 0, u8::try_from(placed.alts).unwrap_or(0), 0),
        (u16::try_from(l).ok()?, u16::try_from(r).ok()?),
        AlignedSpan::new(0, 0, 0),
    );
    // The second indel lives in the last block slot.
    let max_blocks = MAX_MATE_SPANS - usize::from(placed.n_ind > 1);
    let cuts = &placed.cuts[..placed.n_cuts];
    project_segments(ctx, (tpl_start, tpl_stop), (cuts, max_blocks), &mut mate)?;
    for &(b, delta) in &placed.indels[..placed.n_ind] {
        mate.push_indel(b, delta);
    }
    let subs = u8::try_from(placed.subs).unwrap_or(u8::MAX);
    let gap_cost = u8::try_from(placed.n_ind).unwrap_or(2) + (placed.indel_bp >> 3);
    let base = subs.saturating_add(gap_cost).saturating_add(placed.penalty);
    let (score, clip) = score_with_softclip(ctx.read, l, r, base);
    (mate.edit_distance, mate.soft_clipped) = (score, u16::from(clip));
    mate.core_edits = subs.saturating_add(placed.indel_bp);
    (score.saturating_sub(placed.forced_clip) <= ctx.cfg.max_edits_for_len(ctx.read.len))
        .then_some(mate)
}

/// Write the blocks and junctions of template range `[q_s, q_e)` minus the skipped `cuts` into
/// `mate`; `None` if it touches no exon or more than `max_blocks`.
fn project_segments(
    ctx: &VirtualCtx<'_>,
    (q_s, q_e): (u32, u32),
    (cuts, max_blocks): (&[(u32, u32)], usize),
    mate: &mut MateAlignment,
) -> Option<()> {
    let (mut n, mut j) = (0usize, 0usize);
    for seg in &ctx.win.segments {
        let s_s = u32::from(seg.tpl_offset);
        let (ov_s, ov_e) = (q_s.max(s_s), q_e.min(s_s + u32::from(seg.len)));
        if ov_e <= ov_s || cuts.iter().any(|c| c.0 <= s_s && s_s < c.1) {
            continue;
        }
        if n == max_blocks {
            return None;
        }
        let (g_s, len) = (seg.genomic_start + (ov_s - s_s), ov_e - ov_s);
        let len_u16 = u16::try_from(len).ok()?;
        if let Some(prev) = n.checked_sub(1).map(|p| mate.spans[p])
            && g_s > prev.end
            && j < MAX_MATE_JUNCS
        {
            let skipped = cuts.iter().any(|c| c.1 == s_s);
            let strand = if skipped {
                skip_strand(ctx.chr, prev.end as usize, g_s as usize)
            } else {
                ctx.win.strand
            };
            mate.junctions[j] =
                CandidateJunction::new(prev.end, g_s, prev.matched_bases, len_u16, strand);
            j += 1;
        }
        mate.spans[n] = AlignedSpan::new(g_s, g_s + len, len_u16);
        n += 1;
    }
    mate.span_cnt = u8::try_from(n).ok()?;
    mate.junc_cnt = u8::try_from(j).ok()?;
    (n > 0).then_some(())
}

/// Whether a read of `read_len` bases lies on the same genomic bases on two windows (window, diagonal).
pub(crate) fn same_window_bases(
    windows: &[VirtualTranscriptWindow],
    read_len: u8,
    a: (u32, i64),
    b: (u32, i64),
) -> bool {
    let len = i64::from(read_len);
    let on_window = |(wid, diag): (u32, i64)| {
        let win = windows.get(wid as usize)?;
        (diag >= 0 && diag + len <= i64::from(win.template.len)).then_some((win, diag))
    };
    let (Some(a), Some(b)) = (on_window(a), on_window(b)) else {
        return false;
    };
    a.0.chrom_id == b.0.chrom_id && read_blocks(a, len).eq(read_blocks(b, len))
}

/// `(read start, genome start, length)` of each block of a read of `len` bases on a window.
fn read_blocks(
    (win, diag): (&VirtualTranscriptWindow, i64),
    len: i64,
) -> impl Iterator<Item = (i64, i64, i64)> {
    win.segments.iter().filter_map(move |seg| {
        let at = i64::from(seg.tpl_offset) - diag;
        let (lo, hi) = (at.max(0), (at + i64::from(seg.len)).min(len));
        (lo < hi).then(|| (lo, i64::from(seg.genomic_start) + lo - at, hi - lo))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inside_one_exon_falls_back_to_right_slide_on_equal_edit_ties() {
        let segs = [
            TemplateExonSeg {
                genomic_start: 100,
                tpl_offset: 0,
                len: 20,
            },
            TemplateExonSeg {
                genomic_start: 500,
                tpl_offset: 20,
                len: 20,
            },
        ];
        // Split b=19 straddles exon boundary 20 (bp=2 deletes 19..21). Base 18 mismatches only on
        // the right plane so left-slide stops, while base 19 ties (both mismatch) and base 20 ties
        // (both match), sliding right to 21 inside exon 2.
        let mut ew_l = [0u64; 3];
        let mut ew_r = [0u64; 3];
        ew_r[0] |= 1u64 << 18;
        ew_l[0] |= 1u64 << 19;
        ew_r[0] |= 1u64 << 19;
        ew_l[0] |= 1u64 << 21;
        let (p_l, p_r) = ((ew_l, [0u64; 3]), (ew_r, [0u64; 3]));
        let gap = Gap {
            diag: 0,
            bp: 2,
            read: (0, 19, 38),
            planes: (&p_l, &p_r),
        };
        assert_eq!(gap.inside_one_exon(&segs), Some(21));
    }
}
