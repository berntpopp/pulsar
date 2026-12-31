//! Zero-allocation two-exon de novo split rescue, local indel bridging, and mate rescue.

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_exon_skip::restore_inserted_exon;
use crate::aligner_mate::overlaps_n_run;
use crate::aligner_overhang_scan::mate_partner_bound;
use crate::aligner_rescue::{
    CoreContext, extend_exon_left, extend_exon_right, is_adapter_3p_at, is_adapter_5p_at,
};
use crate::aligner_verify::{
    GenomicCand, MateAlignment, compute_genomic_diff_words, count_range_ones, find_xdrop_core,
    score_with_softclip, update_best_mate, verify_genomic_candidate,
};
use crate::junction_learn::all_junctions_known;
use crate::quant_vcf_ase::{count_overlapped_hom_alt_sites, mate_haplotype};
use crate::realign::{RealignTier, best_range_indel_split, realign_abridged_gapped};
use crate::ref_planes::ChromPlanes;
use crate::seq::{PackedRead2Bit, SYNCMER_K};
pub(crate) use crate::splice_motif::{
    MIN_NONCANON_ANCHOR, NONCANON_INTRON_PENALTY, classify_acceptor_dinuc, classify_donor_dinuc,
    classify_dual_allele_motif,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

pub(crate) const MATE_RESCUE_WINDOW: u32 = 3_072;
pub(crate) const DE_NOVO_INTRON_PENALTY: u8 = 3;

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
        let mut prev_rp = usize::MAX;
        for off in [4usize, 18] {
            let rp = (r1 + off).min(m.saturating_sub(10));
            if rp != prev_rp
                && rp >= r1
                && rp + 10 <= m
                && let Some(d2) = probe_shifted_10mer(chr, read, diag1, rp, (-22, 32))
                && let Ok(rp_u16) = u16::try_from(rp)
            {
                return Some((d2, rp_u16, true));
            }
            prev_rp = rp;
        }
    }
    if l1 >= 10 {
        let mut prev_rp = usize::MAX;
        for off in [14usize, 28, 11] {
            let rp = l1.saturating_sub(off);
            if rp != prev_rp
                && rp + 10 <= l1
                && let Some(d0) = probe_shifted_10mer(chr, read, diag1, rp, (-32, 32))
                && let Ok(rp_u16) = u16::try_from(rp)
            {
                return Some((d0, rp_u16, false));
            }
            prev_rp = rp;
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
    if !is_informative_kmer(read, rp, 10) {
        return None;
    }
    let rp_i64 = i64::try_from(rp).ok()?;
    let g_exp = diag1 + rp_i64;
    let s_lo = usize::try_from((g_exp + offsets.0).max(0)).unwrap_or(0);
    let s_hi = usize::try_from((g_exp + offsets.1).max(0))
        .unwrap_or(0)
        .min(chr.ref_seq.len());
    let pat = build_kmer_pattern(read, rp, 10);
    let mut hits = [0usize; 3];
    let n = scan_bitplane_pattern(&chr.blocks, (s_lo, s_hi), &pat, &mut hits);
    let mut shifted = hits[..n]
        .iter()
        .filter_map(|&gh| i64::try_from(gh).ok().map(|gi| gi - rp_i64))
        .filter(|&d| d != diag1);
    let first = shifted.next()?;
    // Multiple shifted hits inside the local window indicate a tandem repeat; let the next probe land past it.
    shifted.next().is_none().then_some(first)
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
        let (Ok(start_u32), Ok(stop_u32), Ok(l_u16), Ok(r_u16), Ok(b_u16), Ok(del_i8)) = (
            u32::try_from(g_start),
            u32::try_from(g_stop),
            u16::try_from(l1),
            u16::try_from(r2),
            u16::try_from(split),
            i8::try_from(delta),
        ) else {
            return;
        };
        let span = AlignedSpan::new(start_u32, stop_u32, u16::try_from(aligned_len).unwrap_or(0));
        let meta = (ctx.chrom_id, ctx.is_rc, RealignTier::Tier1BHorizontalMyers);
        let mut cand =
            MateAlignment::single_span(meta, (score, core_ed, alt_cnt, clip), (l_u16, r_u16), span);
        (cand.indel_r_pos, cand.indel_delta) = (b_u16, del_i8);
        update_best_mate(best, cand);
    }
}

pub(crate) fn rescue_mate_near_anchor(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    (mate_raw, pair_sites): (&PackedRead2Bit, bool),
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
    let first_end = anchor.spans[0].end;
    let last_start = anchor.spans[usize::from(anchor.span_cnt).saturating_sub(1)].start;
    let down_win = (
        (last_start.saturating_sub(4) as usize).min(n),
        (e.saturating_add(w) as usize).min(n),
    );
    let up_win = (
        (s.saturating_sub(w) as usize).min(n),
        (first_end.saturating_add(4) as usize).min(n),
    );
    let (pri, fb) = if anchor.is_rc {
        (up_win, down_win)
    } else {
        (down_win, up_win)
    };
    rescue_mate_in_window(index, (anchor, want_rc, pair_sites), &mate, pri, cfg)
        .or_else(|| rescue_mate_in_window(index, (anchor, want_rc, pair_sites), &mate, fb, cfg))
}

fn rescue_mate_in_window(
    index: &VariantSplicedIndex,
    (anchor, want_rc, pair_sites): (&MateAlignment, bool, bool),
    mate: &PackedRead2Bit,
    win: (usize, usize),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let meta = (anchor.chrom_id, want_rc, pair_sites);
    let chr = index.chroms.get(usize::from(meta.0))?;
    let m = usize::from(mate.len);
    let mut best: Option<MateAlignment> = None;
    let (mut seen_diags, mut n_seen) = ([0i64; 20], 0usize);
    for rp in [
        12.min(m.saturating_sub(10)),
        m >> 2,
        (m >> 1).saturating_sub(5),
        (m * 3) >> 2,
        m.saturating_sub(15),
    ] {
        if !is_informative_kmer(mate, rp, 10) {
            continue;
        }
        let pat = build_kmer_pattern(mate, rp, 10);
        let mut hits = [0usize; 4];
        let n_hits = scan_bitplane_pattern(&chr.blocks, win, &pat, &mut hits);
        for &g_pos in &hits[..n_hits] {
            if let (Ok(g_i64), Ok(q_pos), Ok(p_u16)) =
                (i64::try_from(g_pos), i64::try_from(rp), u16::try_from(rp))
            {
                let d = g_i64 - q_pos;
                if seen_diags[..n_seen].contains(&d) {
                    continue;
                }
                (seen_diags[n_seen], n_seen) = (d, n_seen + 1);
                let mut gc = GenomicCand {
                    pair_sites: meta.2,
                    ..GenomicCand::new(meta.0, meta.1, (d, p_u16), (d, p_u16))
                };
                gc.partner_bound = mate_partner_bound(Some(anchor), &gc, mate.len, cfg);
                // A repeat-capped mate placed by its partner alone: a de novo junction there fits a
                // paralogous exon copy (H7b NBPF reads, source copy never seeded), not a new junction.
                if let Some(cand) = verify_genomic_candidate(index, mate, gc, cfg)
                    && (meta.2 || all_junctions_known(chr, &cand))
                {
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

type SplitDiag = (u8, i64, u16, u16, u16);

fn collect_top_split_diags(g_hits: &mut [(u8, u16, u32)]) -> ([SplitDiag; 24], usize) {
    g_hits.sort_unstable_by_key(|&(c, rp, gp)| (c, i64::from(gp) - i64::from(rp), rp));
    let (mut diags, mut n_d, mut i) = ([SplitDiag::default(); 24], 0usize, 0usize);
    while i < g_hits.len() {
        let (cid, rp0, gp0) = g_hits[i];
        let d0 = i64::from(gp0) - i64::from(rp0);
        let mut cur = (cid, d0, rp0, rp0, 1u16);
        i += 1;
        while i < g_hits.len() {
            let (c, rp, gp) = g_hits[i];
            let d = i64::from(gp) - i64::from(rp);
            if c != cid || d - d0 > 4 {
                break;
            }
            cur = (
                cid,
                d0,
                cur.2.min(rp),
                cur.3.max(rp),
                cur.4.saturating_add(1),
            );
            i += 1;
        }
        if n_d < diags.len() {
            (diags[n_d], n_d) = (cur, n_d + 1);
        } else if let Some(slot) = diags
            .iter_mut()
            .min_by_key(|s| (s.4, s.3.saturating_sub(s.2)))
            && (cur.4, cur.3.saturating_sub(cur.2)) > (slot.4, slot.3.saturating_sub(slot.2))
        {
            *slot = cur;
        }
    }
    diags[..n_d]
        .sort_unstable_by_key(|s| (core::cmp::Reverse((s.4, s.3.saturating_sub(s.2))), s.0, s.1));
    (diags, n_d)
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
    let (diags, n_d) = collect_top_split_diags(g_hits);
    if n_d < 2 {
        return None;
    }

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
                && let Some(cand) = [false, true].into_iter().find_map(|nc| {
                    scan_split_breakpoint(
                        chr,
                        (c1, is_rc, nc),
                        read,
                        (b_left, b_right, d1, d2),
                        cfg,
                    )
                })
            {
                update_best_mate(&mut best, cand);
            }
        }
    }
    best
}

/// `nc`: half-canonical fallback (one site `GT`/`AG`-like on REF/ALT) for variant-created sites.
fn scan_split_breakpoint(
    chr: &IndexedChrom,
    (cid, is_rc, nc): (u8, bool, bool),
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
            && let Some(strand) = if nc {
                let half = classify_donor_dinuc(chr, du) | classify_acceptor_dinuc(chr, au);
                (half != 0).then_some(SpliceStrand::NonCanonical)
            } else {
                classify_dual_allele_motif(chr, du, au)
            }
            && let Some(cand) =
                evaluate_denovo_junction(chr, (cid, is_rc), read, (du, au, b, strand), cfg)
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
    let nc = strand == SpliceStrand::NonCanonical;
    let min_a = if nc {
        MIN_NONCANON_ANCHOR
    } else {
        usize::from(cfg.min_splice_anchor).max(5)
    };
    let (r_start, ed1, alt1) = extend_exon_left(chr, read, b, du);
    let (r_end, ed2, alt2) = extend_exon_right(chr, read, b, au);
    let (left_len, right_len) = (b.saturating_sub(r_start), r_end.saturating_sub(b));
    let non_lq = count_range_ones(&read.hq_mask, 0, usize::from(read.len));
    let raw_ed = ed1.saturating_add(ed2);
    if left_len >= min_a
        && right_len >= min_a
        && (r_end - r_start) * 2 >= non_lq
        && (!nc || raw_ed <= 1)
    {
        let pen = [DE_NOVO_INTRON_PENALTY, NONCANON_INTRON_PENALTY][usize::from(nc)];
        let (score, clip) = score_with_softclip(read, r_start, r_end, raw_ed.saturating_add(pen));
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
    #[expect(clippy::cast_possible_truncation, reason = "r_range <= 192")]
    let r_range = (r_range.0 as u16, r_range.1 as u16);
    let mut m = MateAlignment::single_span((meta.0, meta.1, tier), scores, r_range, sp0);
    (m.span_cnt, m.junc_cnt) = (2, 1);
    m.spans[1] = AlignedSpan::new(a_u32, a_u32 + u32::from(r_u16), r_u16);
    m.junctions[0] = CandidateJunction::new(d_u32, a_u32, l_u16, r_u16, strand);
    Some(m)
}

#[inline]
pub(crate) fn scan_bitplane_pattern(
    blocks: &ChromPlanes,
    range: (usize, usize),
    pat: &BitPattern,
    out: &mut [usize],
) -> usize {
    blocks.scan_pattern(range, (&pat.lo[..pat.len], &pat.hi[..pat.len]), out)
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
    let (n_lo, n_hi) = (!lo & mask, !hi & mask);
    let max_c = u32::try_from((k * 3) >> 2).unwrap_or(u32::MAX);
    (n_lo & n_hi).count_ones() <= max_c
        && (lo & n_hi).count_ones() <= max_c
        && (n_lo & hi).count_ones() <= max_c
        && (lo & hi).count_ones() <= max_c
}

#[inline]
pub(crate) const fn spread_bit(bit: u64) -> u64 {
    0u64.wrapping_sub(bit & 1)
}

pub(crate) fn build_kmer_pattern(read: &PackedRead2Bit, start: usize, k: usize) -> BitPattern {
    let (mut lo, mut hi) = ([0u64; 12], [0u64; 12]);
    let len = k.min(12);
    let mut slo = PackedRead2Bit::slice_plane(&read.seq_lo, start, len);
    let mut shi = PackedRead2Bit::slice_plane(&read.seq_hi, start, len);
    for i in 0..len {
        lo[i] = spread_bit(slo);
        hi[i] = spread_bit(shi);
        slo >>= 1;
        shi >>= 1;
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
    let win = usize::try_from(ctx.diag - 20)
        .ok()
        .filter(|&g_lo| {
            g_lo + 40 + m <= ctx.chr.ref_seq.len()
                && !overlaps_n_run(&ctx.chr.n_runs, g_lo, g_lo + 40 + m)
        })
        .map(|g_lo| (g_lo, ctx.chr.blocks.load_window(g_lo)));
    let Some(hit) = realign_abridged_gapped(
        ctx.read,
        (&ctx.err_words, &ctx.alt_words),
        core,
        max_ed,
        |s| {
            let d = ctx.diag + i64::from(s);
            if let Some((g_lo, ref w)) = win
                && let Ok(gu) = usize::try_from(d)
                && gu >= g_lo
                && gu <= g_lo + 40
            {
                w.diff_words(ctx.read, gu)
            } else {
                compute_genomic_diff_words(ctx.chr, ctx.read, d)
            }
        },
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
        let mut cand = MateAlignment::single_span(meta, sc, (0, u16::from(ctx.read.len)), span);
        (cand.indel_r_pos, cand.indel_delta) = (u16::from(hit.indel1.0), hit.indel1.1);
        if let Some((r2, d2)) = hit.indel2 {
            cand.set_extra_indel(u16::from(r2), d2);
        }
        update_best_mate(best, cand);
    }
}

/// Finish a chosen mate: per-block read bases, het ALT count without `1/1` matches, SAM `HP`/`PS`.
/// A mate whose blocks, indels and clips disagree is not an alignment and is dropped.
pub(crate) fn finish_mate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    best: &mut Option<MateAlignment>,
) {
    let Some(m) = best else { return };
    let chr = index.chroms.get(usize::from(m.chrom_id));
    let len = usize::from(read.len);
    let Some(chr) = chr.filter(|c| m.is_consistent(len, c.ref_seq.len())) else {
        debug_assert!(false, "inconsistent mate: {m:?}");
        *best = None;
        return;
    };
    restore_inserted_exon(chr, read, m);
    m.sync_block_read_bases(len);
    if m.alt_matches > 0 && chr.has_alt() {
        let sub = count_overlapped_hom_alt_sites(chr, read, m).min(m.alt_matches);
        m.alt_matches -= sub;
        m.core_edits = m.core_edits.saturating_add(sub);
    }
    if !chr.alt2_bases.is_empty() {
        correct_triallelic_edits(chr, read, m);
    }
    (m.hp, m.ps) = mate_haplotype(chr, read, m);
}

/// The REF plane holds the second ALT of a `1/2` site: count a read that carries it as one edit
/// against the reference (`NM`), and take back the edit charged to a read with the true REF base.
fn correct_triallelic_edits(chr: &IndexedChrom, read: &PackedRead2Bit, m: &mut MateAlignment) {
    let rd = if m.is_rc { read.revcomp() } else { *read };
    let mut walked = usize::from(m.r_start);
    let (spans, n) = (m.spans, usize::from(m.span_cnt));
    for sp in &spans[..n] {
        let i = chr.alt2_bases.partition_point(|s| s.0 < sp.start);
        let sites = chr.alt2_bases[i..].iter().take_while(|s| s.0 < sp.end);
        for &(p, alt2) in sites {
            let q = m.read_offset_past_indels(walked + (p - sp.start) as usize);
            let Some(base) = q.and_then(|q| called_base(&rd, q)) else {
                continue;
            };
            // The ALT on H2 of a phased site is lower case.
            if base.eq_ignore_ascii_case(&alt2) {
                m.core_edits = m.core_edits.saturating_add(1);
            } else if base.eq_ignore_ascii_case(&chr.ref_seq[p as usize]) {
                m.core_edits = m.core_edits.saturating_sub(1);
                m.edit_distance = m.edit_distance.saturating_sub(1);
            }
        }
        walked += (sp.end - sp.start) as usize;
    }
}

/// Upper-case read base at `q`, at any quality; `None` for `N` or past the read end.
fn called_base(rd: &PackedRead2Bit, q: usize) -> Option<u8> {
    let (w, b) = (q >> 6, q & 63);
    let called = q < usize::from(rd.len) && (rd.n_mask[w] >> b) & 1 == 0;
    let code = ((rd.seq_lo[w] >> b) & 1) | (((rd.seq_hi[w] >> b) & 1) << 1);
    called.then(|| b"ACGT"[(code & 3) as usize])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bitplane_kmer_helpers_match_scalar_reference_across_word_boundaries() {
        let mut seq = Vec::with_capacity(180);
        let mut qual = Vec::with_capacity(180);
        for i in 0..180usize {
            let b = if (50..62).contains(&i) {
                b'A'
            } else {
                b"ACGT"[(i * 7 + (i >> 3)) & 3]
            };
            seq.push(b);
            qual.push(if i == 100 { b'#' } else { b'I' });
        }
        let read = PackedRead2Bit::from_ascii(&seq, &qual);
        for k in [8usize, 9, 10, 12] {
            for start in [0usize, 1, 50, 55, 60, 62, 63, 64, 95, 122, 126, 128, 168] {
                let got_inf = is_informative_kmer(&read, start, k);
                let mask = (1u64 << k) - 1;
                let want_inf = if start + k > usize::from(read.len)
                    || PackedRead2Bit::slice_plane(&read.hq_mask, start, k) != mask
                {
                    false
                } else {
                    let lo = PackedRead2Bit::slice_plane(&read.seq_lo, start, k);
                    let hi = PackedRead2Bit::slice_plane(&read.seq_hi, start, k);
                    let mut counts = [0usize; 4];
                    for i in 0..k {
                        let idx = (usize::from(((hi >> i) & 1) != 0) << 1)
                            | usize::from(((lo >> i) & 1) != 0);
                        counts[idx] += 1;
                    }
                    counts.into_iter().all(|c| c * 4 <= k * 3)
                };
                assert_eq!(got_inf, want_inf, "informative start={start} k={k}");

                let pat = build_kmer_pattern(&read, start, k);
                assert_eq!(pat.len, k);
                for i in 0..k {
                    let rp = start + i;
                    assert_eq!(
                        pat.lo[i],
                        spread_bit((read.seq_lo[rp >> 6] >> (rp & 63)) & 1)
                    );
                    assert_eq!(
                        pat.hi[i],
                        spread_bit((read.seq_hi[rp >> 6] >> (rp & 63)) & 1)
                    );
                }
            }
        }
    }
}
