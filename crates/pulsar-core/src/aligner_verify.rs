//! Zero-allocation dual-allele bitplane X-drop, virtual-window, and genomic candidate verification.

use crate::aligner::{IndexedChrom, VariantSplicedIndex, is_acgt};
use crate::aligner_denovo::{
    discover_local_indel_diag, try_banded_single_indel_gapped, try_bridged_indel_softclip,
};
use crate::aligner_exec::AlignConfig;
pub(crate) use crate::aligner_mate::compute_template_diff_words;
pub use crate::aligner_mate::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use crate::aligner_mate::{boundary_diff_word, overlaps_n_run, project_template_segments};
use crate::aligner_rescue::{CoreContext, build_core_or_spliced_candidate};
use crate::index::RefAltCacheBlock;
use crate::realign::RealignTier;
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

#[inline]
const fn valid_bitmask(width: usize) -> u64 {
    if width >= 64 {
        u64::MAX
    } else {
        (1u64 << width) - 1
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
    cand: (u32, i32, u16, bool),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (win_id, diag, anchor_r, is_rc) = cand;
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
            let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, gu);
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
                    .map(|_| RefAltCacheBlock::extract_u64_planes(&chr.blocks, gu))
            });
        }
    }
    (err_words, alt_words)
}

type LocusKey = (u8, bool, u32, u32);

#[derive(Default)]
pub(crate) struct BestMateTracker {
    pub(crate) best: Option<MateAlignment>,
    tied: [LocusKey; 4],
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
    let cmp = cmp_mate_quality(&cand, cur);
    if cmp.is_lt() {
        (*cur, tr.tied_len) = (cand, 0);
        return;
    }
    let (c_loc, b_loc) = (locus_key(&cand), locus_key(cur));
    if cmp.is_gt()
        || same_locus(c_loc, b_loc)
        || tr.tied[..tr.tied_len].iter().any(|&t| same_locus(c_loc, t))
    {
        return;
    }
    cur.nh = cur.nh.max(1).saturating_add(cand.nh);
    let max_intron = cfg.max_intron_len as usize;
    let swap = anchor.is_some_and(|a| {
        a.is_proper_pair_with_max(&cand, max_intron) && !a.is_proper_pair_with_max(cur, max_intron)
    });
    if tr.tied_len < tr.tied.len() {
        (tr.tied[tr.tied_len], tr.tied_len) = (if swap { b_loc } else { c_loc }, tr.tied_len + 1);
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
        anchor.span_cnt = 2;
        anchor.junc_cnt = 1;
        let r2 = PackedRead2Bit::from_ascii(&mate_seq, &[b'I'; 100]).revcomp();
        let rescued = rescue_mate_near_anchor(&idx, &anchor, &r2, &AlignConfig::default()).unwrap();
        assert_eq!(
            (
                rescued.start_pos(),
                rescued.end_pos(),
                rescued.edit_distance
            ),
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
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: seq.clone(),
            }],
            &[],
            &[],
        );
        let r1 = PackedRead2Bit::from_ascii(&seq[102_100..102_200], &[b'I'; 100]);
        let r2 = PackedRead2Bit::from_ascii(&seq[102_550..102_650], &[b'I'; 100]).revcomp();
        let (m1, m2) = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default());
        let (a, b) = (m1.unwrap(), m2.unwrap());
        assert_eq!((a.start_pos(), b.start_pos()), (102_100, 102_550));
        assert_eq!((a.nh, b.nh), (1, 1));
    }

    #[test]
    fn donor_dinuc_strand_mask_preserves_reverse_strand_under_het_snp_and_12_alt() {
        let mut seq: Vec<u8> = (0..4_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xC33E_1234) & 3) as usize])
            .collect();
        seq[1_200..1_202].copy_from_slice(b"CT");
        seq[2_198..2_200].copy_from_slice(b"AC");
        seq[500] = b'A';
        let snps = [
            IndexSnp {
                chrom_id: 0,
                pos_0b: 1_200,
                alt_base: b'G',
            },
            IndexSnp {
                chrom_id: 0,
                pos_0b: 500,
                alt_base: b'C',
            },
            IndexSnp {
                chrom_id: 0,
                pos_0b: 500,
                alt_base: b'T',
            },
        ];
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: seq.clone(),
            }],
            &snps,
            &[],
        );
        let chr = &idx.chroms[0];
        assert_eq!(chr.alt_seq[500], b'C');
        assert_eq!(classify_donor_dinuc(chr, 1_200), 3);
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
        assert_eq!(m1.junc_cnt, 1);
        assert_eq!(m1.junctions_slice()[0].strand, SpliceStrand::Reverse);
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
