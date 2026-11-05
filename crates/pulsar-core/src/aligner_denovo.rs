//! Zero-allocation two-exon de novo split rescue, local indel bridging, and mate rescue.

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_mate::count_overlapped_hom_alt_sites;
use crate::aligner_rescue::{
    CoreContext, extend_exon_left, extend_exon_right, is_adapter_3p_at, is_adapter_5p_at,
};
use crate::aligner_verify::{
    GenomicCand, MAX_MATE_SPANS, MateAlignment, compute_genomic_diff_words, count_range_ones,
    find_xdrop_core, score_with_softclip, update_best_mate, verify_genomic_candidate,
};
use crate::index::RefAltCacheBlock;
use crate::realign::{RealignTier, best_range_indel_split, realign_abridged_gapped};
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

const MATE_RESCUE_WINDOW: u32 = 3_072;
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
        for off in [4usize, 16] {
            let rp = (r1 + off).min(m.saturating_sub(10));
            if rp != prev_rp
                && rp >= r1
                && rp + 10 <= m
                && let Some(d2) = probe_shifted_10mer(chr, read, diag1, rp, (-12, 32))
                && let Ok(rp_u16) = u16::try_from(rp)
            {
                return Some((d2, rp_u16, true));
            }
            prev_rp = rp;
        }
    }
    for off in [14usize, 26, 11] {
        if l1 >= off {
            let rp = l1 - off;
            if let Some(d0) = probe_shifted_10mer(chr, read, diag1, rp, (-32, 22))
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
        let (Ok(start_u32), Ok(stop_u32), Ok(l_u8), Ok(r_u8), Ok(b_u8), Ok(del_i8)) = (
            u32::try_from(g_start),
            u32::try_from(g_stop),
            u8::try_from(l1),
            u8::try_from(r2),
            u8::try_from(split),
            i8::try_from(delta),
        ) else {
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

fn subtract_m1_spans(
    m1_spans: &[AlignedSpan],
    m2_spans: &[AlignedSpan],
    ase_spans: &mut [AlignedSpan; MAX_MATE_SPANS * 2],
) -> usize {
    let mut w = m1_spans.len();
    let mut push_iv = |lo: u32, hi: u32| {
        if lo < hi && w < ase_spans.len() {
            let len = u16::try_from(hi - lo).unwrap_or(u16::MAX);
            (ase_spans[w], w) = (AlignedSpan::new(lo, hi, len), w + 1);
        }
    };
    for &sp in m2_spans {
        let mut cur = sp.start;
        for &s1 in m1_spans {
            if s1.end > cur && s1.start < sp.end {
                push_iv(cur, s1.start);
                cur = cur.max(s1.end);
            }
        }
        push_iv(cur, sp.end);
    }
    w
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
    let w = subtract_m1_spans(m1.spans_slice(), m2.spans_slice(), ase_spans);
    let (a1, a2) = (
        u16::from(m1.alt_matches & 0x7F),
        u16::from(m2.alt_matches & 0x7F),
    );
    let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
        return (w, 0);
    };
    if a1 == 0 || a2 == 0 || chr.het_snps.is_empty() {
        return (w, 0);
    }
    let snps_in = |list: &[AlignedSpan]| -> u16 {
        list.iter()
            .filter(|s| s.end > s.start)
            .map(|s| {
                let hi = chr.het_snps.partition_point(|&p| p < s.end);
                let lo = chr.het_snps.partition_point(|&p| p < s.start);
                u16::try_from(hi - lo).unwrap_or(u16::MAX)
            })
            .fold(0u16, u16::saturating_add)
    };
    let (s1, s2, s2_rem) = (
        snps_in(m1.spans_slice()),
        snps_in(m2.spans_slice()),
        snps_in(&ase_spans[m1_len..w]),
    );
    let ov = s2.saturating_sub(s2_rem);
    let min_ov_alt = a2
        .saturating_sub(s2_rem)
        .max(a1.saturating_sub(s1.saturating_sub(ov)));
    let max_ov_alt = ov.min(a1).min(a2);
    if ov > 0 && min_ov_alt != max_ov_alt {
        ase_spans[..m1_len].copy_from_slice(m1.spans_slice());
        return (m1_len, a2);
    }
    (w, max_ov_alt)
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
pub(crate) const fn spread_bit(bit: u64) -> u64 {
    0u64.wrapping_sub(bit & 1)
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
            cand.set_extra_indel(u16::from(r2), d2);
        }
        update_best_mate(best, cand);
    }
}

#[inline]
fn matches_chr_at(chr: &IndexedChrom, pos: usize, target: u8) -> bool {
    (chr.ref_seq[pos] | 0x20) == (target | 0x20) || (chr.alt_bytes()[pos] | 0x20) == (target | 0x20)
}

pub(crate) fn classify_donor_dinuc(chr: &IndexedChrom, donor: usize) -> u8 {
    if donor + 2 > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, donor, b'G')
        && (matches_chr_at(chr, donor + 1, b'T') || matches_chr_at(chr, donor + 1, b'C'));
    let rev = matches_chr_at(chr, donor, b'C') && matches_chr_at(chr, donor + 1, b'T');
    u8::from(fwd) | (u8::from(rev) << 1)
}

pub(crate) fn classify_acceptor_dinuc(chr: &IndexedChrom, acceptor: usize) -> u8 {
    if acceptor < 2 || acceptor > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, acceptor - 2, b'A') && matches_chr_at(chr, acceptor - 1, b'G');
    let rev = (matches_chr_at(chr, acceptor - 2, b'A') || matches_chr_at(chr, acceptor - 2, b'G'))
        && matches_chr_at(chr, acceptor - 1, b'C');
    u8::from(fwd) | (u8::from(rev) << 1)
}

#[inline]
pub(crate) const fn mask_to_strand(mask: u8) -> Option<SpliceStrand> {
    if (mask & 1) != 0 {
        Some(SpliceStrand::Forward)
    } else if (mask & 2) != 0 {
        Some(SpliceStrand::Reverse)
    } else {
        None
    }
}

pub(crate) fn classify_dual_allele_motif(
    chr: &IndexedChrom,
    d: usize,
    a: usize,
) -> Option<SpliceStrand> {
    mask_to_strand(classify_donor_dinuc(chr, d) & classify_acceptor_dinuc(chr, a))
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

#[expect(
    clippy::verbose_bit_mask,
    reason = "explicit 0x7F ALT count mask paired with 0x80 RefH2 tag"
)]
pub(crate) fn tag_ref_h2(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    best: &mut Option<MateAlignment>,
) {
    let Some(m) = best else { return };
    let Some(chr) = index.chroms.get(usize::from(m.chrom_id)) else {
        return;
    };
    if (m.alt_matches & 0x7F) > 0 && !chr.alt_seq.is_empty() {
        let sub = count_overlapped_hom_alt_sites(chr, read, m).min(m.alt_matches & 0x7F);
        m.alt_matches -= sub;
        m.core_edits = m.core_edits.saturating_add(sub);
    }
    if (m.alt_matches & 0x7F) == 0
        && m.spans_slice().iter().any(|sp| {
            let i = chr.het_snps.partition_point(|&p| p < sp.start);
            chr.het_snps.get(i).is_some_and(|&p| p < sp.end)
        })
    {
        m.alt_matches |= 0x80;
    }
}
