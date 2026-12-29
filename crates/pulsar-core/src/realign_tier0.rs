//! Final scoring of a rescued spliced mate, with a `1..=15 bp` indel bridged in its outer exon blocks.

use crate::aligner::IndexedChrom;
use crate::aligner_rescue::{is_adapter_3p_at, is_adapter_5p_at};
use crate::aligner_verify::{
    MAX_MATE_SPANS, MateAlignment, compute_genomic_diff_words, count_range_ones,
    score_with_softclip,
};
use crate::realign::{RealignTier, best_range_indel_split};
use crate::seq::PackedRead2Bit;

/// Bridge 5' or 3' exonic `1..=15 bp` indels on a rescued spliced alignment and score soft-clips.
pub(crate) fn finalize_rescued_mate(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    max_edits: u8,
    pen: u8,
    mut mate: MateAlignment,
) -> Option<MateAlignment> {
    let m = usize::from(read.len);
    if mate.junc_cnt > 0 && mate.span_cnt >= 2 {
        if mate.r_start >= 8 && !is_adapter_5p_at(read, 0) && can_bridge(&mate, 0) {
            bridge_left_splice_indel(chr, read, &mut mate);
        }
        let r_e = usize::from(mate.r_end);
        let last = usize::from(mate.span_cnt - 1);
        if m.saturating_sub(r_e) >= 8 && !is_adapter_3p_at(read, r_e) && can_bridge(&mate, last) {
            bridge_right_splice_indel(chr, read, &mut mate);
        }
    }
    let (r_s, r_e) = (usize::from(mate.r_start), usize::from(mate.r_end));
    let aligned_len = r_e.saturating_sub(r_s);
    if aligned_len < 28 || aligned_len * 2 < count_range_ones(&read.hq_mask, 0, m) {
        return None;
    }
    let (_, n_ind) = mate.indels_u16();
    let base_score = if n_ind == 0 {
        mate.core_edits.saturating_add(pen)
    } else {
        let indel_bp = mate.core_edits.saturating_sub(mate.sub_edits());
        let ind_pen = u8::try_from(n_ind).unwrap_or(1) + (indel_bp >> 3);
        mate.sub_edits().saturating_add(ind_pen).saturating_add(pen)
    };
    let (score, soft_clipped) = score_with_softclip(read, r_s, r_e, base_score);
    if score > max_edits
        || (soft_clipped > 0
            && mate.junc_cnt == 0
            && usize::from(mate.core_edits) * 8 > aligned_len)
    {
        return None;
    }
    (mate.edit_distance, mate.soft_clipped) = (score, u16::from(soft_clipped));
    Some(mate)
}

/// Whether terminal block `i` can take a bridged indel: it holds none yet (the bridge finds the
/// junction's read offset from the block length) and the mate has room for one more.
fn can_bridge(mate: &MateAlignment, i: usize) -> bool {
    let (inds, n) = mate.indels_u16();
    let block_bp = u16::try_from(mate.spans[i].end.saturating_sub(mate.spans[i].start));
    let (lo, hi) = if i == 0 {
        (0, mate.r_start.saturating_add(block_bp.unwrap_or(u16::MAX)))
    } else {
        (
            mate.r_end.saturating_sub(block_bp.unwrap_or(u16::MAX)),
            u16::MAX,
        )
    };
    (n == 0 || (n == 1 && usize::from(mate.span_cnt) < MAX_MATE_SPANS))
        && !inds[..n].iter().any(|&(r, _)| (lo..=hi).contains(&r))
}

fn bridge_left_splice_indel(chr: &IndexedChrom, read: &PackedRead2Bit, mate: &mut MateAlignment) {
    let r_s = usize::from(mate.r_start);
    let mut sp0 = mate.spans[0];
    let r_j0 = r_s + usize::from(sp0.matched_bases);
    let d_0 = i64::from(sp0.start) - i64::try_from(r_s).unwrap_or(0);
    let (ew_0, aw_0) = compute_genomic_diff_words(chr, read, d_0);
    let old_ed = count_range_ones(&ew_0, r_s, r_j0);
    let old_alt = count_range_ones(&aw_0, r_s, r_j0);
    let mut best: Option<(usize, i8, i8, u32, u16, u8, usize)> = None;

    for mag in 1..=15i8 {
        for delta in [-mag, mag] {
            let d_l = d_0 - i64::from(delta);
            let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
            if d_l < 0 || r_j0 < ins + 8 {
                continue;
            }
            let (ew_l, aw_l) = compute_genomic_diff_words(chr, read, d_l);
            if let Some((b, ed_sum)) = best_range_indel_split(&ew_l, &ew_0, (0, r_j0), ins)
                && ed_sum <= 1
                && best.is_none_or(|cur| (ed_sum, mag) < (cur.0, cur.1))
                && let (Ok(s_u32), Ok(b_u8)) = (u32::try_from(d_l), u8::try_from(b))
                && sp0.end > s_u32
                && let Ok(mb) = u16::try_from(sp0.end - s_u32)
            {
                let new_alt =
                    count_range_ones(&aw_l, 0, b) + count_range_ones(&aw_0, b + ins, r_j0);
                best = Some((ed_sum, mag, delta, s_u32, mb, b_u8, new_alt));
            }
        }
        if best.is_some_and(|cur| cur.0 == 0) {
            break;
        }
    }
    if let Some((ed_sum, _, delta, s_u32, mb, b_u8, new_alt)) = best {
        (sp0.start, sp0.matched_bases) = (s_u32, mb);
        mate.spans[0] = sp0;
        mate.junctions[0].left_anchor = mb;
        mate.r_start = 0;
        commit_bridged_indel(mate, (b_u8, delta), (old_ed, ed_sum), (old_alt, new_alt));
    }
}

fn bridge_right_splice_indel(chr: &IndexedChrom, read: &PackedRead2Bit, mate: &mut MateAlignment) {
    let (m, r_e) = (usize::from(read.len), usize::from(mate.r_end));
    let last = usize::from(mate.span_cnt - 1);
    let mut sp_l = mate.spans[last];
    let r_j = r_e.saturating_sub(usize::from(sp_l.matched_bases));
    let d_last = i64::from(sp_l.end) - i64::try_from(r_e).unwrap_or(0);
    let (ew_0, aw_0) = compute_genomic_diff_words(chr, read, d_last);
    let old_ed = count_range_ones(&ew_0, r_j, r_e);
    let old_alt = count_range_ones(&aw_0, r_j, r_e);
    let chr_len_i = i64::try_from(chr.ref_seq.len()).unwrap_or(0);
    let mut best: Option<(usize, i8, i8, u32, u16, u8, usize)> = None;

    for mag in 1..=15i8 {
        for delta in [-mag, mag] {
            let d_r = d_last + i64::from(delta);
            let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
            let g_stop = d_r + i64::try_from(m).unwrap_or(0);
            if g_stop <= i64::from(sp_l.start) || g_stop > chr_len_i || m < r_j + ins + 8 {
                continue;
            }
            let (ew_r, aw_r) = compute_genomic_diff_words(chr, read, d_r);
            if let Some((b, ed_sum)) = best_range_indel_split(&ew_0, &ew_r, (r_j, m), ins)
                && ed_sum <= 1
                && best.is_none_or(|cur| (ed_sum, mag) < (cur.0, cur.1))
                && let (Ok(e_u32), Ok(b_u8)) = (u32::try_from(g_stop), u8::try_from(b))
                && let Ok(mb) = u16::try_from(e_u32 - sp_l.start)
            {
                let new_alt = count_range_ones(&aw_0, r_j, b) + count_range_ones(&aw_r, b + ins, m);
                best = Some((ed_sum, mag, delta, e_u32, mb, b_u8, new_alt));
            }
        }
        if best.is_some_and(|cur| cur.0 == 0) {
            break;
        }
    }
    if let Some((ed_sum, _, delta, e_u32, mb, b_u8, new_alt)) = best {
        (sp_l.end, sp_l.matched_bases) = (e_u32, mb);
        mate.spans[last] = sp_l;
        mate.junctions[usize::from(mate.junc_cnt - 1)].right_anchor = mb;
        mate.r_end = u16::from(read.len);
        commit_bridged_indel(mate, (b_u8, delta), (old_ed, ed_sum), (old_alt, new_alt));
    }
}

pub(crate) fn commit_bridged_indel(
    mate: &mut MateAlignment,
    (b_u8, delta): (u8, i8),
    (old_ed, ed_sum): (usize, usize),
    (old_alt, new_alt): (usize, usize),
) {
    mate.push_indel(b_u8, delta);
    mate.tier = RealignTier::Tier1AMicroWfa;
    let (o_ed, n_ed) = (
        u8::try_from(old_ed).unwrap_or(0),
        u8::try_from(ed_sum).unwrap_or(0),
    );
    mate.core_edits = mate
        .core_edits
        .saturating_sub(o_ed)
        .saturating_add(n_ed)
        .saturating_add(delta.unsigned_abs());
    let (o_al, n_al) = (
        u8::try_from(old_alt).unwrap_or(0),
        u8::try_from(new_alt).unwrap_or(0),
    );
    mate.alt_matches = mate.alt_matches.saturating_sub(o_al).saturating_add(n_al);
}
