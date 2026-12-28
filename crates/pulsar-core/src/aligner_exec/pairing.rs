//! Joint placement of the two mates of a fragment.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_denovo::{
    MATE_RESCUE_WINDOW, build_kmer_pattern, is_informative_kmer, rescue_mate_near_anchor,
    scan_bitplane_pattern,
};
use crate::aligner_locus::BestMateTracker;
use crate::aligner_mate::compute_template_diff_words;
use crate::aligner_verify::{
    MateAlignment, cmp_mate_quality, compute_genomic_diff_words, count_range_ones,
    score_with_softclip,
};
use crate::config::AlignConfig;
use crate::junction_learn::all_junctions_known;
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::CandidateJunction;

/// Edits that a placement next to the mate may have more than the best one elsewhere. BWA-MEM's
/// default accepts about 3; at 12, a similar gene copy near one end of a fusion hid the fusion.
const DISCORDANT_PAIR_PENALTY: u16 = 4;

type MateRead<'a> = (&'a PackedRead2Bit, bool);
type Mates = (Option<MateAlignment>, Option<MateAlignment>);

/// Place the two mates together: rescue a missing one, let a uniquely placed mate decide between the
/// equal placements of the other, and resolve a pair that is not concordant.
pub(super) fn place_pair(
    index: &VariantSplicedIndex,
    (r1, r2): (MateRead<'_>, MateRead<'_>),
    (mut t1, mut t2): (BestMateTracker, BestMateTracker),
    cfg: &AlignConfig,
) -> Mates {
    let (a, b) = match (t1.best, t2.best) {
        (Some(a), Some(b)) => (a, b),
        (Some(a), None) => {
            let m1 = t1.finish(&index.chroms);
            return (m1, rescue_missing_mate(index, (&a, m1), r2, cfg));
        }
        (None, Some(b)) => {
            let m2 = t2.finish(&index.chroms);
            return (rescue_missing_mate(index, (&b, m2), r1, cfg), m2);
        }
        (None, None) => return (None, None),
    };
    let (n1, n2) = (t1.loci(&index.chroms), t2.loci(&index.chroms));
    if a.nh > 1 && n2 <= 1 {
        settle_by_mate(index, &mut t1, (r1, &b), cfg);
    }
    if b.nh > 1 && n1 <= 1 {
        settle_by_mate(index, &mut t2, (r2, &t1.best.unwrap_or(a)), cfg);
    }
    let (mut m1, mut m2) = (t1.finish(&index.chroms), t2.finish(&index.chroms));
    if let (Some(a), Some(b)) = (m1, m2)
        && !is_concordant_pair(&a, &b, cfg)
    {
        m1 = prune_novel_beaten_by_mate(index, r1.0, a, &b, cfg);
        m2 = prune_novel_beaten_by_mate(index, r2.0, b, &a, cfg);
        if let (Some(a), Some(b)) = (m1, m2)
            && !is_concordant_pair(&a, &b, cfg)
        {
            resolve_discordant_mates(index, (r1, r2), (&mut m1, &mut m2), &(a, b), cfg);
        }
    }
    (m1, m2)
}

/// Look for a mate without a placement next to the other one. It was found only there, so it has as
/// many loci as its anchor, whose final form is `anchor.1`.
fn rescue_missing_mate(
    index: &VariantSplicedIndex,
    anchor: (&MateAlignment, Option<MateAlignment>),
    read: MateRead<'_>,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let mut m = rescue_mate_near_anchor(index, anchor.0, read, cfg)?;
    if m.junc_cnt > 0 && m.sub_edits() > 0 {
        m = prune_paralog_novel_standalone(index, read.0, m, cfg).0?;
    }
    m.nh = m.nh.max(anchor.1.map_or(1, |a| a.nh));
    Some(m)
}

/// Choose between the placements `tr` of a read with the help of its uniquely placed `mate`; if none
/// of them is within a fragment's reach of it, look for another one there.
fn settle_by_mate(
    index: &VariantSplicedIndex,
    tr: &mut BestMateTracker,
    (read, mate): (MateRead<'_>, &MateAlignment),
    cfg: &AlignConfig,
) {
    let Some(chr) = index.chroms.get(usize::from(mate.chrom_id)) else {
        return;
    };
    if tr.decide_by_mate(chr, mate, cfg) {
        return;
    }
    if let Some(cur) = tr.best
        && let Some(m) = try_reanchor_mate(index, mate, read, &cur, cfg)
    {
        *tr = BestMateTracker::default();
        tr.best = Some(m);
    }
}

fn try_reanchor_mate(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_read: MateRead<'_>,
    cur: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    rescue_mate_near_anchor(index, anchor, mate_read, cfg)
        .filter(|m| cmp_mate_quality(m, cur).is_le() && is_concordant_pair(anchor, m, cfg))
}

fn resolve_discordant_mates(
    index: &VariantSplicedIndex,
    (r1, r2): (MateRead<'_>, MateRead<'_>),
    (m1_out, m2_out): (&mut Option<MateAlignment>, &mut Option<MateAlignment>),
    (a, b): &(MateAlignment, MateAlignment),
    cfg: &AlignConfig,
) {
    // Only a concordant placement may replace a mate that already aligns elsewhere: the rescue also
    // searches the wrong side of its anchor, where a diverged copy is no better evidence.
    let near = |anchor: &MateAlignment, orig: &MateAlignment, read| {
        let chr = index.chroms.get(usize::from(anchor.chrom_id))?;
        rescue_mate_near_anchor(index, anchor, read, cfg)
            .filter(|m| is_concordant_pair(anchor, m, cfg))
            .filter(|m| {
                m.edit_distance <= orig.edit_distance
                    || (all_junctions_known(chr, anchor) && all_junctions_known(chr, m))
            })
            .map(|m| {
                // If the read already aligns strictly better elsewhere (e.g. a fusion partner),
                // mark the moved copy multi-mapped so paralog mismatches do not call 1/1 PASS SNVs.
                let nh = if m.edit_distance > orig.edit_distance {
                    m.nh.max(anchor.nh).saturating_add(orig.nh.max(1))
                } else {
                    m.nh.max(anchor.nh)
                };
                MateAlignment { nh, ..m }
            })
    };
    let (r2_near_a, r1_near_b) = (near(a, b, r2), near(b, a, r1));
    let (ea, eb) = (u16::from(a.edit_distance), u16::from(b.edit_distance));
    // Both sides count both mates: the errors of the read that stays do not weigh against the pair.
    let single_cost = ea + eb + DISCORDANT_PAIR_PENALTY;
    let cost_a = r2_near_a.map_or(u16::MAX, |m| ea + u16::from(m.edit_distance));
    let cost_b = r1_near_b.map_or(u16::MAX, |m| u16::from(m.edit_distance) + eb);
    if r2_near_a.is_some() && cost_a <= cost_b && cost_a <= single_cost {
        *m2_out = r2_near_a;
    } else if r1_near_b.is_some() && cost_b < cost_a && cost_b <= single_cost {
        *m1_out = r1_near_b;
    }
}

#[inline]
pub(super) fn is_concordant_pair(a: &MateAlignment, b: &MateAlignment, cfg: &AlignConfig) -> bool {
    a.is_proper_pair_with_max(b, cfg.max_intron_len as usize)
}

pub(super) type SeedHits<'a> = (&'a [(u8, u16, u32)], &'a [(u32, i32, u16)]);
pub(super) type ParalogJunc = (u8, u32, u32);

/// Reject or trim a mate carrying an unannotated junction whose mismatched outer exon aligns
/// strictly better to another locus in the read's seed hits (fusion cis-spliced into a paralog, `#407`).
/// Also returns the rejected `(chrom_id, donor, acceptor)` key when a paralog junction was pruned.
pub(super) fn prune_paralog_novel_junction(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    hits: SeedHits<'_>,
    cand: MateAlignment,
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<ParalogJunc>) {
    if cand.junc_cnt == 0 || cand.sub_edits() == 0 || cand.span_cnt < 2 {
        return (Some(cand), None);
    }
    let Some(chr) = index.chroms.get(usize::from(cand.chrom_id)) else {
        return (Some(cand), None);
    };
    let (n_s, n_j) = (usize::from(cand.span_cnt), usize::from(cand.junc_cnt));
    let (r_s, r_e) = (usize::from(cand.r_start), usize::from(cand.r_end));
    let (inds, n_ind) = cand.indels_u16();
    for drop_first in [false, true] {
        let (sp, j) = if drop_first {
            (cand.spans[0], cand.junctions[0])
        } else {
            (cand.spans[n_s - 1], cand.junctions[n_j - 1])
        };
        let len = (sp.end - sp.start) as usize;
        if is_annotated_junc(chr, &j) || len < SYNCMER_K || r_s + len > r_e {
            continue;
        }
        let (lo, hi, g_ref, r_ref) = if drop_first {
            (r_s, r_s + len, sp.start, r_s)
        } else {
            (r_e - len, r_e, sp.end, r_e)
        };
        let has_ind = inds[..n_ind]
            .iter()
            .any(|&(p, _)| usize::from(p) >= lo && usize::from(p) < hi);
        if !has_ind
            && let Ok(r_i) = i64::try_from(r_ref)
            && side_beaten_elsewhere(
                index,
                read,
                hits,
                (cand.chrom_id, i64::from(g_ref) - r_i),
                (lo, hi),
            )
        {
            let trimmed = trim_outer_span(chr, read, &cand, drop_first, cfg);
            return (trimmed, Some((cand.chrom_id, j.donor_pos, j.acceptor_pos)));
        }
    }
    (Some(cand), None)
}

fn is_annotated_junc(chr: &IndexedChrom, j: &CandidateJunction) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < j.donor_pos);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == j.donor_pos)
        .any(|s| s.1 == j.acceptor_pos)
}

fn side_beaten_elsewhere(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    (g_hits, v_hits): SeedHits<'_>,
    (cid_here, diag_here): (u8, i64),
    (lo, hi): (usize, usize),
) -> bool {
    let Some(chr) = index.chroms.get(usize::from(cid_here)) else {
        return false;
    };
    let ed_here = count_range_ones(&compute_genomic_diff_words(chr, read, diag_here).0, lo, hi);
    if ed_here == 0 {
        return false;
    }
    let (mut seen_g, mut n_g) = ([(0u8, 0i64); 8], 0usize);
    for &(cid, rp, gp) in g_hits {
        let rpu = usize::from(rp);
        let d = i64::from(gp) - i64::from(rp);
        if rpu < lo
            || rpu + SYNCMER_K > hi
            || (cid == cid_here && d.abs_diff(diag_here) <= 16)
            || seen_g[..n_g].contains(&(cid, d))
        {
            continue;
        }
        if n_g == seen_g.len() {
            break;
        }
        (seen_g[n_g], n_g) = ((cid, d), n_g + 1);
        if let Some(other) = index.chroms.get(usize::from(cid))
            && count_range_ones(&compute_genomic_diff_words(other, read, d).0, lo, hi) < ed_here
        {
            return true;
        }
    }
    let (mut seen_v, mut n_v) = ([(0u32, 0i32); 4], 0usize);
    for &(wid, diag, rp) in v_hits {
        let rpu = usize::from(rp);
        if rpu < lo || rpu + SYNCMER_K > hi || seen_v[..n_v].contains(&(wid, diag)) {
            continue;
        }
        if let Some(win) = index.virtual_windows.get(wid as usize)
            && win.chrom_id != cid_here
        {
            if n_v == seen_v.len() {
                break;
            }
            (seen_v[n_v], n_v) = ((wid, diag), n_v + 1);
            let ew = compute_template_diff_words(&win.template, read, diag).0;
            if count_range_ones(&ew, lo, hi) < ed_here {
                return true;
            }
        }
    }
    false
}

fn trim_outer_span(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    cand: &MateAlignment,
    drop_first: bool,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if cand.span_cnt != 2 || cand.indel_delta != 0 {
        return None;
    }
    let sp = cand.spans[usize::from(drop_first)];
    let len = (sp.end - sp.start) as usize;
    let (nr_s, nr_e) = if drop_first {
        let re = usize::from(cand.r_end);
        (re.checked_sub(len)?, re)
    } else {
        let rs = usize::from(cand.r_start);
        (rs, rs + len)
    };
    let non_lq = count_range_ones(&read.hq_mask, 0, usize::from(read.len));
    if len < 28 || len * 2 < non_lq {
        return None;
    }
    let diag = i64::from(sp.start) - i64::try_from(nr_s).ok()?;
    let (ew, aw) = compute_genomic_diff_words(chr, read, diag);
    let ed = count_range_ones(&ew, nr_s, nr_e);
    if ed * 8 > len {
        return None;
    }
    let (ed_u8, alt_u8) = (
        u8::try_from(ed).unwrap_or(u8::MAX),
        u8::try_from(count_range_ones(&aw, nr_s, nr_e)).unwrap_or(0),
    );
    let (score, clip) = score_with_softclip(read, nr_s, nr_e, ed_u8);
    if score > cfg.max_edits_for_len(read.len) {
        return None;
    }
    Some(MateAlignment::single_span(
        (cand.chrom_id, cand.is_rc, cand.tier),
        (score, ed_u8, alt_u8, clip),
        (u16::try_from(nr_s).ok()?, u16::try_from(nr_e).ok()?),
        sp,
    ))
}

/// Re-probe seed hits for a rescued missing mate carrying an unannotated mismatched junction.
fn prune_paralog_novel_standalone(
    index: &VariantSplicedIndex,
    raw_read: &PackedRead2Bit,
    cand: MateAlignment,
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<ParalogJunc>) {
    let Some(chr) = index.chroms.get(usize::from(cand.chrom_id)) else {
        return (Some(cand), None);
    };
    if cand
        .junctions_slice()
        .iter()
        .all(|j| is_annotated_junc(chr, j))
    {
        return (Some(cand), None);
    }
    let oriented = if cand.is_rc {
        raw_read.revcomp()
    } else {
        *raw_read
    };
    let mut scratch = super::AlignScratch::default();
    super::seed_hits::collect_seed_hits(index, &oriented, &mut scratch);
    prune_paralog_novel_junction(
        index,
        &oriented,
        (&scratch.g_hits, &scratch.v_hits),
        cand,
        cfg,
    )
}

/// Trim any short-overhang mate in a chunk that still uses an unannotated junction proven to be a
/// paralog cis-splice by `>= 2` longer-overhang reads in the same chunk (`#407`).
pub(super) fn trim_chunk_paralog_juncs(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    mates: &mut [(Option<MateAlignment>, Option<MateAlignment>)],
    rejected: &[ParalogJunc],
    cfg: &AlignConfig,
) {
    let mut counts: FxHashMap<ParalogJunc, u32> = FxHashMap::default();
    for &k in rejected {
        *counts.entry(k).or_insert(0) += 1;
    }
    let bad: FxHashSet<ParalogJunc> = counts
        .into_iter()
        .filter(|&(_, c)| c >= 2)
        .map(|(k, _)| k)
        .collect();
    if bad.is_empty() {
        return;
    }
    for ((r1, r2), (m1, m2)) in pairs.iter().zip(mates.iter_mut()) {
        let mut changed = false;
        for (raw, slot) in [(r1, &mut *m1), (r2, &mut *m2)] {
            if let Some(m) = *slot
                && m.junc_cnt > 0
                && let Some(chr) = index.chroms.get(usize::from(m.chrom_id))
            {
                let (n_j, cid) = (usize::from(m.junc_cnt), m.chrom_id);
                let j_last = m.junctions[n_j - 1];
                let j_first = m.junctions[0];
                let drop_last = bad.contains(&(cid, j_last.donor_pos, j_last.acceptor_pos));
                let drop_first =
                    !drop_last && bad.contains(&(cid, j_first.donor_pos, j_first.acceptor_pos));
                if drop_last || drop_first {
                    let rd = if m.is_rc { raw.revcomp() } else { *raw };
                    *slot = trim_outer_span(chr, &rd, &m, drop_first, cfg);
                    crate::aligner_denovo::finish_mate(index, raw, slot);
                    changed = true;
                }
            }
        }
        if changed && let (Some(a), Some(b)) = (m1, m2) {
            a.mark_pair(b, cfg.max_intron_len);
        }
    }
}

/// For a discordant pair, trim a mismatched unannotated outer exon on `cand` if it matches near
/// its partner `other` with strictly fewer edits (catches `12..37 bp` fusion overhangs without syncmers).
fn prune_novel_beaten_by_mate(
    index: &VariantSplicedIndex,
    raw_read: &PackedRead2Bit,
    cand: MateAlignment,
    other: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if cand.junc_cnt == 0 || cand.sub_edits() == 0 || cand.span_cnt < 2 {
        return Some(cand);
    }
    let chr = index.chroms.get(usize::from(cand.chrom_id))?;
    let o_chr = index.chroms.get(usize::from(other.chrom_id))?;
    let (n_s, n_j) = (usize::from(cand.span_cnt), usize::from(cand.junc_cnt));
    let (first_novel, last_novel) = (
        !is_annotated_junc(chr, &cand.junctions[0]),
        !is_annotated_junc(chr, &cand.junctions[n_j - 1]),
    );
    if !first_novel && !last_novel {
        return Some(cand);
    }
    let oriented = if cand.is_rc {
        raw_read.revcomp()
    } else {
        *raw_read
    };
    let (r_s, r_e) = (usize::from(cand.r_start), usize::from(cand.r_end));
    let (first, last) = (cand.spans[0], cand.spans[n_s - 1]);
    let (len0, len_l) = (
        (first.end - first.start) as usize,
        (last.end - last.start) as usize,
    );
    let win = (
        (other.start_pos().saturating_sub(MATE_RESCUE_WINDOW) as usize).min(o_chr.ref_seq.len()),
        (other.end_pos().saturating_add(MATE_RESCUE_WINDOW) as usize).min(o_chr.ref_seq.len()),
    );
    if last_novel
        && len_l >= 10
        && r_e >= r_s + len_l
        && let Ok(re_i) = i64::try_from(r_e)
        && side_beaten_in_window(
            (chr, o_chr),
            &oriented,
            (i64::from(last.end) - re_i, cand.chrom_id == other.chrom_id),
            (r_e - len_l, r_e),
            win,
        )
    {
        return trim_outer_span(chr, &oriented, &cand, false, cfg);
    }
    if first_novel
        && len0 >= 10
        && r_s + len0 <= r_e
        && let Ok(rs_i) = i64::try_from(r_s)
        && side_beaten_in_window(
            (chr, o_chr),
            &oriented,
            (
                i64::from(first.start) - rs_i,
                cand.chrom_id == other.chrom_id,
            ),
            (r_s, r_s + len0),
            win,
        )
    {
        return trim_outer_span(chr, &oriented, &cand, true, cfg);
    }
    Some(cand)
}

fn side_beaten_in_window(
    (chr, o_chr): (&IndexedChrom, &IndexedChrom),
    read: &PackedRead2Bit,
    (diag_here, same_chr): (i64, bool),
    (lo, hi): (usize, usize),
    win: (usize, usize),
) -> bool {
    let ed_here = count_range_ones(&compute_genomic_diff_words(chr, read, diag_here).0, lo, hi);
    if ed_here == 0 || hi < lo + 10 {
        return false;
    }
    let probes = [lo, (lo + hi - 10) >> 1, hi - 10];
    let mut hits = [0usize; 4];
    for rp in probes {
        if !is_informative_kmer(read, rp, 10) {
            continue;
        }
        let pat = build_kmer_pattern(read, rp, 10);
        let n = scan_bitplane_pattern(&o_chr.blocks, win, &pat, &mut hits);
        let Ok(rp_i) = i64::try_from(rp) else {
            continue;
        };
        for &gh in &hits[..n] {
            let Ok(g_i) = i64::try_from(gh) else { continue };
            let d = g_i - rp_i;
            if same_chr && d.abs_diff(diag_here) <= 16 {
                continue;
            }
            if count_range_ones(&compute_genomic_diff_words(o_chr, read, d).0, lo, hi) < ed_here {
                return true;
            }
        }
    }
    false
}
