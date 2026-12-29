//! Joint placement of the two mates of a fragment.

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
    for (raw, slot) in [(r1.0, &mut m1), (r2.0, &mut m2)] {
        if let Some(m) = *slot
            && m.junc_cnt > 0
            && m.sub_edits() > 0
            && m.nh <= 1
        {
            *slot = prune_paralog_novel_standalone(index, raw, m, cfg);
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
        m = prune_paralog_novel_standalone(index, read.0, m, cfg)?;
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
            .filter(|m| m.edit_distance <= orig.edit_distance || all_junctions_known(chr, m))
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

/// Guard a mate carrying an unannotated junction whose mismatched outer exon aligns strictly
/// better to another locus in the read's seed hits (`#407`):
/// - Margin `>= 2` edits: trim/reject the diverged paralog outer exon.
/// - Margin `== 1` edit: keep the alignment (so a single SNP/error never drops a genuine novel
///   junction), but mark `nh >= 2` (`MAPQ <= 3`) so paralog mismatches never call `PASS` SNVs or
///   get learned as unique novel junctions.
pub(super) fn prune_paralog_novel_junction(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    hits: SeedHits<'_>,
    mut cand: MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if cand.junc_cnt == 0 || cand.sub_edits() == 0 || cand.span_cnt < 2 {
        return Some(cand);
    }
    let chr = index.chroms.get(usize::from(cand.chrom_id))?;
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
        if !has_ind && let Ok(r_i) = i64::try_from(r_ref) {
            let margin = side_beaten_margin(
                index,
                read,
                hits,
                (cand.chrom_id, i64::from(g_ref) - r_i),
                (lo, hi),
            );
            if margin >= 2 {
                return trim_outer_span(chr, read, &cand, drop_first, cfg);
            }
            if margin == 1 {
                cand.nh = cand.nh.max(2);
            }
        }
    }
    Some(cand)
}

fn is_annotated_junc(chr: &IndexedChrom, j: &CandidateJunction) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < j.donor_pos);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == j.donor_pos)
        .any(|s| s.1 == j.acceptor_pos)
}

/// Largest edit advantage `ed_here - ed_other` (clamped at 2) of another locus in `hits` on `[lo, hi)`.
fn side_beaten_margin(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    (g_hits, v_hits): SeedHits<'_>,
    (cid_here, diag_here): (u8, i64),
    (lo, hi): (usize, usize),
) -> usize {
    let Some(chr) = index.chroms.get(usize::from(cid_here)) else {
        return 0;
    };
    let ed_here = count_range_ones(&compute_genomic_diff_words(chr, read, diag_here).0, lo, hi);
    if ed_here == 0 {
        return 0;
    }
    let mut best = 0usize;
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
        if let Some(other) = index.chroms.get(usize::from(cid)) {
            let ed = count_range_ones(&compute_genomic_diff_words(other, read, d).0, lo, hi);
            best = best.max(ed_here.saturating_sub(ed));
            if best >= 2 {
                return 2;
            }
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
            best = best.max(ed_here.saturating_sub(count_range_ones(&ew, lo, hi)));
            if best >= 2 {
                return 2;
            }
        }
    }
    best
}

fn score_kept_spans(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    kept: &[crate::splicing::AlignedSpan],
    nr_s: usize,
) -> Option<(usize, usize, usize)> {
    let (mut rp, mut ed, mut alt) = (nr_s, 0usize, 0usize);
    for sp in kept {
        let sp_len = (sp.end - sp.start) as usize;
        let diag = i64::from(sp.start) - i64::try_from(rp).ok()?;
        let (ew, aw) = compute_genomic_diff_words(chr, read, diag);
        ed += count_range_ones(&ew, rp, rp + sp_len);
        alt += count_range_ones(&aw, rp, rp + sp_len);
        rp += sp_len;
    }
    Some((rp, ed, alt))
}

fn trim_outer_span(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    cand: &MateAlignment,
    drop_first: bool,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (s_cnt, j_cnt) = (usize::from(cand.span_cnt), usize::from(cand.junc_cnt));
    if s_cnt < 2 || j_cnt + 1 != s_cnt || cand.indel_delta != 0 {
        return None;
    }
    let (s_lo, s_hi) = if drop_first {
        (1, s_cnt)
    } else {
        (0, s_cnt - 1)
    };
    let (kept, kept_j) = (&cand.spans[s_lo..s_hi], &cand.junctions[s_lo..s_hi - 1]);
    let drop_sp = cand.spans[if drop_first { 0 } else { s_cnt - 1 }];
    let drop_len = (drop_sp.end - drop_sp.start) as usize;
    let (rs, re) = (usize::from(cand.r_start), usize::from(cand.r_end));
    let (nr_s, nr_e) = if drop_first {
        (rs + drop_len, re)
    } else {
        (rs, re.checked_sub(drop_len)?)
    };
    let len = nr_e.checked_sub(nr_s)?;
    if len < 28 || len * 2 < count_range_ones(&read.hq_mask, 0, usize::from(read.len)) {
        return None;
    }
    let (rp, ed, alt) = score_kept_spans(chr, read, kept, nr_s)?;
    if rp != nr_e || ed * 8 > len {
        return None;
    }
    let junc_pen = kept_j.iter().fold(0u8, |p, j| {
        p.saturating_add(u8::from(!is_annotated_junc(chr, j)) * 2)
    });
    let (ed_u8, alt_u8) = (
        u8::try_from(ed).unwrap_or(u8::MAX),
        u8::try_from(alt).unwrap_or(0),
    );
    let (score, clip) = score_with_softclip(read, nr_s, nr_e, ed_u8.saturating_add(junc_pen));
    if score > cfg.max_edits_for_len(read.len) {
        return None;
    }
    let mut trimmed = MateAlignment {
        edit_distance: score,
        core_edits: ed_u8,
        alt_matches: alt_u8,
        soft_clipped: u16::from(clip),
        r_start: u16::try_from(nr_s).ok()?,
        r_end: u16::try_from(nr_e).ok()?,
        nh: cand.nh.max(1),
        span_cnt: u8::try_from(kept.len()).ok()?,
        spans: MateAlignment::empty_spans(),
        junc_cnt: u8::try_from(kept_j.len()).ok()?,
        junctions: MateAlignment::empty_juncs(),
        ..*cand
    };
    trimmed.spans[..kept.len()].copy_from_slice(kept);
    trimmed.junctions[..kept_j.len()].copy_from_slice(kept_j);
    Some(trimmed)
}

/// Re-probe seed hits for a rescued missing mate carrying an unannotated mismatched junction.
fn prune_paralog_novel_standalone(
    index: &VariantSplicedIndex,
    raw_read: &PackedRead2Bit,
    cand: MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let chr = index.chroms.get(usize::from(cand.chrom_id))?;
    if cand
        .junctions_slice()
        .iter()
        .all(|j| is_annotated_junc(chr, j))
    {
        return Some(cand);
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

/// For a discordant pair, trim a mismatched unannotated outer exon on `cand` if it matches near
/// its partner `other` with strictly fewer edits (handles both same- and opposite-strand fusions).
fn prune_novel_beaten_by_mate(
    index: &VariantSplicedIndex,
    raw_read: &PackedRead2Bit,
    cand: MateAlignment,
    other: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (n_s, n_j) = (usize::from(cand.span_cnt), usize::from(cand.junc_cnt));
    if n_j == 0 || cand.sub_edits() == 0 || n_s < 2 || n_j + 1 != n_s || cand.indel_delta != 0 {
        return Some(cand);
    }
    let chr = index.chroms.get(usize::from(cand.chrom_id))?;
    let o_chr = index.chroms.get(usize::from(other.chrom_id))?;
    let oriented = if cand.is_rc {
        raw_read.revcomp()
    } else {
        *raw_read
    };
    let flip = cand.is_rc == other.is_rc;
    let probe_read = if flip { oriented.revcomp() } else { oriented };
    let (r_s, r_e) = (usize::from(cand.r_start), usize::from(cand.r_end));
    let win = (
        (other.start_pos().saturating_sub(MATE_RESCUE_WINDOW) as usize).min(o_chr.ref_seq.len()),
        (other.end_pos().saturating_add(MATE_RESCUE_WINDOW) as usize).min(o_chr.ref_seq.len()),
    );
    for drop_first in [false, true] {
        let (sp, j) = if drop_first {
            (cand.spans[0], cand.junctions[0])
        } else {
            (cand.spans[n_s - 1], cand.junctions[n_j - 1])
        };
        let len = (sp.end - sp.start) as usize;
        if is_annotated_junc(chr, &j) || len < 10 || r_s + len > r_e {
            continue;
        }
        let (lo, hi, g_ref, r_ref) = if drop_first {
            (r_s, r_s + len, sp.start, r_s)
        } else {
            (r_e - len, r_e, sp.end, r_e)
        };
        if let Ok(r_i) = i64::try_from(r_ref)
            && side_beaten_in_window(
                (chr, o_chr),
                (&oriented, &probe_read, flip),
                (i64::from(g_ref) - r_i, cand.chrom_id == other.chrom_id),
                (lo, hi),
                win,
            )
        {
            return trim_outer_span(chr, &oriented, &cand, drop_first, cfg);
        }
    }
    Some(cand)
}

fn side_beaten_in_window(
    (chr, o_chr): (&IndexedChrom, &IndexedChrom),
    (read, probe_read, flip): (&PackedRead2Bit, &PackedRead2Bit, bool),
    (diag_here, same_chr): (i64, bool),
    (lo, hi): (usize, usize),
    win: (usize, usize),
) -> bool {
    let ed_here = count_range_ones(&compute_genomic_diff_words(chr, read, diag_here).0, lo, hi);
    if ed_here == 0 || hi < lo + 10 {
        return false;
    }
    let m = usize::from(probe_read.len);
    let (p_lo, p_hi) = if flip { (m - hi, m - lo) } else { (lo, hi) };
    let probes = [p_lo, (p_lo + p_hi - 10) >> 1, p_hi - 10];
    let mut hits = [0usize; 4];
    for rp in probes {
        if !is_informative_kmer(probe_read, rp, 10) {
            continue;
        }
        let pat = build_kmer_pattern(probe_read, rp, 10);
        let n = scan_bitplane_pattern(&o_chr.blocks, win, &pat, &mut hits);
        let Ok(rp_i) = i64::try_from(rp) else {
            continue;
        };
        for &gh in &hits[..n] {
            let Ok(g_i) = i64::try_from(gh) else { continue };
            let d = g_i - rp_i;
            if same_chr && !flip && d.abs_diff(diag_here) <= 16 {
                continue;
            }
            let ew = compute_genomic_diff_words(o_chr, probe_read, d).0;
            if count_range_ones(&ew, p_lo, p_hi) < ed_here {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};
    use crate::realign::RealignTier;
    use crate::splicing::{AlignedSpan, SpliceStrand};

    #[test]
    fn trim_outer_span_preserves_inner_annotated_junction_on_three_span_mate() {
        let seq: Vec<u8> = (0..1_200).map(|i| b"ACGT"[(i * 7 + 3) & 3]).collect();
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 140), (300, 340)],
        };
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: seq.clone(),
            }],
            &[],
            &[tx],
        );
        let chr = &idx.chroms[0];
        let read_seq = [&seq[100..140], &seq[300..340], &seq[900..930]].concat();
        let read = PackedRead2Bit::from_ascii(&read_seq, &vec![b'I'; read_seq.len()]);
        let mut mate = MateAlignment::single_span(
            (0, false, RealignTier::Tier0HammingVcf),
            (4, 2, 0, 0),
            (0, 110),
            AlignedSpan::new(100, 140, 40),
        );
        mate.spans[1] = AlignedSpan::new(300, 340, 40);
        mate.spans[2] = AlignedSpan::new(900, 930, 30);
        mate.span_cnt = 3;
        mate.junctions[0] = CandidateJunction::new(140, 300, 40, 40, SpliceStrand::Forward);
        mate.junctions[1] = CandidateJunction::new(340, 900, 40, 30, SpliceStrand::Forward);
        mate.junc_cnt = 2;

        let trimmed = trim_outer_span(chr, &read, &mate, false, &AlignConfig::default())
            .expect("3-span outer trim keeps inner 2-span annotated alignment");
        assert_eq!(
            (
                trimmed.span_cnt,
                trimmed.junc_cnt,
                trimmed.r_start,
                trimmed.r_end
            ),
            (2, 1, 0, 80)
        );
        assert_eq!(
            (
                trimmed.junctions[0].donor_pos,
                trimmed.junctions[0].acceptor_pos
            ),
            (140, 300)
        );
    }
}
