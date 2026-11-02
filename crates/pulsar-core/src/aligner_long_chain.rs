//! Collinear anchor chaining DP, GTF intron snapping, and indel-tolerant X-drop extension for long reads.

use crate::aligner::IndexedChrom;
use crate::aligner_exec::AlignConfig;
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

const MIN_INTRON_BP: u32 = 50;
const DP_LOOKBACK: usize = 64;
const XDROP_EXT_CUTOFF: i32 = 18;

#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct LongAnchor {
    pub(crate) r_pos: u32,
    pub(crate) g_pos: u32,
    pub(crate) is_vwin: bool,
}

#[derive(Debug, Copy, Clone)]
pub(crate) struct ExonCluster {
    pub(crate) r_start: u32,
    pub(crate) r_end: u32,
    pub(crate) g_start: u32,
    pub(crate) g_end: u32,
}

pub(crate) fn chain_locus_anchors(
    chr: &IndexedChrom,
    oriented_seq: &[u8],
    anchors: &[LongAnchor],
    cfg: &AlignConfig,
) -> Option<(Vec<AlignedSpan>, Vec<CandidateJunction>, i32)> {
    let (chain, chain_score) = dp_collinear_chain(chr, anchors, cfg)?;
    let mut clusters = group_into_exon_clusters(&chain, oriented_seq.len(), chr.ref_seq.len());
    if clusters.is_empty() {
        return None;
    }
    rescue_5p_terminal_splice(chr, oriented_seq, &mut clusters);
    rescue_3p_terminal_splice(chr, oriented_seq, &mut clusters);
    extend_5p_exon_end(chr, oriented_seq, &mut clusters[0]);
    if let Some(last) = clusters.last_mut() {
        extend_3p_exon_end(chr, oriented_seq, last);
    }
    let (spans, junctions) = resolve_exon_chain_junctions(chr, oriented_seq, &clusters);
    (!spans.is_empty()).then_some((spans, junctions, chain_score))
}

fn dp_collinear_chain(
    chr: &IndexedChrom,
    anchors: &[LongAnchor],
    cfg: &AlignConfig,
) -> Option<(Vec<LongAnchor>, i32)> {
    let n = anchors.len();
    if n == 0 {
        return None;
    }
    let mut dp = vec![0i32; n];
    let mut prev = vec![usize::MAX; n];
    let mut best_idx = 0usize;

    for i in 0..n {
        let base_w = if anchors[i].is_vwin { 24 } else { 21 };
        dp[i] = base_w;
        let lo = i.saturating_sub(DP_LOOKBACK);
        for j in lo..i {
            if let Some(delta) = score_anchor_transition(chr, anchors[j], anchors[i], cfg) {
                let cand = dp[j] + delta;
                if cand > dp[i] {
                    dp[i] = cand;
                    prev[i] = j;
                }
            }
        }
        if dp[i] > dp[best_idx] {
            best_idx = i;
        }
    }
    if dp[best_idx] < 21 {
        return None;
    }
    let mut chain = Vec::new();
    let mut cur = best_idx;
    while cur < n {
        chain.push(anchors[cur]);
        cur = prev[cur];
    }
    chain.reverse();
    Some((chain, dp[best_idx]))
}

fn score_anchor_transition(
    chr: &IndexedChrom,
    prev: LongAnchor,
    next: LongAnchor,
    cfg: &AlignConfig,
) -> Option<i32> {
    if next.r_pos <= prev.r_pos || next.g_pos <= prev.g_pos {
        return None;
    }
    let dr = next.r_pos - prev.r_pos;
    let dg = next.g_pos - prev.g_pos;
    let diag_diff = dg.abs_diff(dr);
    let bonus = if next.is_vwin { 3 } else { 0 };

    if dr <= 2_500 && dg < dr + 45 && diag_diff <= 20 + (dr >> 3) {
        let step_w = i32::try_from(dr.min(21)).unwrap_or(21) + bonus;
        let pen = i32::try_from(diag_diff).unwrap_or(100) * 2 + i32::try_from(dr >> 7).unwrap_or(0);
        return Some(step_w - pen);
    }
    if dr <= 1_800 && dg >= dr + MIN_INTRON_BP && dg - dr <= cfg.max_intron_len {
        let intron_est = dg - dr;
        let pen = if has_gtf_intron_near(&chr.annotated_donors, prev.g_pos, dr, intron_est) {
            2
        } else {
            10 + (i32::try_from(intron_est.ilog2()).unwrap_or(12) >> 2)
        };
        return Some(21 + bonus - pen);
    }
    None
}

fn has_gtf_intron_near(
    donors: &[(u32, u32, SpliceStrand)],
    g_prev: u32,
    dr: u32,
    intron_est: u32,
) -> bool {
    let lo_d = g_prev;
    let hi_d = g_prev.saturating_add(dr + 48);
    let idx = donors.partition_point(|&(d, _, _)| d < lo_d);
    let tol = 32 + (dr >> 2);
    for &(d, a, _) in &donors[idx..] {
        if d > hi_d {
            break;
        }
        let len = a.saturating_sub(d);
        if len.abs_diff(intron_est) <= tol {
            return true;
        }
    }
    false
}

fn group_into_exon_clusters(
    chain: &[LongAnchor],
    read_len: usize,
    chr_len: usize,
) -> Vec<ExonCluster> {
    let r_lim = u32::try_from(read_len).unwrap_or(u32::MAX);
    let g_lim = u32::try_from(chr_len).unwrap_or(u32::MAX);
    let mut out: Vec<ExonCluster> = Vec::new();
    for &a in chain {
        let r_stop = (a.r_pos + 21).min(r_lim);
        let g_stop = (a.g_pos + 21).min(g_lim);
        if let Some(last) = out.last_mut() {
            let prev_r = last.r_end.saturating_sub(21);
            let prev_g = last.g_end.saturating_sub(21);
            let dr = a.r_pos.saturating_sub(prev_r);
            let dg = a.g_pos.saturating_sub(prev_g);
            if dg < dr + 45 && dr < dg + 45 {
                last.r_end = r_stop;
                last.g_end = g_stop;
                continue;
            }
        }
        out.push(ExonCluster {
            r_start: a.r_pos,
            r_end: r_stop,
            g_start: a.g_pos,
            g_end: g_stop,
        });
    }
    prune_spurious_terminal_clusters(chain, &mut out);
    out
}

fn prune_spurious_terminal_clusters(chain: &[LongAnchor], clusters: &mut Vec<ExonCluster>) {
    if let [.., prev, last] = clusters.as_slice()
        && !chain.last().is_some_and(|a| a.is_vwin)
        && last.r_end.saturating_sub(last.r_start) <= 21
        && last.g_start.saturating_sub(prev.g_end) > 12_000
    {
        clusters.pop();
    }
    if let [first, next, ..] = clusters.as_slice()
        && !chain.first().is_some_and(|a| a.is_vwin)
        && first.r_end.saturating_sub(first.r_start) <= 21
        && next.g_start.saturating_sub(first.g_end) > 12_000
    {
        clusters.remove(0);
    }
}

fn rescue_5p_terminal_splice(chr: &IndexedChrom, seq: &[u8], clusters: &mut Vec<ExonCluster>) {
    let first = clusters[0];
    if first.r_start < 8 {
        return;
    }
    let (lo_a, hi_a) = (
        first.g_start.saturating_sub(first.r_start + 12),
        first.g_start + 12,
    );
    let idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < lo_a);
    let mut best: Option<(u32, u32, u32, usize)> = None;
    for &(a, d, _) in &chr.annotated_acceptors[idx..] {
        if a > hi_a {
            break;
        }
        let r_junc = u32::try_from(
            (i64::from(first.r_start) + i64::from(a) - i64::from(first.g_start)).max(0),
        )
        .unwrap_or(0);
        let check_len = (r_junc as usize).min(36).min(d as usize);
        if !(6..=first.r_start + 8).contains(&r_junc)
            || (r_junc as usize) > seq.len()
            || check_len < 6
        {
            continue;
        }
        let score = best_shifted_matches(
            &seq[r_junc as usize - check_len..r_junc as usize],
            &chr.ref_seq,
            (d as usize) - check_len,
            4,
        );
        if score * 4 >= check_len * 3 && best.is_none_or(|b| score > b.3) {
            best = Some((d, a, r_junc, score));
        }
    }
    if let Some((d, a, r_junc, _)) = best {
        (clusters[0].g_start, clusters[0].r_start) = (a, r_junc);
        clusters.insert(
            0,
            ExonCluster {
                r_start: r_junc.saturating_sub(12),
                r_end: r_junc,
                g_start: d.saturating_sub(12),
                g_end: d,
            },
        );
    }
}

fn rescue_3p_terminal_splice(chr: &IndexedChrom, seq: &[u8], clusters: &mut Vec<ExonCluster>) {
    let Some(&last) = clusters.last() else {
        return;
    };
    let r_len = u32::try_from(seq.len()).unwrap_or(0);
    if r_len.saturating_sub(last.r_end) < 8 {
        return;
    }
    let (lo_d, hi_d) = (
        last.g_end.saturating_sub(12),
        last.g_end + r_len.saturating_sub(last.r_end) + 12,
    );
    let idx = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo_d);
    let mut best: Option<(u32, u32, u32, usize)> = None;
    for &(d, a, _) in &chr.annotated_donors[idx..] {
        if d > hi_d {
            break;
        }
        let r_junc =
            u32::try_from((i64::from(last.r_end) + i64::from(d) - i64::from(last.g_end)).max(0))
                .unwrap_or(0);
        let tail = r_len.saturating_sub(r_junc);
        let check_len = (tail as usize)
            .min(36)
            .min(chr.ref_seq.len().saturating_sub(a as usize));
        if tail < 6 || (r_junc as usize) >= seq.len() || check_len < 6 {
            continue;
        }
        let score = best_shifted_matches(
            &seq[r_junc as usize..r_junc as usize + check_len],
            &chr.ref_seq,
            a as usize,
            4,
        );
        if score * 4 >= check_len * 3 && best.is_none_or(|b| score > b.3) {
            best = Some((d, a, r_junc, score));
        }
    }
    if let Some((d, a, r_junc, _)) = best
        && let Some(last_mut) = clusters.last_mut()
    {
        (last_mut.g_end, last_mut.r_end) = (d, r_junc);
        let g_lim = u32::try_from(chr.ref_seq.len()).unwrap_or(a);
        clusters.push(ExonCluster {
            r_start: r_junc,
            r_end: (r_junc + 12).min(r_len),
            g_start: a,
            g_end: (a + 12).min(g_lim),
        });
    }
}

fn best_shifted_matches(
    read_seg: &[u8],
    ref_seq: &[u8],
    ref_start: usize,
    max_shift: isize,
) -> usize {
    (-max_shift..=max_shift)
        .filter_map(|sh| ref_start.checked_add_signed(sh))
        .filter(|&rs| rs + read_seg.len() <= ref_seq.len())
        .map(|rs| count_exact(read_seg, &ref_seq[rs..rs + read_seg.len()]))
        .max()
        .unwrap_or(0)
}

fn extend_5p_exon_end(chr: &IndexedChrom, seq: &[u8], first: &mut ExonCluster) {
    let (mut r, mut g) = (first.r_start as usize, first.g_start as usize);
    let (mut score, mut peak, mut best_r, mut best_g) = (0i32, 0i32, r, g);
    while r > 0 && g > 0 {
        let (dr, dg, dsc) = if seq[r - 1].eq_ignore_ascii_case(&chr.ref_seq[g - 1]) {
            (1, 1, 1)
        } else if let Some((hr, hg)) = find_left_indel_hop(seq, &chr.ref_seq, r - 1, g - 1) {
            (hr, hg, -1)
        } else {
            (1, 1, -2)
        };
        (r, g, score) = (r - dr, g - dg, score + dsc);
        if score >= peak {
            (peak, best_r, best_g) = (score, r, g);
        } else if peak - score >= XDROP_EXT_CUTOFF {
            break;
        }
    }
    first.r_start = u32::try_from(best_r).unwrap_or(first.r_start);
    first.g_start = u32::try_from(best_g).unwrap_or(first.g_start);
}

fn extend_3p_exon_end(chr: &IndexedChrom, seq: &[u8], last: &mut ExonCluster) {
    let (r_lim, g_lim) = (seq.len(), chr.ref_seq.len());
    let (mut r, mut g) = (
        (last.r_end as usize).min(r_lim),
        (last.g_end as usize).min(g_lim),
    );
    let (mut score, mut peak, mut best_r, mut best_g) = (0i32, 0i32, r, g);
    while r < r_lim && g < g_lim {
        let (dr, dg, dsc) = if seq[r].eq_ignore_ascii_case(&chr.ref_seq[g]) {
            (1, 1, 1)
        } else if let Some((hr, hg)) = find_right_indel_hop(seq, &chr.ref_seq, r, g) {
            (hr, hg, -1)
        } else {
            (1, 1, -2)
        };
        (r, g, score) = (r + dr, g + dg, score + dsc);
        if score >= peak {
            (peak, best_r, best_g) = (score, r, g);
        } else if peak - score >= XDROP_EXT_CUTOFF {
            break;
        }
    }
    last.r_end = u32::try_from(best_r).unwrap_or(last.r_end);
    last.g_end = u32::try_from(best_g).unwrap_or(last.g_end);
}

fn find_left_indel_hop(seq: &[u8], ref_seq: &[u8], r: usize, g: usize) -> Option<(usize, usize)> {
    (1..=4).find_map(|sh| {
        if g >= sh + 5 && r >= 5 && match_win6(seq, r - 5, ref_seq, g - sh - 5) {
            Some((1, 1 + sh))
        } else if r >= sh + 5 && g >= 5 && match_win6(seq, r - sh - 5, ref_seq, g - 5) {
            Some((1 + sh, 1))
        } else {
            None
        }
    })
}

fn find_right_indel_hop(seq: &[u8], ref_seq: &[u8], r: usize, g: usize) -> Option<(usize, usize)> {
    (1..=4).find_map(|sh| {
        if match_win6(seq, r, ref_seq, g + sh) {
            Some((1, 1 + sh))
        } else if match_win6(seq, r + sh, ref_seq, g) {
            Some((1 + sh, 1))
        } else {
            None
        }
    })
}

#[inline]
fn match_win6(seq: &[u8], r: usize, ref_seq: &[u8], g: usize) -> bool {
    seq.get(r..r + 6)
        .zip(ref_seq.get(g..g + 6))
        .is_some_and(|(a, b)| count_exact(a, b) >= 5)
}

#[inline]
fn count_exact(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|(x, y)| x.eq_ignore_ascii_case(y))
        .count()
}

fn resolve_exon_chain_junctions(
    chr: &IndexedChrom,
    seq: &[u8],
    clusters: &[ExonCluster],
) -> (Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let mut spans = Vec::with_capacity(clusters.len() + 2);
    let mut raw_juncs: Vec<(u32, u32, SpliceStrand)> = Vec::with_capacity(clusters.len());
    let mut cur_g_start = clusters[0].g_start;

    for pair in clusters.windows(2) {
        let (left, right) = (pair[0], pair[1]);
        let (r1, g1, r2, g2) = (left.r_end, left.g_end, right.r_start, right.g_start);
        if let Some((d1, a1, d2, a2, st)) = try_bridge_internal_gtf_exon(chr, (r1, g1), (r2, g2))
            && cur_g_start < d1
            && a1 < d2
        {
            push_span(&mut spans, cur_g_start, d1);
            raw_juncs.push((d1, a1, st));
            push_span(&mut spans, a1, d2);
            raw_juncs.push((d2, a2, st));
            cur_g_start = a2;
            continue;
        }
        let (d, a, st) = snap_or_refine_single_intron(chr, seq, (r1, g1), (r2, g2));
        if cur_g_start < d && d < a {
            push_span(&mut spans, cur_g_start, d);
            raw_juncs.push((d, a, st));
            cur_g_start = a;
        }
    }
    if let Some(last) = clusters.last()
        && cur_g_start < last.g_end
    {
        push_span(&mut spans, cur_g_start, last.g_end);
    }
    let junctions = build_junction_records(&spans, &raw_juncs);
    (spans, junctions)
}

#[inline]
fn push_span(spans: &mut Vec<AlignedSpan>, start: u32, end: u32) {
    let len = u16::try_from(end.saturating_sub(start)).unwrap_or(u16::MAX);
    if len > 0 {
        spans.push(AlignedSpan::new(start, end, len));
    }
}

fn build_junction_records(
    spans: &[AlignedSpan],
    raw_juncs: &[(u32, u32, SpliceStrand)],
) -> Vec<CandidateJunction> {
    let mut out = Vec::with_capacity(raw_juncs.len());
    for (i, &(d, a, st)) in raw_juncs.iter().enumerate() {
        let l_anchor = spans.get(i).map_or(25, |s| s.matched_bases);
        let r_anchor = spans.get(i + 1).map_or(25, |s| s.matched_bases);
        out.push(CandidateJunction::new(d, a, l_anchor, r_anchor, st));
    }
    out
}

fn snap_or_refine_single_intron(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> (u32, u32, SpliceStrand) {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let dr_gap = r2.saturating_sub(r1);
    let lo_d = g1.saturating_sub(24);
    let hi_d = g1 + dr_gap + 40;
    let tol = i64::from(18 + (dr_gap >> 2));
    let idx = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo_d);

    let mut best_gtf: Option<(i64, u32, u32, SpliceStrand)> = None;
    for &(d, a, st) in &chr.annotated_donors[idx..] {
        if d > hi_d {
            break;
        }
        if a < d + MIN_INTRON_BP || a > g2 + 32 || g2 + dr_gap + 40 < a {
            continue;
        }
        let exp_dr = (i64::from(d) - i64::from(g1)) + (i64::from(g2) - i64::from(a));
        let err = (exp_dr - i64::from(dr_gap)).abs();
        if err <= tol && best_gtf.is_none_or(|b| err < b.0) {
            best_gtf = Some((err, d, a, st));
        }
    }
    if let Some((_, d, a, st)) = best_gtf {
        return (d, a, st);
    }
    if let Some(paired) = try_pair_known_splice_sites(chr, left, right) {
        return paired;
    }
    refine_denovo_intron_split(chr, seq, left, right)
}

fn try_pair_known_splice_sites(
    chr: &IndexedChrom,
    left: (u32, u32),
    right: (u32, u32),
) -> Option<(u32, u32, SpliceStrand)> {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let dr_gap = r2.saturating_sub(r1);
    let d_idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g1.saturating_sub(16));
    let a_idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g2.saturating_sub(dr_gap + 16));
    let tol = i64::from(12 + (dr_gap >> 3));
    let mut best: Option<(i64, u32, u32, SpliceStrand)> = None;

    for &(d, _, st_d) in &chr.annotated_donors[d_idx..] {
        if d > g1 + dr_gap + 16 {
            break;
        }
        for &(a, _, st_a) in &chr.annotated_acceptors[a_idx..] {
            if a > g2 + 16 {
                break;
            }
            if a >= d + MIN_INTRON_BP && (st_d == st_a || st_d == SpliceStrand::Unknown) {
                let exp_dr = (i64::from(d) - i64::from(g1)) + (i64::from(g2) - i64::from(a));
                let err = (exp_dr - i64::from(dr_gap)).abs();
                if err <= tol && best.is_none_or(|b| err < b.0) {
                    best = Some((err, d, a, st_d));
                }
            }
        }
    }
    best.map(|(_, d, a, st)| (d, a, st))
}

fn try_bridge_internal_gtf_exon(
    chr: &IndexedChrom,
    left: (u32, u32),
    right: (u32, u32),
) -> Option<(u32, u32, u32, u32, SpliceStrand)> {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let dr_gap = r2.saturating_sub(r1);
    if !(20..=450).contains(&dr_gap) {
        return None;
    }
    let d_idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g1.saturating_sub(20));
    let a_idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g2.saturating_sub(dr_gap + 20));
    let tol = i64::from(16 + (dr_gap >> 2));
    let mut best: Option<(i64, u32, u32, u32, u32, SpliceStrand)> = None;

    for &(d1, a1, st1) in &chr.annotated_donors[d_idx..] {
        if d1 > g1 + dr_gap + 20 {
            break;
        }
        for &(a2, d2, _) in &chr.annotated_acceptors[a_idx..] {
            if a2 > g2 + 20 {
                break;
            }
            if d2 > a1 && d2 - a1 >= 15 && d2 - a1 <= dr_gap + 24 {
                let exp_dr = (i64::from(d1) - i64::from(g1))
                    + i64::from(d2 - a1)
                    + (i64::from(g2) - i64::from(a2));
                let err = (exp_dr - i64::from(dr_gap)).abs();
                if err <= tol && best.is_none_or(|b| err < b.0) {
                    best = Some((err, d1, a1, d2, a2, st1));
                }
            }
        }
    }
    best.map(|(_, d1, a1, d2, a2, st)| (d1, a1, d2, a2, st))
}

fn refine_denovo_intron_split(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> (u32, u32, SpliceStrand) {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let (diag_l, diag_r) = (i64::from(g1) - i64::from(r1), i64::from(g2) - i64::from(r2));
    let r_mid = i64::midpoint(i64::from(r1), i64::from(r2));
    let half_w = i64::from(r2.abs_diff(r1) >> 1) + 14;
    let d_cands = collect_motif_sites(&chr.ref_seq, diag_l + r_mid, half_w, true);
    let a_cands = collect_motif_sites(&chr.ref_seq, diag_r + r_mid, half_w, false);

    let mut best = (
        i32::MIN,
        g1,
        g2.max(g1 + MIN_INTRON_BP),
        SpliceStrand::Unknown,
    );
    let r_base = (r1.min(r2).saturating_sub(10) as usize).min(seq.len());
    let r_stop = ((r1.max(r2) + 10) as usize).min(seq.len());
    for &(d, d_bon) in &d_cands {
        let r_l = usize::try_from((i64::from(d) - diag_l).max(0))
            .unwrap_or(0)
            .min(seq.len());
        let kl = r_l
            .saturating_sub(r_base)
            .clamp(8, 64)
            .min(r_l)
            .min(d as usize);
        let m_l = count_exact(
            &seq[r_l - kl..r_l],
            &chr.ref_seq[d as usize - kl..d as usize],
        );
        let sc_l = i32::try_from(m_l * 4).unwrap_or(0) - i32::try_from(kl * 2).unwrap_or(0) + d_bon;
        for &(a, a_bon) in &a_cands {
            if a < d + MIN_INTRON_BP {
                continue;
            }
            let r_r = usize::try_from((i64::from(a) - diag_r).max(0))
                .unwrap_or(0)
                .min(seq.len());
            let indel_err = r_l.abs_diff(r_r);
            if indel_err > 10 {
                continue;
            }
            let kr = r_stop
                .saturating_sub(r_r)
                .clamp(8, 64)
                .min(seq.len() - r_r)
                .min(chr.ref_seq.len() - a as usize);
            let m_r = count_exact(
                &seq[r_r..r_r + kr],
                &chr.ref_seq[a as usize..a as usize + kr],
            );
            let sc_r =
                i32::try_from(m_r * 4).unwrap_or(0) - i32::try_from(kr * 2).unwrap_or(0) + a_bon;
            let (pair_bon, st) = canonical_motif_score(&chr.ref_seq, d as usize, a as usize);
            let sc = sc_l + sc_r + pair_bon - i32::try_from(indel_err * 2).unwrap_or(0);
            if sc > best.0 {
                best = (sc, d, a, st);
            }
        }
    }
    (best.1, best.2, best.3)
}

fn collect_motif_sites(
    ref_seq: &[u8],
    center: i64,
    half_w: i64,
    is_donor: bool,
) -> Vec<(u32, i32)> {
    let mut out = Vec::with_capacity(8);
    let max_g = i64::try_from(ref_seq.len().saturating_sub(2)).unwrap_or(0);
    let lo = (center - half_w).max(2);
    let hi = (center + half_w).min(max_g);
    for g in lo..=hi {
        let Ok(gu) = usize::try_from(g) else {
            continue;
        };
        let Ok(g_u32) = u32::try_from(g) else {
            continue;
        };
        let bon = if is_donor {
            if matches!(
                [ref_seq[gu] | 0x20, ref_seq[gu + 1] | 0x20],
                [b'g' | b'c', b't']
            ) {
                6
            } else {
                0
            }
        } else if matches!(
            [ref_seq[gu - 2] | 0x20, ref_seq[gu - 1] | 0x20],
            [b'a', b'g' | b'c']
        ) {
            6
        } else {
            0
        };
        if bon > 0 || g == center {
            out.push((g_u32, bon));
        }
    }
    out
}

fn canonical_motif_score(ref_seq: &[u8], d: usize, a: usize) -> (i32, SpliceStrand) {
    if d + 2 > ref_seq.len() || a < 2 || a > ref_seq.len() {
        return (0, SpliceStrand::Unknown);
    }
    let dm = [ref_seq[d] | 0x20, ref_seq[d + 1] | 0x20];
    let am = [ref_seq[a - 2] | 0x20, ref_seq[a - 1] | 0x20];
    if dm == *b"gt" && am == *b"ag" {
        (10, SpliceStrand::Forward)
    } else if dm == *b"ct" && am == *b"ac" {
        (10, SpliceStrand::Reverse)
    } else if (dm == *b"gc" && am == *b"ag") || (dm == *b"ct" && am == *b"gc") {
        (5, SpliceStrand::Unknown)
    } else {
        (0, SpliceStrand::Unknown)
    }
}
