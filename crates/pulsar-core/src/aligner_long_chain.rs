//! Collinear anchor chaining DP, GTF intron snapping, and indel-tolerant X-drop extension for long reads.

use crate::aligner::IndexedChrom;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long_cigar::count_exact;
use crate::aligner_long_gapdp::bridge_novel_exon;
use crate::aligner_long_split::{fill_intron_gaps, snap_or_refine_single_intron};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand, is_donor_dinuc};

const MIN_INTRON_BP: u32 = 50;
const DP_MIN_LOOKBACK: usize = 64;
const DP_LOOKBACK: usize = 256;
const DP_STAGNATION: usize = 25;
const XDROP_EXT_CUTOFF: i32 = 18;
/// Length of an index syncmer seed anchor.
pub(crate) const INDEX_SEED_LEN: u8 = 21;
const _: () = assert!(INDEX_SEED_LEN as usize == crate::seq::SYNCMER_K);

#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct LongAnchor {
    pub(crate) r_pos: u32,
    pub(crate) g_pos: u32,
    pub(crate) is_vwin: bool,
    /// Exact-match length: `SYNCMER_K` for index seeds, `>= LOCAL_SEED_K` for local window seeds.
    pub(crate) len: u8,
}

#[derive(Debug, Copy, Clone)]
pub(crate) struct ExonCluster {
    pub(crate) r_start: u32,
    pub(crate) r_end: u32,
    pub(crate) g_start: u32,
    pub(crate) g_end: u32,
}

pub(crate) type ChainedLocus = (Vec<AlignedSpan>, Vec<CandidateJunction>, (u32, u32), i32);

pub(crate) fn chain_locus_anchors(
    chr: &IndexedChrom,
    oriented_seq: &[u8],
    anchors: &[LongAnchor],
    cfg: &AlignConfig,
    precise: bool,
) -> Option<ChainedLocus> {
    let (mut chain, chain_score) = dp_collinear_chain(chr, anchors, cfg)?;
    fill_intron_gaps(chr, oriented_seq, &mut chain);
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
    let q_bounds = (clusters[0].r_start, clusters.last().map_or(0, |c| c.r_end));
    let (spans, junctions) = resolve_exon_chain_junctions(chr, oriented_seq, &clusters, precise);
    let adj_score = chain_score + i32::try_from(junctions.len()).unwrap_or(0) * 6;
    (!spans.is_empty()).then_some((spans, junctions, q_bounds, adj_score))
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
        dp[i] = anchor_weight(anchors[i]) + if anchors[i].is_vwin { VWIN_BONUS } else { 0 };
        let lo = i.saturating_sub(DP_LOOKBACK);
        let mut stagnant = 0usize;
        for j in (lo..i).rev() {
            if let Some(delta) = score_anchor_transition(chr, anchors[j], anchors[i], cfg) {
                let cand = dp[j] + delta;
                if cand > dp[i] {
                    dp[i] = cand;
                    prev[i] = j;
                    stagnant = 0;
                } else {
                    stagnant += 1;
                    if i - j >= DP_MIN_LOOKBACK && stagnant >= DP_STAGNATION {
                        break;
                    }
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
    let discount = if cfg.junction.neutral_rank {
        annotation_discount(chr, &chain, cfg)
    } else {
        0
    };
    Some((chain, dp[best_idx] - discount))
}

/// Score the chained path gained from the annotation (`#365`): the GTF intron discount and the
/// transcript-window anchor bonus. Subtracting it ranks loci and sets `MAPQ` as if the locus were
/// unannotated, while both still picked the path within it.
fn annotation_discount(chr: &IndexedChrom, chain: &[LongAnchor], cfg: &AlignConfig) -> i32 {
    let introns: i32 = chain
        .windows(2)
        .filter_map(|w| intron_step(w[0], w[1], cfg).map(|(dr, est)| (w[0].g_pos, dr, est)))
        .filter(|&(g, dr, est)| has_gtf_intron_near(&chr.annotated_donors, g, dr, est))
        .map(|(_, _, est)| novel_intron_pen(est) - ANNOTATED_INTRON_PEN)
        .sum();
    let vwin = chain.iter().filter(|a| a.is_vwin).count();
    introns.saturating_add(VWIN_BONUS.saturating_mul(i32::try_from(vwin).unwrap_or(i32::MAX)))
}

/// `(read gap, intron length)` when `prev -> next` is an intron transition of the chain DP.
fn intron_step(prev: LongAnchor, next: LongAnchor, cfg: &AlignConfig) -> Option<(u32, u32)> {
    let dr = next.r_pos.checked_sub(prev.r_pos).filter(|&d| d > 0)?;
    let dg = next.g_pos.checked_sub(prev.g_pos).filter(|&d| d > 0)?;
    (dr <= 1_800 && dg >= dr + MIN_INTRON_BP && dg - dr <= cfg.max_intron_len)
        .then(|| (dr, dg - dr))
}

/// Chain bonus of an anchor from an annotated transcript window.
const VWIN_BONUS: i32 = 3;
/// Intron cost near a GTF intron.
const ANNOTATED_INTRON_PEN: i32 = 2;

/// Intron cost elsewhere: `10 + log2(len) / 4`.
fn novel_intron_pen(intron_est: u32) -> i32 {
    10 + (i32::try_from(intron_est.ilog2()).unwrap_or(12) >> 2)
}

#[inline]
fn anchor_weight(a: LongAnchor) -> i32 {
    i32::from(a.len.min(21))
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
    let bonus = if next.is_vwin { VWIN_BONUS } else { 0 };

    if dr <= 2_500 && dg < dr + 45 && diag_diff <= 20 + (dr >> 3) {
        let step_w = i32::try_from(dr).map_or(0, |d| d.min(anchor_weight(next))) + bonus;
        // Affine-log gap cost `0.01*k*|l| + 0.5*log2|l|` (Li 2018, k = 21): noisy ONT cDNA reads drift
        // ~1 bp per 100 bp of read, which a 2/bp cost broke into fragmentary partial chains.
        let log_pen = diag_diff.checked_ilog2().map_or(0, |l| l >> 1);
        let pen = i32::try_from((diag_diff >> 2) + log_pen + (dr >> 7)).unwrap_or(i32::MAX);
        return Some(step_w - pen);
    }
    if let Some((_, intron_est)) = intron_step(prev, next, cfg) {
        let pen = if has_gtf_intron_near(&chr.annotated_donors, prev.g_pos, dr, intron_est) {
            ANNOTATED_INTRON_PEN
        } else {
            novel_intron_pen(intron_est)
        };
        // Credit only new read bases (Li 2018 `min(dr, w)`): overlapping anchors hopping between
        // nearby GTF introns must not out-score a contiguous locus.
        let step_w = i32::try_from(dr).map_or(0, |d| d.min(anchor_weight(next)));
        return Some(step_w + bonus - pen);
    }
    None
}

fn has_gtf_intron_near(
    donors: &[(u32, u32, SpliceStrand)],
    g_prev: u32,
    dr: u32,
    intron_est: u32,
) -> bool {
    let idx = donors.partition_point(|&(d, _, _)| d < g_prev);
    donors[idx..]
        .iter()
        .take_while(|&&(d, _, _)| d <= g_prev.saturating_add(dr + 48))
        .any(|&(d, a, _)| a.saturating_sub(d).abs_diff(intron_est) <= 32 + (dr >> 2))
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
        let r_stop = (a.r_pos + u32::from(a.len)).min(r_lim);
        let g_stop = (a.g_pos + u32::from(a.len)).min(g_lim);
        if let Some(last) = out.last_mut() {
            let prev_r = last.r_end.saturating_sub(21);
            let prev_g = last.g_end.saturating_sub(21);
            let dr = a.r_pos.saturating_sub(prev_r);
            let dg = a.g_pos.saturating_sub(prev_g);
            if dg < dr + 45 {
                last.r_end = last.r_end.max(r_stop);
                last.g_end = last.g_end.max(g_stop);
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
        let step = r_junc.min(12).min(d);
        clusters.insert(
            0,
            ExonCluster {
                r_start: r_junc - step,
                r_end: r_junc,
                g_start: d - step,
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
        let step = r_len
            .saturating_sub(r_junc)
            .min(12)
            .min(g_lim.saturating_sub(a));
        clusters.push(ExonCluster {
            r_start: r_junc,
            r_end: r_junc + step,
            g_start: a,
            g_end: a + step,
        });
    }
}

pub(crate) fn best_shifted_matches(
    needle: &[u8],
    hay: &[u8],
    center: usize,
    max_shift: isize,
) -> usize {
    (-max_shift..=max_shift)
        .filter_map(|sh| center.checked_add_signed(sh))
        .filter(|&hs| hs + needle.len() <= hay.len())
        .map(|hs| count_exact(needle, &hay[hs..hs + needle.len()]))
        .max()
        .unwrap_or(0)
}

pub(crate) fn extend_5p_exon_end(chr: &IndexedChrom, seq: &[u8], first: &mut ExonCluster) {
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

pub(crate) fn extend_3p_exon_end(chr: &IndexedChrom, seq: &[u8], last: &mut ExonCluster) {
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
        } else {
            (r >= sh + 5 && g >= 5 && match_win6(seq, r - sh - 5, ref_seq, g - 5))
                .then_some((1 + sh, 1))
        }
    })
}

fn find_right_indel_hop(seq: &[u8], ref_seq: &[u8], r: usize, g: usize) -> Option<(usize, usize)> {
    (1..=4).find_map(|sh| {
        match_win6(seq, r, ref_seq, g + sh)
            .then_some((1, 1 + sh))
            .or_else(|| match_win6(seq, r + sh, ref_seq, g).then_some((1 + sh, 1)))
    })
}

#[inline]
fn match_win6(seq: &[u8], r: usize, ref_seq: &[u8], g: usize) -> bool {
    seq.get(r..r + 6)
        .zip(ref_seq.get(g..g + 6))
        .is_some_and(|(a, b)| count_exact(a, b) >= 5)
}

/// `precise` adds the banded splice-aware split and middle-exon search (the winning candidate).
fn resolve_exon_chain_junctions(
    chr: &IndexedChrom,
    seq: &[u8],
    clusters: &[ExonCluster],
    precise: bool,
) -> (Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let mut spans = Vec::with_capacity(clusters.len() + 2);
    let mut raw_juncs: Vec<(u32, u32, SpliceStrand)> = Vec::with_capacity(clusters.len());
    let mut cur_g_start = clusters[0].g_start;

    for pair in clusters.windows(2) {
        let (left, right) = (pair[0], pair[1]);
        let (r1, g1, r2, g2) = (left.r_end, left.g_end, right.r_start, right.g_start);
        if let Some((d1, a1, d2, a2, st)) =
            try_bridge_internal_gtf_exon(chr, seq, (r1, g1), (r2, g2))
            && cur_g_start < d1
            && a1 < d2
        {
            cur_g_start = push_two(
                &mut spans,
                &mut raw_juncs,
                cur_g_start,
                ((d1, a1, st), (d2, a2, st)),
            );
            continue;
        }
        let (d, a, st) = snap_or_refine_single_intron(chr, seq, (r1, g1), (r2, g2), precise);
        if let Some((j1, j2)) = precise
            .then(|| bridge_novel_exon(chr, seq, (r1, g1), (r2, g2), (d, a, st)))
            .flatten()
            && cur_g_start < j1.0
        {
            cur_g_start = push_two(&mut spans, &mut raw_juncs, cur_g_start, (j1, j2));
            continue;
        }
        if cur_g_start < d && d < a {
            push_span(&mut spans, cur_g_start, d);
            raw_juncs.push((d, a, st));
            cur_g_start = a;
        } else if g1.saturating_sub(left.g_start) >= 20 && g1 > cur_g_start && g2 > g1 {
            push_span(&mut spans, cur_g_start, g1);
            raw_juncs.push((g1, g2, st));
            cur_g_start = g2;
        } else if d < a {
            if let Some(j) = raw_juncs.last_mut() {
                j.1 = a;
            }
            cur_g_start = a;
        }
    }
    if let Some(last) = clusters.last()
        && cur_g_start < last.g_end
    {
        push_span(&mut spans, cur_g_start, last.g_end);
    }
    raw_juncs.truncate(spans.len().saturating_sub(1));
    let junctions = raw_juncs
        .iter()
        .enumerate()
        .map(|(i, &(d, a, st))| {
            let l = spans.get(i).map_or(25, |s| s.matched_bases);
            let r = spans.get(i + 1).map_or(25, |s| s.matched_bases);
            CandidateJunction::new(d, a, l, r, st)
        })
        .collect();
    (spans, junctions)
}

/// Push the exon up to `j1`, the middle exon and both introns; returns the next exon start.
fn push_two(
    spans: &mut Vec<AlignedSpan>,
    raw_juncs: &mut Vec<(u32, u32, SpliceStrand)>,
    cur_g_start: u32,
    (j1, j2): ((u32, u32, SpliceStrand), (u32, u32, SpliceStrand)),
) -> u32 {
    push_span(spans, cur_g_start, j1.0);
    push_span(spans, j1.1, j2.0);
    raw_juncs.extend([j1, j2]);
    j2.1
}

#[inline]
fn push_span(spans: &mut Vec<AlignedSpan>, start: u32, end: u32) {
    let len = u16::try_from(end.saturating_sub(start)).unwrap_or(u16::MAX);
    if len > 0 {
        spans.push(AlignedSpan::new(start, end, len));
    }
}

type BridgeHit = ((usize, i64), [u32; 4], SpliceStrand);

fn try_bridge_internal_gtf_exon(
    chr: &IndexedChrom,
    seq: &[u8],
    (r1, g1): (u32, u32),
    (r2, g2): (u32, u32),
) -> Option<(u32, u32, u32, u32, SpliceStrand)> {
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
    let mut best: Option<BridgeHit> = None;
    for &(d1, a1, st1) in chr.annotated_donors[d_idx..]
        .iter()
        .take_while(|&&(d1, _, _)| d1 <= g1 + dr_gap + 20)
    {
        for &(a2, d2, _) in chr.annotated_acceptors[a_idx..]
            .iter()
            .take_while(|&&(a2, _, _)| a2 <= g2 + 20)
        {
            if d2 > a1 && (15..=dr_gap + 24).contains(&(d2 - a1)) {
                let single_dr = (i64::from(d1) - i64::from(g1)) + (i64::from(g2) - i64::from(a2));
                let single_err = (single_dr - i64::from(dr_gap)).abs();
                let bridge_err = (single_dr + i64::from(d2 - a1) - i64::from(dr_gap)).abs();
                if bridge_err <= tol
                    && bridge_err < single_err
                    && let Some(mm) = internal_exon_mismatches(chr, seq, (r1, g1, d1), (a1, d2))
                    && best.is_none_or(|b| (mm, bridge_err) < b.0)
                {
                    best = Some(((mm, bridge_err), [d1, a1, d2, a2], st1));
                }
            }
        }
    }
    best.map(|(_, [d1, a1, d2, a2], st)| (d1, a1, d2, a2, st))
}

fn internal_exon_mismatches(
    chr: &IndexedChrom,
    seq: &[u8],
    (r1, g1, d1): (u32, u32, u32),
    (a1, d2): (u32, u32),
) -> Option<usize> {
    let (ex_s, ex_e) = (a1 as usize, d2 as usize);
    if ex_e <= ex_s || ex_e > chr.ref_seq.len() {
        return None;
    }
    let ex_len = ex_e - ex_s;
    let r_ex = usize::try_from((i64::from(r1) + i64::from(d1) - i64::from(g1)).max(0)).ok()?;
    let m = best_shifted_matches(&chr.ref_seq[ex_s..ex_e], seq, r_ex, 3);
    (m * 4 >= ex_len * 3).then(|| ex_len.saturating_sub(m))
}

pub(crate) fn find_exon_a_end_q_offset(
    ref_seq: &[u8],
    seq: &[u8],
    span_a: &AlignedSpan,
    q_est: usize,
) -> Option<(usize, u32)> {
    let match_at = |r: usize, qe: usize| {
        (r >= 9 && r <= ref_seq.len() && seq.len() >= 9).then(|| {
            (qe.saturating_sub(20).max(9)..=(qe + 20).min(seq.len()))
                .filter(|&q| seq[q - 9..q].eq_ignore_ascii_case(&ref_seq[r - 9..r]))
                .min_by_key(|&q| q.abs_diff(qe))
        })?
    };
    match_at(span_a.end as usize, q_est)
        .map(|q| (q, span_a.end))
        .or_else(|| {
            (1..=28u32).find_map(|sh| {
                let d = span_a.end.saturating_sub(sh);
                let du = d as usize;
                (d > span_a.start + 8
                    && du + 2 <= ref_seq.len()
                    && is_donor_dinuc(ref_seq[du], ref_seq[du + 1]))
                .then(|| match_at(du, q_est.saturating_sub(sh as usize)).map(|q| (q, d)))?
            })
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn drifting_noisy_read_anchors_stay_in_one_chain() {
        // ONT cDNA: deletions outnumber insertions, so anchors drift ~30 bp over 600 bp of read.
        let a = |r_pos, g_pos| LongAnchor {
            r_pos,
            g_pos,
            is_vwin: false,
            len: INDEX_SEED_LEN,
        };
        let anchors = [a(0, 1000), a(600, 1630), a(1200, 2260)];
        let (chain, _) =
            dp_collinear_chain(&IndexedChrom::default(), &anchors, &AlignConfig::default())
                .unwrap_or_default();
        assert_eq!(chain, anchors);
        // #394: DP_LOOKBACK = 256 bridges > 64 intervening non-collinear repeat anchors.
        let mut wide = vec![a(0, 1_000)];
        wide.extend((0..80u32).map(|k| a(100 + k, 9_000 - k)));
        wide.push(a(250, 2_250));
        let (c2, _) = dp_collinear_chain(&IndexedChrom::default(), &wide, &AlignConfig::default())
            .unwrap_or_default();
        assert_eq!(c2, [a(0, 1_000), a(250, 2_250)]);
    }
    #[test]
    fn rescue_5p_3p_7bp_overhangs_and_truncate_dangling_terminal_junction() {
        let r: Vec<u8> = (0..6000).map(|i| b"ACGT"[(i * 29) & 3]).collect();
        let st = SpliceStrand::Forward;
        let chr = IndexedChrom {
            name: "c".into(),
            ref_seq: r.clone(),
            annotated_donors: vec![(1500, 4000, st)],
            annotated_acceptors: vec![(4000, 1500, st)],
            ..IndexedChrom::default()
        };
        let ec = |r_start, r_end, g_start, g_end| ExonCluster {
            r_start,
            r_end,
            g_start,
            g_end,
        };
        let len = |c: ExonCluster| (c.r_end - c.r_start, c.g_end - c.g_start);
        let (mut c5, mut c3) = (vec![ec(10, 107, 4003, 4100)], vec![ec(0, 97, 1400, 1497)]);
        rescue_5p_terminal_splice(&chr, &[&r[1493..1500], &r[4000..4100]].concat(), &mut c5);
        rescue_3p_terminal_splice(&chr, &[&r[1400..1500], &r[4000..4007]].concat(), &mut c3);
        assert_eq!((len(c5[0]), len(c3[1])), ((7, 7), (7, 7)));
        let rj = |cl: &[_]| {
            let (s, j) = resolve_exon_chain_junctions(&chr, &r, cl, true);
            (s.len(), j.len())
        };
        let c1 = [ec(0, 99, 1380, 1480), ec(99, 119, 3975, 3995)];
        let c2 = [
            ec(0, 50, 500, 550),
            ec(50, 76, 2005, 2026),
            ec(40, 90, 4500, 4550),
        ];
        assert_eq!((rj(&c1), rj(&c2)), ((1, 0), (3, 2)));
        let la = |r_pos| LongAnchor {
            r_pos,
            g_pos: 1000,
            is_vwin: false,
            len: 21,
        };
        assert_eq!(
            group_into_exon_clusters(&[la(100), la(500)], 1000, 5000).len(),
            1
        );
    }
}
