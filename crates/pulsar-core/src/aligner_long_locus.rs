//! Candidate genomic loci of a long read: seed-density bins, their chaining windows, and the growth
//! of a window along genes wider than it (`DMD`-sized: exons spread over 0.5-2.5 Mb).
//!
//! A window starts as the densest 16 kb seed bin plus half the maximum intron on both sides. A chain
//! that leaves read bases unaligned then extends its window from its own ends, exon by exon, as long
//! as collinear anchors of the unaligned read part lie within reach.

use std::cmp::Reverse;
use std::ops::Range;

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, OrientedSeedHit, tidy_locus_anchors};
use crate::aligner_long_cand::chain_candidate;
use crate::aligner_long_chain::LongAnchor;
use crate::aligner_long_cigar::{orient_seq, poly_tail_bounds};

/// Candidate locus window `(chrom, is_rc, lo, hi)`.
pub(crate) type Locus = (u8, bool, u32, u32);
/// A chained candidate and the anchors it was chained from.
pub(crate) type Cand = (LongReadAlignment, Vec<LongAnchor>);

const LOCUS_BIN_SHIFT: u32 = 14; // 16,384 bp exon-cluster density bin
/// Candidate loci chained per read.
const MAX_LOCI: usize = 6;
/// Unaligned read bases (beyond poly(A/T) tails) that let a window grow.
const GROW_MIN_UNALIGNED: usize = 60;
/// Read overlap allowed between a chain end and the first anchor beyond it.
const GROW_READ_SLOP: u32 = 32;
/// Growth rounds per candidate; each must align more of the read and moves the reach by one intron.
const MAX_GROW_ROUNDS: usize = 24;

type LocusBinVal = (u32, u32, u32, u32);

/// 16 kb density bins as unpadded extents, best first: ranked by read-distinct seed votes
/// (transcript-window seeds count twice).
fn rank_locus_bins(hits: &[OrientedSeedHit]) -> impl Iterator<Item = Locus> {
    let mut bins: FxHashMap<(u8, bool, u32), LocusBinVal> = FxHashMap::default();
    for h in hits {
        let (g, r_bin) = (h.anchor.g_pos, (h.anchor.r_pos >> 3).max(1));
        let b0 = g >> LOCUS_BIN_SHIFT;
        for b in [b0.saturating_sub(1), b0] {
            let e = bins.entry((h.chrom_id, h.is_rc, b)).or_insert((0, g, g, 0));
            (e.1, e.2) = (e.1.min(g), e.2.max(g));
            if e.3 != r_bin {
                (e.0, e.3) = (e.0 + if h.anchor.is_vwin { 2 } else { 1 }, r_bin);
            }
        }
    }
    let mut ranked: Vec<_> = bins.into_iter().collect();
    ranked.sort_unstable_by_key(|&((cid, is_rc, b), (votes, min_g, _, _))| {
        (Reverse(votes), cid, is_rc, min_g, b)
    });
    ranked
        .into_iter()
        .map(|((cid, is_rc, _), (_, min_g, max_g, _))| (cid, is_rc, min_g, max_g))
}

fn pad_locus((cid, is_rc, min_g, max_g): Locus, max_intron_len: u32) -> Locus {
    let pad = max_intron_len >> 1;
    let (lo, hi) = (min_g.saturating_sub(pad), max_g.saturating_add(pad));
    (cid, is_rc, lo, hi)
}

fn window_holds(&(c, r, l, h): &Locus, &(cid, is_rc, min_g, max_g): &Locus) -> bool {
    c == cid && r == is_rc && min_g >= l && max_g <= h
}

/// Append to `out` up to 6 padded bins of `hits` whose unpadded extent no window of `out` already
/// contains (a 16 kb bin shift of a known locus is not a new locus).
pub(crate) fn extend_candidate_loci(
    mut out: Vec<Locus>,
    hits: &[OrientedSeedHit],
    max_intron_len: u32,
) -> Vec<Locus> {
    let cap = out.len() + MAX_LOCI;
    for bin in rank_locus_bins(hits) {
        if out.len() >= cap {
            break;
        }
        if !out.iter().any(|w| window_holds(w, &bin)) {
            out.push(pad_locus(bin, max_intron_len));
        }
    }
    out
}

/// Chain the top candidate loci of `hits` (best bin first), each window grown along its gene.
/// Returns the chained candidates and the (ungrown) windows tried.
pub(crate) fn chain_top_loci(
    index: &VariantSplicedIndex,
    (seq, rc_cache): (&[u8], &mut Option<Vec<u8>>),
    hits: &[OrientedSeedHit],
    cfg: &AlignConfig,
) -> (Vec<Cand>, Vec<Locus>) {
    let (mut cands, mut loci): (Vec<Cand>, Vec<Locus>) = (Vec::new(), Vec::new());
    for bin in rank_locus_bins(hits) {
        if loci.len() >= MAX_LOCI {
            break;
        }
        if loci.iter().any(|w| window_holds(w, &bin)) || cands.iter().any(|c| on_exon(&c.0, &bin)) {
            continue;
        }
        let oriented = if bin.1 {
            rc_cache.get_or_insert_with(|| orient_seq(seq, true).into_owned())
        } else {
            seq
        };
        let window = pad_locus(bin, cfg.max_intron_len);
        loci.push(window);
        if let Some(c) = chain_locus(index, oriented, (hits, window), &cands, cfg) {
            let copies = chain_nearby_copies(index, oriented, (hits, window), &c, cfg);
            cands.push(c);
            cands.extend(copies);
        }
    }
    drop_shared_exon_runner_ups(&mut cands);
    (cands, loci)
}

/// Chain the hits of `window` left and right of the chained candidate that hold most of its seeds
/// again: a tandem gene copy, which lies in the same window and so has no locus of its own.
fn chain_nearby_copies(
    index: &VariantSplicedIndex,
    oriented: &[u8],
    (hits, (chrom_id, is_rc, lo, hi)): (&[OrientedSeedHit], Locus),
    (c, chained): &Cand,
    cfg: &AlignConfig,
) -> Vec<Cand> {
    let reads = |anchors: &[LongAnchor], range: &Range<u32>| {
        let mut r: Vec<u32> = anchors
            .iter()
            .filter(|a| range.contains(&a.g_pos))
            .map(|a| a.r_pos)
            .collect();
        r.sort_unstable();
        r.dedup();
        r.len()
    };
    let own = reads(chained, &(c.start..c.end));
    [lo..c.start, c.end..hi.saturating_add(1)]
        .into_iter()
        .filter_map(|side| {
            let on_side = |h: &&OrientedSeedHit| {
                h.chrom_id == chrom_id && h.is_rc == is_rc && side.contains(&h.anchor.g_pos)
            };
            // Most reads have no copy: a plain count, an upper bound of `reads`, rules it out cheaply.
            let n = hits.iter().filter(on_side).count();
            if n == 0 || n * 4 < own * 3 {
                return None;
            }
            let mut anchors: Vec<LongAnchor> =
                hits.iter().filter(on_side).map(|h| h.anchor).collect();
            if reads(&anchors, &side) * 4 < own * 3 {
                return None;
            }
            tidy_locus_anchors(&mut anchors);
            let copy = chain_candidate(index, oriented, &anchors, (chrom_id, is_rc, false), cfg)?;
            Some((copy, anchors))
        })
        .collect()
}

/// Chain the anchors of `hits` inside `window`, then grow the window along the gene. `known`: the
/// candidates of better loci, which a growing window must not run into.
pub(crate) fn chain_locus(
    index: &VariantSplicedIndex,
    oriented: &[u8],
    (hits, window): (&[OrientedSeedHit], Locus),
    known: &[Cand],
    cfg: &AlignConfig,
) -> Option<Cand> {
    let (chrom_id, is_rc, lo, hi) = window;
    let on_locus = |h: &&OrientedSeedHit| h.chrom_id == chrom_id && h.is_rc == is_rc;
    let mut anchors: Vec<LongAnchor> = hits
        .iter()
        .filter(on_locus)
        .filter(|h| (lo..=hi).contains(&h.anchor.g_pos))
        .map(|h| h.anchor)
        .collect();
    tidy_locus_anchors(&mut anchors);
    let tag = (chrom_id, is_rc, false);
    let mut best = (
        chain_candidate(index, oriented, &anchors, tag, cfg)?,
        anchors,
    );
    let chr = index.chroms.get(usize::from(chrom_id))?;
    let mut edges = (lo, hi);
    for _ in 0..MAX_GROW_ROUNDS {
        // The next annotated exon first; the one behind it only if the read skips that one.
        let grown = (1..=2).find_map(|introns| {
            let reach = grown_window(chr, oriented, &best.0, (edges, introns), cfg);
            let merged = anchors_within(hits, (chrom_id, is_rc, edges.0, edges.1), reach, &best)?;
            let grown = chain_candidate(index, oriented, &merged, tag, cfg)
                .filter(|n| n.q_end - n.q_start > best.0.q_end - best.0.q_start)
                .filter(|n| !known.iter().any(|k| shares_exon(&k.0, n)));
            Some(((grown?, merged), reach))
        });
        let Some(n) = grown else { break };
        (best, edges) = n;
    }
    Some(best)
}

/// The anchors of the candidate and those between the window and `reach` that the chain leaves
/// open; `None` if the latter cannot open an exon.
fn anchors_within(
    hits: &[OrientedSeedHit],
    (chrom_id, is_rc, lo, hi): Locus,
    reach: (u32, u32),
    (c, chained): &Cand,
) -> Option<Vec<LongAnchor>> {
    // A chain end can hold read bases without anchors: in annotated neighbour exons past the window
    // edge, or run into an intron. They stay open to the anchors that support or replace them.
    let on_exon = |a: &&LongAnchor| c.spans.iter().any(|s| (s.start..s.end).contains(&a.g_pos));
    let (first, last) = chained
        .iter()
        .filter(on_exon)
        .fold((u32::MAX, 0), |(first, last), a| {
            (first.min(a.r_pos), last.max(a.r_pos + u32::from(a.len)))
        });
    let beyond = |a: &LongAnchor| {
        let head = c.start < lo
            || a.r_pos + u32::from(a.len) <= first.max(c.q_start).saturating_add(GROW_READ_SLOP);
        let tail = c.end > hi || a.r_pos.saturating_add(GROW_READ_SLOP) >= last.min(c.q_end);
        ((reach.0..lo).contains(&a.g_pos) && head) || (a.g_pos > hi && a.g_pos <= reach.1 && tail)
    };
    let on_locus = hits
        .iter()
        .filter(|h| h.chrom_id == chrom_id && h.is_rc == is_rc);
    let mut merged: Vec<LongAnchor> = on_locus.map(|h| h.anchor).filter(beyond).collect();
    if !opens_new_exon(&merged) {
        return None;
    }
    merged.extend_from_slice(chained);
    tidy_locus_anchors(&mut merged);
    Some(merged)
}

/// The window reachable from the ends of `c` that leave read bases unaligned: half the longest
/// intron beyond the chain end, or `introns` whole annotated introns in a row from there.
fn grown_window(
    chr: &IndexedChrom,
    oriented: &[u8],
    c: &LongReadAlignment,
    ((lo, hi), introns): ((u32, u32), usize),
    cfg: &AlignConfig,
) -> (u32, u32) {
    let (r0, re) = poly_tail_bounds(oriented);
    let pad = cfg.max_intron_len >> 1;
    let head = c.q_start as usize >= r0 + GROW_MIN_UNALIGNED;
    let tail = c.q_end as usize + GROW_MIN_UNALIGNED <= re;
    let new_lo = if head {
        let (mut exon, mut far) = ((c.start.saturating_sub(64), c.start + 64), c.start);
        for _ in 0..introns {
            far = annotated_reach(&chr.annotated_acceptors, exon).fold(far, u32::min);
            exon = (far.saturating_sub(GROW_EXON_BP), far);
        }
        lo.min(c.start.saturating_sub(pad)).min(exon.0)
    } else {
        lo
    };
    let new_hi = if tail {
        let (mut exon, mut far) = ((c.end.saturating_sub(64), c.end + 64), c.end);
        for _ in 0..introns {
            far = annotated_reach(&chr.annotated_donors, exon).fold(far, u32::max);
            exon = (far, far.saturating_add(GROW_EXON_BP));
        }
        hi.max(c.end.saturating_add(pad)).max(exon.1)
    } else {
        hi
    };
    (new_lo, new_hi)
}

/// Exon bases kept in reach beyond an annotated intron.
const GROW_EXON_BP: u32 = 5_000;

/// Far ends of the annotated introns `(near, far, _)` that start in `exon`.
fn annotated_reach<S>(introns: &[(u32, u32, S)], exon: (u32, u32)) -> impl Iterator<Item = u32> {
    introns[introns.partition_point(|i| i.0 < exon.0)..]
        .iter()
        .take_while(move |i| i.0 <= exon.1)
        .map(|i| i.1)
}

/// `true` when anchors beyond the window can open an exon: a transcript-window seed or two distinct
/// read positions (the chainer prunes a terminal exon that rests on one genomic seed).
fn opens_new_exon(anchors: &[LongAnchor]) -> bool {
    anchors.iter().any(|a| a.is_vwin)
        || anchors
            .first()
            .is_some_and(|f| anchors.iter().any(|a| a.r_pos != f.r_pos))
}

/// `true` when an exon of `c` overlaps the bin extent.
fn on_exon(c: &LongReadAlignment, &(cid, is_rc, min_g, max_g): &Locus) -> bool {
    c.chrom_id == cid
        && c.is_rc == is_rc
        && c.spans.iter().any(|s| s.start <= max_g && min_g < s.end)
}

fn shares_exon(a: &LongReadAlignment, b: &LongReadAlignment) -> bool {
    a.chrom_id == b.chrom_id
        && a.is_rc == b.is_rc
        && a.start < b.end
        && b.start < a.end
        && a.spans
            .iter()
            .any(|x| b.spans.iter().any(|y| x.start < y.end && y.start < x.end))
}

/// Drop every candidate that shares an exon with a better one: overlapping windows of one wide gene
/// chain the same exons, which is not a competing locus for the choice or for `MAPQ`.
pub(crate) fn drop_shared_exon_runner_ups(cands: &mut Vec<Cand>) {
    let mut order: Vec<usize> = (0..cands.len()).collect();
    order.sort_by_key(|&i| Reverse(cands[i].0.chain_score));
    let mut keep = vec![true; cands.len()];
    for (k, &i) in order.iter().enumerate() {
        keep[i] = !order[..k]
            .iter()
            .any(|&j| keep[j] && shares_exon(&cands[j].0, &cands[i].0));
    }
    let mut it = keep.iter();
    cands.retain(|_| it.next().copied().unwrap_or(true));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(g_pos: u32) -> OrientedSeedHit {
        let anchor = LongAnchor {
            r_pos: g_pos % 1_000,
            g_pos,
            is_vwin: false,
            len: 21,
        };
        OrientedSeedHit {
            chrom_id: 0,
            is_rc: false,
            anchor,
        }
    }

    /// Re-review #3: a locus already proposed (padded window around `15_000..18_000`) is not re-added
    /// when its seeds reach 1 kb further, past a 16 kb bin boundary (unpadded extent inside the
    /// window); a padded-window containment test re-added it and tied the locus with itself.
    #[test]
    fn extend_candidate_loci_skips_a_bin_shifted_known_locus() {
        let known = vec![(0u8, false, 15_000 - 1_000, 18_000 + 1_000)];
        let hits: Vec<OrientedSeedHit> = (15_200..18_800).step_by(100).map(hit).collect();
        assert_eq!(extend_candidate_loci(known.clone(), &hits, 2_000), known);
        let far: Vec<OrientedSeedHit> = (40_000..41_000).step_by(100).map(hit).collect();
        assert_eq!(extend_candidate_loci(known.clone(), &far, 2_000).len(), 2);
    }
}
