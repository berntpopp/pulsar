//! Annotation-blind second opinion on the long-read locus choice (`#365`).
//!
//! Annotation adds seed evidence only at annotated loci: transcript-window anchors (and their chain
//! bonus), the GTF intron discount, and the exon-only dense `k = 15` table. A read from a gene missing
//! from the GTF, or from a gene with an annotated processed pseudogene, can then lose its true locus
//! to an annotated copy that aligns worse. The candidates are re-ranked without that evidence; when
//! the annotation-blind winner differs, both are aligned and the blind one is kept only if it has
//! strictly fewer edits plus unaligned read bases. Annotation stays a tie-breaker, never outweighs
//! base-level evidence.

use rustc_hash::FxHashSet;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, OrientedSeedHit};
use crate::aligner_long_cand::{chain_candidate, rechain_precise};
use crate::aligner_long_chain::LongAnchor;
use crate::aligner_long_cigar::{orient_seq, poly_tail_bounds, populate_long_alignment_cigar};

type Cand = (LongReadAlignment, Vec<LongAnchor>);
type AnchorKey = (u8, bool, u32, u32);

/// Seed hits without annotation-derived anchors: transcript-window hits and the dense exon-table
/// hits `hits[n_primary..]`.
pub(crate) fn annotation_blind_hits(
    hits: &[OrientedSeedHit],
    n_primary: usize,
) -> Vec<OrientedSeedHit> {
    hits.iter()
        .take(n_primary)
        .filter(|h| !h.anchor.is_vwin)
        .copied()
        .collect()
}

/// Append the `extra` loci not contained in any of `loci`.
pub(crate) fn add_uncovered_loci(
    loci: &mut Vec<(u8, bool, u32, u32)>,
    extra: &[(u8, bool, u32, u32)],
) {
    for &(c, r, lo, hi) in extra {
        if !loci
            .iter()
            .any(|&(c2, r2, l2, h2)| c2 == c && r2 == r && lo >= l2 && hi <= h2)
        {
            loci.push((c, r, lo, hi));
        }
    }
}

/// Index of the highest score (first wins ties).
fn arg_max(scores: impl Iterator<Item = Option<i32>>) -> Option<usize> {
    let mut best: Option<(usize, i32)> = None;
    for (i, s) in scores.enumerate() {
        if let Some(s) = s
            && best.is_none_or(|(_, b)| s > b)
        {
            best = Some((i, s));
        }
    }
    best.map(|(i, _)| i)
}

/// Chain score of `c` re-ranked: `blind` drops annotation-derived anchors and uses
/// annotation-neutral intron costs; otherwise every anchor with the full annotation discount.
fn rescore(
    index: &VariantSplicedIndex,
    seq: &[u8],
    c: &Cand,
    blind: Option<&FxHashSet<AnchorKey>>,
    cfg: &AlignConfig,
) -> Option<i32> {
    let (a, anchors) = c;
    let kept: Vec<LongAnchor> = anchors
        .iter()
        .filter(|x| {
            blind
                .is_none_or(|d| !x.is_vwin && !d.contains(&(a.chrom_id, a.is_rc, x.r_pos, x.g_pos)))
        })
        .copied()
        .collect();
    let mut c2 = *cfg;
    c2.junction.neutral_rank = blind.is_some();
    let oriented = orient_seq(seq, a.is_rc);
    chain_candidate(index, &oriented, &kept, (a.chrom_id, a.is_rc, false), &c2)
        .map(|x| x.chain_score)
}

/// Edits of the exact (`CIGAR`) alignment plus read bases left unaligned outside poly(A/T) tails;
/// the fast `NM` estimate mis-ordered near-equal copies (segmental duplications).
fn base_cost(index: &VariantSplicedIndex, seq: &[u8], aln: &LongReadAlignment) -> u64 {
    let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) else {
        return u64::MAX;
    };
    let oriented = orient_seq(seq, aln.is_rc);
    let (r0, re) = poly_tail_bounds(&oriented);
    let mut a = aln.clone();
    populate_long_alignment_cigar(&chr.ref_seq, &oriented, &mut a);
    let clip = (a.q_start as usize).saturating_sub(r0) + re.saturating_sub(a.q_end as usize);
    u64::from(a.nm) + clip as u64
}

/// The chain-score winner (precisely re-chained) and the runner-up score, unless the winner of a
/// re-ranking (annotation-blind; with `neutral_rank` also full-annotation) aligns with strictly lower
/// [`base_cost`]: then that one, with the old winner's score as runner-up (low `MAPQ`).
pub(crate) fn pick_with_blind_check(
    index: &VariantSplicedIndex,
    seq: &[u8],
    mut cands: Vec<Cand>,
    dense: &[OrientedSeedHit],
    cfg: &AlignConfig,
) -> (Option<LongReadAlignment>, i32) {
    let Some(w) = arg_max(cands.iter().map(|c| Some(c.0.chain_score))) else {
        return (None, 0);
    };
    let second = cands
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != w)
        .map(|(_, c)| c.0.chain_score)
        .fold(0, i32::max);
    let dense: FxHashSet<AnchorKey> = dense
        .iter()
        .map(|h| (h.chrom_id, h.is_rc, h.anchor.r_pos, h.anchor.g_pos))
        .collect();
    let rank = |blind: Option<&FxHashSet<AnchorKey>>| {
        arg_max(cands.iter().map(|c| rescore(index, seq, c, blind, cfg)))
    };
    let mut alts = vec![rank(Some(&dense))];
    if cfg.junction.neutral_rank {
        alts.push(rank(None));
    }
    let win = rechain_precise(index, seq, core::mem::take(&mut cands[w]), cfg);
    let (mut best, mut cost) = (None, base_cost(index, seq, &win));
    let mut tried = vec![w];
    for b in alts.into_iter().flatten() {
        if tried.contains(&b) {
            continue;
        }
        tried.push(b);
        let alt = rechain_precise(index, seq, core::mem::take(&mut cands[b]), cfg);
        let c = base_cost(index, seq, &alt);
        if c < cost {
            (best, cost) = (Some(alt), c);
        }
    }
    match best {
        Some(alt) => (Some(alt), win.chain_score),
        None => (Some(win), second),
    }
}
