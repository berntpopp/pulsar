//! Annotation-blind second opinion on the long-read locus choice (`#365`).
//!
//! Annotation adds seed evidence only at annotated loci: transcript-window anchors (and their chain
//! bonus), the GTF intron discount, and the exon-only dense `k = 15` table; `junction_neutral_rank`
//! instead charges every true intron the novel cost, which favours an intronless processed copy. A
//! read can then lose its true locus to a copy that aligns worse. The loci are re-ranked on genomic
//! seeds alone with annotation-neutral costs (and, under `neutral_rank`, with the full annotation);
//! when a re-ranking winner lies elsewhere, both are aligned and it replaces the winner only with
//! strictly fewer exact edits plus unaligned read bases. Annotation stays a tie-breaker.

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, OrientedSeedHit, extract_locus_anchors};
use crate::aligner_long_cand::{chain_candidate, extend_candidate_loci, rechain_precise};
use crate::aligner_long_chain::LongAnchor;
use crate::aligner_long_cigar::{orient_seq, poly_tail_bounds, populate_long_alignment_cigar};

type Cand = (LongReadAlignment, Vec<LongAnchor>);
/// Candidate locus window `(chrom, is_rc, lo, hi)`.
pub(crate) type Locus = (u8, bool, u32, u32);
/// Largest edit advantage credited to `MAPQ` (2 x 30 = the `MAPQ` cap of 60).
const MAX_EDIT_GAP: u64 = 30;

/// Score gap within which a re-ranking's runner-up still counts as a near tie of its winner.
const NEAR_TIE: i32 = 30;

/// A re-ranking's winner with its score, the runner-up score of that ranking, and the runner-up
/// candidate itself (compared when the winner is the chain-score winner's locus).
pub(crate) struct Alt {
    cand: Cand,
    score: i32,
    runner_up: i32,
    next: Option<Cand>,
}

/// Highest-scoring candidate (first wins ties) with the best other score (`0` floor) and candidate.
fn top_with_runner_up(cands: Vec<(Cand, i32)>) -> Option<Alt> {
    let mut ranked: Vec<(i32, usize, Cand)> = cands
        .into_iter()
        .enumerate()
        .map(|(i, (c, s))| (s, i, c))
        .collect();
    ranked.sort_unstable_by_key(|&(s, i, _)| (core::cmp::Reverse(s), i));
    let mut it = ranked.into_iter();
    let (score, _, cand) = it.next()?;
    let next = it.next();
    let runner_up = next.as_ref().map_or(0, |n| n.0.max(0));
    Some(Alt {
        cand,
        score,
        runner_up,
        next: next.map(|n| n.2),
    })
}

/// Genomic seeds without transcript-window hits and the loci they rank (`loci` plus their top loci);
/// `None` when the read touched no annotation-derived seed or only one locus is in play.
pub(crate) fn blind_loci(
    (hits, n_primary): (&[OrientedSeedHit], usize),
    loci: &[Locus],
    cfg: &AlignConfig,
) -> Option<(Vec<OrientedSeedHit>, Vec<Locus>)> {
    let genomic = hits.get(..n_primary).unwrap_or(hits);
    if n_primary >= hits.len() && !genomic.iter().any(|h| h.anchor.is_vwin) {
        return None;
    }
    let blind: Vec<OrientedSeedHit> = genomic
        .iter()
        .filter(|h| !h.anchor.is_vwin)
        .copied()
        .collect();
    let all = extend_candidate_loci(loci.to_vec(), &blind, cfg.max_intron_len);
    (all.len() >= 2).then_some((blind, all))
}

/// Winner of the [`blind_loci`] chained on those seeds with annotation-neutral intron costs.
pub(crate) fn blind_proposal(
    index: &VariantSplicedIndex,
    oriented: [&[u8]; 2],
    (blind, all): (Vec<OrientedSeedHit>, Vec<Locus>),
    cfg: &AlignConfig,
) -> Option<Alt> {
    let mut neutral = *cfg;
    neutral.junction.neutral_rank = true;
    let ranked = all
        .iter()
        .filter_map(|&(c, r, lo, hi)| {
            let anchors = extract_locus_anchors(&blind, (c, r), (lo, hi));
            let x = chain_candidate(
                index,
                oriented[usize::from(r)],
                &anchors,
                (c, r, false),
                &neutral,
            )?;
            let s = x.chain_score;
            Some(((x, anchors), s))
        })
        .collect();
    top_with_runner_up(ranked)
}

/// `true` when [`annotated_proposal`] can propose: `neutral_rank`, two or more candidates, and
/// some candidate carries transcript-window anchors.
pub(crate) fn annotated_ready(cands: &[Cand], cfg: &AlignConfig) -> bool {
    cfg.junction.neutral_rank
        && cands.len() >= 2
        && cands.iter().any(|(_, a)| a.iter().any(|x| x.is_vwin))
}

/// Under `neutral_rank`: the winner of the same candidates scored with the full annotation discount
/// (`None` unless some candidate carries transcript-window anchors).
pub(crate) fn annotated_proposal(
    index: &VariantSplicedIndex,
    oriented: [&[u8]; 2],
    cands: &[Cand],
    cfg: &AlignConfig,
) -> Option<Alt> {
    if !annotated_ready(cands, cfg) {
        return None;
    }
    let mut full = *cfg;
    full.junction.neutral_rank = false;
    let ranked = cands
        .iter()
        .filter_map(|(a, anchors)| {
            let x = chain_candidate(
                index,
                oriented[usize::from(a.is_rc)],
                anchors,
                (a.chrom_id, a.is_rc, false),
                &full,
            )?;
            let s = x.chain_score;
            Some(((x, anchors.clone()), s))
        })
        .collect();
    top_with_runner_up(ranked)
}

/// Edits of the exact (`CIGAR`) alignment plus read bases left unaligned outside poly(A/T) tails;
/// the fast `NM` estimate wrongly ordered near-equal copies (segmental duplications).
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

fn same_locus(a: &LongReadAlignment, b: &LongReadAlignment) -> bool {
    a.chrom_id == b.chrom_id && a.is_rc == b.is_rc && a.start < b.end && b.start < a.end
}

/// `true` when an aligned span of `aln` carries an indexed (VCF) variant: the reference-only
/// [`base_cost`] would then favour a paralog matching the ALT allele (allelic reference bias).
fn has_variants(index: &VariantSplicedIndex, aln: &LongReadAlignment) -> bool {
    let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) else {
        return false;
    };
    let lists = [&chr.het_snps, &chr.hom_alt_snps, &chr.unphased_het_snps];
    aln.spans.iter().any(|sp| {
        lists.iter().any(|v| {
            let i = v.partition_point(|&p| p < sp.start);
            v.get(i).is_some_and(|&p| p < sp.end)
        })
    })
}

/// Picked alignment, runner-up score for `MAPQ`, and the query span `(q_start, q_end)` of the
/// chain-score winner before any switch (the dense re-seed decisions use it, as without the switch).
pub(crate) type Picked = (Option<LongReadAlignment>, i32, Option<(u32, u32)>);

/// The chain-score winner of `cands` (precisely re-chained) and the runner-up score for `MAPQ`
/// (`2 x` score gap), arbitrated against `alts`. Two switch paths, both only with strictly lower
/// [`base_cost`] and no indexed VCF variant in the aligned spans of either locus:
/// 1. a re-ranking winner on another locus; `MAPQ` gap = min(edit advantage, its ranking lead);
/// 2. when the re-ranking winner is the chain-score winner's own locus, that ranking's runner-up if it
///    trails by `<= NEAR_TIE`; `MAPQ` gap 0 (`MAPQ` 1), as the ranking itself preferred the old winner.
///
/// An alternative that ties or loses on cost caps the winner's `MAPQ` gap at the cost difference.
pub(crate) fn pick_with_blind_check(
    index: &VariantSplicedIndex,
    seq: &[u8],
    mut cands: Vec<Cand>,
    alts: Vec<Alt>,
    cfg: &AlignConfig,
) -> Picked {
    let mut w: Option<usize> = None;
    for (i, c) in cands.iter().enumerate() {
        if w.is_none_or(|j| c.0.chain_score > cands[j].0.chain_score) {
            w = Some(i);
        }
    }
    let Some(w) = w else {
        return (None, 0, None);
    };
    let second = (0..cands.len())
        .filter(|&i| i != w)
        .map(|i| cands[i].0.chain_score)
        .fold(0, i32::max);
    let win = rechain_precise(index, seq, core::mem::take(&mut cands[w]), cfg);
    let span = Some((win.q_start, win.q_end));
    // (candidate, its lead in its ranking): switch path 1, else path 2 (lead 0).
    let others: Vec<(Cand, i32)> = alts
        .into_iter()
        .filter_map(|a| {
            let lead = a.score.saturating_sub(a.runner_up);
            if !same_locus(&a.cand.0, &win) {
                return Some((a.cand, lead));
            }
            a.next
                .filter(|n| lead <= NEAR_TIE && !same_locus(&n.0, &win))
                .map(|n| (n, 0))
        })
        .collect();
    if others.is_empty() || has_variants(index, &win) {
        return (Some(win), second, span);
    }
    let win_cost = base_cost(index, seq, &win);
    let (mut best, mut min_cost) = (None::<(LongReadAlignment, u64, i32)>, u64::MAX);
    for (cand, lead) in others {
        let aln = rechain_precise(index, seq, cand, cfg);
        if has_variants(index, &aln) {
            continue;
        }
        let c = base_cost(index, seq, &aln);
        min_cost = min_cost.min(c);
        if c < win_cost && best.as_ref().is_none_or(|b| c < b.1) {
            best = Some((aln, c, lead));
        }
    }
    if min_cost == u64::MAX {
        return (Some(win), second, span);
    }
    let gap = |d: u64| i32::try_from(d.min(MAX_EDIT_GAP)).unwrap_or(0);
    if let Some((aln, c, lead)) = best {
        let margin = gap(win_cost - c).min(lead).max(0);
        let runner_up = aln.chain_score.saturating_sub(margin);
        return (Some(aln), runner_up, span);
    }
    let runner_up = second.max(
        win.chain_score
            .saturating_sub(gap(min_cost.saturating_sub(win_cost))),
    );
    (Some(win), runner_up, span)
}
