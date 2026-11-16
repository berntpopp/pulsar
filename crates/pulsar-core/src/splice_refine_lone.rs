//! Long-read junction precision (`#365`, `junction.drop_lone_noncanon`): on simulated `ONT cDNA`
//! truth ~half of the false novel junctions have 1 read, a non-canonical motif, and no supported or
//! annotated junction within 10 bp, so [`super::snap_noisy_long_junctions`] cannot snap them. Such a
//! junction is removed by soft-clipping the shorter side of the read (the CIGAR is re-derived).

use rayon::prelude::*;

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{is_canonical_splice_motif, sync_junction_anchors};
use crate::splice_refine::{JuncCountMap, build_consensus_junctions};
use crate::splicing::{AlignedSpan, CandidateJunction};

/// A supported or annotated junction this close (donor + acceptor shift, bp) keeps a lone junction.
const LONE_NEIGHBOUR_BP: u32 = 10;

/// Soft-clip the shorter side of every lone non-canonical novel junction; returns how many were
/// dropped. Touched alignments are marked dirty (`nm = u32::MAX`, empty CIGAR) for the refresh.
pub(crate) fn drop_lone_noncanonical_junctions(
    index: &VariantSplicedIndex,
    alignments: &mut [Option<LongReadAlignment>],
) -> usize {
    let (counts, _) = build_consensus_junctions(index, alignments);
    let mut support: Vec<(u8, u32, u32)> = counts
        .iter()
        .filter(|&(_, &(c, _))| c >= 2)
        .map(|(&k, _)| k)
        .collect();
    support.sort_unstable();
    alignments
        .par_iter_mut()
        .flatten()
        .filter(|a| a.junctions.len() + 1 == a.spans.len())
        .map(|aln| {
            let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) else {
                return 0;
            };
            let (cid, mut dropped) = (aln.chrom_id, 0usize);
            let lone = |j: &CandidateJunction| is_lone(chr, cid, j, (&counts, &support));
            while let Some(k) = aln.junctions.iter().position(lone) {
                clip_shorter_side(aln, k);
                dropped += 1;
            }
            if dropped > 0 {
                sync_junction_anchors(&aln.spans, &mut aln.junctions);
                (aln.cigar, aln.nm) = (Vec::new(), u32::MAX);
            }
            dropped
        })
        .sum()
}

fn is_lone(
    chr: &IndexedChrom,
    cid: u8,
    j: &CandidateJunction,
    (counts, support): (&JuncCountMap, &[(u8, u32, u32)]),
) -> bool {
    let (d, a) = (j.donor_pos, j.acceptor_pos);
    let lo = support.partition_point(|&k| k < (cid, d.saturating_sub(LONE_NEIGHBOUR_BP), 0));
    counts.get(&(cid, d, a)).is_some_and(|c| c.0 == 1)
        && !is_canonical_splice_motif(&chr.ref_seq, d, a)
        && !support[lo..]
            .iter()
            .take_while(|&&(c, sd, _)| c == cid && sd <= d.saturating_add(LONE_NEIGHBOUR_BP))
            .any(|&(_, sd, sa)| sd.abs_diff(d) + sa.abs_diff(a) <= LONE_NEIGHBOUR_BP)
}

/// Drop junction `k` with the spans on its side holding fewer reference bases; the query bound moves
/// in by that many bases (a hint: the CIGAR refresh re-finds the clipped end).
fn clip_shorter_side(aln: &mut LongReadAlignment, k: usize) {
    let len = |s: &[AlignedSpan]| s.iter().map(|x| x.end - x.start).sum::<u32>();
    let (left, right) = (len(&aln.spans[..=k]), len(&aln.spans[k + 1..]));
    if left <= right {
        aln.spans.drain(..=k);
        aln.junctions.drain(..=k);
        aln.q_start = aln.q_start.saturating_add(left).min(aln.q_end);
    } else {
        aln.spans.truncate(k + 1);
        aln.junctions.truncate(k);
        aln.q_end = aln.q_end.saturating_sub(right).max(aln.q_start);
    }
    (aln.start, aln.end) = (
        aln.spans.first().map_or(aln.start, |s| s.start),
        aln.spans.last().map_or(aln.end, |s| s.end),
    );
}
