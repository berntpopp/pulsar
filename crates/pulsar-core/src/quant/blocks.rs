//! Block-level gene assignment (`#368`): a fragment's aligned blocks, not its span, decide which
//! genes' exons it overlaps, so an intron or the unsequenced insert between mates never makes it
//! overlap (or be ambiguous with) a gene there.

use std::cmp::Reverse;

use super::{BIN_SHIFT, GeneFragmentCounts, GeneQuantIndex, exon_overlap, mark_seen};
use crate::aligner::FragmentLocus;
use crate::aligner_mate::{MAX_MATE_SPANS, MateAlignment};
use crate::splicing::SpliceStrand;

/// A fragment's locus and its assigned gene (`None`: unassigned).
pub(crate) type AssignedLocus = (FragmentLocus, Option<u32>);

/// `--library-strand` (#368): a stranded fragment never counts for an antisense gene.
fn strand_compatible(frag: SpliceStrand, gene: SpliceStrand) -> bool {
    frag == SpliceStrand::Unknown || gene == SpliceStrand::Unknown || gene == frag
}

impl GeneQuantIndex {
    /// Gene of a fragment on `loc.chrom_id`/`loc.strand` whose union exons overlap its aligned
    /// `blocks` (`[start, end)`, sorted and disjoint) the most; ties prefer a multi-exon gene, then
    /// the lower gene index. `None` when no exon overlaps a block, or under
    /// [`Self::drop_ambiguous`] when exons of two or more genes do (featureCounts' rule).
    #[must_use]
    pub fn lookup_blocks_gene(&self, loc: &FragmentLocus, blocks: &[(u32, u32)]) -> Option<u32> {
        let (gene, ambiguous) = self.best_blocks_gene(loc, blocks);
        gene.filter(|_| !self.drop_ambiguous || !ambiguous)
    }

    /// The gene with the largest overlap, and whether exons of two or more genes overlap `blocks`.
    fn best_blocks_gene(&self, loc: &FragmentLocus, blocks: &[(u32, u32)]) -> (Option<u32>, bool) {
        debug_assert!(blocks.windows(2).all(|w| w[0].1 <= w[1].0), "{blocks:?}");
        let (mut seen, mut n_seen) = ([u32::MAX; 16], 0usize);
        let (mut best, mut first, mut amb) = (None, None::<u32>, false);
        for &(s, e) in blocks.iter().filter(|b| b.1 > b.0) {
            for bin in (s >> BIN_SHIFT)..=((e - 1) >> BIN_SHIFT) {
                for &g_idx in self.bin_candidates(loc.chrom_id, bin) {
                    let gene = &self.genes[g_idx as usize];
                    if !mark_seen(&mut seen, &mut n_seen, g_idx)
                        || !strand_compatible(loc.strand, gene.strand)
                    {
                        continue;
                    }
                    let ex = &gene.union_exons;
                    let ov: u32 = blocks.iter().map(|&(s, e)| exon_overlap(ex, s, e)).sum();
                    if ov == 0 {
                        continue;
                    }
                    amb |= *first.get_or_insert(g_idx) != g_idx;
                    let key = (ov, ex.len() > 1, Reverse(g_idx));
                    best = best.max(Some(key));
                }
            }
        }
        (best.map(|(.., Reverse(g_idx))| g_idx), amb)
    }

    /// [`Self::lookup_blocks_gene`] for the merged mates.
    pub(crate) fn lookup_mates_gene(
        &self,
        loc: &FragmentLocus,
        mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    ) -> Option<u32> {
        let (gene, ambiguous) = self.best_mates_gene(loc, mates);
        gene.filter(|_| !self.drop_ambiguous || !ambiguous)
    }

    /// [`Self::best_blocks_gene`] over the union of the merged mates' aligned blocks, so bases
    /// both mates cover count once.
    pub(crate) fn best_mates_gene(
        &self,
        loc: &FragmentLocus,
        mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    ) -> (Option<u32>, bool) {
        let mut blocks = [(0u32, 0u32); 2 * MAX_MATE_SPANS];
        let mut n = 0;
        for sp in [mates.0, mates.1]
            .into_iter()
            .flatten()
            .flat_map(MateAlignment::spans_slice)
        {
            (blocks[n], n) = ((sp.start, sp.end), n + 1);
        }
        let blocks = &mut blocks[..n];
        blocks.sort_unstable();
        let mut m = 0;
        for i in 0..blocks.len() {
            if m > 0 && blocks[i].0 <= blocks[m - 1].1 {
                blocks[m - 1].1 = blocks[m - 1].1.max(blocks[i].1);
            } else {
                (blocks[m], m) = (blocks[i], m + 1);
            }
        }
        self.best_blocks_gene(loc, &blocks[..m])
    }

    /// Fold fragments with already-assigned genes into `acc`: integer sums, so any chunking gives
    /// identical totals. Every item counts as a fragment, mapped (`Some`) or not.
    pub(crate) fn fold_assigned(
        &self,
        acc: &mut GeneFragmentCounts,
        frags: impl IntoIterator<Item = Option<AssignedLocus>>,
    ) {
        acc.raw.resize(self.genes.len(), 0);
        acc.spliced.resize(self.genes.len(), 0);
        for f in frags {
            acc.fragments += 1;
            let Some((loc, gene)) = f else { continue };
            if let Some(g) = gene.map(|g| g as usize) {
                acc.raw[g] += 1;
                acc.spliced[g] += u32::from(loc.is_spliced);
            }
            // The mean fragment length deliberately uses the span (insert size), not the blocks.
            let sp = loc.end.saturating_sub(loc.start);
            if !loc.is_spliced && (50..=800).contains(&sp) {
                acc.fld = (acc.fld.0 + u64::from(sp), acc.fld.1 + 1);
            }
        }
    }
}
