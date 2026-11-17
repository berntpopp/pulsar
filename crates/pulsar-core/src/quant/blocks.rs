//! Block-level gene assignment (`#368`): a fragment's aligned blocks, not its span, decide which
//! genes' exons it overlaps, so an intron or the unsequenced insert between mates never makes it
//! overlap (or be ambiguous with) a gene there.

use super::{BIN_SHIFT, GeneFragmentCounts, GeneQuantIndex, exon_overlap, mark_seen};
use crate::aligner::FragmentLocus;
use crate::splicing::{AlignedSpan, SpliceStrand};

/// A fragment's locus and its assigned gene (`None`: unassigned).
pub(crate) type AssignedLocus = (FragmentLocus, Option<u32>);

/// `--library-strand` (#368): a stranded fragment never counts for an antisense gene.
pub(super) fn strand_compatible(frag: SpliceStrand, gene: SpliceStrand) -> bool {
    frag == SpliceStrand::Unknown || gene == SpliceStrand::Unknown || gene == frag
}

impl GeneQuantIndex {
    /// Gene of a fragment on `loc.chrom_id`/`loc.strand` whose union exons overlap its aligned
    /// `blocks` (both mates) the most; ties prefer a multi-exon gene, then the first candidate.
    /// `None` when no exon overlaps a block, or under [`Self::drop_ambiguous`] when exons of two
    /// or more genes do.
    pub(crate) fn lookup_blocks_gene<'a, I>(&self, loc: &FragmentLocus, blocks: &I) -> Option<u32>
    where
        I: Iterator<Item = &'a AlignedSpan> + Clone,
    {
        let (mut seen, mut n_seen) = ([u32::MAX; 16], 0usize);
        let (mut best, mut first, mut amb) = (None::<((u32, u32), u32)>, None::<u32>, false);
        for b in blocks.clone().filter(|b| b.end > b.start) {
            for bin in (b.start >> BIN_SHIFT)..=((b.end - 1) >> BIN_SHIFT) {
                for &g_idx in self.bin_candidates(loc.chrom_id, bin) {
                    let gene = &self.genes[g_idx as usize];
                    if !mark_seen(&mut seen, &mut n_seen, g_idx)
                        || !strand_compatible(loc.strand, gene.strand)
                    {
                        continue;
                    }
                    let ex = &gene.union_exons;
                    let ov: u32 = blocks
                        .clone()
                        .map(|b| exon_overlap(ex, b.start, b.end))
                        .sum();
                    if ov == 0 {
                        continue;
                    }
                    amb |= *first.get_or_insert(g_idx) != g_idx;
                    let key = (ov, u32::from(ex.len() > 1));
                    if best.is_none_or(|(b_key, _)| key > b_key) {
                        best = Some((key, g_idx));
                    }
                }
            }
        }
        best.filter(|_| !self.drop_ambiguous || !amb)
            .map(|(_, idx)| idx)
    }

    /// Fold fragments with already-assigned genes into `acc`: integer sums, so any chunking gives
    /// identical totals. `frags.len()` counts every fragment, mapped or not.
    pub(crate) fn fold_assigned(
        &self,
        acc: &mut GeneFragmentCounts,
        frags: &[Option<AssignedLocus>],
    ) {
        acc.fragments += frags.len();
        if self.genes.is_empty() {
            return;
        }
        acc.raw.resize(self.genes.len(), 0);
        acc.spliced.resize(self.genes.len(), 0);
        for (loc, gene) in frags.iter().flatten() {
            if let Some(g) = gene.map(|g| g as usize) {
                acc.raw[g] += 1;
                acc.spliced[g] += u32::from(loc.is_spliced);
            }
            // mean fragment length from unspliced `50..=800` bp spans
            let sp = loc.end.saturating_sub(loc.start);
            if !loc.is_spliced && (50..=800).contains(&sp) {
                acc.fld = (acc.fld.0 + u64::from(sp), acc.fld.1 + 1);
            }
        }
    }
}
