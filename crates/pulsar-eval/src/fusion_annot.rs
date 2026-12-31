//! Gene annotation of `--out-fusions` breakpoints (#364): which GTF genes contain a breakpoint and
//! how far it lies from the nearest annotated splice site (an internal exon boundary).

use pulsar_core::quant::QuantTranscript;
use pulsar_core::splicing::SpliceStrand;

/// Per-contig gene spans and splice sites of the GTF (empty without `--gtf`).
#[derive(Debug, Clone, Default)]
pub struct FusionAnnot {
    /// Per contig: `(start, end, gene)` sorted, `gene` indexing `names`.
    spans: Vec<Vec<(u32, u32, usize)>>,
    /// Per contig: the longest gene span (bounds the backward scan of [`Self::genes_at`]).
    max_len: Vec<u32>,
    /// Per contig: sorted, deduplicated intron starts and ends (0-based; an exon end and the next
    /// exon start of a transcript; transcript starts and ends are not splice sites).
    sites: Vec<Vec<u32>>,
    names: Vec<String>,
    /// Per gene: its GTF strand.
    strands: Vec<SpliceStrand>,
}

impl FusionAnnot {
    /// Gene spans (union of each gene's transcripts per contig) and splice sites of `txs`.
    #[must_use]
    pub fn new(n_contigs: usize, txs: &[QuantTranscript]) -> Self {
        let mut a = Self {
            spans: vec![Vec::new(); n_contigs],
            max_len: vec![0; n_contigs],
            sites: vec![Vec::new(); n_contigs],
            names: Vec::new(),
            strands: Vec::new(),
        };
        let mut by_gene = std::collections::BTreeMap::new();
        for t in txs {
            let c = usize::from(t.chrom_id);
            let (Some(b), Some(lo), Some(hi)) = (
                a.sites.get_mut(c),
                t.exons.iter().map(|e| e.0).min(),
                t.exons.iter().map(|e| e.1).max(),
            ) else {
                continue;
            };
            let mut ex = t.exons.clone();
            ex.sort_unstable();
            b.extend(ex.windows(2).flat_map(|w| [w[0].1, w[1].0]));
            let span = by_gene.entry((t.gene_id.as_str(), c)).or_insert((
                lo,
                hi,
                t.gene_name.as_str(),
                t.strand,
            ));
            (span.0, span.1) = (span.0.min(lo), span.1.max(hi));
        }
        for ((_, c), (lo, hi, name, strand)) in by_gene {
            a.spans[c].push((lo, hi, a.names.len()));
            a.max_len[c] = a.max_len[c].max(hi - lo);
            a.names.push(name.to_owned());
            a.strands.push(strand);
        }
        a.spans.iter_mut().for_each(|v| v.sort_unstable());
        for b in &mut a.sites {
            b.sort_unstable();
            b.dedup();
        }
        a
    }

    /// `true` without GTF genes (gene-based filters then do not apply).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// Sorted indices of the genes whose span contains the 0-based `pos` (a breakpoint at a span's
    /// exclusive end counts too: an exon end is a 5' partner's breakpoint).
    #[must_use]
    pub fn genes_at(&self, contig: u8, pos: u32) -> Vec<usize> {
        let c = usize::from(contig);
        let (Some(v), Some(&ml)) = (self.spans.get(c), self.max_len.get(c)) else {
            return Vec::new();
        };
        let lo = v.partition_point(|s| s.0 < pos.saturating_sub(ml));
        let hi = v.partition_point(|s| s.0 <= pos);
        let mut g: Vec<usize> = v[lo..hi]
            .iter()
            .filter(|s| s.1 >= pos)
            .map(|s| s.2)
            .collect();
        g.sort_unstable();
        g
    }

    /// `true` if a gene at `pos` lies on `strand`.
    #[must_use]
    pub fn has_gene_on(&self, contig: u8, pos: u32, strand: SpliceStrand) -> bool {
        (self.genes_at(contig, pos).into_iter()).any(|g| self.strands.get(g) == Some(&strand))
    }

    /// Gene name (or id) of a [`Self::genes_at`] index.
    #[must_use]
    pub fn name(&self, gene: usize) -> &str {
        self.names.get(gene).map_or(".", String::as_str)
    }

    /// Distance of `pos` from the nearest splice site on `contig` (`u32::MAX` without one).
    #[must_use]
    pub fn splice_site_dist(&self, contig: u8, pos: u32) -> u32 {
        let Some(v) = self.sites.get(usize::from(contig)) else {
            return u32::MAX;
        };
        let i = v.partition_point(|&b| b < pos);
        let near = |j: usize| v.get(j).map(|&b| b.abs_diff(pos));
        [i.checked_sub(1).and_then(near), near(i)]
            .into_iter()
            .flatten()
            .min()
            .unwrap_or(u32::MAX)
    }
}

#[cfg(test)]
mod tests {
    use super::{FusionAnnot, QuantTranscript, SpliceStrand};

    fn tx(gene: &str, chrom_id: u8, exons: Vec<(u32, u32)>) -> QuantTranscript {
        QuantTranscript {
            transcript_id: format!("{gene}.t"),
            gene_id: gene.to_owned(),
            gene_name: format!("{gene}n"),
            chrom_id,
            strand: SpliceStrand::Forward,
            exons,
        }
    }

    #[test]
    fn genes_and_exon_boundaries_at_breakpoints() {
        let txs = [
            tx("A", 0, vec![(100, 200), (300, 400)]),
            tx("A", 0, vec![(150, 200), (500, 600)]),
            tx("B", 0, vec![(550, 900)]),
            tx("C", 1, vec![(10, 20)]),
        ];
        let a = FusionAnnot::new(2, &txs);
        assert!(!a.is_empty() && FusionAnnot::default().is_empty());
        let names = |c, p| {
            a.genes_at(c, p)
                .into_iter()
                .map(|g| a.name(g).to_owned())
                .collect::<Vec<_>>()
        };
        assert_eq!(names(0, 100), ["An"]);
        assert_eq!(names(0, 580), ["An", "Bn"]);
        assert_eq!(names(0, 600), ["An", "Bn"]);
        assert!(names(0, 950).is_empty() && names(0, 99).is_empty());
        assert_eq!(names(1, 15), ["Cn"]);
        assert_eq!(names(7, 15), Vec::<String>::new());
        // Splice sites 200/300 (A.t #1) and 200/500 (A.t #2); C (one exon) has none.
        assert_eq!(a.splice_site_dist(0, 203), 3);
        assert_eq!(a.splice_site_dist(0, 297), 3);
        assert_eq!(a.splice_site_dist(0, 0), 200);
        assert_eq!(a.splice_site_dist(0, 1000), 500);
        assert_eq!(a.splice_site_dist(1, 15), u32::MAX);
        assert_eq!(a.splice_site_dist(9, 0), u32::MAX);
    }
}
