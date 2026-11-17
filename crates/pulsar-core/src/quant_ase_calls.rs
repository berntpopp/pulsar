//! Gene ASE site options (`#370`): credit a het site to every gene with an exon over it
//! (`align.ase_overlap_all`), and turn inline-genotyper `0/1` SNV calls into unphased ASE sites
//! when no `--vcf` is given (`align.ase_from_calls`), minus RNA-editing-pattern sites (ADAR; APOBEC1 in its `WCA` context).

use crate::aligner::VariantSplicedIndex;
use crate::quant::{BIN_SHIFT, GeneQuantIndex, exon_overlap};
use crate::quant_diff::CalledVariant;
use crate::short_vcf::{GenotypeCall, ShortVcfRecord};
use crate::splicing::SpliceStrand;

impl GeneQuantIndex {
    /// Genes credited with a het site at `pos_0b`: [`Self::lookup_pos`]'s pick, or under
    /// `ase_overlap_all` every gene with an exon covering the site (sorted; the pick when none does).
    #[must_use]
    pub(crate) fn ase_site_genes(&self, chrom_id: u8, pos_0b: u32) -> Vec<u32> {
        let pick = self.lookup_pos(chrom_id, pos_0b);
        if !self.ase_overlap_all {
            return pick.into_iter().collect();
        }
        let mut genes: Vec<u32> = (self.bin_candidates(chrom_id, pos_0b >> BIN_SHIFT))
            .iter()
            .copied()
            .filter(|&g| exon_overlap(&self.genes[g as usize].union_exons, pos_0b, pos_0b + 1) > 0)
            .collect();
        genes.sort_unstable();
        genes.dedup();
        if genes.is_empty() {
            genes.extend(pick);
        }
        genes
    }

    /// A>G is the `+`-strand ADAR A-to-I editing signature and T>C its `-`-strand mirror; C>T / G>A
    /// is the APOBEC1 C-to-U one, but only in its preferred `WCA` context on that strand (5' A/U,
    /// 3' A; Rosenberg et al. 2011), since same-strand C>T is also the commonest true het. Such a
    /// site is kept only when every gene credited with it lies on the other strand.
    fn is_editing_pattern(&self, r: &ShortVcfRecord, seq: &[u8]) -> bool {
        let base = |p: Option<u32>| {
            p.and_then(|p| seq.get(p as usize))
                .map(u8::to_ascii_uppercase)
        };
        let (prev, next) = (base(r.pos_0b.checked_sub(1)), base(r.pos_0b.checked_add(1)));
        let w = |b: Option<u8>| matches!(b, Some(b'A' | b'T'));
        let safe_strand = match (
            r.ref_base.to_ascii_uppercase(),
            r.alt_base.to_ascii_uppercase(),
        ) {
            (b'A', b'G') => SpliceStrand::Reverse,
            (b'T', b'C') => SpliceStrand::Forward,
            (b'C', b'T') if w(prev) && next == Some(b'A') => SpliceStrand::Reverse,
            (b'G', b'A') if w(next) && prev == Some(b'T') => SpliceStrand::Forward,
            _ => return false,
        };
        let genes = self.ase_site_genes(r.chrom_id, r.pos_0b);
        genes.is_empty()
            || genes
                .iter()
                .any(|&g| self.genes[g as usize].strand != safe_strand)
    }

    /// Unphased (`0/1`) ASE sites from inline-genotyper het SNV calls, editing-pattern sites dropped
    /// (`index` gives the reference context of each site).
    #[must_use]
    pub fn ase_calls_from_genotyper(
        &self,
        index: &VariantSplicedIndex,
        recs: &[ShortVcfRecord],
    ) -> Vec<CalledVariant> {
        let seq = |c: u8| {
            index
                .chroms
                .get(usize::from(c))
                .map_or(&[][..], |c| &c.ref_seq[..])
        };
        recs.iter()
            .filter(|r| r.gt == GenotypeCall::Het && !self.is_editing_pattern(r, seq(r.chrom_id)))
            .map(|r| CalledVariant {
                chrom_id: r.chrom_id,
                pos_0b: r.pos_0b,
                ref_allele: vec![r.ref_base],
                alt_allele: vec![r.alt_base],
                ref_count: r.ref_count,
                alt_count: r.alt_count,
                gq: r.gq,
                ..CalledVariant::default()
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::IndexContig;
    use crate::quant::QuantTranscript;
    use crate::quant_diff::accumulate_combined_ase;

    /// `GA` (`+`, exon `10_000..11_000`) and `GB` (`-`, exon `10_500..11_500`) share
    /// `10_500..11_000`; `GC` (`+`) lies alone at `20_000..21_000`.
    fn overlapping(all: bool) -> GeneQuantIndex {
        let tx = |id: &str, strand, exons| QuantTranscript {
            transcript_id: format!("T{id}"),
            gene_id: id.into(),
            gene_name: id.into(),
            chrom_id: 0,
            strand,
            exons,
        };
        let mut idx = GeneQuantIndex::build(
            1,
            &[
                tx("GA", SpliceStrand::Forward, vec![(10_000, 11_000)]),
                tx("GB", SpliceStrand::Reverse, vec![(10_500, 11_500)]),
                tx("GC", SpliceStrand::Forward, vec![(20_000, 21_000)]),
            ],
        );
        idx.ase_overlap_all = all;
        idx
    }

    fn het(pos_0b: u32, ref_base: u8, alt_base: u8) -> ShortVcfRecord {
        ShortVcfRecord {
            chrom_id: 0,
            pos_0b,
            ref_base,
            alt_base,
            ref_count: 4,
            alt_count: 30,
            depth: 34,
            af: 30.0 / 34.0,
            gt: GenotypeCall::Het,
            gq: 50,
            pl: [99, 0, 99],
            is_target_site: false,
        }
    }

    /// Default: a site in the shared exon goes to one gene; `ase_overlap_all` credits both.
    #[test]
    fn overlap_all_credits_every_gene_with_an_exon_at_the_site() {
        let call = CalledVariant {
            pos_0b: 10_700,
            ref_count: 4,
            alt_count: 30,
            ..CalledVariant::default()
        };
        let credited = |all| {
            let ase = accumulate_combined_ase(&overlapping(all), &[], std::slice::from_ref(&call));
            ase.iter().filter(|&&c| c == (30, 4)).count()
        };
        assert_eq!(credited(false), 1);
        assert_eq!(credited(true), 2);
        assert_eq!(overlapping(true).ase_site_genes(0, 10_200), vec![0]);
        assert_eq!(
            overlapping(true).ase_site_genes(0, 15_000),
            overlapping(false).ase_site_genes(0, 15_000)
        );
    }

    /// Reference `G` everywhere except `WCA` / `TGW` (APOBEC1 C-to-U on `+` / `-`) contexts around
    /// the sites at `20_200` and `11_300` / `10_710`.
    fn context_index() -> VariantSplicedIndex {
        let mut seq = vec![b'G'; 51_000];
        for (p, b) in [
            (20_199, b'A'),
            (20_201, b'A'),
            (11_299, b'T'),
            (11_301, b'A'),
        ] {
            seq[p] = b;
        }
        (seq[10_709], seq[10_711]) = (b'T', b'A');
        VariantSplicedIndex::build(
            &[IndexContig {
                name: "c".into(),
                seq,
            }],
            &[],
            &[],
        )
    }

    /// A>G is dropped on a `+` gene and kept on a `-` gene, T>C the reverse; C>T / G>A likewise but
    /// only in the APOBEC1 `WCA` context of that strand; all are dropped where genes of both strands
    /// (or no gene) cover the site; transversions pass.
    #[test]
    fn genotyper_calls_drop_editing_pattern_by_gene_strand() {
        let ctx = context_index();
        let kept = |all, recs: &[ShortVcfRecord]| -> Vec<u32> {
            let idx = overlapping(all);
            idx.ase_calls_from_genotyper(&ctx, recs)
                .iter()
                .map(|c| c.pos_0b)
                .collect()
        };
        let hom = ShortVcfRecord {
            gt: GenotypeCall::HomAlt,
            ..het(20_100, b'C', b'T')
        };
        let recs = [
            het(10_100, b'A', b'G'), // GA (+): editing, dropped
            het(10_101, b'T', b'C'), // GA (+): kept
            het(11_200, b'A', b'G'), // GB (-): kept
            het(11_201, b'T', b'C'), // GB (-): editing, dropped
            het(20_200, b'C', b'T'), // GC (+): APOBEC1 C-to-U in ACA, dropped
            het(20_204, b'C', b'T'), // GC (+): C>T in GCG, kept
            het(20_206, b'G', b'A'), // GC (+): kept
            het(11_300, b'G', b'A'), // GB (-): APOBEC1 in TGA = UCA on `-`, dropped
            het(11_310, b'G', b'A'), // GB (-): G>A in GGG, kept
            het(11_320, b'C', b'T'), // GB (-): kept
            het(20_208, b'C', b'G'), // transversion, not an editing pattern: kept
            het(50_000, b'T', b'C'), // no gene, strand unknown: dropped
            hom,
        ];
        assert_eq!(
            kept(false, &recs),
            vec![10_101, 11_200, 20_204, 20_206, 11_310, 11_320, 20_208]
        );
        // Shared exon: under overlap-all both strands cover it, so every pattern is dropped.
        let shared = [
            het(10_700, b'A', b'G'),
            het(10_701, b'T', b'C'),
            het(10_702, b'G', b'A'),
            het(10_710, b'G', b'A'),
        ];
        assert_eq!(kept(true, &shared), vec![10_702]);
        let calls = overlapping(false).ase_calls_from_genotyper(&ctx, &recs[1..2]);
        assert_eq!(calls[0].phased_h1_h2_counts(), Some((30, 4, None)));
        assert_eq!((calls[0].genotype.as_str(), calls[0].gq), ("0/1", 50));
    }

    /// Both options off (default) are absent from the canonical TOML and provenance JSON, so
    /// default runs keep their config hash; on, they round-trip.
    #[test]
    fn ase_options_default_is_invisible_and_round_trips() {
        use crate::config::PulsarConfig;
        let def = PulsarConfig::default();
        let json = serde_json::to_string(&def).unwrap_or_default();
        assert!(!def.to_toml_string().contains("ase_") && !json.contains("ase_"));
        let mut on = PulsarConfig::default();
        let toml = "[align]\nase_overlap_all = true\nase_from_calls = true\n";
        assert!(on.apply_toml_str(toml).is_ok());
        let mut back = PulsarConfig::default();
        assert!(back.apply_toml_str(&on.to_toml_string()).is_ok());
        assert!(back.align.ase_overlap_all && back.align.ase_from_calls);
    }
}
