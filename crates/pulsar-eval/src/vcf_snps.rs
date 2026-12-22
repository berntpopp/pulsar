//! `--vcf` SNPs for the dual-allele index, plus what gene ASE needs to orient them: the unphased
//! het sites, the phase sets (`FORMAT/PS`) and the second ALT of `1/2` genotypes.

use std::collections::BTreeSet;
use std::path::Path;

use pulsar_core::aligner::{HOM_ALT_FLAG, IndexSnp, VariantSplicedIndex};
use pulsar_io::vcf::{VcfVariantSet, read_vcf_variants_for_sample};
use rustc_hash::FxHashMap;

use crate::real_data::EvalError;

/// Het phasing of one contig's SNPs, every list sorted by position (see the `IndexedChrom` fields
/// `unphased_het_snps`, `het_phase_sets` and `het_second_alts`).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct ContigHetPhasing {
    pub unphased: Vec<u32>,
    pub phase_sets: Vec<(u32, u32)>,
    pub second_alts: Vec<(u32, u8)>,
}

/// Per contig id, ascending: [`ContigHetPhasing`].
pub type HetPhasing = Vec<(u8, ContigHetPhasing)>;

/// Load VCF SNPs mapped onto `map` as [`IndexSnp`]s, plus the phasing of the het ones.
///
/// # Errors
/// As [`load_snps_for_sample`].
#[expect(clippy::implicit_hasher, reason = "VCF loader")]
pub fn load_snps(
    vcf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    load_snps_for_sample(vcf, None, map)
}

/// Load VCF SNPs for an optional `sample` column (`--vcf-sample <SM>`).
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read or the requested sample is absent/ambiguous.
#[expect(clippy::implicit_hasher, clippy::print_stderr, reason = "VCF loader")]
pub fn load_snps_for_sample(
    vcf: &Path,
    sample: Option<&str>,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    let set = read_vcf_variants_for_sample(vcf, sample)?;
    let has_vcf_chroms = !set.snps_by_chrom.is_empty();
    let mut phasing: HetPhasing = (set.snps_by_chrom.keys())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .filter_map(|c| Some((*map.get(c)?, contig_het_phasing(&set, c))))
        .collect();
    phasing.sort_unstable_by_key(|(c, _)| *c);
    let mut snps = Vec::new();
    for (chrom, list) in set.snps_by_chrom {
        if let Some(&chrom_id) = map.get(&chrom) {
            let hom = set.hom_alt_by_chrom.get(&chrom);
            snps.extend(list.into_iter().map(|(pos_0b, _, alt)| {
                let is_hom = hom.is_some_and(|v| v.binary_search(&pos_0b).is_ok());
                IndexSnp {
                    chrom_id,
                    pos_0b,
                    alt_base: alt | if is_hom { HOM_ALT_FLAG } else { 0 },
                }
            }));
        }
    }
    if has_vcf_chroms && snps.is_empty() {
        eprintln!("warning: VCF {} had 0 matched FASTA contigs", vcf.display());
    }
    Ok((snps, phasing))
}

fn contig_het_phasing(set: &VcfVariantSet, chrom: &str) -> ContigHetPhasing {
    let unphased = set.unphased_het_by_chrom.get(chrom);
    let mut out = ContigHetPhasing {
        unphased: unphased.cloned().unwrap_or_default(),
        phase_sets: (set.phase_set_by_chrom.get(chrom).cloned()).unwrap_or_default(),
        second_alts: Vec::new(),
    };
    out.unphased.sort_unstable();
    out.unphased.dedup();
    out.phase_sets.sort_unstable();
    out.phase_sets.dedup_by_key(|e| e.0);
    let hom = set.hom_alt_by_chrom.get(chrom);
    if let Some(snps) = set.snps_by_chrom.get(chrom) {
        out.second_alts = second_alts(snps, |p| {
            hom.is_none_or(|h| h.binary_search(&p).is_err())
                .then(|| out.unphased.binary_search(&p).is_err())
        });
    }
    out
}

/// The second ALT of each het SNP listed with two (`1/2`, or its split `bcftools norm -m-` rows).
/// The index keeps a site's first ALT, so "second" is the first later one with another base; at a
/// phased site it must be on the other haplotype (the letter case holds the haplotype).
/// `phased(pos)` is `None` for a hom-ALT site.
fn second_alts(snps: &[(u32, u8, u8)], phased: impl Fn(u32) -> Option<bool>) -> Vec<(u32, u8)> {
    let mut by_pos: Vec<(u32, u8)> = snps.iter().map(|&(p, _, alt)| (p, alt)).collect();
    by_pos.sort_by_key(|e| e.0); // stable: file order within a site
    (by_pos.chunk_by(|a, b| a.0 == b.0))
        .filter(|site| site.len() > 1)
        .filter_map(|site| {
            let (pos, first) = site[0];
            let is_phased = phased(pos)?;
            let &(_, alt) = (site[1..].iter()).find(|e| !e.1.eq_ignore_ascii_case(&first))?;
            let opposite = alt.is_ascii_lowercase() != first.is_ascii_lowercase();
            (opposite || !is_phased).then(|| (pos, alt.to_ascii_uppercase()))
        })
        .collect()
}

/// Mark the VCF's unphased het SNPs, het phase sets and second ALTs on the built index.
pub fn set_het_phasing(index: &mut VariantSplicedIndex, phasing: HetPhasing) {
    for (cid, p) in phasing {
        if let Some(chr) = index.chroms.get_mut(usize::from(cid)) {
            chr.unphased_het_snps = p.unphased;
            chr.het_phase_sets = p.phase_sets;
            chr.het_second_alts = p.second_alts;
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// Load VCF `rows` (`POS REF ALT GT`) on a 100-bp contig of repeated `ACGT`.
    fn load(
        name: &str,
        rows: &[(u32, &str, &str, &str)],
    ) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        );
        for (pos, r, a, gt) in rows {
            let _ = writeln!(text, "c\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT\t{gt}");
        }
        let p = std::env::temp_dir().join(format!("pulsar_{name}_{}.vcf", std::process::id()));
        std::fs::write(&p, text).unwrap();
        let map = std::iter::once(("c".to_owned(), 0u8)).collect();
        let out = load_snps(&p, &map);
        std::fs::remove_file(&p).unwrap();
        out
    }

    #[test]
    fn second_alt_of_a_het_site_is_kept_for_ase() {
        let rows = [
            (1, "A", "C,G", "1|2"),
            (2, "C", "T,A", "1/2"),
            (3, "G", "A", "0/1"),
        ];
        let (snps, phasing) = load("alt2", &rows).unwrap();
        assert_eq!(snps.len(), 5);
        assert_eq!(phasing[0].1.second_alts, [(0, b'G'), (1, b'A')]);
        assert_eq!(phasing[0].1.unphased, [1, 2]);
        // A phased site alone, without `FORMAT/PS`.
        let (_, phasing) = load("alt2ps", &rows[..1]).unwrap();
        assert_eq!(phasing[0].1.second_alts, [(0, b'G')]);
    }
}
