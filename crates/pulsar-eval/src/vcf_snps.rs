//! `--vcf` SNPs for the dual-allele index, the unphased het sites gene ASE must not orient, and the
//! phase sets (`FORMAT/PS`) that bound haplotype orientation.

use std::path::Path;

use pulsar_core::aligner::{IndexSnp, VariantSplicedIndex};
use pulsar_io::vcf::read_vcf_variants_for_sample;
use rustc_hash::FxHashMap;

use crate::real_data::EvalError;

/// Per contig id: sorted unphased (`0/1`) het positions and sorted `(pos, PS)` of phased hets
/// (see `IndexedChrom::unphased_het_snps` / `het_phase_sets`).
pub type HetPhasing = Vec<(u8, Vec<u32>, Vec<(u32, u32)>)>;

/// Load VCF biallelic SNPs mapped onto `map` as [`IndexSnp`]s, plus the unphased het positions
/// (never oriented by gene ASE) and the phase set of each phased het.
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read.
#[expect(clippy::implicit_hasher, reason = "VCF loader")]
pub fn load_snps(
    vcf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    load_snps_for_sample(vcf, None, map)
}

/// Load VCF biallelic SNPs for an optional `sample` column (`--vcf-sample <SM>`).
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read or the requested sample is absent/ambiguous.
#[expect(clippy::implicit_hasher, clippy::print_stderr, reason = "VCF loader")]
pub fn load_snps_for_sample(
    vcf: &Path,
    sample: Option<&str>,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    let vcf_set = read_vcf_variants_for_sample(vcf, sample)?;
    let chroms = vcf_set.unphased_het_by_chrom.keys();
    let mut phasing: HetPhasing = chroms
        .chain(vcf_set.phase_set_by_chrom.keys())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .filter_map(|c| {
            let mut v = vcf_set
                .unphased_het_by_chrom
                .get(c)
                .cloned()
                .unwrap_or_default();
            let mut ps = vcf_set
                .phase_set_by_chrom
                .get(c)
                .cloned()
                .unwrap_or_default();
            v.sort_unstable();
            v.dedup();
            ps.sort_unstable();
            ps.dedup_by_key(|e| e.0);
            Some((*map.get(c)?, v, ps))
        })
        .collect();
    phasing.sort_unstable_by_key(|(c, _, _)| *c);
    let has_vcf_chroms = !vcf_set.snps_by_chrom.is_empty();
    let mut snps = Vec::new();
    for (chrom, list) in vcf_set.snps_by_chrom {
        if let Some(&cid) = map.get(&chrom) {
            let hom = vcf_set.hom_alt_by_chrom.get(&chrom);
            snps.extend(list.into_iter().map(|(pos_0b, _, alt)| {
                let flag = if hom.is_some_and(|v| v.binary_search(&pos_0b).is_ok()) {
                    pulsar_core::aligner::HOM_ALT_FLAG
                } else {
                    0
                };
                IndexSnp {
                    chrom_id: cid,
                    pos_0b,
                    alt_base: alt | flag,
                }
            }));
        }
    }
    if has_vcf_chroms && snps.is_empty() {
        eprintln!("warning: VCF {} had 0 matched FASTA contigs", vcf.display());
    }
    Ok((snps, phasing))
}

/// Mark the VCF's unphased het SNPs and het phase sets on the built index.
pub fn set_het_phasing(index: &mut VariantSplicedIndex, phasing: HetPhasing) {
    for (cid, v, ps) in phasing {
        if let Some(chr) = index.chroms.get_mut(usize::from(cid)) {
            (chr.unphased_het_snps, chr.het_phase_sets) = (v, ps);
        }
    }
}
