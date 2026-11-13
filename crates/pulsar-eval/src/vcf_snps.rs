//! `--vcf` SNPs for the dual-allele index, and the unphased het sites gene ASE must not orient.

use std::path::Path;

use pulsar_core::aligner::{IndexSnp, VariantSplicedIndex};
use pulsar_io::vcf::read_vcf_variants;
use rustc_hash::FxHashMap;

use crate::real_data::EvalError;

/// Unphased (`0/1`) het SNP positions per contig id, sorted (see `IndexedChrom::unphased_het_snps`).
pub type UnphasedHets = Vec<(u8, Vec<u32>)>;

/// Load VCF biallelic SNPs mapped onto `map` as [`IndexSnp`]s, plus the unphased het positions,
/// which gene ASE must not orient.
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read.
#[expect(clippy::implicit_hasher, clippy::print_stderr, reason = "VCF loader")]
pub fn load_snps(
    vcf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexSnp>, UnphasedHets), EvalError> {
    let vcf_set = read_vcf_variants(vcf)?;
    let mut unphased: UnphasedHets = vcf_set
        .unphased_het_by_chrom
        .iter()
        .filter_map(|(c, v)| {
            let mut v = v.clone();
            v.sort_unstable();
            v.dedup();
            Some((*map.get(c)?, v))
        })
        .collect();
    unphased.sort_unstable_by_key(|(c, _)| *c);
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
    Ok((snps, unphased))
}

/// Mark the VCF's unphased het SNPs on the built index.
pub fn set_unphased_hets(index: &mut VariantSplicedIndex, unphased: UnphasedHets) {
    for (cid, v) in unphased {
        if let Some(chr) = index.chroms.get_mut(usize::from(cid)) {
            chr.unphased_het_snps = v;
        }
    }
}
