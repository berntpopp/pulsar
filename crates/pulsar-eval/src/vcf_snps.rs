//! `--vcf` SNPs for the dual-allele index, checked against the reference, plus what gene ASE needs
//! to orient them: the unphased het sites, the phase sets (`FORMAT/PS`) and the second ALT of
//! `1/2` genotypes.

use std::collections::BTreeSet;
use std::path::Path;

use pulsar_core::aligner::{HOM_ALT_FLAG, IndexContig, IndexSnp, VariantSplicedIndex};
use pulsar_io::error::IoError;
use pulsar_io::vcf::{VcfVariantSet, read_vcf_variants_for_sample};
use rustc_hash::FxHashMap;

use crate::real_data::EvalError;

/// Het phasing of one contig's SNPs, every list sorted by position (see the `IndexedChrom` fields
/// `unphased_het_snps`, `het_phase_sets`, `het_second_alts` and `ungenotyped_snps`).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct ContigHetPhasing {
    pub unphased: Vec<u32>,
    pub phase_sets: Vec<(u32, u32)>,
    pub second_alts: Vec<(u32, u8)>,
    pub ungenotyped: Vec<u32>,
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
    contigs: &[IndexContig],
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    load_snps_for_sample(vcf, None, map, contigs)
}

/// Load VCF SNPs for an optional `sample` column (`--vcf-sample <SM>`). A SNP whose `REF` differs
/// from the reference base is skipped, with one warning that counts them.
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read, the requested sample is absent/ambiguous, or
/// most `REF` alleles disagree with the reference (a VCF of another genome build).
#[expect(clippy::implicit_hasher, clippy::print_stderr, reason = "VCF loader")]
pub fn load_snps_for_sample(
    vcf: &Path,
    sample: Option<&str>,
    map: &FxHashMap<String, u8>,
    contigs: &[IndexContig],
) -> Result<(Vec<IndexSnp>, HetPhasing), EvalError> {
    let mut set = read_vcf_variants_for_sample(vcf, sample)?;
    if set.malformed_rows > 0 {
        let (n, at) = (set.malformed_rows, vcf.display());
        eprintln!("warning: VCF {at}: skipped {n} malformed rows; is the file complete?");
    }
    let has_vcf_chroms = !set.snps_by_chrom.is_empty();
    let mut check = RefCheck::default();
    for (chrom, list) in &mut set.snps_by_chrom {
        if let Some(contig) = map.get(chrom).and_then(|&c| contigs.get(usize::from(c))) {
            list.retain(|&(pos_0b, r, _)| check.keep(contig, pos_0b, r));
        }
    }
    check.report(vcf)?;
    let mut phasing: HetPhasing = (set.snps_by_chrom.keys())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .filter_map(|c| Some((*map.get(c)?, contig_het_phasing(&set, c))))
        .collect();
    phasing.sort_unstable_by_key(|(c, _)| *c);
    if let Some(msg) = site_only_warning(vcf, &phasing) {
        eprintln!("{msg}");
    }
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
    if snps.is_empty() {
        let why = if has_vcf_chroms {
            "had 0 matched FASTA contigs"
        } else {
            "has no SNV of this sample that passes its filters; no known variant is used"
        };
        eprintln!("warning: VCF {} {why}", vcf.display());
    }
    Ok((snps, phasing))
}

/// Tally of VCF `REF` bases against the reference.
#[derive(Debug, Default)]
struct RefCheck {
    compared: usize,
    mismatched: usize,
    /// First mismatch in contig-name order: `(contig, pos_0b, VCF REF, reference base)`.
    example: Option<(String, u32, char, char)>,
}

impl RefCheck {
    /// Compare one SNP; `false` drops it. An `N`/IUPAC reference base says nothing about the build
    /// and is kept (the index skips such sites); a position past the contig end is a mismatch.
    fn keep(&mut self, contig: &IndexContig, pos_0b: u32, vcf_ref: u8) -> bool {
        let base = (contig.seq.get(pos_0b as usize)).map_or(b'-', u8::to_ascii_uppercase);
        if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'-') {
            return true;
        }
        self.compared += 1;
        if base == vcf_ref.to_ascii_uppercase() {
            return true;
        }
        self.mismatched += 1;
        let at = (contig.name.as_str(), pos_0b);
        if (self.example.as_ref()).is_none_or(|e| at < (e.0.as_str(), e.1)) {
            let (r, b) = (char::from(vcf_ref), char::from(base));
            self.example = Some((contig.name.clone(), pos_0b, r, b));
        }
        false
    }

    /// Fail when more than half of the compared SNPs mismatch, warn about fewer. A VCF of the
    /// right build has close to none; on another build REF agrees only by chance (1 in 4 bases, so
    /// about 3 in 4 mismatch) outside the few segments the builds share, which leaves one half far
    /// from both.
    #[expect(clippy::print_stderr, reason = "VCF loader")]
    fn report(&self, vcf: &Path) -> Result<(), EvalError> {
        let Some((contig, pos_0b, r, b)) = &self.example else {
            return Ok(());
        };
        let example = format!("{contig}:{} REF {r}, reference {b}", pos_0b + 1);
        let (bad, n) = (self.mismatched, self.compared);
        if bad * 2 > n {
            return Err(EvalError::Io(IoError::Parse {
                path: vcf.to_path_buf(),
                detail: format!(
                    "{bad} of {n} VCF SNPs have a REF allele that differs from --fasta (e.g. {example}): \
                     the VCF is for another genome build; lift it over or use the matching FASTA"
                ),
            }));
        }
        eprintln!(
            "warning: VCF {}: skipped {bad} of {n} SNPs whose REF allele differs from the reference (e.g. {example})",
            vcf.display()
        );
        Ok(())
    }
}

/// Sites without a genotype give no ASE. Picking those where the RNA reads show both alleles would
/// not do instead: it drops the genes with the strongest imbalance and biases the p-values of the rest.
fn site_only_warning(vcf: &Path, phasing: &[(u8, ContigHetPhasing)]) -> Option<String> {
    let n: usize = phasing.iter().map(|(_, p)| p.ungenotyped.len()).sum();
    (n > 0).then(|| {
        format!(
            "warning: VCF {}: {n} SNP sites have no genotype of the sample; they are aligned to as known \
             variants, but give no allele-specific expression (it needs known heterozygous sites)",
            vcf.display()
        )
    })
}

fn contig_het_phasing(set: &VcfVariantSet, chrom: &str) -> ContigHetPhasing {
    let unphased = set.unphased_het_by_chrom.get(chrom);
    let mut out = ContigHetPhasing {
        unphased: unphased.cloned().unwrap_or_default(),
        phase_sets: (set.phase_set_by_chrom.get(chrom).cloned()).unwrap_or_default(),
        second_alts: Vec::new(),
        ungenotyped: (set.ungenotyped_by_chrom.get(chrom).cloned()).unwrap_or_default(),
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
            chr.ungenotyped_snps = p.ungenotyped;
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use pulsar_core::aligner::{AlignConfig, PairedStreamState};
    use pulsar_core::quant::{GeneFragmentCounts, GeneQuantIndex, QuantTranscript};
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::SpliceStrand;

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
        let contigs = [IndexContig {
            name: "c".into(),
            seq: b"ACGTacgtACGTNCGT".repeat(7)[..100].to_vec(),
        }];
        let map = std::iter::once(("c".to_owned(), 0u8)).collect();
        let out = load_snps(&p, &map, &contigs);
        std::fs::remove_file(&p).unwrap();
        out
    }

    /// `(H1, H2)` fragments of a gene whose SNP is `rows` in a VCF with `columns`, from 40 pairs of
    /// which 30 carry the ALT, and their alignments.
    fn gene_ase(name: &str, columns: &str, row: &str) -> ((u32, u32), String) {
        let mut lcg = 7u32;
        let seq: Vec<u8> = (0..1_200)
            .map(|_| {
                lcg = lcg.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                b"ACGT"[(lcg >> 16) as usize & 3]
            })
            .collect();
        let alt = if seq[500] == b'A' { b'C' } else { b'A' };
        let row = row
            .replace("REF", &char::from(seq[500]).to_string())
            .replace("ALT", &char::from(alt).to_string());
        let p = std::env::temp_dir().join(format!("pulsar_{name}_{}.vcf", std::process::id()));
        std::fs::write(&p, format!("##fileformat=VCFv4.2\n{columns}\n{row}\n")).unwrap();
        let contigs = [IndexContig {
            name: "c".into(),
            seq: seq.clone(),
        }];
        let map = std::iter::once(("c".to_owned(), 0u8)).collect();
        let (snps, phasing) = load_snps(&p, &map, &contigs).unwrap();
        std::fs::remove_file(&p).unwrap();
        assert_eq!(snps.len(), 1);
        let mut index = VariantSplicedIndex::build(&contigs, &snps, &[]);
        set_het_phasing(&mut index, phasing);
        let mut alt_hap = seq.clone();
        alt_hap[500] = alt;
        let pairs: Vec<_> = (0..40)
            .map(|i| {
                let hap = if i % 4 < 3 { &alt_hap } else { &seq };
                let read = |at: usize| PackedRead2Bit::from_ascii(&hap[at..at + 100], &[b'I'; 100]);
                (read(410 + 2 * i), read(620 + i).revcomp())
            })
            .collect();
        let cfg = AlignConfig::default();
        let mut mates = Vec::new();
        PairedStreamState::align_chunk(&index, &pairs, &cfg, &mut mates);
        let summary = crate::real_data::align_pairs(&index, &pairs, &cfg);
        let genes = GeneQuantIndex::build(
            1,
            &[QuantTranscript {
                transcript_id: "T".into(),
                gene_id: "G".into(),
                gene_name: "G".into(),
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons: vec![(300, 1_000)],
            }],
        );
        let gene = &genes.quantify_counts(GeneFragmentCounts::default(), &summary)[0];
        ((gene.h1_alt_count, gene.h2_ref_count), format!("{mates:?}"))
    }

    /// QR3: a VCF without genotypes names variants, not the sample's hets: it makes no ASE. The
    /// reads align to it as to an unphased het.
    #[test]
    fn site_only_vcf_gives_no_ase_and_the_same_alignments() {
        let site = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let row = "c\t501\t.\tREF\tALT\t50\tPASS\t.";
        let (none, mates) = gene_ase("siteonly", site, row);
        assert_eq!(none, (0, 0));
        let (het, het_mates) = gene_ase(
            "genotyped",
            &format!("{site}\tFORMAT\tS"),
            &format!("{row}\tGT\t0/1"),
        );
        assert!(het.0 + het.1 >= 35 && het.0.abs_diff(het.1) > 10, "{het:?}");
        assert_eq!(mates, het_mates);
        for (name, columns, fields) in [
            ("nocall", "\tFORMAT\tS", "\tGT\t./."),
            ("nogt", "\tFORMAT\tS", "\tDP\t9"),
            ("nosample", "\tFORMAT", "\tGT"),
        ] {
            let got = gene_ase(name, &format!("{site}{columns}"), &format!("{row}{fields}"));
            assert_eq!(got, (none, mates.clone()), "{name}");
        }
    }

    #[test]
    fn site_only_warning_counts_the_sites_once() {
        let chrom = |ungenotyped: &[u32]| ContigHetPhasing {
            unphased: vec![1, 2, 3],
            ungenotyped: ungenotyped.to_vec(),
            ..ContigHetPhasing::default()
        };
        let vcf = Path::new("x.vcf");
        assert_eq!(site_only_warning(vcf, &[(0, chrom(&[]))]), None);
        let msg = site_only_warning(vcf, &[(0, chrom(&[1, 2])), (1, chrom(&[3]))]).unwrap();
        assert!(msg.starts_with("warning: VCF x.vcf: 3 SNP sites have no genotype"));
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

    /// Q11: a few REF mismatches are skipped; soft-masked and `N` reference bases are no mismatch.
    #[test]
    fn ref_mismatches_are_skipped() {
        let rows = [
            (1, "A", "C", "0|1"),
            (6, "C", "T", "0|1"),
            (13, "A", "T", "0|1"),
            (17, "G", "T", "0|1"), // reference A
        ];
        let (snps, _) = load("few", &rows).unwrap();
        let pos: Vec<u32> = snps.iter().map(|s| s.pos_0b).collect();
        assert_eq!(pos, [0, 5, 12]);
    }

    /// Q11: a VCF of another genome build is an error, not a silently empty result.
    #[test]
    fn mostly_mismatching_ref_is_an_error() {
        let rows = [
            (1, "A", "C", "0|1"),
            (2, "G", "T", "0|1"),
            (3, "A", "T", "0|1"),
            (900, "A", "T", "0|1"), // past the contig end
        ];
        let err = load("most", &rows).unwrap_err().to_string();
        assert!(
            err.contains("3 of 4 VCF SNPs") && err.contains("c:2 REF G, reference C"),
            "{err}"
        );
    }
}
