//! Plain and `.vcf.gz` variant loader and phased VCF v4.3 / `ASJ` TSV emitters.

use std::fmt::Write as _;
use std::path::Path;

use pulsar_core::phasing::{AlleleSpecificJunction, DiscoveredRnaVariant};
use pulsar_core::splicing::SpliceStrand;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

/// Single normalized VCF indel or multi-nucleotide variant (`0`-based coordinate).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct VcfVariant {
    pub chrom: String,
    pub pos_0b: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
}

/// Partitioned variant set ready for `RefAltCacheBlock` SNP bitplanes and normalized indels.
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct VcfVariantSet {
    /// Per-chromosome `(pos_0b, ref_base, alt_base)` SNP list.
    pub snps_by_chrom: FxHashMap<String, Vec<(u32, u8, u8)>>,
    /// Per-chromosome indels (`|REF| != |ALT|`).
    pub indels_by_chrom: FxHashMap<String, Vec<VcfVariant>>,
}

/// Load SNPs and indels from a plain or `.vcf.gz` file.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure.
pub fn read_vcf_variants(path: &Path) -> Result<VcfVariantSet, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let mut set = VcfVariantSet::default();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_vcf_row(trimmed, &mut set);
    }
    Ok(set)
}

fn parse_vcf_row(row: &str, set: &mut VcfVariantSet) {
    let mut cols = row.split('\t');
    let (Some(chrom), Some(pos_str), Some(_id), Some(ref_s), Some(alt_s)) = (
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
    ) else {
        return;
    };
    let filter_col = cols.nth(1).unwrap_or(".");
    if !matches!(filter_col, "PASS" | "." | "") {
        return;
    }
    let sample_col = cols.nth(2);
    let Ok(pos_1b) = pos_str.parse::<u32>() else {
        return;
    };
    if pos_1b == 0 || ref_s.is_empty() {
        return;
    }
    let Some((a_bytes, alt_on_h2)) = select_vcf_alt(alt_s, sample_col) else {
        return;
    };
    insert_vcf_alleles(
        set,
        chrom,
        pos_1b - 1,
        (ref_s.as_bytes(), a_bytes, alt_on_h2),
    );
}

fn is_valid_alt(a: &str) -> bool {
    let b = a.as_bytes();
    !b.is_empty() && b != b"*" && b[0] != b'<'
}

fn select_vcf_alt<'a>(alt_s: &'a str, sample_col: Option<&str>) -> Option<(&'a [u8], bool)> {
    let Some(sample) = sample_col.filter(|s| !s.is_empty()) else {
        let chosen = alt_s.split(',').find(|a| is_valid_alt(a))?;
        return Some((chosen.as_bytes(), false));
    };
    let gt = sample.split(':').next().unwrap_or("").trim();
    let alt_on_h2 = gt.split_once('|').is_some_and(|(h1, h2)| {
        h1.parse::<usize>().unwrap_or(0) == 0 && h2.parse::<usize>().unwrap_or(0) > 0
    });
    let chosen = gt
        .split(['/', '|'])
        .filter_map(|t| t.parse::<usize>().ok())
        .filter(|&idx| idx > 0)
        .filter_map(|idx| alt_s.split(',').nth(idx - 1))
        .find(|a| is_valid_alt(a))?;
    Some((chosen.as_bytes(), alt_on_h2))
}

fn insert_vcf_alleles(
    set: &mut VcfVariantSet,
    chrom: &str,
    pos_0b: u32,
    alleles: (&[u8], &[u8], bool),
) {
    let (r_bytes, a_bytes, alt_on_h2) = alleles;
    if r_bytes.len() == a_bytes.len() {
        for (idx, (&r_raw, &a_raw)) in r_bytes.iter().zip(a_bytes.iter()).enumerate() {
            let r_b = r_raw.to_ascii_uppercase();
            let a_up = a_raw.to_ascii_uppercase();
            if r_b == a_up {
                continue;
            }
            let alt_b = if alt_on_h2 {
                a_raw.to_ascii_lowercase()
            } else {
                a_up
            };
            #[expect(clippy::cast_possible_truncation, reason = "MNP length << 4Gbp")]
            let snp = (pos_0b.saturating_add(idx as u32), r_b, alt_b);
            if let Some(vec) = set.snps_by_chrom.get_mut(chrom) {
                vec.push(snp);
            } else {
                set.snps_by_chrom.insert(chrom.to_owned(), vec![snp]);
            }
        }
    } else {
        let var = VcfVariant {
            chrom: chrom.to_owned(),
            pos_0b,
            ref_allele: r_bytes.iter().map(u8::to_ascii_uppercase).collect(),
            alt_allele: a_bytes.iter().map(u8::to_ascii_uppercase).collect(),
        };
        if let Some(vec) = set.indels_by_chrom.get_mut(chrom) {
            vec.push(var);
        } else {
            set.indels_by_chrom.insert(chrom.to_owned(), vec![var]);
        }
    }
}

/// Format natively discovered & phased RNA-seq variants as a standard VCF v4.3 document.
#[must_use]
pub fn format_phased_vcf(
    contig_names: &[String],
    sample_name: &str,
    variants: &[DiscoveredRnaVariant],
) -> String {
    let mut s = String::with_capacity(1_024 + variants.len() * 96);
    s.push_str("##fileformat=VCFv4.3\n##source=PULSAR\n");
    s.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    s.push_str("##FILTER=<ID=RNA_EDIT,Description=\"Post-transcriptional ADAR A-to-I or APOBEC C-to-U RNA editing site\">\n");
    s.push_str("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Clean exonic read depth\">\n");
    s.push_str(
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    );
    s.push_str("##INFO=<ID=PS,Number=1,Type=Integer,Description=\"1-based Phase Set anchor coordinate\">\n");
    s.push_str("##INFO=<ID=VC,Number=1,Type=String,Description=\"Variant class: GERMLINE_HET, RNA_EDIT_ATOI, RNA_EDIT_CTOU\">\n");
    s.push_str("##INFO=<ID=R2,Number=1,Type=Float,Description=\"Pairwise haplotype linkage concordance R^2\">\n");
    s.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype (0|1 or 1|0 when phased; 0/1 when singleton)\">\n");
    s.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set identifier\">\n");
    s.push_str(
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample informative read depth\">\n",
    );
    s.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">\n");
    s.push_str(
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">\n",
    );
    let _ = writeln!(
        s,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    );
    for v in variants {
        let cname = contig_names
            .get(v.chrom_id as usize)
            .map_or("unknown", String::as_str);
        let pos_1b = v.pos_0b + 1;
        let r_ch = v.ref_base as char;
        let a_ch = v.alt_base as char;
        let vc_str = v.class.as_vcf_str();
        let (gt, ps_fmt, ps_info) = if let Some(ps) = v.phase_set_1b {
            let gt_s = if v.alt_on_hap1 { "1|0" } else { "0|1" };
            (gt_s, ps.to_string(), format!(";PS={ps}"))
        } else if v.class == pulsar_core::phasing::VariantClass::GermlineHomAlt {
            ("1/1", ".".to_owned(), String::new())
        } else {
            ("0/1", ".".to_owned(), String::new())
        };
        let filt = match v.class {
            pulsar_core::phasing::VariantClass::GermlineHet
            | pulsar_core::phasing::VariantClass::GermlineHomAlt => "PASS",
            pulsar_core::phasing::VariantClass::RnaEditAtoI
            | pulsar_core::phasing::VariantClass::RnaEditCtoU => "RNA_EDIT",
        };
        let _ = writeln!(
            s,
            "{cname}\t{pos_1b}\t.\t{r_ch}\t{a_ch}\t{}\t{filt}\tDP={};AF={:.4}{ps_info};VC={vc_str};R2={:.4}\tGT:PS:DP:AD:GQ\t{gt}:{ps_fmt}:{}:{},{}:{}",
            v.gq, v.depth, v.af, v.linkage_r2, v.depth, v.ref_count, v.alt_count, v.gq
        );
    }
    s
}

/// Format Allele-Specific Splicing Junctions (`ASJ`) as a deterministic 16-column TSV.
#[must_use]
pub fn format_asj_tsv(contig_names: &[String], rows: &[AlleleSpecificJunction]) -> String {
    let mut s = String::with_capacity(256 + rows.len() * 96);
    s.push_str("chrom\tdonor\tacceptor\tstrand\tphase_set\tanchor_snp_pos\th1_inc\th1_exc\th2_inc\th2_exc\tpsi_h1\tpsi_h2\tdelta_psi\tp_value\tpadj_fdr\tclassification\n");
    for r in rows {
        let cname = contig_names
            .get(r.chrom_id as usize)
            .map_or("unknown", String::as_str);
        let st_ch = match r.strand {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let _ = writeln!(
            s,
            "{cname}\t{}\t{}\t{st_ch}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4e}\t{:.4e}\t{}",
            r.donor_pos,
            r.acceptor_pos,
            r.phase_set_1b,
            r.anchor_snp_1b,
            r.h1_inc,
            r.h1_exc,
            r.h2_inc,
            r.h2_exc,
            r.psi_h1,
            r.psi_h2,
            r.delta_psi,
            r.p_value,
            r.padj_fdr,
            r.classification.as_str()
        );
    }
    s
}
