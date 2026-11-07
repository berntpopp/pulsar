//! Plain and `.vcf.gz` variant loader and phased VCF v4.3 / `ASJ` TSV emitters.

use std::fmt::Write as _;
use std::path::Path;

use pulsar_core::phasing::{AlleleSpecificJunction, DiscoveredRnaVariant, VariantClass};
use pulsar_core::phasing_indel::DiscoveredRnaIndel;
use pulsar_core::splicing::SpliceStrand;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

/// Partitioned variant set ready for `RefAltCacheBlock` SNP bitplanes.
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
#[expect(
    clippy::struct_field_names,
    reason = "explicit *_by_chrom field names required by API"
)]
pub struct VcfVariantSet {
    /// Per-chromosome `(pos_0b, ref_base, alt_base)` SNP list.
    pub snps_by_chrom: FxHashMap<String, Vec<(u32, u8, u8)>>,
    /// Per-chromosome 0-based positions of homozygous-ALT (`1/1`, `1|1`) SNPs.
    pub hom_alt_by_chrom: FxHashMap<String, Vec<u32>>,
    /// Per-chromosome 0-based positions of unphased heterozygous (`0/1`) or site-only SNPs.
    pub unphased_het_by_chrom: FxHashMap<String, Vec<u32>>,
}

#[derive(Copy, Clone)]
enum VcfZygosity {
    PhasedHet { on_h2: bool },
    HomAlt,
    UnphasedHet,
}

/// Load SNPs from a plain or `.vcf.gz` file.
///
/// For multi-sample VCFs, only the first sample column's `GT` field is inspected so that
/// single-sample haplotype phasing (`alt_on_h2` lowercase encoding) remains consistent.
/// On site-only rows (no sample column), all valid `ALT` alleles are inserted.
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
    for v in set.hom_alt_by_chrom.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    for v in set.unphased_het_by_chrom.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    Ok(set)
}

fn parse_vcf_row(row: &str, set: &mut VcfVariantSet) {
    let cols: Vec<&str> = row.split('\t').collect();
    if cols.len() < 5 {
        return;
    }
    let (chrom, pos_str, ref_s, alt_s) = (cols[0], cols[1], cols[3], cols[4]);
    let filter_col = cols.get(6).copied().unwrap_or(".");
    if !matches!(filter_col, "PASS" | "." | "") {
        return;
    }
    let Ok(pos_1b) = pos_str.parse::<u32>() else {
        return;
    };
    if pos_1b == 0 || ref_s.is_empty() {
        return;
    }
    let (r_bytes, pos_0b) = (ref_s.as_bytes(), pos_1b - 1);
    if cols.len() >= 10 {
        let Some(gt_idx) = cols[8].split(':').position(|k| k == "GT") else {
            return;
        };
        let Some(gt) = cols[9]
            .split(':')
            .nth(gt_idx)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        else {
            return;
        };
        let phased = gt.contains('|');
        let mut parts = gt.split(['/', '|']).map(|t| t.parse::<usize>().ok());
        let a1 = parts.next().flatten().unwrap_or(0);
        let a2 = match parts.next() {
            Some(opt) => opt.unwrap_or(0),
            None => a1, // Haploid call (chrX in males, chrY, chrM): map to HomAlt
        };
        let indices = if a1 == a2 { [a1, 0] } else { [a1, a2] };
        for idx in indices.into_iter().filter(|&i| i > 0) {
            let zyg = if a1 == a2 {
                VcfZygosity::HomAlt
            } else if phased {
                VcfZygosity::PhasedHet { on_h2: idx == a2 }
            } else {
                VcfZygosity::UnphasedHet
            };
            if let Some(alt) = alt_s.split(',').nth(idx - 1).filter(|a| is_valid_alt(a)) {
                insert_vcf_alleles(set, chrom, pos_0b, (r_bytes, alt.as_bytes()), zyg);
            }
        }
    } else if cols.len() < 9 {
        for alt in alt_s.split(',').filter(|a| is_valid_alt(a)) {
            insert_vcf_alleles(
                set,
                chrom,
                pos_0b,
                (r_bytes, alt.as_bytes()),
                VcfZygosity::UnphasedHet,
            );
        }
    }
}

fn is_valid_alt(a: &str) -> bool {
    let b = a.as_bytes();
    !b.is_empty() && b != b"*" && b[0] != b'<'
}

fn insert_vcf_alleles(
    set: &mut VcfVariantSet,
    chrom: &str,
    pos_0b: u32,
    (r_bytes, a_bytes): (&[u8], &[u8]),
    zyg: VcfZygosity,
) {
    if r_bytes.len() != a_bytes.len() {
        return;
    }
    let alt_on_h2 = matches!(zyg, VcfZygosity::PhasedHet { on_h2: true });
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
        let snp_pos = pos_0b.saturating_add(idx as u32);
        set.snps_by_chrom
            .entry(chrom.to_owned())
            .or_default()
            .push((snp_pos, r_b, alt_b));
        match zyg {
            VcfZygosity::HomAlt => push_unique_pos(&mut set.hom_alt_by_chrom, chrom, snp_pos),
            VcfZygosity::UnphasedHet => {
                push_unique_pos(&mut set.unphased_het_by_chrom, chrom, snp_pos);
            }
            VcfZygosity::PhasedHet { .. } => {}
        }
    }
}

fn push_unique_pos(map: &mut FxHashMap<String, Vec<u32>>, chrom: &str, pos_0b: u32) {
    let vec = map.entry(chrom.to_owned()).or_default();
    if vec.last() != Some(&pos_0b) {
        vec.push(pos_0b);
    }
}

#[derive(Copy, Clone)]
enum PhasedVcfRow<'a> {
    Snv(&'a DiscoveredRnaVariant),
    Indel(&'a DiscoveredRnaIndel),
}

impl<'a> PhasedVcfRow<'a> {
    fn sort_key(self) -> (u8, u32, u8, &'a [u8], &'a [u8]) {
        match self {
            Self::Snv(v) => (
                v.chrom_id,
                v.pos_0b,
                0,
                core::slice::from_ref(&v.ref_base),
                core::slice::from_ref(&v.alt_base),
            ),
            Self::Indel(v) => (v.chrom_id, v.pos_0b, 1, &v.ref_allele, &v.alt_allele),
        }
    }
}

fn push_phased_vcf_header(s: &mut String, contigs: &[(String, usize)], sample_name: &str) {
    s.push_str("##fileformat=VCFv4.3\n##source=PULSAR\n");
    for (name, len) in contigs {
        if *len > 0 {
            let _ = writeln!(s, "##contig=<ID={name},length={len}>");
        } else {
            let _ = writeln!(s, "##contig=<ID={name}>");
        }
    }
    s.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    s.push_str("##FILTER=<ID=RNA_EDIT,Description=\"Post-transcriptional ADAR A-to-I or APOBEC C-to-U RNA editing site\">\n");
    s.push_str("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Clean exonic read depth\">\n");
    s.push_str(
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    );
    s.push_str("##INFO=<ID=PS,Number=1,Type=Integer,Description=\"1-based Phase Set anchor coordinate\">\n");
    s.push_str("##INFO=<ID=VC,Number=1,Type=String,Description=\"Variant class: GERMLINE_HET, GERMLINE_INDEL, RNA_EDIT_ATOI, RNA_EDIT_CTOU\">\n");
    s.push_str("##INFO=<ID=R2,Number=1,Type=Float,Description=\"Pairwise haplotype linkage concordance R^2\">\n");
    s.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype (0|1 or 1|0 when phased; 0/1 when singleton)\">\n");
    s.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set identifier\">\n");
    s.push_str(
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample informative read depth\">\n",
    );
    s.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">\n");
    s.push_str(
        "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    );
    s.push_str(
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">\n",
    );
    let _ = writeln!(
        s,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    );
}

fn push_phased_snv_row(s: &mut String, contigs: &[(String, usize)], v: &DiscoveredRnaVariant) {
    let cname = contigs
        .get(v.chrom_id as usize)
        .map_or("unknown", |(n, _)| n.as_str());
    let pos_1b = v.pos_0b + 1;
    let r_ch = v.ref_base as char;
    let a_ch = v.alt_base as char;
    let vc_str = v.class.as_vcf_str();
    let (gt, ps_fmt, ps_info) = if let Some(ps) = v.phase_set_1b {
        let gt_s = if v.alt_on_hap1 { "1|0" } else { "0|1" };
        (gt_s, ps.to_string(), format!(";PS={ps}"))
    } else if v.class == VariantClass::GermlineHomAlt {
        ("1/1", ".".to_owned(), String::new())
    } else {
        ("0/1", ".".to_owned(), String::new())
    };
    let filt = match v.class {
        VariantClass::GermlineHet | VariantClass::GermlineHomAlt => "PASS",
        VariantClass::RnaEditAtoI | VariantClass::RnaEditCtoU => "RNA_EDIT",
    };
    let _ = writeln!(
        s,
        "{cname}\t{pos_1b}\t.\t{r_ch}\t{a_ch}\t{}\t{filt}\tDP={};AF={:.4}{ps_info};VC={vc_str};R2={:.4}\tGT:PS:DP:AD:AF:GQ\t{gt}:{ps_fmt}:{}:{},{}:{:.4}:{}",
        v.gq, v.depth, v.af, v.linkage_r2, v.depth, v.ref_count, v.alt_count, v.af, v.gq
    );
}

fn push_phased_indel_row(s: &mut String, contigs: &[(String, usize)], v: &DiscoveredRnaIndel) {
    let cname = contigs
        .get(v.chrom_id as usize)
        .map_or("unknown", |(n, _)| n.as_str());
    let pos_1b = v.pos_0b + 1;
    let ref_s = String::from_utf8_lossy(&v.ref_allele);
    let alt_s = String::from_utf8_lossy(&v.alt_allele);
    let (gt, ps_fmt, ps_info) = if let Some(ps) = v.phase_set_1b {
        let gt_s = if v.alt_on_hap1 { "1|0" } else { "0|1" };
        (gt_s, ps.to_string(), format!(";PS={ps}"))
    } else {
        ("0/1", ".".to_owned(), String::new())
    };
    let _ = writeln!(
        s,
        "{cname}\t{pos_1b}\t.\t{ref_s}\t{alt_s}\t{}\tPASS\tDP={};AF={:.4}{ps_info};VC=GERMLINE_INDEL\tGT:PS:DP:AD:AF:GQ\t{gt}:{ps_fmt}:{}:{},{}:{:.4}:{}",
        v.gq, v.depth, v.af, v.depth, v.ref_count, v.alt_count, v.af, v.gq
    );
}

/// Format natively discovered & phased RNA-seq SNVs and indels as a standard VCF v4.3 document.
#[must_use]
pub fn format_phased_vcf_with_indels(
    variants: &[DiscoveredRnaVariant],
    indels: &[DiscoveredRnaIndel],
    contigs: &[(String, usize)],
    sample_name: &str,
) -> String {
    let mut s = String::with_capacity(1_024 + (variants.len() + indels.len()) * 96);
    push_phased_vcf_header(&mut s, contigs, sample_name);
    let mut rows: Vec<PhasedVcfRow<'_>> = variants
        .iter()
        .map(PhasedVcfRow::Snv)
        .chain(
            indels
                .iter()
                .filter(|d| d.delta_len != 0)
                .map(PhasedVcfRow::Indel),
        )
        .collect();
    rows.sort_by_key(|r| r.sort_key());
    for row in rows {
        match row {
            PhasedVcfRow::Snv(v) => push_phased_snv_row(&mut s, contigs, v),
            PhasedVcfRow::Indel(v) => push_phased_indel_row(&mut s, contigs, v),
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vcf_dp_gt_format_and_phased_indels_with_contigs() {
        let mut set = VcfVariantSet::default();
        parse_vcf_row("chr1\t10\t.\tA\tG\t60\tPASS\t.\tDP:GT\t12:0/0", &mut set);
        assert!(set.snps_by_chrom.is_empty());
        parse_vcf_row("chr1\t20\t.\tC\tT\t60\tPASS\t.\tDP:GT\t12:0/1", &mut set);
        assert_eq!(set.snps_by_chrom["chr1"], vec![(19, b'C', b'T')]);

        let snv = DiscoveredRnaVariant {
            chrom_id: 0,
            pos_0b: 200,
            ref_base: b'A',
            alt_base: b'G',
            ref_count: 6,
            alt_count: 6,
            depth: 12,
            af: 0.5,
            gq: 99,
            strand: SpliceStrand::Forward,
            class: VariantClass::GermlineHet,
            phase_set_1b: Some(101),
            alt_on_hap1: true,
            linkage_r2: 1.0,
        };
        let ind = DiscoveredRnaIndel {
            chrom_id: 0,
            pos_0b: 100,
            ref_allele: b"ATG".to_vec(),
            alt_allele: b"A".to_vec(),
            delta_len: -2,
            is_frameshift: true,
            ref_count: 5,
            alt_count: 5,
            depth: 10,
            af: 0.5,
            gq: 60,
            strand: SpliceStrand::Forward,
            phase_set_1b: Some(101),
            alt_on_hap1: false,
        };
        let contigs = vec![("chr1".to_owned(), 5000), ("chr2".to_owned(), 0)];
        let vcf = format_phased_vcf_with_indels(&[snv], &[ind], &contigs, "S1");
        assert!(vcf.contains("##contig=<ID=chr1,length=5000>\n"));
        assert!(vcf.contains("##contig=<ID=chr2>\n"));
        let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(rows.len(), 2);
        assert!(rows[0].starts_with("chr1\t101\t.\tATG\tA\t60\tPASS\t"));
        assert!(rows[0].contains("\tGT:PS:DP:AD:AF:GQ\t0|1:101:10:5,5:0.5000:60"));
        assert!(rows[1].starts_with("chr1\t201\t.\tA\tG\t99\tPASS\t"));
        assert!(rows[1].contains("\tGT:PS:DP:AD:AF:GQ\t1|0:101:12:6,6:0.5000:99"));
    }

    #[test]
    fn parse_haploid_vcf_gt_produces_hom_alt() {
        let mut set = VcfVariantSet::default();
        let row = "chrY\t500\t.\tA\tC\t.\tPASS\t.\tGT\t1";
        parse_vcf_row(row, &mut set);
        let hom_alts = set.hom_alt_by_chrom.get("chrY").expect("chrY present");
        assert_eq!(hom_alts.len(), 1);
        assert_eq!(hom_alts[0], 499);
    }
}
