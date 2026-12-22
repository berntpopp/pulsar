//! Plain and `.vcf.gz` variant loader and phased VCF v4.3 / `ASJ` TSV emitters.
// loc-allow: plain/gzip VCF variant/cohort reader, phased VCF/ASJ emitters, and unit tests

use std::fmt::Write as _;
use std::path::Path;

use pulsar_core::causal_splice::{CisVariantCandidate, SvType};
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
    /// Per-chromosome 0-based positions of SNPs without a genotype of the sample (also in
    /// `unphased_het_by_chrom`).
    pub ungenotyped_by_chrom: FxHashMap<String, Vec<u32>>,
    /// Per-chromosome (unsorted) `(pos_0b, PS)` of phased het SNPs whose row carries a `FORMAT/PS`.
    pub phase_set_by_chrom: FxHashMap<String, Vec<(u32, u32)>>,
}

#[derive(Copy, Clone)]
enum VcfZygosity {
    PhasedHet {
        on_h2: bool,
        ps: Option<u32>,
    },
    HomAlt,
    UnphasedHet,
    /// No genotype of the sample: an index allele whose zygosity nobody knows.
    Unknown,
}

impl VcfVariantSet {
    /// Add the SNPs of rows without a genotype, except where another row has one: a multi-allelic
    /// site split into rows can leave `./.` in some of them.
    fn add_ungenotyped(&mut self, sites: Self) {
        for (chrom, snps) in sites.snps_by_chrom {
            let all = self.snps_by_chrom.entry(chrom.clone()).or_default();
            let mut genotyped: Vec<u32> = all.iter().map(|s| s.0).collect();
            genotyped.sort_unstable();
            for snp in snps {
                if genotyped.binary_search(&snp.0).is_err() {
                    all.push(snp);
                    push_unique_pos(&mut self.unphased_het_by_chrom, &chrom, snp.0);
                    push_unique_pos(&mut self.ungenotyped_by_chrom, &chrom, snp.0);
                }
            }
            all.sort_by_key(|s| s.0);
        }
    }
}

/// Load SNPs from a plain or `.vcf.gz` file (single-sample or site-only).
///
/// Errors if the `#CHROM` header has more than one sample column; call
/// [`read_vcf_variants_for_sample`] to select a sample from a multi-sample VCF.
/// On rows without a genotype (no sample column, no `GT` or `./.`), all valid `ALT` alleles are
/// inserted as ungenotyped sites.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or multi-sample ambiguity.
pub fn read_vcf_variants(path: &Path) -> Result<VcfVariantSet, IoError> {
    read_vcf_variants_for_sample(path, None)
}

/// Load SNPs from a plain or `.vcf.gz` file for an optional `sample` column (`--vcf-sample <SM>`).
///
/// When `sample` is `None`, single-sample and site-only VCFs work as before while multi-sample
/// VCFs (`#CHROM` with >10 tab-separated columns) return [`IoError::Parse`] directing the user to
/// pass `--vcf-sample <SM>`. When `sample` is `Some(sm)`, the matching `#CHROM` sample column is
/// selected or [`IoError::Parse`] is returned if absent.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure, missing sample column, or multi-sample ambiguity.
pub fn read_vcf_variants_for_sample(
    path: &Path,
    sample: Option<&str>,
) -> Result<VcfVariantSet, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let (mut set, mut sites) = (VcfVariantSet::default(), VcfVariantSet::default());
    let (mut sample_col, mut saw_chrom_hdr) = (9usize, false);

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
        if trimmed.starts_with("#CHROM") {
            saw_chrom_hdr = true;
            sample_col = resolve_vcf_sample_col(path, trimmed, sample)?;
            continue;
        }
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_vcf_row(trimmed, sample_col, [&mut set, &mut sites]);
    }
    if let Some(sm) = sample
        && !saw_chrom_hdr
    {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: format!("VCF lacks #CHROM header; cannot select --vcf-sample '{sm}'"),
        });
    }
    set.add_ungenotyped(sites);
    let pos_lists = set.hom_alt_by_chrom.values_mut();
    let pos_lists = pos_lists.chain(set.unphased_het_by_chrom.values_mut());
    for v in pos_lists.chain(set.ungenotyped_by_chrom.values_mut()) {
        v.sort_unstable();
        v.dedup();
    }
    Ok(set)
}

fn resolve_vcf_sample_col(
    path: &Path,
    header_line: &str,
    sample: Option<&str>,
) -> Result<usize, IoError> {
    if let Some(sm) = sample {
        let wanted = [sm.to_owned()];
        return map_vcf_samples(header_line, &wanted)
            .first()
            .map(|&(col_idx, _)| col_idx)
            .ok_or_else(|| IoError::Parse {
                path: path.to_path_buf(),
                detail: format!("VCF sample '{sm}' not found in #CHROM header"),
            });
    }
    let n_samples = map_vcf_samples(header_line, &[]).len();
    if n_samples > 1 {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: format!(
                "multi-sample VCF has {n_samples} sample columns; pass --vcf-sample <SM> to select one"
            ),
        });
    }
    Ok(9)
}

/// Add a row to the first set, or to the second one if the sample has no genotype there.
fn parse_vcf_row(row: &str, sample_col: usize, [set, sites]: [&mut VcfVariantSet; 2]) {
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
        let gt = sample_field(&cols, sample_col, "GT").unwrap_or(".");
        if gt.split(['/', '|']).all(|a| matches!(a, "" | ".")) {
            insert_ungenotyped(sites, (chrom, pos_0b), r_bytes, alt_s);
            return;
        }
        let phased = gt.contains('|');
        let ps = sample_field(&cols, sample_col, "PS").and_then(|s| s.parse::<u32>().ok());
        let mut parts = gt.split(['/', '|']).map(|t| t.parse::<usize>().ok());
        let a1 = parts.next().flatten().unwrap_or(0);
        let a2 = match parts.next() {
            Some(opt) => opt.unwrap_or(0),
            None => a1, // Haploid call (chrX in males, chrY, chrM): map to HomAlt
        };
        let indices = if a1 == a2 { [a1, 0] } else { [a1, a2] };
        for idx in indices.into_iter().filter(|&i| i > 0) {
            let on_h2 = idx == a2;
            let zyg = if a1 == a2 {
                VcfZygosity::HomAlt
            } else if phased {
                VcfZygosity::PhasedHet { on_h2, ps }
            } else {
                VcfZygosity::UnphasedHet
            };
            if let Some(alt) = alt_s.split(',').nth(idx - 1).filter(|a| is_valid_alt(a)) {
                insert_vcf_alleles(set, chrom, pos_0b, (r_bytes, alt.as_bytes()), zyg);
            }
        }
    } else {
        insert_ungenotyped(sites, (chrom, pos_0b), r_bytes, alt_s);
    }
}

/// Add the alleles of a site at which the sample has no genotype: no sample column, no `GT`, or a
/// missing one such as `./.`.
fn insert_ungenotyped(
    set: &mut VcfVariantSet,
    (chrom, pos_0b): (&str, u32),
    ref_bytes: &[u8],
    alts: &str,
) {
    for alt in alts.split(',').filter(|a| is_valid_alt(a)) {
        let alleles = (ref_bytes, alt.as_bytes());
        insert_vcf_alleles(set, chrom, pos_0b, alleles, VcfZygosity::Unknown);
    }
}

/// The `sample_col`-th column's `FORMAT` field `key` (`cols.len() >= 10`).
fn sample_field<'a>(cols: &[&'a str], sample_col: usize, key: &str) -> Option<&'a str> {
    let i = cols[8].split(':').position(|k| k == key)?;
    cols.get(sample_col)?.split(':').nth(i).map(str::trim)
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
    let alt_on_h2 = matches!(zyg, VcfZygosity::PhasedHet { on_h2: true, .. });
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
            VcfZygosity::Unknown => {
                push_unique_pos(&mut set.unphased_het_by_chrom, chrom, snp_pos);
                push_unique_pos(&mut set.ungenotyped_by_chrom, chrom, snp_pos);
            }
            VcfZygosity::PhasedHet { ps, .. } => {
                let sets = set.phase_set_by_chrom.entry(chrom.to_owned()).or_default();
                sets.extend(ps.map(|ps| (snp_pos, ps)));
            }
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

const PHASED_VCF_META: &str = concat!(
    "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    "##FILTER=<ID=RNA_EDIT,Description=\"Post-transcriptional ADAR A-to-I or APOBEC C-to-U RNA editing site\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Clean exonic read depth\">\n",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    "##INFO=<ID=PS,Number=1,Type=Integer,Description=\"1-based Phase Set anchor coordinate\">\n",
    "##INFO=<ID=VC,Number=1,Type=String,Description=\"Variant class: GERMLINE_HET, GERMLINE_INDEL, RNA_EDIT_ATOI, RNA_EDIT_CTOU\">\n",
    "##INFO=<ID=R2,Number=1,Type=Float,Description=\"Pairwise haplotype linkage concordance R^2\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype (0|1 or 1|0 when phased; 0/1 when singleton)\">\n",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set identifier\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample informative read depth\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">\n",
    "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">\n",
);

fn push_phased_vcf_header(s: &mut String, contigs: &[(String, usize)], sample_name: &str) {
    s.push_str("##fileformat=VCFv4.3\n##source=PULSAR\n");
    for (name, len) in contigs {
        if *len > 0 {
            let _ = writeln!(s, "##contig=<ID={name},length={len}>");
        } else {
            let _ = writeln!(s, "##contig=<ID={name}>");
        }
    }
    let _ = writeln!(
        s,
        "{PHASED_VCF_META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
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
        let gt_s = if v.hom_alt { "1/1" } else { "0/1" };
        (gt_s, ".".to_owned(), String::new())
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

#[derive(Default)]
struct VcfInfoFields {
    af: Option<f64>,
    ac: Option<u32>,
    an: Option<u32>,
    sv_type: SvType,
    end_1b: Option<u32>,
    sv_len: Option<i32>,
}

/// `SVTYPE` value or symbolic allele, with an optional subtype (`<INS:ME:ALU>`, `<DUP:TANDEM>`).
fn parse_sv_tag(s: &str) -> SvType {
    let tag = s.trim_matches(['<', '>']);
    match tag.split_once(':').map_or(tag, |(class, _)| class) {
        "DEL" => SvType::Del,
        "DUP" | "CNV" => SvType::Dup,
        "INV" => SvType::Inv,
        "INS" => SvType::Ins,
        _ => SvType::None,
    }
}

fn parse_vcf_info(info_str: &str, alt_str: &str, alt_idx_0b: usize) -> VcfInfoFields {
    let mut info = VcfInfoFields {
        sv_type: parse_sv_tag(alt_str),
        ..VcfInfoFields::default()
    };
    for (k, v) in info_str.split(';').filter_map(|t| t.split_once('=')) {
        let by_alt = v.split(',').nth(alt_idx_0b).unwrap_or(v);
        let first = v.split(',').next().unwrap_or(v);
        match k {
            "AF" => info.af = by_alt.parse::<f64>().ok(),
            "AC" => info.ac = by_alt.parse::<u32>().ok(),
            "AN" => info.an = first.parse::<u32>().ok(),
            "SVTYPE" if info.sv_type == SvType::None => info.sv_type = parse_sv_tag(first),
            "END" => info.end_1b = first.parse::<u32>().ok(),
            "SVLEN" => info.sv_len = by_alt.parse::<i32>().ok(),
            _ => {}
        }
    }
    info
}

fn resolve_chrom_id(chrom: &str, chrom_lookup: &FxHashMap<String, u8>) -> Option<u8> {
    chrom_lookup
        .get(chrom)
        .copied()
        .or_else(|| chrom_lookup.get(chrom.strip_prefix("chr")?).copied())
        .or_else(|| chrom_lookup.get(&format!("chr{chrom}")).copied())
}

fn map_vcf_samples(header_line: &str, sample_names: &[String]) -> Vec<(usize, usize)> {
    header_line
        .split('\t')
        .enumerate()
        .skip(9)
        .filter_map(|(col_idx, name)| {
            if sample_names.is_empty() {
                Some((col_idx, col_idx - 9))
            } else {
                sample_names
                    .iter()
                    .position(|s| s == name)
                    .map(|s_idx| (col_idx, s_idx))
            }
        })
        .collect()
}

fn parse_gt_zygosity(col_val: &str, gt_idx: usize, target_allele: u8) -> (u8, u32, u32) {
    let Some(gt) = col_val.split(':').nth(gt_idx).map(str::trim) else {
        return (0, 0, 0);
    };
    let (mut alt_cnt, mut tot_cnt) = (0u8, 0u32);
    for a_idx in gt.split(['/', '|']).filter_map(|a| a.parse::<u8>().ok()) {
        tot_cnt += 1;
        alt_cnt = alt_cnt.saturating_add(u8::from(a_idx == target_allele));
    }
    let zyg = if tot_cnt == 1 && alt_cnt == 1 {
        2
    } else {
        alt_cnt.min(2)
    };
    (zyg, u32::from(alt_cnt), tot_cnt)
}

fn extract_cohort_carriers(
    cols: &[&str],
    sample_map: &[(usize, usize)],
    target_allele: u8,
) -> (Vec<(usize, u8)>, u32, u32) {
    let Some(gt_idx) = cols
        .get(8)
        .and_then(|f| f.split(':').position(|k| k == "GT"))
    else {
        return (Vec::new(), 0, 0);
    };
    let (mut carriers, mut ac, mut an) = (Vec::new(), 0u32, 0u32);
    for &(col_idx, sample_idx) in sample_map {
        if let Some(&val) = cols.get(col_idx) {
            let (zyg, alt_c, called) = parse_gt_zygosity(val, gt_idx, target_allele);
            (an, ac) = (an + called, ac + alt_c);
            if zyg > 0 {
                carriers.push((sample_idx, zyg));
            }
        }
    }
    carriers.sort_unstable_by_key(|&(s, _)| s);
    (carriers, ac, an)
}

fn parse_cohort_cis_row(
    row: &str,
    chrom_lookup: &FxHashMap<String, u8>,
    sample_map: &[(usize, usize)],
    max_af: f64,
    out: &mut Vec<CisVariantCandidate>,
) {
    let cols: Vec<&str> = row.split('\t').collect();
    if cols.len() < 8 || !matches!(cols[6], "PASS" | "." | "") {
        return;
    }
    let (Some(chrom_id), Ok(pos_1b)) = (
        resolve_chrom_id(cols[0], chrom_lookup),
        cols[1].parse::<u32>(),
    ) else {
        return;
    };
    if pos_1b == 0 || cols[3].is_empty() || cols[4].is_empty() {
        return;
    }
    let (pos_0b, alts) = (
        pos_1b - 1,
        cols[4].split(',').map(str::trim).collect::<Vec<_>>(),
    );
    for (alt_idx_0b, &alt_str) in alts.iter().enumerate() {
        let Ok(target_allele) = u8::try_from(alt_idx_0b + 1) else {
            break;
        };
        if alt_str.is_empty() || alt_str == "*" {
            continue;
        }
        let (carriers, alt_sum, called_sum) =
            extract_cohort_carriers(&cols, sample_map, target_allele);
        if !sample_map.is_empty() && carriers.is_empty() {
            continue;
        }
        let info = parse_vcf_info(cols[7], alt_str, alt_idx_0b);
        let af = info
            .af
            .or_else(|| Some(f64::from(info.ac?) / f64::from(info.an.filter(|&n| n > 0)?)))
            .unwrap_or_else(|| f64::from(alt_sum) / f64::from(called_sum.max(1)));
        if af > max_af {
            continue;
        }
        let (ref_allele, alt_allele) = (cols[3].as_bytes().to_vec(), alt_str.as_bytes().to_vec());
        let (end_0b, sv_len) = resolve_sv_bounds(pos_0b, &ref_allele, &alt_allele, &info);
        let variant_id = if cols[2].is_empty() || cols[2] == "." || alts.len() > 1 {
            format!("{}:{pos_1b}:{}:{alt_str}", cols[0], cols[3])
        } else {
            cols[2].to_owned()
        };
        out.push(CisVariantCandidate {
            chrom_id,
            pos_0b,
            end_0b,
            variant_id,
            ref_allele,
            alt_allele,
            sv_type: info.sv_type,
            sv_len,
            af,
            carriers,
        });
    }
}

/// `(end of the reference interval, length change)`; `POS` of a symbolic allele is the base before it.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    reason = "allele lengths << 2Gbp"
)]
fn resolve_sv_bounds(
    pos_0b: u32,
    ref_bytes: &[u8],
    alt_bytes: &[u8],
    info: &VcfInfoFields,
) -> (u32, i32) {
    let after = pos_0b.saturating_add(1);
    let ref_end = pos_0b.saturating_add(ref_bytes.len().max(1) as u32);
    let end_0b = match (info.sv_type, info.end_1b, info.sv_len) {
        (ty, Some(end), _) if ty != SvType::Ins => end.max(after),
        (SvType::Del | SvType::Dup | SvType::Inv, None, Some(len)) => {
            after.saturating_add(len.unsigned_abs())
        }
        _ => ref_end,
    };
    let sv_len = info.sv_len.unwrap_or_else(|| {
        let span = end_0b.saturating_sub(after) as i32;
        match info.sv_type {
            _ if !alt_bytes.starts_with(b"<") => alt_bytes.len() as i32 - ref_bytes.len() as i32,
            SvType::Del => -span,
            SvType::Dup | SvType::Inv => span,
            SvType::Ins | SvType::None => 0,
        }
    });
    (end_0b, sv_len)
}

/// Stream a cohort VCF or `.vcf.gz` file and extract rare cis-variants and SVs (`af <= max_af`).
///
/// Library-only: the input of `pulsar_core::causal_splice`, not used by any `pulsar` command.
///
/// # Errors
/// Returns [`IoError`] if the VCF file cannot be opened or read.
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap required by workspace API"
)]
pub fn read_cohort_cis_variants(
    path: &Path,
    chrom_lookup: &FxHashMap<String, u8>,
    sample_names: &[String],
    max_af: f64,
) -> Result<Vec<CisVariantCandidate>, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let (mut line, mut sample_map, mut out) =
        (String::with_capacity(1_024), Vec::new(), Vec::new());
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
        if trimmed.starts_with("#CHROM") {
            sample_map = map_vcf_samples(trimmed, sample_names);
        } else if !trimmed.is_empty() && !trimmed.starts_with('#') {
            parse_cohort_cis_row(trimmed, chrom_lookup, &sample_map, max_af, &mut out);
        }
    }
    out.sort_by(|a, b| {
        (a.chrom_id, a.pos_0b, a.end_0b, &a.variant_id).cmp(&(
            b.chrom_id,
            b.pos_0b,
            b.end_0b,
            &b.variant_id,
        ))
    });
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn het_deletion() -> DiscoveredRnaIndel {
        DiscoveredRnaIndel {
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
            hom_alt: false,
        }
    }

    #[test]
    fn vcf_dp_gt_format_haploid_and_phased_indels_with_contigs() {
        let mut set = VcfVariantSet::default();
        parse_vcf_row(
            "chr1\t10\t.\tA\tG\t60\tPASS\t.\tDP:GT\t12:0/0",
            9,
            [&mut set, &mut VcfVariantSet::default()],
        );
        assert!(set.snps_by_chrom.is_empty());
        parse_vcf_row(
            "chr1\t20\t.\tC\tT\t60\tPASS\t.\tDP:GT\t12:0/1",
            9,
            [&mut set, &mut VcfVariantSet::default()],
        );
        parse_vcf_row(
            "chrY\t500\t.\tA\tC\t.\tPASS\t.\tGT\t1",
            9,
            [&mut set, &mut VcfVariantSet::default()],
        );
        assert_eq!(
            (&set.snps_by_chrom["chr1"], &set.hom_alt_by_chrom["chrY"]),
            (&vec![(19, b'C', b'T')], &vec![499])
        );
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
        let ind = het_deletion();
        let hom = DiscoveredRnaIndel {
            pos_0b: 300,
            phase_set_1b: None,
            hom_alt: true,
            ..ind.clone()
        };
        let vcf = format_phased_vcf_with_indels(
            &[snv],
            &[ind, hom],
            &[("chr1".into(), 5000), ("chr2".into(), 0)],
            "S1",
        );
        assert!(
            vcf.contains("##contig=<ID=chr1,length=5000>\n")
                && vcf.contains("##contig=<ID=chr2>\n")
        );
        let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(
            rows[0].starts_with("chr1\t101\t.\tATG\tA\t60\tPASS\t")
                && rows[1].starts_with("chr1\t201\t.\tA\tG\t99\tPASS\t")
                && rows[2].contains("\tGT:PS:DP:AD:AF:GQ\t1/1:.:")
        );
    }

    #[test]
    fn parses_cohort_cis_snvs_multiallelic_and_structural_variants() {
        let lookup: FxHashMap<String, u8> = [("chr10".into(), 0), ("chr2".into(), 1)]
            .into_iter()
            .collect();
        let samples = vec!["HG001".into(), "HG002".into(), "HG003".into()];
        let sample_map = map_vcf_samples(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001\tHG002\tHG003",
            &samples,
        );
        let mut out = Vec::new();
        for row in [
            "chr10\t89222511\trs116928232\tC\tT,G\t100\tPASS\tAC=2,1;AN=1188;AF=0.00168,0.00084\tGT\t0|1\t1|0\t0|2",
            "2\t230491501\tHGSV_39185\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;SVLEN=-3136;AF=0.00168\tGT\t0/0\t0/0\t1/1",
        ] {
            parse_cohort_cis_row(row, &lookup, &sample_map, 0.01, &mut out);
        }
        assert_eq!(
            (out.len(), &out[0].carriers[..], &out[1].carriers[..]),
            (3, &[(0, 1), (1, 1)][..], &[(2, 1)][..])
        );
        assert_eq!(
            (out[2].sv_type, out[2].end_0b, out[2].carriers[0]),
            (SvType::Del, 230_494_637, (2, 2))
        );
    }

    /// A row without a usable genotype names a variant of unknown zygosity, unless another row of the
    /// same site has the genotype.
    #[test]
    fn rows_without_a_genotype_are_ungenotyped_sites() {
        let load = |name: &str, rows: &str| {
            let name = format!("pulsar_nogt_{name}_{}.vcf", std::process::id());
            let p = std::env::temp_dir().join(name);
            std::fs::write(&p, rows).unwrap();
            let set = read_vcf_variants(&p).unwrap();
            std::fs::remove_file(&p).unwrap();
            let snps = set.snps_by_chrom.get("1").cloned().unwrap_or_default();
            let open = set.ungenotyped_by_chrom.get("1").cloned();
            (snps, open.unwrap_or_default())
        };
        let row = |alt: &str, tail: &str| format!("1\t9\t.\tA\t{alt}\t.\tPASS\t.{tail}\n");
        let snp = |alt: u8| (8u32, b'A', alt);
        let no_gt = [
            "\tGT\t./.",
            "\tGT\t.|.",
            "\tGT:DP\t.:7",
            "\tDP\t7",
            "\tGT\t",
            "\tGT",
        ];
        for (i, tail) in no_gt.into_iter().enumerate() {
            let got = load(&format!("a{i}"), &row("C", tail));
            assert_eq!(got, (vec![snp(b'C')], vec![8]), "{tail:?}");
        }
        assert_eq!(load("ref", &row("C", "\tGT\t0/0")), (vec![], vec![]));
        let half = load("half", &row("C", "\tGT\t./1"));
        assert_eq!(half, (vec![snp(b'C')], vec![]));
        let (open, het) = (row("G", "\tGT\t./."), row("C", "\tGT\t0/1"));
        for rows in [format!("{open}{het}"), format!("{het}{open}")] {
            assert_eq!(load("split", &rows), (vec![snp(b'C')], vec![]));
        }
    }

    #[test]
    fn multisample_vcf_requires_sample_and_selects_requested_column() {
        let dir = std::env::temp_dir().join(format!("pulsar_vcf_ms_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let p = dir.join("multi.vcf");
        let body = concat!(
            "##fileformat=VCFv4.3\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tMOTHER\tFATHER\n",
            "chr1\t10\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0/0:.\t0|1:10\t1/1:.\n",
            "chr1\t20\t.\tC\tT\t60\tPASS\t.\tGT:PS\t1|0:20\t0/0:.\t0/1:.\n",
        );
        std::fs::write(&p, body).expect("write multi.vcf");

        let err = read_vcf_variants(&p).expect_err("multi-sample without --vcf-sample must fail");
        assert!(err.to_string().contains("--vcf-sample"), "{err}");

        let miss = read_vcf_variants_for_sample(&p, Some("UNKNOWN"))
            .expect_err("unknown sample must fail");
        assert!(miss.to_string().contains("UNKNOWN"), "{miss}");

        let mom = read_vcf_variants_for_sample(&p, Some("MOTHER")).expect("MOTHER");
        assert_eq!(mom.snps_by_chrom.get("chr1"), Some(&vec![(9, b'A', b'g')]));
        assert_eq!(mom.phase_set_by_chrom.get("chr1"), Some(&vec![(9, 10)]));

        let dad = read_vcf_variants_for_sample(&p, Some("FATHER")).expect("FATHER");
        assert_eq!(
            dad.snps_by_chrom.get("chr1"),
            Some(&vec![(9, b'A', b'G'), (19, b'C', b'T')])
        );
        assert_eq!(dad.hom_alt_by_chrom.get("chr1"), Some(&vec![9]));
        assert_eq!(dad.unphased_het_by_chrom.get("chr1"), Some(&vec![19]));

        let single_p = dir.join("single.vcf");
        let single = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t10\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        std::fs::write(&single_p, single).expect("write single.vcf");
        let s_none = read_vcf_variants(&single_p).expect("single default");
        let s_named = read_vcf_variants_for_sample(&single_p, Some("S1")).expect("single named");
        assert_eq!(s_none.snps_by_chrom, s_named.snps_by_chrom);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
