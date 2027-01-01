//! `VCFv4.2` text of the inline genotyper's records (`--out-vcf`).

use std::fmt::Write as _;

use crate::short_vcf::{ShortVcfConfig, ShortVcfRecord};

const VCF_HEADER_BODY: &str = concat!(
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Informative read depth\">\n",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample informative read depth\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">\n",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">\n",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled likelihoods for genotypes in VCF order (0/0,0/1,1/1; then 0/2,1/2,2/2 with two ALT alleles)\">\n",
);

/// The meta lines and the `#CHROM` line; `min_gq` is the limit of `FILTER=LowGQ`.
#[must_use]
pub fn short_read_vcf_header(contigs: &[(String, usize)], sample_name: &str, min_gq: u8) -> String {
    let sample = match sample_name.trim() {
        "" => "SAMPLE",
        s => s,
    };
    let mut s = String::from("##fileformat=VCFv4.2\n##source=pulsar\n");
    for (name, len) in contigs {
        if *len > 0 {
            let _ = writeln!(s, "##contig=<ID={name},length={len}>");
        } else {
            let _ = writeln!(s, "##contig=<ID={name}>");
        }
    }
    let _ = writeln!(
        s,
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=RNA_EDIT,Description=\"Suspected APOBEC/ADAR RNA-editing site\">\n\
         ##FILTER=<ID=LowGQ,Description=\"GQ is below {min_gq}: the genotype is uncertain\">\n\
         {VCF_HEADER_BODY}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    );
    s
}

/// Append one row per record. A record with a second ALT has `ALT=a,b` and per-allele `AF`, `AD`
/// (`Number=R`) and `PL` (`Number=G`) values.
pub fn append_short_read_vcf_rows(
    s: &mut String,
    records: &[ShortVcfRecord],
    contigs: &[(String, usize)],
) {
    let allele = |full: &[u8], base: u8| {
        if full.is_empty() {
            String::from(char::from(base.to_ascii_uppercase()))
        } else {
            String::from_utf8_lossy(full).into_owned()
        }
    };
    for r in records {
        let cname = contigs
            .get(usize::from(r.chrom_id))
            .map_or("unknown", |(n, _)| n.as_str());
        let ref_s = allele(&r.ref_allele, r.ref_base);
        let alt_s = allele(&r.alt_allele, r.alt_base);
        let flt = match (r.is_low_gq, r.is_rna_edit) {
            (true, _) => "LowGQ",
            (false, true) => "RNA_EDIT",
            (false, false) => "PASS",
        };
        let (gt, [p0, p1, p2]) = (r.gt.as_vcf_str(), r.pl);
        let [mut alt2, mut af2, mut ad2, mut pl2] = [const { String::new() }; 4];
        if let Some(b) = &r.second_alt {
            let [q0, q1, q2] = b.pl;
            alt2 = format!(",{}", String::from_utf8_lossy(&b.allele));
            (af2, ad2) = (format!(",{:.4}", b.af), format!(",{}", b.count));
            pl2 = format!(",{q0},{q1},{q2}");
        }
        let _ = writeln!(
            s,
            "{cname}\t{}\t.\t{ref_s}\t{alt_s}{alt2}\t{}\t{flt}\tDP={};AF={:.4}{af2}\tGT:DP:AD:GQ:PL\t{gt}:{}:{},{}{ad2}:{}:{p0},{p1},{p2}{pl2}",
            r.pos_0b + 1,
            p0.min(99),
            r.depth,
            r.af,
            r.depth,
            r.ref_count,
            r.alt_count,
            r.gq,
        );
    }
}

/// Format coordinate-sorted [`ShortVcfRecord`] calls, made with the default limits, as a
/// standards-compliant `VCFv4.2` document.
#[must_use]
pub fn format_short_read_vcf(
    records: &[ShortVcfRecord],
    contigs: &[(String, usize)],
    sample_name: &str,
) -> String {
    let mut s = short_read_vcf_header(contigs, sample_name, ShortVcfConfig::default().min_gq);
    s.reserve(records.len() * 80);
    append_short_read_vcf_rows(&mut s, records, contigs);
    s
}
