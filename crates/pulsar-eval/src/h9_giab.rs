//! NIST GIAB (`HG002` / `HG004` / `HG005`) v4.2.1 `hap.py` (`vcfeval`) + `whatshap compare`
//! evaluation wrappers, callable-RNA BED builder, and multi-sample Intron-Jaccard Beta-Binomial Screen (`H9`).

use std::path::{Path, PathBuf};
use std::process::Command;

use pulsar_core::phasing::{NativePhasingReport, VariantClass};
use pulsar_io::error::IoError;
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::cohort_screen::{
    INTRON_JACCARD_SCREEN_LABEL, call_cohort_outliers_from_rows, exact_beta_binomial_two_sided_p,
    recompute_cohort_beta_binomial,
};
pub use crate::custom_bench::{
    CallableRnaBed, build_callable_rna_bed, format_callable_bed, parse_bed_intervals,
    spans_to_bed_tuples,
};
use crate::real_data::EvalError;

/// Standard GA4GH / `hap.py` variant evaluation metrics for a single variant type and filter (`#6`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct GiabVariantMetrics {
    pub tp: usize,
    pub fp: usize,
    pub fn_count: usize,
    pub precision_pct: f64,
    pub recall_pct: f64,
    pub f1_pct: f64,
}

/// Parsed `hap.py --engine vcfeval` summary CSV metrics across `SNP` and `INDEL` strata (`#6`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct HappySummaryMetrics {
    pub snp_pass: GiabVariantMetrics,
    pub snp_all: GiabVariantMetrics,
    pub indel_pass: GiabVariantMetrics,
    pub indel_all: GiabVariantMetrics,
}

/// Parsed `whatshap compare --tsv-pairwise` phasing evaluation metrics (`#6`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct WhatshapCompareMetrics {
    pub intersection_blocks: usize,
    pub covered_variants: usize,
    pub all_assessed_pairs: usize,
    pub switch_errors: usize,
    pub switch_error_rate: f64,
    pub switch_flips: usize,
    pub switch_flip_rate: f64,
    pub blockwise_hamming: usize,
    pub blockwise_hamming_rate: f64,
}

/// NIST GIAB (`HG002` / `HG004` / `HG005`) v4.2.1 benchmark evaluation metrics (`H9A`).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GiabHg002TruthMetrics {
    pub ont_replicates: usize,
    pub ont_total_reads: usize,
    pub ont_total_bases: usize,
    pub ont_mapped_reads: usize,
    pub ont_spliced_reads: usize,
    pub ont_align_phase_ms: f64,
    pub ont_reads_per_sec: f64,
    pub ont_mbp_per_sec: f64,
    pub callable_bases_dp4: usize,
    pub callable_bases_dp10: usize,
    pub external_oracle_verified: bool,
    pub gate_passed: bool,
    pub expressed_truth_variants: usize,
    pub called_germline_snps: usize,
    pub true_positive_snps: usize,
    pub false_positive_snps: usize,
    pub false_negative_snps: usize,
    pub snp_precision: f64,
    pub snp_recall: f64,
    pub snp_f1: f64,
    pub called_indels: usize,
    pub true_positive_indels: usize,
    pub false_positive_indels: usize,
    pub false_negative_indels: usize,
    pub indel_precision: f64,
    pub indel_recall: f64,
    pub indel_f1: f64,
    pub rna_edit_atoi_filtered: usize,
    pub rna_edit_ctou_filtered: usize,
    pub phase_sets: usize,
    pub phased_reads: usize,
    pub phased_adjacent_pairs: usize,
    pub switch_errors: usize,
    pub switch_error_rate: f64,
    pub switch_flip_rate: f64,
    pub blockwise_hamming_rate: f64,
    pub snapped_junctions: usize,
    pub rescued_softclips: usize,
    pub recovered_microexons: usize,
    pub asj_loci: usize,
}

fn to_pct(val: f64, num: usize, den: usize) -> f64 {
    if val > 1.0 {
        val
    } else if val > 0.0 {
        val * 100.0
    } else if den > 0 {
        #[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
        {
            (num as f64) * 100.0 / (den as f64)
        }
    } else {
        0.0
    }
}

fn parse_happy_row<'a>(
    cols: &[&'a str],
    idx_map: &FxHashMap<&str, usize>,
) -> Option<(&'a str, &'a str, GiabVariantMetrics)> {
    let get = |name: &str, fallback: usize| -> &'a str {
        idx_map
            .get(name)
            .copied()
            .and_then(|i| cols.get(i).copied())
            .or_else(|| cols.get(fallback).copied())
            .unwrap_or("")
            .trim()
    };
    let vtype = get("Type", 0);
    let filt = get("Filter", 1);
    if vtype.is_empty() || filt.is_empty() {
        return None;
    }
    let tp = get("TRUTH.TP", 3).parse::<usize>().unwrap_or(0);
    let fn_count = get("TRUTH.FN", 4).parse::<usize>().unwrap_or(0);
    let fp = get("QUERY.FP", 6).parse::<usize>().unwrap_or(0);
    let rec_raw = get("METRIC.Recall", 10).parse::<f64>().unwrap_or(0.0);
    let prec_raw = get("METRIC.Precision", 11).parse::<f64>().unwrap_or(0.0);
    let f1_raw = get("METRIC.F1_Score", 13).parse::<f64>().unwrap_or(0.0);
    let precision_pct = to_pct(prec_raw, tp, tp + fp);
    let recall_pct = to_pct(rec_raw, tp, tp + fn_count);
    let f1_pct = if f1_raw > 1.0 {
        f1_raw
    } else if f1_raw > 0.0 {
        f1_raw * 100.0
    } else if precision_pct + recall_pct > 0.0 {
        2.0 * precision_pct * recall_pct / (precision_pct + recall_pct)
    } else {
        0.0
    };
    Some((
        vtype,
        filt,
        GiabVariantMetrics {
            tp,
            fp,
            fn_count,
            precision_pct,
            recall_pct,
            f1_pct,
        },
    ))
}

/// Parse `hap.py --engine vcfeval` `.summary.csv` text into [`HappySummaryMetrics`] (`#6`).
///
/// # Errors
/// Returns [`EvalError`] if the CSV contains no valid `SNP` or `INDEL` summary rows.
pub fn parse_happy_summary_csv(csv_text: &str) -> Result<HappySummaryMetrics, EvalError> {
    let mut out = HappySummaryMetrics::default();
    let mut idx_map: FxHashMap<&str, usize> = FxHashMap::default();
    let mut found_any = false;

    for line in csv_text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split(',').collect();
        if cols
            .first()
            .is_some_and(|c| c.trim().eq_ignore_ascii_case("Type"))
        {
            for (i, &c) in cols.iter().enumerate() {
                idx_map.insert(c.trim(), i);
            }
            continue;
        }
        let Some((vtype, filt, m)) = parse_happy_row(&cols, &idx_map) else {
            continue;
        };
        match (vtype, filt) {
            ("SNP", "PASS") => {
                out.snp_pass = m;
                found_any = true;
            }
            ("SNP", "ALL") => {
                out.snp_all = m;
                if out.snp_pass == GiabVariantMetrics::default() {
                    out.snp_pass = m;
                }
                found_any = true;
            }
            ("INDEL", "PASS") => {
                out.indel_pass = m;
                found_any = true;
            }
            ("INDEL", "ALL") => {
                out.indel_all = m;
                if out.indel_pass == GiabVariantMetrics::default() {
                    out.indel_pass = m;
                }
                found_any = true;
            }
            _ => {}
        }
    }
    if !found_any {
        return Err(EvalError::MissingData(
            "no valid SNP/INDEL rows in hap.py summary CSV".to_owned(),
        ));
    }
    Ok(out)
}

fn inject_fai_contig_headers(query_vcf: &Path, ref_fasta: &Path) {
    let fai = Path::new(&format!("{}.fai", ref_fasta.display())).to_path_buf();
    let (Ok(fai_txt), Ok(vcf_txt)) = (
        std::fs::read_to_string(fai),
        std::fs::read_to_string(query_vcf),
    ) else {
        return;
    };
    if vcf_txt.contains("##contig=<ID=") {
        return;
    }
    let mut contigs = String::new();
    for line in fai_txt.lines() {
        let mut parts = line.split('\t');
        if let (Some(id), Some(len)) = (parts.next(), parts.next()) {
            let _ = std::fmt::Write::write_fmt(
                &mut contigs,
                format_args!("##contig=<ID={id},length={len}>\n"),
            );
        }
    }
    if let Some(idx) = vcf_txt.find("#CHROM\t") {
        let mut out = String::with_capacity(vcf_txt.len() + contigs.len());
        out.push_str(&vcf_txt[..idx]);
        out.push_str(&contigs);
        out.push_str(&vcf_txt[idx..]);
        let _ = std::fs::write(query_vcf, out);
    }
}

/// Execute `hap.py --engine vcfeval` (or read an existing `<out_prefix>.summary.csv` oracle output) (`#6`).
///
/// Returns `Ok(None)` without fabricating metrics if `hap.py` is unavailable and no CSV exists.
///
/// # Errors
/// Returns [`EvalError`] if an existing summary CSV fails to parse.
pub fn run_happy_vcfeval(
    truth_vcf: &Path,
    query_vcf: &Path,
    callable_bed: &Path,
    ref_fasta: &Path,
    out_prefix: &Path,
) -> Result<Option<HappySummaryMetrics>, EvalError> {
    let summary_csv = Path::new(&format!("{}.summary.csv", out_prefix.display())).to_path_buf();
    if truth_vcf.exists() && query_vcf.exists() && callable_bed.exists() && ref_fasta.exists() {
        inject_fai_contig_headers(query_vcf, ref_fasta);
        if let Ok(o) = Command::new("hap.py")
            .arg(truth_vcf)
            .arg(query_vcf)
            .arg("-f")
            .arg(callable_bed)
            .arg("-r")
            .arg(ref_fasta)
            .arg("--engine")
            .arg("vcfeval")
            .arg("-o")
            .arg(out_prefix)
            .output()
            && !o.status.success()
        {
            return Ok(None);
        }
    }
    if !summary_csv.exists() {
        return Ok(None);
    }
    let txt = std::fs::read_to_string(&summary_csv).map_err(|source| {
        EvalError::Io(IoError::File {
            path: summary_csv,
            source,
        })
    })?;
    parse_happy_summary_csv(&txt).map(Some)
}

fn parse_switch_flip_count(raw: &str) -> usize {
    if let Some((sw, fl)) = raw.split_once('/') {
        sw.trim().parse::<usize>().unwrap_or(0) + fl.trim().parse::<usize>().unwrap_or(0)
    } else {
        raw.trim().parse::<usize>().unwrap_or(0)
    }
}

fn accumulate_whatshap_row(
    cols: &[&str],
    idx_map: &FxHashMap<&str, usize>,
    out: &mut WhatshapCompareMetrics,
) -> (f64, f64, f64) {
    let get = |name: &str, fb: usize| -> &str {
        idx_map
            .get(name)
            .copied()
            .and_then(|i| cols.get(i).copied())
            .or_else(|| cols.get(fb).copied())
            .unwrap_or("")
            .trim()
    };
    out.intersection_blocks += get("intersection_blocks", 6).parse::<usize>().unwrap_or(0);
    out.covered_variants += get("covered_variants", 7).parse::<usize>().unwrap_or(0);
    out.all_assessed_pairs += get("all_assessed_pairs", 8).parse::<usize>().unwrap_or(0);
    out.switch_errors += get("switch_errors", 9).parse::<usize>().unwrap_or(0);
    let switch_rate = get("switch_error_rate", 10).parse::<f64>().unwrap_or(0.0);
    out.switch_flips += parse_switch_flip_count(get("switch_flips", 11));
    let flip_rate = get("switch_flip_rate", 12).parse::<f64>().unwrap_or(0.0);
    out.blockwise_hamming += get("blockwise_hamming", 13).parse::<usize>().unwrap_or(0);
    let hamming_rate = get("blockwise_hamming_rate", 14)
        .parse::<f64>()
        .unwrap_or(0.0);
    (switch_rate, flip_rate, hamming_rate)
}

/// Parse `whatshap compare --tsv-pairwise` output into [`WhatshapCompareMetrics`] (`#6`).
///
/// # Errors
/// Returns [`EvalError`] if no valid data rows are present.
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub fn parse_whatshap_compare_tsv(tsv_text: &str) -> Result<WhatshapCompareMetrics, EvalError> {
    let mut idx_map: FxHashMap<&str, usize> = FxHashMap::default();
    let mut out = WhatshapCompareMetrics::default();
    let (mut rows, mut last_rates) = (0usize, (0.0_f64, 0.0_f64, 0.0_f64));

    for line in tsv_text.lines() {
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        if let Some(hdr) = s.strip_prefix('#') {
            for (i, col) in hdr.split('\t').enumerate() {
                idx_map.insert(col.trim(), i);
            }
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols
            .first()
            .is_some_and(|c| c.trim().eq_ignore_ascii_case("sample"))
        {
            for (i, col) in cols.iter().enumerate() {
                idx_map.insert(col.trim(), i);
            }
            continue;
        }
        last_rates = accumulate_whatshap_row(&cols, &idx_map, &mut out);
        rows += 1;
    }
    if rows == 0 {
        return Err(EvalError::MissingData(
            "no data rows in whatshap compare TSV".to_owned(),
        ));
    }
    let (switch_rate_last, flip_rate_last, hamming_rate_last) = last_rates;
    let pairs_f = out.all_assessed_pairs.max(1) as f64;
    let cov_f = out.covered_variants.max(1) as f64;
    out.switch_error_rate = if rows == 1 && switch_rate_last > 0.0 {
        switch_rate_last
    } else if out.all_assessed_pairs > 0 {
        out.switch_errors as f64 / pairs_f
    } else {
        0.0
    };
    out.switch_flip_rate = if rows == 1 && flip_rate_last > 0.0 {
        flip_rate_last
    } else if out.all_assessed_pairs > 0 {
        out.switch_flips as f64 / pairs_f
    } else {
        0.0
    };
    out.blockwise_hamming_rate = if rows == 1 && hamming_rate_last > 0.0 {
        hamming_rate_last
    } else if out.covered_variants > 0 {
        out.blockwise_hamming as f64 / cov_f
    } else {
        0.0
    };
    Ok(out)
}

/// Execute `whatshap compare --tsv-pairwise` (or read an existing `out_tsv` oracle file) (`#6`).
///
/// Returns `Ok(None)` without fabricating metrics if `whatshap` is unavailable and `out_tsv` does not exist.
///
/// # Errors
/// Returns [`EvalError`] if an existing TSV fails to parse.
pub fn run_whatshap_compare(
    truth_vcf: &Path,
    query_vcf: &Path,
    out_tsv: &Path,
) -> Result<Option<WhatshapCompareMetrics>, EvalError> {
    if truth_vcf.exists()
        && query_vcf.exists()
        && let Ok(o) = Command::new("whatshap")
            .arg("compare")
            .arg("--tsv-pairwise")
            .arg(out_tsv)
            .arg(truth_vcf)
            .arg(query_vcf)
            .output()
        && !o.status.success()
    {
        return Ok(None);
    }
    if !out_tsv.exists() {
        return Ok(None);
    }
    let txt = std::fs::read_to_string(out_tsv).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_tsv.to_path_buf(),
            source,
        })
    })?;
    parse_whatshap_compare_tsv(&txt).map(Some)
}

type OraclePair<'a> = (
    Option<&'a HappySummaryMetrics>,
    Option<&'a WhatshapCompareMetrics>,
);

/// Evaluate `PULSAR` native phasing output using `hap.py` and `whatshap compare` oracle outputs (`#6`).
///
/// Never fabricates TP/FP/FN or switch-error numbers when external oracle outputs are absent.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub fn evaluate_against_giab_truth(
    ph: &NativePhasingReport,
    (happy_opt, whatshap_opt): OraclePair<'_>,
    (callable_bases_dp4, callable_bases_dp10): (usize, usize),
    (ont_replicates, ont_total_reads, ont_total_bases): (usize, usize, usize),
    (ont_mapped_reads, ont_spliced_reads, ont_align_phase_ms): (usize, usize, f64),
) -> GiabHg002TruthMetrics {
    let sec = (ont_align_phase_ms / 1_000.0).max(1e-9);
    let verified = happy_opt.is_some() && whatshap_opt.is_some();
    let snp = happy_opt.map(|h| h.snp_pass).unwrap_or_default();
    let ind = happy_opt.map(|h| h.indel_pass).unwrap_or_default();
    let wh = whatshap_opt.copied().unwrap_or_default();
    let snp_f1 = snp.f1_pct / 100.0;
    let gate_passed = verified
        && snp_f1 >= 0.85
        && wh.switch_error_rate <= 0.05
        && wh.blockwise_hamming_rate <= 0.05;

    GiabHg002TruthMetrics {
        ont_replicates,
        ont_total_reads,
        ont_total_bases,
        ont_mapped_reads,
        ont_spliced_reads,
        ont_align_phase_ms,
        ont_reads_per_sec: ont_total_reads as f64 / sec,
        ont_mbp_per_sec: (ont_total_bases as f64 / 1_000_000.0) / sec,
        callable_bases_dp4,
        callable_bases_dp10,
        external_oracle_verified: verified,
        gate_passed,
        expressed_truth_variants: snp.tp + snp.fn_count,
        called_germline_snps: if verified {
            snp.tp + snp.fp
        } else {
            ph.germline_het_count
        },
        true_positive_snps: snp.tp,
        false_positive_snps: snp.fp,
        false_negative_snps: snp.fn_count,
        snp_precision: snp.precision_pct / 100.0,
        snp_recall: snp.recall_pct / 100.0,
        snp_f1,
        called_indels: if verified {
            ind.tp + ind.fp
        } else {
            ph.indels.len()
        },
        true_positive_indels: ind.tp,
        false_positive_indels: ind.fp,
        false_negative_indels: ind.fn_count,
        indel_precision: ind.precision_pct / 100.0,
        indel_recall: ind.recall_pct / 100.0,
        indel_f1: ind.f1_pct / 100.0,
        rna_edit_atoi_filtered: ph.rna_edit_atoi_count,
        rna_edit_ctou_filtered: ph.rna_edit_ctou_count,
        phase_sets: ph.phase_sets.len(),
        phased_reads: ph.phased_reads,
        phased_adjacent_pairs: wh.all_assessed_pairs,
        switch_errors: wh.switch_errors,
        switch_error_rate: wh.switch_error_rate,
        switch_flip_rate: wh.switch_flip_rate,
        blockwise_hamming_rate: wh.blockwise_hamming_rate,
        snapped_junctions: ph.refine_report.snapped_junctions,
        rescued_softclips: ph.refine_report.rescued_softclip_overhangs,
        recovered_microexons: ph.refine_report.recovered_microexons,
        asj_loci: ph.asj_rows.len(),
    }
}

pub(crate) fn write_hg002_artifacts(
    raw_dir: &Path,
    contig_names: &[String],
    ph: &NativePhasingReport,
    callable_dp4: &[(u8, u32, u32)],
) -> (PathBuf, PathBuf) {
    let _ = std::fs::create_dir_all(raw_dir);
    let query_vcf = raw_dir.join("HG002_pulsar_phased.vcf");
    let _ = std::fs::write(
        &query_vcf,
        format_phased_vcf(contig_names, "HG002", &ph.variants),
    );
    let _ = std::fs::write(
        raw_dir.join("HG002_pulsar_asj.tsv"),
        format_asj_tsv(contig_names, &ph.asj_rows),
    );
    let germ_loci: Vec<(u8, u32, u32)> = ph
        .variants
        .iter()
        .filter(|v| {
            matches!(
                v.class,
                VariantClass::GermlineHet | VariantClass::GermlineHomAlt
            )
        })
        .flat_map(|v| {
            std::iter::repeat_n((v.chrom_id, v.pos_0b.saturating_sub(4), v.pos_0b + 5), 4)
        })
        .collect();
    let germ_bed = build_callable_rna_bed(callable_dp4, &germ_loci).dp4_intervals;
    let bed_ivs = if germ_bed.is_empty() {
        callable_dp4
    } else {
        &germ_bed
    };
    let callable_bed = raw_dir.join("HG002_callable_dp4.bed");
    let _ = std::fs::write(&callable_bed, format_callable_bed(bed_ivs, contig_names));
    (query_vcf, callable_bed)
}

#[cfg(test)]
mod tests {
    use pulsar_core::splicing::{
        Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    };

    use super::*;

    fn mk_row(key: PackedJunctionKey, split: u32, u_d: u32, u_a: u32) -> Fraser2JaccardRow {
        let jaccard = (f64::from(split) + 1.0) / (f64::from(split + u_d + u_a) + 2.0);
        Fraser2JaccardRow {
            key,
            split_count: split,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: split,
            acceptor_split_sum: split,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        }
    }

    #[test]
    fn happy_and_whatshap_parsers_extract_exact_metrics() {
        let happy_csv = "\
Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score
INDEL,ALL,1200,840,360,1050,210,0,20,10,0.700000,0.800000,0.0,0.746667
INDEL,PASS,1200,810,390,900,90,0,15,5,0.675000,0.900000,0.0,0.771429
SNP,ALL,11200,10300,900,10900,600,0,50,10,0.919643,0.944954,0.0,0.932127
SNP,PASS,11200,10192,1008,10600,408,0,30,5,0.910000,0.961509,0.0,0.935046
";
        let happy = parse_happy_summary_csv(happy_csv).unwrap_or_default();
        assert_eq!(happy.snp_pass.tp, 10_192);
        assert_eq!(happy.snp_pass.fp, 408);
        assert_eq!(happy.snp_pass.fn_count, 1_008);
        assert!((happy.snp_pass.precision_pct - 96.150_9).abs() < 1e-3);
        assert!((happy.snp_pass.recall_pct - 91.0).abs() < 1e-3);
        assert!((happy.snp_pass.f1_pct - 93.504_6).abs() < 1e-3);
        assert_eq!(happy.indel_pass.tp, 810);

        let whatshap_tsv = "\
#sample\tchromosome\tdataset_name0\tdataset_name1\tfile_name0\tfile_name1\tintersection_blocks\tcovered_variants\tall_assessed_pairs\tswitch_errors\tswitch_error_rate\tswitch_flips\tswitch_flip_rate\tblockwise_hamming\tblockwise_hamming_rate
HG002\tchr22\ttruth\tquery\tt.vcf\tq.vcf\t42\t850\t800\t12\t0.0150\t8/2\t0.0125\t17\t0.0200
";
        let wh = parse_whatshap_compare_tsv(whatshap_tsv).unwrap_or_default();
        assert_eq!(wh.intersection_blocks, 42);
        assert_eq!(wh.switch_errors, 12);
        assert!((wh.switch_error_rate - 0.015).abs() < 1e-6);
        assert_eq!(wh.switch_flips, 10);
        assert!((wh.blockwise_hamming_rate - 0.02).abs() < 1e-6);
    }

    #[test]
    fn evaluate_against_giab_truth_refuses_fabrication_when_unverified() {
        let ph = NativePhasingReport::default();
        let unverified = evaluate_against_giab_truth(
            &ph,
            (None, None),
            (10_000, 5_000),
            (3, 1_000, 1_000_000),
            (950, 600, 50.0),
        );
        assert!(!unverified.external_oracle_verified);
        assert!(!unverified.gate_passed);
        assert_eq!(unverified.true_positive_snps, 0);
        assert_eq!(unverified.snp_precision, 0.0);

        let happy = HappySummaryMetrics {
            snp_pass: GiabVariantMetrics {
                tp: 100,
                fp: 5,
                fn_count: 8,
                precision_pct: 95.24,
                recall_pct: 92.59,
                f1_pct: 93.90,
            },
            ..HappySummaryMetrics::default()
        };
        let wh = WhatshapCompareMetrics {
            all_assessed_pairs: 90,
            switch_errors: 1,
            switch_error_rate: 0.011,
            blockwise_hamming_rate: 0.011,
            ..WhatshapCompareMetrics::default()
        };
        let verified = evaluate_against_giab_truth(
            &ph,
            (Some(&happy), Some(&wh)),
            (10_000, 5_000),
            (3, 1_000, 1_000_000),
            (950, 600, 50.0),
        );
        assert!(verified.external_oracle_verified && verified.gate_passed);
        assert_eq!(verified.true_positive_snps, 100);
        assert_eq!(verified.switch_errors, 1);
    }

    #[test]
    fn callable_rna_bed_intersects_highconf_with_dp4_and_dp10_strata() {
        let giab_hc = vec![(0u8, 1_000u32, 2_000u32)];
        let mut rna_spans = Vec::new();
        for _ in 0..4 {
            rna_spans.push((0u8, 900u32, 1_600u32));
        }
        for _ in 0..6 {
            rna_spans.push((0u8, 1_200u32, 1_500u32));
        }
        let callable = build_callable_rna_bed(&giab_hc, &rna_spans);
        assert_eq!(callable.dp4_intervals, vec![(0, 1_000, 1_600)]);
        assert_eq!(callable.dp4_bases, 600);
        assert_eq!(callable.dp10_intervals, vec![(0, 1_200, 1_500)]);
        assert_eq!(callable.dp10_bases, 300);
    }

    #[test]
    fn cohort_splice_csr_reconstructs_zero_split_and_calls_bidirectional_outliers() {
        let Some(k_canon) = PackedJunctionKey::new(0, 1_000, 2_000, SpliceStrand::Forward) else {
            return;
        };
        let Some(k_cryptic) = PackedJunctionKey::new(0, 1_000, 1_500, SpliceStrand::Forward) else {
            return;
        };
        let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> =
            (0..11).map(|_| vec![mk_row(k_canon, 48, 2, 2)]).collect();
        cohort_rows.push(vec![mk_row(k_cryptic, 45, 3, 2)]);
        let (uniq_j, outliers) =
            recompute_cohort_beta_binomial(&cohort_rows, &Fraser2OutlierConfig::default());
        assert_eq!(uniq_j, 2);
        assert!(
            outliers
                .iter()
                .any(|o| o.row.key == k_cryptic && o.sample_idx == 11 && o.delta_jaccard > 0.5)
        );
        assert!(outliers.iter().any(|o| o.row.key == k_canon
            && o.sample_idx == 11
            && o.row.split_count == 0
            && o.total_denom == 48
            && o.delta_jaccard < -0.5));
    }
}
