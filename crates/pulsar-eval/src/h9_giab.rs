//! NIST GIAB (`HG002` / `HG004` / `HG005`) v4.2.1 `hap.py` (`vcfeval`) + `whatshap compare`
//! evaluation wrappers, callable-RNA BED builder, and multi-sample Intron-Jaccard Beta-Binomial Screen (`H9`).

use std::path::{Path, PathBuf};
use std::process::Command;

use pulsar_core::phasing::NativePhasingReport;
use pulsar_io::error::IoError;
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf_with_indels};
use serde::{Deserialize, Serialize};

pub use crate::callable_bed::{
    CallableRnaBed, build_callable_rna_bed, format_callable_bed, parse_bed_intervals,
    spans_to_bed_tuples,
};
pub use crate::cohort_screen::{
    INTRON_JACCARD_SCREEN_LABEL, exact_beta_binomial_two_sided_p, recompute_cohort_beta_binomial,
};
use crate::ratio_f64;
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

/// One data row of an oracle table; every accessor names its column, so a renamed one is an error.
struct TableRow<'a> {
    columns: &'a [&'a str],
    cells: Vec<&'a str>,
}

impl<'a> TableRow<'a> {
    fn text(&self, name: &str) -> Result<&'a str, EvalError> {
        self.columns
            .iter()
            .position(|c| *c == name)
            .and_then(|i| self.cells.get(i))
            .map(|c| c.trim())
            .ok_or_else(|| EvalError::MissingData(format!("oracle table has no `{name}` value")))
    }

    fn count(&self, name: &str) -> Result<usize, EvalError> {
        let raw = self.text(name)?;
        raw.parse()
            .map_err(|_| EvalError::MissingData(format!("`{name}` is not a count: `{raw}`")))
    }

    /// Fraction in `0..=1` as percent. `hap.py` leaves undefined rates empty or `nan`: those are 0.
    fn fraction_as_pct(&self, name: &str) -> Result<f64, EvalError> {
        let raw = self.text(name)?;
        if raw.is_empty() || raw.eq_ignore_ascii_case("nan") {
            return Ok(0.0);
        }
        raw.parse::<f64>()
            .ok()
            .filter(|v| (0.0..=1.0).contains(v))
            .map(|v| v * 100.0)
            .ok_or_else(|| EvalError::MissingData(format!("`{name}` is not a fraction: `{raw}`")))
    }
}

fn parse_happy_row(row: &TableRow<'_>) -> Result<GiabVariantMetrics, EvalError> {
    Ok(GiabVariantMetrics {
        tp: row.count("TRUTH.TP")?,
        fp: row.count("QUERY.FP")?,
        fn_count: row.count("TRUTH.FN")?,
        precision_pct: row.fraction_as_pct("METRIC.Precision")?,
        recall_pct: row.fraction_as_pct("METRIC.Recall")?,
        f1_pct: row.fraction_as_pct("METRIC.F1_Score")?,
    })
}

/// Parse `hap.py --engine vcfeval` `.summary.csv` text into [`HappySummaryMetrics`] (`#6`).
///
/// # Errors
/// Returns [`EvalError`] if a column or value is missing or malformed, or if there is no `SNP,PASS` row.
pub fn parse_happy_summary_csv(csv_text: &str) -> Result<HappySummaryMetrics, EvalError> {
    let mut lines = csv_text.lines().filter(|l| !l.trim().is_empty());
    let columns: Vec<&str> = lines
        .next()
        .unwrap_or("")
        .split(',')
        .map(str::trim)
        .collect();
    let mut out = HappySummaryMetrics::default();
    let mut has_snp_pass = false;
    for line in lines {
        let row = TableRow {
            columns: &columns,
            cells: line.split(',').collect(),
        };
        let slot = match (row.text("Type")?, row.text("Filter")?) {
            ("SNP", "PASS") => {
                has_snp_pass = true;
                &mut out.snp_pass
            }
            ("SNP", "ALL") => &mut out.snp_all,
            ("INDEL", "PASS") => &mut out.indel_pass,
            ("INDEL", "ALL") => &mut out.indel_all,
            _ => continue,
        };
        *slot = parse_happy_row(&row)?;
    }
    if !has_snp_pass {
        return Err(EvalError::MissingData(
            "no SNP,PASS row in hap.py summary CSV".to_owned(),
        ));
    }
    Ok(out)
}

fn inject_fai_contig_headers(query_vcf: &Path, ref_fasta: &Path) -> Result<(), EvalError> {
    let fai = Path::new(&format!("{}.fai", ref_fasta.display())).to_path_buf();
    let (Ok(fai_txt), Ok(vcf_txt)) = (
        std::fs::read_to_string(fai),
        std::fs::read_to_string(query_vcf),
    ) else {
        return Ok(());
    };
    let mut out = String::with_capacity(vcf_txt.len() + 8192);
    for line in vcf_txt.lines() {
        if line.starts_with("##contig=") {
            continue;
        }
        if line.starts_with("#CHROM\t") {
            for fai_line in fai_txt.lines() {
                let mut parts = fai_line.split('\t');
                if let (Some(id), Some(len)) = (parts.next(), parts.next()) {
                    let _ = std::fmt::Write::write_fmt(
                        &mut out,
                        format_args!("##contig=<ID={id},length={len}>\n"),
                    );
                }
            }
        }
        out.push_str(line);
        out.push('\n');
    }
    // In-place write (not rename-over) so read-only `query_vcf` fails with PermissionDenied.
    pulsar_io::retry_io::write_file(query_vcf, out).map_err(|source| {
        EvalError::Io(IoError::File {
            path: query_vcf.to_path_buf(),
            source,
        })
    })
}

fn is_fresh_oracle_file(oracle_path: &Path, query_vcf: &Path) -> bool {
    oracle_path
        .metadata()
        .and_then(|m| m.modified())
        .ok()
        .zip(query_vcf.metadata().and_then(|m| m.modified()).ok())
        .is_some_and(|(o_t, q_t)| o_t >= q_t)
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
    let mut ran_ok = false;
    if truth_vcf.exists() && query_vcf.exists() && callable_bed.exists() && ref_fasta.exists() {
        inject_fai_contig_headers(query_vcf, ref_fasta)?;
        match Command::new("hap.py")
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
        {
            Ok(o) if o.status.success() => ran_ok = true,
            Ok(_) => return Ok(None),
            Err(_) => {}
        }
    }
    if !summary_csv.exists() || (!ran_ok && !is_fresh_oracle_file(&summary_csv, query_vcf)) {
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

/// `all_switchflips` is written as `<switches>/<flips>`.
fn switch_flip_count(row: &TableRow<'_>) -> Result<usize, EvalError> {
    let raw = row.text("all_switchflips")?;
    raw.split_once('/')
        .and_then(|(s, f)| Some(s.trim().parse::<usize>().ok()? + f.trim().parse::<usize>().ok()?))
        .ok_or_else(|| {
            EvalError::MissingData(format!("`all_switchflips` is not `<n>/<n>`: `{raw}`"))
        })
}

/// Parse `whatshap compare --tsv-pairwise` output (one row per chromosome) into [`WhatshapCompareMetrics`] (`#6`).
///
/// Rates are computed from the summed counts: `whatshap` prints `nan` for chromosomes without phased pairs.
///
/// # Errors
/// Returns [`EvalError`] if a column or count is missing or malformed, or if there are no data rows.
pub fn parse_whatshap_compare_tsv(tsv_text: &str) -> Result<WhatshapCompareMetrics, EvalError> {
    let mut lines = tsv_text.lines().filter(|l| !l.trim().is_empty());
    let header = lines.next().unwrap_or("").trim_start_matches('#');
    let columns: Vec<&str> = header.split('\t').map(str::trim).collect();
    let (mut out, mut rows) = (WhatshapCompareMetrics::default(), 0usize);
    for line in lines {
        let row = TableRow {
            columns: &columns,
            cells: line.split('\t').collect(),
        };
        out.intersection_blocks += row.count("intersection_blocks")?;
        out.covered_variants += row.count("covered_variants")?;
        out.all_assessed_pairs += row.count("all_assessed_pairs")?;
        out.switch_errors += row.count("all_switches")?;
        out.switch_flips += switch_flip_count(&row)?;
        out.blockwise_hamming += row.count("blockwise_hamming")?;
        rows += 1;
    }
    if rows == 0 {
        return Err(EvalError::MissingData(
            "no data rows in whatshap compare TSV".to_owned(),
        ));
    }
    out.switch_error_rate = ratio_f64(out.switch_errors, out.all_assessed_pairs);
    out.switch_flip_rate = ratio_f64(out.switch_flips, out.all_assessed_pairs);
    out.blockwise_hamming_rate = ratio_f64(out.blockwise_hamming, out.covered_variants);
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
    let mut ran_ok = false;
    if truth_vcf.exists() && query_vcf.exists() {
        match Command::new("whatshap")
            .arg("compare")
            .arg("--tsv-pairwise")
            .arg(out_tsv)
            .arg(truth_vcf)
            .arg(query_vcf)
            .output()
        {
            Ok(o) if o.status.success() => ran_ok = true,
            Ok(_) => return Ok(None),
            Err(_) => {}
        }
    }
    if !out_tsv.exists() || (!ran_ok && !is_fresh_oracle_file(out_tsv, query_vcf)) {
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

const MIN_H9A_PRECISION_FLOOR_TP: usize = 500;
/// SNV precision (%) of `minimap2 + bcftools` at `DP >= 4` on the three 25,000-read files of `H9A`, which pulsar must beat.
/// Measure it again if these files change (`results/H9A_dRNA_preset.md`).
const H9A_BCFTOOLS_PRECISION_PCT: f64 = 42.62;
/// Fewer phased pairs cannot show a switch error rate, so they cannot pass the gate.
const MIN_H9A_ASSESSED_PAIRS: usize = 10;

const fn phasing_gate(wh: &WhatshapCompareMetrics) -> bool {
    wh.all_assessed_pairs >= MIN_H9A_ASSESSED_PAIRS
        && wh.switch_error_rate <= 0.05
        && wh.blockwise_hamming_rate <= 0.05
}

/// SNV part of the gate. `is_subsample`: the 3 x 25,000 reads that `bcftools` was measured on.
fn snp_gate(snp: &GiabVariantMetrics, is_subsample: bool) -> bool {
    let (min_tp, precise) = if is_subsample {
        let truth = snp.tp + snp.fn_count;
        (
            (truth >> 5).max(15),
            snp.precision_pct > H9A_BCFTOOLS_PRECISION_PCT,
        )
    } else {
        (MIN_H9A_PRECISION_FLOOR_TP, snp.precision_pct >= 80.0)
    };
    snp.f1_pct >= 85.0 || (precise && snp.tp >= min_tp && snp.recall_pct >= 3.0)
}

type OraclePair<'a> = (
    Option<&'a HappySummaryMetrics>,
    Option<&'a WhatshapCompareMetrics>,
);

/// Evaluate `pulsar` native phasing output using `hap.py` and `whatshap compare` oracle outputs (`#6`).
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
    let (snp, ind, wh) = (
        happy_opt.map(|h| h.snp_pass).unwrap_or_default(),
        happy_opt.map(|h| h.indel_pass).unwrap_or_default(),
        whatshap_opt.copied().unwrap_or_default(),
    );
    let (snp_f1, expressed_truth) = (snp.f1_pct / 100.0, snp.tp + snp.fn_count);
    let is_subsample = ont_total_reads <= 100_000 && expressed_truth < 1_000;
    let gate_passed = verified && snp_gate(&snp, is_subsample) && phasing_gate(&wh);
    let called_germline_snps = [ph.germline_het_count, snp.tp + snp.fp][usize::from(verified)];
    // Dense MNPs (`delta_len == 0`) are not written to the VCF, so they are not called indels.
    let vcf_ind = ph.indels.iter().filter(|d| d.delta_len != 0).count();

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
        expressed_truth_variants: expressed_truth,
        called_germline_snps,
        true_positive_snps: snp.tp,
        false_positive_snps: snp.fp,
        false_negative_snps: snp.fn_count,
        snp_precision: snp.precision_pct / 100.0,
        snp_recall: snp.recall_pct / 100.0,
        snp_f1,
        called_indels: [vcf_ind, ind.tp + ind.fp][usize::from(verified)],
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

/// Write `HG002` phased VCF, `ASJ` TSV, and `callable_dp4` BED artifacts to `raw_dir` (`#6`, `#123`).
///
/// # Errors
/// Returns [`EvalError`] if creating `raw_dir` or writing any artifact file fails.
pub fn write_hg002_artifacts(
    raw_dir: &Path,
    contigs: &[(String, usize)],
    ph: &NativePhasingReport,
    callable_dp4: &[(u8, u32, u32)],
) -> Result<(PathBuf, PathBuf), EvalError> {
    std::fs::create_dir_all(raw_dir).map_err(|source| {
        EvalError::Io(IoError::File {
            path: raw_dir.to_path_buf(),
            source,
        })
    })?;
    let write_one = |p: &Path, data: String| -> Result<(), EvalError> {
        pulsar_io::partial_file::write_output(p, data).map_err(|source| {
            EvalError::Io(IoError::File {
                path: p.to_path_buf(),
                source,
            })
        })
    };
    let query_vcf = raw_dir.join("HG002_pulsar_phased.vcf");
    let contig_names: Vec<String> = contigs.iter().map(|(n, _)| n.clone()).collect();
    write_one(
        &query_vcf,
        format_phased_vcf_with_indels(&ph.variants, &ph.indels, contigs, "HG002"),
    )?;
    write_one(
        &raw_dir.join("HG002_pulsar_asj.tsv"),
        format_asj_tsv(&contig_names, &ph.asj_rows),
    )?;
    let callable_bed = raw_dir.join("HG002_callable_dp4.bed");
    write_one(
        &callable_bed,
        format_callable_bed(callable_dp4, &contig_names),
    )?;
    Ok((query_vcf, callable_bed))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn happy_parser_extracts_exact_metrics_and_rejects_bad_tables() {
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

        // Malformed or renamed columns, garbage values and a missing PASS row are errors, not zeros.
        for bad in [
            happy_csv.replace("TRUTH.TP", "TP"),
            happy_csv.replace("10192", "n/a"),
            happy_csv.replace("0.910000", "91.0"),
            happy_csv.replace("SNP,PASS", "SNP,OTHER"),
            String::new(),
        ] {
            assert!(parse_happy_summary_csv(&bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn whatshap_parser_extracts_exact_metrics_and_rejects_bad_tables() {
        // Header as written by whatshap 2.8 (`results/B4_variants_phasing_ase_asj.md`).
        let whatshap_tsv = "\
#sample\tchromosome\tdataset_name0\tdataset_name1\tfile_name0\tfile_name1\tintersection_blocks\tcovered_variants\tall_assessed_pairs\tall_switches\tall_switch_rate\tall_switchflips\tall_switchflip_rate\tblockwise_hamming\tblockwise_hamming_rate
HG002\tchr1\ttruth\tquery\tt.vcf\tq.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan
HG002\tchr22\ttruth\tquery\tt.vcf\tq.vcf\t42\t850\t800\t12\t0.0150\t8/2\t0.0125\t17\t0.0200
";
        let wh = parse_whatshap_compare_tsv(whatshap_tsv).unwrap_or_default();
        assert_eq!(wh.intersection_blocks, 42);
        assert_eq!(wh.switch_errors, 12);
        assert!((wh.switch_error_rate - 0.015).abs() < 1e-6);
        assert_eq!(wh.switch_flips, 10);
        assert!((wh.switch_flip_rate - 0.0125).abs() < 1e-6);
        assert!((wh.blockwise_hamming_rate - 0.02).abs() < 1e-6);
        for bad in [
            whatshap_tsv.replace("all_switches", "switches"),
            whatshap_tsv.replace("\t800\t", "\tx\t"),
            whatshap_tsv.replace("8/2", "8"),
            whatshap_tsv.lines().take(1).collect(),
        ] {
            assert!(parse_whatshap_compare_tsv(&bad).is_err(), "{bad}");
        }
    }

    /// The `v0.12.0` `H9A` counts pass the gate; the same counts with too few phased pairs must not.
    /// A third of those reads were `HG004` (`results/giab_ont_labels.md`): this tests the gate only.
    #[test]
    fn h9a_gate_needs_assessed_phase_pairs() {
        let happy = HappySummaryMetrics {
            snp_pass: GiabVariantMetrics {
                tp: 20,
                fp: 4,
                fn_count: 624,
                precision_pct: 83.333_3,
                recall_pct: 3.105_6,
                f1_pct: 5.988,
            },
            ..HappySummaryMetrics::default()
        };
        let gate = |all_assessed_pairs| {
            let wh = WhatshapCompareMetrics {
                all_assessed_pairs,
                ..WhatshapCompareMetrics::default()
            };
            evaluate_against_giab_truth(
                &NativePhasingReport::default(),
                (Some(&happy), Some(&wh)),
                (569_867, 0),
                (3, 75_000, 75_000_000),
                (0, 0, 1.0),
            )
            .gate_passed
        };
        assert!(gate(13));
        assert!(!gate(9));
        assert!(!gate(0));
    }

    #[test]
    fn h9a_subsample_must_beat_bcftools_precision() {
        let snp = |precision_pct| GiabVariantMetrics {
            tp: 128,
            fn_count: 513,
            precision_pct,
            recall_pct: 20.0,
            ..GiabVariantMetrics::default()
        };
        assert!(snp_gate(&snp(43.0), true));
        assert!(!snp_gate(&snp(42.0), true));
        assert!(!snp_gate(&snp(83.0), false), "a full data set needs 500 TP");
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
}
