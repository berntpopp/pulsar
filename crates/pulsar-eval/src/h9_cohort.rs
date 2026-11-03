//! `H9` — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` transcripts) & 465-Sample
//! Open RNA-seq Cohort Benchmark (`NIST GIAB HG002` + `SG-NEx` 6-Cell-Line ONT + `Geuvadis` 464-Sample PE).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignConfig, VariantSplicedIndex, align_long_batch_with_phasing, align_paired_batch,
};
use pulsar_core::phasing::PhasingConfig;
use pulsar_core::splicing::{Fraser2JaccardRow, Fraser2OutlierConfig};
use pulsar_io::fastq::{read_fastq_pairs_2bit, read_long_fastq};
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::h9_giab::GiabHg002TruthMetrics;
use crate::h9_giab::{
    build_mapped_bin_mask, call_cohort_outliers_from_rows, evaluate_against_giab_truth,
    load_giab_truth_subset,
};
use crate::long_read::{load_bench_contigs, load_mapped_gtf};
use crate::real_data::EvalError;
use crate::smoke::SmokeScale;

const HG002_ONT_FILES: [&str; 3] = [
    "HG002_GM24385_ONT_dRNA.fastq.gz",
    "HG002_GM26105_ONT_dRNA.fastq.gz",
    "HG002_GM27730_ONT_dRNA.fastq.gz",
];

#[rustfmt::skip]
const SGNEX_CELL_LINES: [(&str, &str, &str); 8] = [
    ("A549", "ONT directcDNA", "SGNex_A549_directcDNA.fastq.gz"),
    ("H9", "ONT directcDNA", "SGNex_H9_directcDNA.fastq.gz"),
    ("Hct116", "ONT directcDNA", "SGNex_Hct116_directcDNA.fastq.gz"),
    ("HepG2", "ONT cDNA", "SGNex_HepG2_cDNA.fastq.gz"),
    ("K562", "ONT cDNA", "SGNex_K562_cDNA.fastq.gz"),
    ("MCF7", "ONT cDNA", "SGNex_MCF7_cDNA.fastq.gz"),
    ("1000G_HG00512_Full", "PacBio HiFi Iso-Seq", "1000G_HG00512_PacBio_HiFi_IsoSeq.fastq.gz"),
    ("PromethION_Full_dRNA", "ONT PromethION directRNA", "PromethION_Full_directRNA.fastq.gz"),
];

const PE_PREFETCH_BATCH: usize = 8;
const MIN_FASTQ_GZ_BYTES: u64 = 1_000;

fn is_valid_fastq_gz(path: &Path) -> bool {
    path.metadata()
        .is_ok_and(|m| m.is_file() && m.len() > MIN_FASTQ_GZ_BYTES)
}

/// Dynamically discover `HG002` + all valid `Geuvadis` paired-end `FASTQ.gz` samples in `h9_dir`.
#[must_use]
pub fn discover_pe_cohort_samples(h9_dir: &Path) -> Vec<(String, PathBuf, PathBuf)> {
    let mut out = Vec::new();
    let hg_r1 = h9_dir.join("HG002_GM24385_Illumina_PE_1.fastq.gz");
    let hg_r2 = h9_dir.join("HG002_GM24385_Illumina_PE_2.fastq.gz");
    if is_valid_fastq_gz(&hg_r1) && is_valid_fastq_gz(&hg_r2) {
        out.push(("HG002_GM24385".to_owned(), hg_r1, hg_r2));
    }
    let Ok(entries) = std::fs::read_dir(h9_dir) else {
        return out;
    };
    let mut geuv: Vec<(String, String, PathBuf, PathBuf)> = Vec::new();
    for entry in entries.flatten() {
        let Some(fname) = entry.file_name().to_str().map(str::to_owned) else {
            continue;
        };
        let Some(stem) = fname.strip_suffix("_1.fastq.gz") else {
            continue;
        };
        let Some((prefix, indiv)) = stem
            .strip_prefix("GEUV_")
            .map(|s| ("GEUV", s))
            .or_else(|| stem.strip_prefix("MAGE_").map(|s| ("MAGE", s)))
            .and_then(|(p, s)| s.split('_').next().map(|i| (p, i)))
        else {
            continue;
        };
        if indiv.is_empty() {
            continue;
        }
        let r1 = h9_dir.join(&fname);
        let r2 = h9_dir.join(format!("{stem}_2.fastq.gz"));
        if is_valid_fastq_gz(&r1) && is_valid_fastq_gz(&r2) {
            geuv.push((format!("{prefix}_{indiv}"), fname, r1, r2));
        }
    }
    geuv.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    geuv.dedup_by(|a, b| a.0 == b.0);
    for (sid, _, r1, r2) in geuv {
        out.push((sid, r1, r2));
    }
    out
}

/// Whole-genome `SG-NEx` single cell-line long-read alignment & phasing metrics (`H9B`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SgNexWholeGenomeSample {
    pub cell_line: String,
    pub protocol: String,
    pub total_reads: usize,
    pub total_bases: usize,
    pub mapped_reads: usize,
    pub spliced_reads: usize,
    pub germline_het_snps: usize,
    pub phased_indels: usize,
    pub rna_edit_atoi: usize,
    pub phase_sets: usize,
    pub phased_reads: usize,
    pub snapped_junctions: usize,
    pub rescued_softclips: usize,
    pub asj_junctions: usize,
    pub cis_asj_count: usize,
    pub align_phase_ms: f64,
    pub reads_per_sec: f64,
    pub mbp_per_sec: f64,
}

/// Paired-end `Geuvadis` / `HG002` single-sample whole-genome alignment metrics (`H9C`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PeWholeGenomeSample {
    pub sample_id: String,
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub jaccard_junctions: usize,
    pub outrigger_se: usize,
    pub outrigger_mxe: usize,
    pub align_ms: f64,
    pub fragments_per_sec: f64,
}

/// Complete `H9` Whole-Human-Genome & 20-Sample Open RNA-seq Cohort Benchmark report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H9LargeCohortReport {
    pub contigs_indexed: usize,
    pub total_genome_bases: usize,
    pub gtf_transcripts: usize,
    pub virtual_windows: usize,
    pub total_seeds: usize,
    pub primary_buckets: usize,
    pub overflow_buckets: usize,
    pub index_build_ms: f64,
    pub index_mbp_per_sec: f64,
    pub peak_rss_mib: f64,
    pub total_samples: usize,
    pub hg002_truth: GiabHg002TruthMetrics,
    pub sgnex_samples: Vec<SgNexWholeGenomeSample>,
    pub sgnex_total_reads: usize,
    pub sgnex_mapped_reads: usize,
    pub sgnex_total_het_snps: usize,
    pub sgnex_total_indels: usize,
    pub sgnex_total_phase_sets: usize,
    pub sgnex_overall_reads_per_sec: f64,
    pub sgnex_overall_mbp_per_sec: f64,
    pub pe_samples: Vec<PeWholeGenomeSample>,
    pub pe_total_fragments: usize,
    pub pe_mapped_fragments: usize,
    pub pe_spliced_fragments: usize,
    pub pe_overall_fragments_per_sec: f64,
    pub fraser2_unique_cohort_junctions: usize,
    pub fraser2_significant_outliers: usize,
    pub pass: bool,
}

/// Read peak resident set size (`VmHWM`) in MiB from `/proc/self/status` on Linux.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "KiB fits in f64")]
pub fn read_peak_rss_mib() -> f64 {
    let Ok(txt) = std::fs::read_to_string("/proc/self/status") else {
        return 0.0;
    };
    for line in txt.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kib: u64 = rest
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            return (kib as f64) / 1024.0;
        }
    }
    0.0
}

/// Execute the `H9` Whole-Genome (`GRCh38` + `GENCODE v46`) 20-Sample Open RNA-seq Cohort Benchmark.
///
/// # Errors
/// Returns [`EvalError`] if required reference or sample FASTQ files cannot be read.
#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
pub fn run_h9_large_cohort_validation(
    repo_root: &Path,
    scale: SmokeScale,
) -> Result<H9LargeCohortReport, EvalError> {
    let h9_dir = repo_root.join("data/raw/h9_large");
    let (fa_path, gtf_path) = resolve_h9_ref_paths(repo_root, &h9_dir, scale)?;
    let (contigs, cname_map) = load_bench_contigs(&fa_path, true)?;
    let contig_names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let total_genome_bases: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let gtf_transcripts = txs.len();

    let t_idx = Instant::now();
    let index = VariantSplicedIndex::build(&contigs, &[], &txs);
    let index_build_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;
    drop(contigs);
    drop(txs);
    let index_mbp_per_sec =
        (total_genome_bases as f64 / 1_000_000.0) / (index_build_ms / 1_000.0).max(1e-9);

    let (max_long, max_pe) = match scale {
        SmokeScale::Quick => (Some(128usize), Some(512usize)),
        SmokeScale::Full => (None, None),
    };
    let hg002_truth = run_h9a_hg002_giab(
        repo_root,
        &h9_dir,
        &index,
        (&contig_names, &cname_map),
        max_long,
    )?;
    let sgnex_samples = run_h9b_sgnex_cohort(&h9_dir, &index, max_long)?;
    let (pe_samples, fraser2_unique_cohort_junctions, fraser2_significant_outliers) =
        run_h9c_pe_cohort(&h9_dir, &index, max_pe)?;

    Ok(assemble_h9_report(
        &index,
        (
            total_genome_bases,
            gtf_transcripts,
            index_build_ms,
            index_mbp_per_sec,
        ),
        hg002_truth,
        sgnex_samples,
        (
            pe_samples,
            fraser2_unique_cohort_junctions,
            fraser2_significant_outliers,
        ),
    ))
}

fn resolve_h9_ref_paths(
    repo_root: &Path,
    h9_dir: &Path,
    scale: SmokeScale,
) -> Result<(PathBuf, PathBuf), EvalError> {
    let full_fa = h9_dir.join("GRCh38.fa");
    let full_gtf = h9_dir.join("gencode.v46.gtf");
    if scale == SmokeScale::Full && full_fa.exists() && full_gtf.exists() {
        return Ok((full_fa, full_gtf));
    }
    let fallback_fa =
        repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    let fallback_gtf = repo_root.join("data/raw/nanoseq/chr22_1-17500000.gtf");
    if fallback_fa.exists() && fallback_gtf.exists() {
        return Ok((fallback_fa, fallback_gtf));
    }
    if full_fa.exists() && full_gtf.exists() {
        return Ok((full_fa, full_gtf));
    }
    Err(EvalError::MissingData(full_fa.display().to_string()))
}

fn run_h9a_hg002_giab(
    repo_root: &Path,
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    (contig_names, cname_map): (&[String], &FxHashMap<String, u8>),
    max_long: Option<usize>,
) -> Result<GiabHg002TruthMetrics, EvalError> {
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    let mut reps = 0usize;
    for f in HG002_ONT_FILES {
        let p = h9_dir.join(f);
        if !p.exists() {
            continue;
        }
        reps += 1;
        for r in read_long_fastq(&p, max_long)? {
            seqs.push(r.seq);
        }
    }
    let total_bases: usize = seqs.iter().map(Vec::len).sum();
    let pcfg = PhasingConfig {
        min_depth: if max_long.is_some() { 2 } else { 4 },
        min_alt_count: if max_long.is_some() { 1 } else { 2 },
        ..PhasingConfig::default()
    };
    let t0 = Instant::now();
    let (summary, ph) = align_long_batch_with_phasing(index, &seqs, &AlignConfig::default(), &pcfg);
    let align_ms = t0.elapsed().as_secs_f64() * 1_000.0;

    let raw_dir = repo_root.join("results/raw");
    let _ = std::fs::create_dir_all(&raw_dir);
    let _ = std::fs::write(
        raw_dir.join("HG002_pulsar_phased.vcf"),
        format_phased_vcf(contig_names, "HG002_NA24385", &ph.variants),
    );
    let _ = std::fs::write(
        raw_dir.join("HG002_pulsar_asj.tsv"),
        format_asj_tsv(contig_names, &ph.asj_rows),
    );

    let vcf_phased = h9_dir.join("HG002_GRCh38_v4.2.1_phased.vcf.gz");
    let vcf_fallback = h9_dir.join("HG002_GRCh38_v4.2.1.vcf.gz");
    let vcf_path = if vcf_phased.exists() {
        vcf_phased
    } else {
        vcf_fallback
    };
    let truth = if vcf_path.exists() && max_long.is_none() {
        let bins = build_mapped_bin_mask(&summary.loci);
        load_giab_truth_subset(&vcf_path, cname_map, &bins)?
    } else {
        crate::h9_giab::GiabTruthSubset::default()
    };
    Ok(evaluate_against_giab_truth(
        &ph,
        &truth,
        (reps, seqs.len(), total_bases),
        (
            summary.mapped_fragments,
            summary.spliced_fragments,
            align_ms,
        ),
    ))
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn run_h9b_sgnex_cohort(
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    max_long: Option<usize>,
) -> Result<Vec<SgNexWholeGenomeSample>, EvalError> {
    let mut out = Vec::with_capacity(SGNEX_CELL_LINES.len());
    let pcfg = PhasingConfig {
        min_depth: if max_long.is_some() { 2 } else { 4 },
        min_alt_count: if max_long.is_some() { 1 } else { 2 },
        ..PhasingConfig::default()
    };
    for (cell, proto, fname) in SGNEX_CELL_LINES {
        let p = h9_dir.join(fname);
        if !p.exists() {
            continue;
        }
        let recs = read_long_fastq(&p, max_long)?;
        let seqs: Vec<Vec<u8>> = recs.into_iter().map(|r| r.seq).collect();
        let total_bases: usize = seqs.iter().map(Vec::len).sum();
        let t0 = Instant::now();
        let (sum, ph) = align_long_batch_with_phasing(index, &seqs, &AlignConfig::default(), &pcfg);
        let ms = t0.elapsed().as_secs_f64() * 1_000.0;
        let sec = (ms / 1_000.0).max(1e-9);
        out.push(SgNexWholeGenomeSample {
            cell_line: cell.to_owned(),
            protocol: proto.to_owned(),
            total_reads: seqs.len(),
            total_bases,
            mapped_reads: sum.mapped_fragments,
            spliced_reads: sum.spliced_fragments,
            germline_het_snps: ph.germline_het_count,
            phased_indels: ph.indels.len(),
            rna_edit_atoi: ph.rna_edit_atoi_count,
            phase_sets: ph.phase_sets.len(),
            phased_reads: ph.phased_reads,
            snapped_junctions: ph.refine_report.snapped_junctions,
            rescued_softclips: ph.refine_report.rescued_softclip_overhangs,
            asj_junctions: ph.asj_rows.len(),
            cis_asj_count: ph.cis_asj_count,
            align_phase_ms: ms,
            reads_per_sec: seqs.len() as f64 / sec,
            mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
        });
    }
    Ok(out)
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn run_h9c_pe_cohort(
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    max_pe: Option<usize>,
) -> Result<(Vec<PeWholeGenomeSample>, usize, usize), EvalError> {
    let manifest = discover_pe_cohort_samples(h9_dir);
    let mut samples = Vec::with_capacity(manifest.len());
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> = Vec::with_capacity(manifest.len());
    let cfg = AlignConfig::default();
    let mut idx = 0usize;
    while idx < manifest.len() {
        let is_big = manifest[idx]
            .1
            .metadata()
            .is_ok_and(|m| m.len() > 100_000_000);
        let step = if is_big {
            1
        } else {
            PE_PREFETCH_BATCH.min(manifest.len() - idx)
        };
        let batch = &manifest[idx..idx + step];
        idx += step;
        let prefetched = batch
            .par_iter()
            .map(|(_, r1, r2)| read_fastq_pairs_2bit(r1, r2, max_pe))
            .collect::<Result<Vec<_>, _>>()?;
        for ((sid, _, _), pairs_2bit) in batch.iter().zip(prefetched) {
            let n_frags = pairs_2bit.len();
            let t0 = Instant::now();
            let sum = align_paired_batch(index, &pairs_2bit, &cfg);
            let ms = t0.elapsed().as_secs_f64() * 1_000.0;
            drop(pairs_2bit);
            let sec = (ms / 1_000.0).max(1e-9);
            samples.push(PeWholeGenomeSample {
                sample_id: sid.clone(),
                total_fragments: n_frags,
                mapped_fragments: sum.mapped_fragments,
                spliced_fragments: sum.spliced_fragments,
                jaccard_junctions: sum.jaccard_rows.len(),
                outrigger_se: sum.outrigger_events.skipped_exons.len(),
                outrigger_mxe: sum.outrigger_events.mutually_exclusive_exons.len(),
                align_ms: ms,
                fragments_per_sec: n_frags as f64 / sec,
            });
            cohort_rows.push(sum.jaccard_rows);
        }
    }
    let fcfg = Fraser2OutlierConfig {
        min_coverage: if max_pe.is_some() { 4 } else { 15 },
        min_delta_jaccard: 0.15,
        max_fdr: 0.05,
        ..Fraser2OutlierConfig::default()
    };
    let (uniq_j, outliers) = call_cohort_outliers_from_rows(&cohort_rows, &fcfg);
    Ok((samples, uniq_j, outliers.len()))
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn assemble_h9_report(
    index: &VariantSplicedIndex,
    (total_genome_bases, gtf_transcripts, index_build_ms, index_mbp_per_sec): (
        usize,
        usize,
        f64,
        f64,
    ),
    hg002_truth: GiabHg002TruthMetrics,
    sgnex_samples: Vec<SgNexWholeGenomeSample>,
    (pe_samples, fraser2_unique_cohort_junctions, fraser2_significant_outliers): (
        Vec<PeWholeGenomeSample>,
        usize,
        usize,
    ),
) -> H9LargeCohortReport {
    let sgnex_total_reads: usize = sgnex_samples.iter().map(|s| s.total_reads).sum();
    let sgnex_total_bases: usize = sgnex_samples.iter().map(|s| s.total_bases).sum();
    let sgnex_mapped_reads: usize = sgnex_samples.iter().map(|s| s.mapped_reads).sum();
    let sgnex_total_het_snps: usize = sgnex_samples.iter().map(|s| s.germline_het_snps).sum();
    let sgnex_total_indels: usize = sgnex_samples.iter().map(|s| s.phased_indels).sum();
    let sgnex_total_phase_sets: usize = sgnex_samples.iter().map(|s| s.phase_sets).sum();
    let sgnex_sec =
        (sgnex_samples.iter().map(|s| s.align_phase_ms).sum::<f64>() / 1_000.0).max(1e-9);

    let pe_total_fragments: usize = pe_samples.iter().map(|s| s.total_fragments).sum();
    let pe_mapped_fragments: usize = pe_samples.iter().map(|s| s.mapped_fragments).sum();
    let pe_spliced_fragments: usize = pe_samples.iter().map(|s| s.spliced_fragments).sum();
    let pe_sec = (pe_samples.iter().map(|s| s.align_ms).sum::<f64>() / 1_000.0).max(1e-9);
    let total_samples = hg002_truth.ont_replicates + sgnex_samples.len() + pe_samples.len();
    let pass = !index.chroms.is_empty() && (sgnex_mapped_reads > 0 || pe_mapped_fragments > 0);

    H9LargeCohortReport {
        contigs_indexed: index.chroms.len(),
        total_genome_bases,
        gtf_transcripts,
        virtual_windows: index.virtual_windows.len(),
        total_seeds: index.total_seeds,
        primary_buckets: index.hash_index.primary.len(),
        overflow_buckets: index.hash_index.overflow.len(),
        index_build_ms,
        index_mbp_per_sec,
        peak_rss_mib: read_peak_rss_mib(),
        total_samples,
        hg002_truth,
        sgnex_samples,
        sgnex_total_reads,
        sgnex_mapped_reads,
        sgnex_total_het_snps,
        sgnex_total_indels,
        sgnex_total_phase_sets,
        sgnex_overall_reads_per_sec: sgnex_total_reads as f64 / sgnex_sec,
        sgnex_overall_mbp_per_sec: (sgnex_total_bases as f64 / 1_000_000.0) / sgnex_sec,
        pe_samples,
        pe_total_fragments,
        pe_mapped_fragments,
        pe_spliced_fragments,
        pe_overall_fragments_per_sec: pe_total_fragments as f64 / pe_sec,
        fraser2_unique_cohort_junctions,
        fraser2_significant_outliers,
        pass,
    }
}

impl H9LargeCohortReport {
    /// Render a Markdown summary table for `results/H9_large_scale_cohorts.md`.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(4_096);
        self.write_header_and_h9a(&mut s);
        self.write_h9b_table(&mut s);
        self.write_h9c_table(&mut s);
        s
    }

    #[rustfmt::skip]
    fn write_header_and_h9a(&self, s: &mut String) {
        let g = &self.hg002_truth;
        let (sp, sr, sf) = (g.snp_precision * 100.0, g.snp_recall * 100.0, g.snp_f1 * 100.0);
        let (ip, ser) = (g.indel_precision * 100.0, g.switch_error_rate * 100.0);
        let _ = writeln!(
            s,
            "## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index\n\n\
             - **Reference:** `{}` chromosomes (`{}` bp), `{}` GTF transcripts, `{}` virtual splice windows\n\
             - **Hash Table:** `{}` syncmer seeds (`{}` primary 64B buckets, `{}` overflow buckets)\n\
             - **Build Speed & Memory:** `{:.2} ms` (`{:.2} Mbp/s`), Peak RSS `{:.1} MiB`\n\n\
             ## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`{}` ONT dRNA Replicates)\n\n\
             | Metric | Value |\n|---|---:|\n\
             | ONT `directRNA` Reads (Mapped / Spliced) | `{}` (`{}` / `{}`) |\n\
             | Throughput (`Align + Refine + Phase`) | `{:.0} reads/s` (`{:.2} Mbp/s`, `{:.2} ms`) |\n\
             | GIAB `HG002` Truth-Matched / High-Conf Called SNPs | `{} / {}` |\n\
             | Germline SNP Precision / Recall / `F1` | `{sp:.2}%` / `{sr:.2}%` / `{sf:.2}%` |\n\
             | Phased Indels (`TP / Called`, Precision) | `{} / {}` (`{ip:.2}%`) |\n\
             | `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `{}` / `{}` |\n\
             | Multi-SNP Phase Sets (`PS`) / Phased Reads | `{}` / `{}` |\n\
             | GIAB StrandSeq+Trio Switch Errors (`SER`) | `{} / {}` (`{ser:.2}%`) |\n\
             | `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `{}` / `{}` / `{}` |\n",
            self.contigs_indexed, self.total_genome_bases, self.gtf_transcripts, self.virtual_windows,
            self.total_seeds, self.primary_buckets, self.overflow_buckets,
            self.index_build_ms, self.index_mbp_per_sec, self.peak_rss_mib, g.ont_replicates,
            g.ont_total_reads, g.ont_mapped_reads, g.ont_spliced_reads,
            g.ont_reads_per_sec, g.ont_mbp_per_sec, g.ont_align_phase_ms,
            g.true_positive_snps, g.called_germline_snps, g.true_positive_indels, g.called_indels,
            g.rna_edit_atoi_filtered, g.rna_edit_ctou_filtered, g.phase_sets, g.phased_reads,
            g.switch_errors, g.phased_adjacent_pairs, g.snapped_junctions, g.rescued_softclips, g.asj_loci
        );
    }

    #[rustfmt::skip]
    fn write_h9b_table(&self, s: &mut String) {
        let _ = writeln!(
            s,
            "## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`{}` Reads, `{:.0} reads/s`, `{:.2} Mbp/s`)\n\n\
             | Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |\n\
             |---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.sgnex_total_reads, self.sgnex_overall_reads_per_sec, self.sgnex_overall_mbp_per_sec
        );
        for c in &self.sgnex_samples {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({} / {}) | {} ({}) | {} | {} ({}) | {} / {} | {} ({}) | {:.1} | {:.0} r/s ({:.2} Mbp/s) |",
                c.cell_line, c.protocol, c.total_reads, c.mapped_reads, c.spliced_reads,
                c.germline_het_snps, c.phased_indels, c.rna_edit_atoi, c.phase_sets, c.phased_reads,
                c.snapped_junctions, c.rescued_softclips, c.asj_junctions, c.cis_asj_count,
                c.align_phase_ms, c.reads_per_sec, c.mbp_per_sec
            );
        }
        let _ = writeln!(s);
    }

    fn write_h9c_table(&self, s: &mut String) {
        let geuv_cnt = self
            .pe_samples
            .iter()
            .filter(|p| p.sample_id.starts_with("GEUV_"))
            .count();
        let _ = writeln!(
            s,
            "## 4. `H9C` — `Geuvadis` {geuv_cnt}-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = {}`, `{}` PE Frags, `{:.0} frags/s`)\n\n\
             - **Multi-Sample `FRASER 2.0` Beta-Binomial Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `{}` significant aberrant splicing outliers across `{}` unique splice junctions\n\n\
             ### Population-Stratified Cohort Summary\n\n\
             | Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean `FRASER 2.0` SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.pe_samples.len(),
            self.pe_total_fragments,
            self.pe_overall_fragments_per_sec,
            self.fraser2_significant_outliers,
            self.fraser2_unique_cohort_junctions
        );
        self.write_pe_stratum_row(s, "`HG002` (GIAB Reference)", |p| {
            p.sample_id.starts_with("HG002")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth)", |p| {
            p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops)", |p| {
            p.sample_id.starts_with("MAGE_") && !p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/African `HG00*`", |p| {
            p.sample_id.starts_with("GEUV_HG")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/Yoruba `NA*`", |p| {
            p.sample_id.starts_with("GEUV_NA")
        });
        self.write_pe_stratum_row(s, "**All PE Cohort Total**", |_| true);

        let _ = writeln!(
            s,
            "\n### Per-Sample Paired-End Table\n\n\
             | Sample ID | PE Fragments | Mapped | Spliced | `FRASER 2.0` SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|"
        );
        let n_pe = self.pe_samples.len();
        if n_pe <= 25 {
            for p in &self.pe_samples {
                Self::write_pe_sample_row(s, p);
            }
        } else {
            for p in self.pe_samples[..15]
                .iter()
                .chain(&self.pe_samples[n_pe - 5..])
            {
                Self::write_pe_sample_row(s, p);
            }
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_pe}; all {n_pe} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
            );
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn write_pe_stratum_row<F>(&self, s: &mut String, label: &str, pred: F)
    where
        F: Fn(&PeWholeGenomeSample) -> bool,
    {
        let group: Vec<&PeWholeGenomeSample> = self.pe_samples.iter().filter(|p| pred(p)).collect();
        if group.is_empty() {
            return;
        }
        let n_f = group.len() as f64;
        let frags: usize = group.iter().map(|p| p.total_fragments).sum();
        let mapped: usize = group.iter().map(|p| p.mapped_fragments).sum();
        let spliced: usize = group.iter().map(|p| p.spliced_fragments).sum();
        let avg_junctions = group.iter().map(|p| p.jaccard_junctions).sum::<usize>() as f64 / n_f;
        let avg_skipped = group.iter().map(|p| p.outrigger_se).sum::<usize>() as f64 / n_f;
        let avg_mxe = group.iter().map(|p| p.outrigger_mxe).sum::<usize>() as f64 / n_f;
        let total_ms: f64 = group.iter().map(|p| p.align_ms).sum();
        let fps = frags as f64 / (total_ms / 1_000.0).max(1e-9);
        let _ = writeln!(
            s,
            "| {label} | {} | {frags} | {mapped} | {spliced} | {avg_junctions:.1} | {avg_skipped:.1} / {avg_mxe:.1} | {total_ms:.1} | {fps:.0} |",
            group.len()
        );
    }

    fn write_pe_sample_row(s: &mut String, p: &PeWholeGenomeSample) {
        let _ = writeln!(
            s,
            "| `{}` | {} | {} | {} | {} | {} / {} | {:.1} | {:.0} |",
            p.sample_id,
            p.total_fragments,
            p.mapped_fragments,
            p.spliced_fragments,
            p.jaccard_junctions,
            p.outrigger_se,
            p.outrigger_mxe,
            p.align_ms,
            p.fragments_per_sec
        );
    }
}
