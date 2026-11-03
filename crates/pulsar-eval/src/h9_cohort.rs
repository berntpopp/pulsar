//! `H9` — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` transcripts)
//! Open RNA-seq Cohort Benchmark (`NIST GIAB HG002/HG004/HG005` + `SG-NEx` ONT + `Geuvadis`/`MAGE` PE).

use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignConfig, VariantSplicedIndex, align_long_batch_with_phasing, align_paired_batch,
};
use pulsar_core::phasing::{NativePhasingReport, PhasingConfig, VariantClass};
use pulsar_core::splicing::{Fraser2JaccardRow, Fraser2OutlierConfig};
use pulsar_io::fastq::{read_fastq_pairs_2bit, read_long_fastq};
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::h9_giab::{GiabHg002TruthMetrics, INTRON_JACCARD_SCREEN_LABEL};
use crate::h9_giab::{
    build_callable_rna_bed, evaluate_against_giab_truth, format_callable_bed, parse_bed_intervals,
    recompute_cohort_beta_binomial, run_happy_vcfeval, run_whatshap_compare,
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

const LONG_PREFETCH_BATCH: usize = 8;
const LONG_LARGE_FILE_BYTES: u64 = 15_000_000;
const PE_PREFETCH_BATCH: usize = 32;
const PE_LARGE_FILE_BYTES: u64 = 100_000_000;
const MIN_FASTQ_GZ_BYTES: u64 = 1_000;

fn is_valid_fastq_gz(path: &Path) -> bool {
    path.metadata()
        .is_ok_and(|m| m.is_file() && m.len() > MIN_FASTQ_GZ_BYTES)
}

/// Dynamically discover `HG002` + all valid `Geuvadis` / `MAGE` paired-end `FASTQ.gz` samples in `h9_dir`.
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
    out.extend(geuv.into_iter().map(|(sid, _, r1, r2)| (sid, r1, r2)));
    out
}

/// Dynamically discover all long-read `SG-NEx` / `1000G` / `LONG_*` cohort FASTQ files in `h9_dir`.
#[must_use]
pub fn discover_long_cohort_samples(h9_dir: &Path) -> Vec<(String, String, PathBuf)> {
    let mut out = Vec::new();
    for (cell, proto, fname) in SGNEX_CELL_LINES {
        let p = h9_dir.join(fname);
        if is_valid_fastq_gz(&p) {
            out.push((cell.to_owned(), proto.to_owned(), p));
        }
    }
    let Ok(entries) = std::fs::read_dir(h9_dir) else {
        return out;
    };
    let mut extra: Vec<(String, String, PathBuf)> = Vec::new();
    for entry in entries.flatten() {
        let Some(fname) = entry.file_name().to_str().map(str::to_owned) else {
            continue;
        };
        let Some(stem) = fname
            .strip_prefix("LONG_")
            .and_then(|s| s.strip_suffix(".fastq.gz"))
        else {
            continue;
        };
        let (cell, proto) = stem
            .split_once("__")
            .map_or((stem, "ONT long-read"), |(c, p)| (c, p));
        let p = h9_dir.join(&fname);
        if !cell.is_empty() && is_valid_fastq_gz(&p) {
            extra.push((cell.to_owned(), proto.replace('_', " "), p));
        }
    }
    extra.sort_by(|a, b| a.0.cmp(&b.0));
    extra.dedup_by(|a, b| a.0 == b.0);
    out.extend(extra);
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

/// Paired-end `Geuvadis` / `MAGE` / `HG002` single-sample whole-genome alignment metrics (`H9C`).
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

/// Complete `H9` Whole-Human-Genome & Open RNA-seq Cohort Benchmark report.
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
    txt.lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .and_then(|r| r.split_whitespace().next()?.parse::<u64>().ok())
        .map_or(0.0, |kib| (kib as f64) / 1024.0)
}

/// Execute the `H9` Whole-Genome (`GRCh38` + `GENCODE v46`) Open RNA-seq Cohort Benchmark.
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
    let genome_bp: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let n_tx = txs.len();

    let t_idx = Instant::now();
    let index = VariantSplicedIndex::build(&contigs, &[], &txs);
    let idx_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;
    drop(contigs);
    drop(txs);
    let idx_mbps = (genome_bp as f64 / 1_000_000.0) / (idx_ms / 1_000.0).max(1e-9);

    let (max_long, max_pe) = match scale {
        SmokeScale::Quick => (Some(128usize), Some(512usize)),
        SmokeScale::Full => (None, None),
    };
    let hg002_truth = run_h9a_hg002_giab(
        repo_root,
        (&h9_dir, &fa_path),
        &index,
        (&contig_names, &cname_map),
        max_long,
    )?;
    let sgnex_samples = run_h9b_sgnex_cohort(&h9_dir, &index, max_long)?;
    let pe_res = run_h9c_pe_cohort(&h9_dir, &index, max_pe)?;
    let idx_stats = (genome_bp, n_tx, idx_ms, idx_mbps);
    Ok(assemble_h9_report(
        &index,
        idx_stats,
        hg002_truth,
        sgnex_samples,
        pe_res,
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

fn load_hg002_ont_reads(
    h9_dir: &Path,
    max_long: Option<usize>,
) -> Result<(usize, Vec<Vec<u8>>), EvalError> {
    let paths: Vec<PathBuf> = HG002_ONT_FILES
        .iter()
        .map(|f| h9_dir.join(f))
        .filter(|p| p.exists())
        .collect();
    let reps = paths.len();
    let chunks = paths
        .par_iter()
        .map(|p| read_long_fastq(p, max_long))
        .collect::<Result<Vec<_>, _>>()?;
    let seqs = chunks.into_iter().flatten().map(|r| r.seq).collect();
    Ok((reps, seqs))
}

fn write_hg002_artifacts(
    raw_dir: &Path,
    contig_names: &[String],
    ph: &NativePhasingReport,
    callable_dp4: &[(u8, u32, u32)],
) -> (PathBuf, PathBuf) {
    let _ = std::fs::create_dir_all(raw_dir);
    let query_vcf = raw_dir.join("HG002_pulsar_phased.vcf");
    let _ = std::fs::write(
        &query_vcf,
        format_phased_vcf(contig_names, "HG002_NA24385", &ph.variants),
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
            let iv = (
                v.chrom_id,
                v.pos_0b.saturating_sub(15),
                v.pos_0b.saturating_add(16),
            );
            std::iter::repeat_n(iv, 4)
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

fn run_h9a_hg002_giab(
    repo_root: &Path,
    (h9_dir, fa_path): (&Path, &Path),
    index: &VariantSplicedIndex,
    (contig_names, cname_map): (&[String], &FxHashMap<String, u8>),
    max_long: Option<usize>,
) -> Result<GiabHg002TruthMetrics, EvalError> {
    let (reps, seqs) = load_hg002_ont_reads(h9_dir, max_long)?;
    let total_bases: usize = seqs.iter().map(Vec::len).sum();
    let t0 = Instant::now();
    let (acfg, pcfg) = (AlignConfig::default(), PhasingConfig::default());
    let (summary, ph) = align_long_batch_with_phasing(index, &seqs, &acfg, &pcfg);
    let align_ms = t0.elapsed().as_secs_f64() * 1_000.0;
    let rna_spans = if ph.exonic_spans.is_empty() {
        summary
            .loci
            .iter()
            .flatten()
            .map(|loc| (loc.chrom_id, loc.start, loc.end))
            .collect()
    } else {
        ph.exonic_spans.clone()
    };
    let hc_path = h9_dir.join("HG002_GRCh38_v4.2.1_highconf.bed");
    let giab_hc = std::fs::read_to_string(hc_path).map_or_else(
        |_| rna_spans.clone(),
        |t| parse_bed_intervals(&t, cname_map),
    );
    let callable = build_callable_rna_bed(&giab_hc, &rna_spans);
    let raw_dir = repo_root.join("results/raw");
    let (query_vcf, callable_bed) =
        write_hg002_artifacts(&raw_dir, contig_names, &ph, &callable.dp4_intervals);
    let p_vcf = h9_dir.join("HG002_GRCh38_v4.2.1_phased.vcf.gz");
    let truth_vcf = if p_vcf.exists() {
        p_vcf
    } else {
        h9_dir.join("HG002_GRCh38_v4.2.1.vcf.gz")
    };
    let happy_dir = raw_dir.join("HG002_happy");
    let happy_res = run_happy_vcfeval(&truth_vcf, &query_vcf, &callable_bed, fa_path, &happy_dir)?;
    let whatshap_res =
        run_whatshap_compare(&truth_vcf, &query_vcf, &raw_dir.join("HG002_whatshap.tsv"))?;
    let map_stats = (
        summary.mapped_fragments,
        summary.spliced_fragments,
        align_ms,
    );
    Ok(evaluate_against_giab_truth(
        &ph,
        (happy_res.as_ref(), whatshap_res.as_ref()),
        (callable.dp4_bases, callable.dp10_bases),
        (reps, seqs.len(), total_bases),
        map_stats,
    ))
}

type PrefetchedLongSample = (String, String, Vec<Vec<u8>>);

fn batch_slices<T>(manifest: &[T], max_batch: usize, is_large: impl Fn(&T) -> bool) -> Vec<&[T]> {
    let mut batches = Vec::new();
    let mut idx = 0usize;
    while idx < manifest.len() {
        let max_s = max_batch.min(manifest.len() - idx);
        let step = manifest[idx..idx + max_s]
            .iter()
            .position(&is_large)
            .map_or(max_s, |pos| pos.max(1));
        batches.push(&manifest[idx..idx + step]);
        idx += step;
    }
    batches
}

fn batch_time_scale(n: usize, raw_sum: f64, batch_ms: f64) -> f64 {
    if n > 1 && raw_sum > batch_ms && batch_ms > 0.0 {
        batch_ms / raw_sum
    } else {
        1.0
    }
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn align_sgnex_batch(
    index: &VariantSplicedIndex,
    pcfg: &PhasingConfig,
    prefetched: Vec<PrefetchedLongSample>,
) -> Vec<SgNexWholeGenomeSample> {
    let t_batch = Instant::now();
    let mut out: Vec<SgNexWholeGenomeSample> = prefetched
        .into_par_iter()
        .map(|(cell, proto, seqs)| {
            let (n_reads, total_bases) = (seqs.len(), seqs.iter().map(Vec::len).sum());
            let t0 = Instant::now();
            let (sum, ph) =
                align_long_batch_with_phasing(index, &seqs, &AlignConfig::default(), pcfg);
            let ms = t0.elapsed().as_secs_f64() * 1_000.0;
            drop(seqs);
            SgNexWholeGenomeSample {
                cell_line: cell,
                protocol: proto,
                total_reads: n_reads,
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
                reads_per_sec: 0.0,
                mbp_per_sec: 0.0,
            }
        })
        .collect();
    let raw_sum: f64 = out.iter().map(|s| s.align_phase_ms).sum();
    let batch_ms = t_batch.elapsed().as_secs_f64() * 1_000.0;
    let scale = batch_time_scale(out.len(), raw_sum, batch_ms);
    for s in &mut out {
        s.align_phase_ms *= scale;
        let sec = (s.align_phase_ms / 1_000.0).max(1e-9);
        s.reads_per_sec = s.total_reads as f64 / sec;
        s.mbp_per_sec = (s.total_bases as f64 / 1_000_000.0) / sec;
    }
    out
}

fn run_h9b_sgnex_cohort(
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    max_long: Option<usize>,
) -> Result<Vec<SgNexWholeGenomeSample>, EvalError> {
    let manifest = discover_long_cohort_samples(h9_dir);
    let batches = batch_slices(&manifest, LONG_PREFETCH_BATCH, |(cell, _, p)| {
        cell.contains("Full") || p.metadata().is_ok_and(|m| m.len() > LONG_LARGE_FILE_BYTES)
    });
    let mut out = Vec::with_capacity(manifest.len());
    let pcfg = PhasingConfig::default();
    let prefetch = |b: &[(String, String, PathBuf)]| -> Result<Vec<_>, EvalError> {
        b.par_iter()
            .map(|(c, pr, p)| {
                let seqs = read_long_fastq(p, max_long)?
                    .into_iter()
                    .map(|r| r.seq)
                    .collect();
                Ok((c.clone(), pr.clone(), seqs))
            })
            .collect()
    };
    let mut cur = batches.first().map_or(Ok(Vec::new()), |&b| prefetch(b))?;
    for (i, _) in batches.iter().enumerate() {
        let next_b = batches.get(i + 1).copied();
        let (aligned, next_res) = rayon::join(
            || align_sgnex_batch(index, &pcfg, cur),
            || next_b.map(prefetch),
        );
        out.extend(aligned);
        cur = next_res.transpose()?.unwrap_or_default();
    }
    Ok(out)
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn record_pe_batch(
    batch_out: Vec<(PeWholeGenomeSample, Vec<Fraser2JaccardRow>)>,
    batch_ms: f64,
    samples: &mut Vec<PeWholeGenomeSample>,
    cohort_rows: &mut Vec<Vec<Fraser2JaccardRow>>,
) {
    let raw_sum: f64 = batch_out.iter().map(|(s, _)| s.align_ms).sum();
    let scale = batch_time_scale(batch_out.len(), raw_sum, batch_ms);
    for (mut s, rows) in batch_out {
        s.align_ms *= scale;
        s.fragments_per_sec = s.total_fragments as f64 / (s.align_ms / 1_000.0).max(1e-9);
        samples.push(s);
        cohort_rows.push(rows);
    }
}

fn run_h9c_pe_cohort(
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    max_pe: Option<usize>,
) -> Result<(Vec<PeWholeGenomeSample>, usize, usize), EvalError> {
    let manifest = discover_pe_cohort_samples(h9_dir);
    let batches = batch_slices(&manifest, PE_PREFETCH_BATCH, |(_, r1, _)| {
        r1.metadata().is_ok_and(|m| m.len() > PE_LARGE_FILE_BYTES)
    });
    let mut samples = Vec::with_capacity(manifest.len());
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> = Vec::with_capacity(manifest.len());
    let cfg = AlignConfig::default();
    let prefetch = |b: &[(String, PathBuf, PathBuf)]| {
        b.par_iter()
            .map(|(_, r1, r2)| read_fastq_pairs_2bit(r1, r2, max_pe))
            .collect::<Result<Vec<_>, _>>()
    };
    let mut cur = batches.first().map_or(Ok(Vec::new()), |&b| prefetch(b))?;
    for (i, &batch) in batches.iter().enumerate() {
        let next_b = batches.get(i + 1).copied();
        let t_batch = Instant::now();
        let (batch_out, next_res) = rayon::join(
            || {
                batch
                    .par_iter()
                    .zip(cur)
                    .map(|((sid, _, _), pairs_2bit)| {
                        let n_frags = pairs_2bit.len();
                        let t0 = Instant::now();
                        let sum = align_paired_batch(index, &pairs_2bit, &cfg);
                        let ms = t0.elapsed().as_secs_f64() * 1_000.0;
                        drop(pairs_2bit);
                        let sample = PeWholeGenomeSample {
                            sample_id: sid.clone(),
                            total_fragments: n_frags,
                            mapped_fragments: sum.mapped_fragments,
                            spliced_fragments: sum.spliced_fragments,
                            jaccard_junctions: sum.jaccard_rows.len(),
                            outrigger_se: sum.outrigger_events.skipped_exons.len(),
                            outrigger_mxe: sum.outrigger_events.mutually_exclusive_exons.len(),
                            align_ms: ms,
                            fragments_per_sec: 0.0,
                        };
                        (sample, sum.jaccard_rows)
                    })
                    .collect::<Vec<_>>()
            },
            || next_b.map(prefetch),
        );
        let batch_ms = t_batch.elapsed().as_secs_f64() * 1_000.0;
        record_pe_batch(batch_out, batch_ms, &mut samples, &mut cohort_rows);
        cur = next_res.transpose()?.unwrap_or_default();
    }
    let fcfg = Fraser2OutlierConfig {
        min_coverage: 15,
        min_delta_jaccard: 0.15,
        max_fdr: 0.05,
        ..Fraser2OutlierConfig::default()
    };
    let (uniq_j, outliers) = recompute_cohort_beta_binomial(&cohort_rows, &fcfg);
    Ok((samples, uniq_j, outliers.len()))
}

/// Evaluate the pre-registered `H9` accuracy and mapping pass gate (`#11`, `#32`).
#[must_use]
pub const fn evaluate_h9_gate(
    hg002_truth: &GiabHg002TruthMetrics,
    (sgnex_mapped_reads, sgnex_total_reads): (usize, usize),
    (pe_mapped_fragments, pe_total_fragments): (usize, usize),
) -> bool {
    let sgnex_ok = sgnex_total_reads > 0 && sgnex_mapped_reads * 10 >= sgnex_total_reads * 9;
    let pe_ok = pe_total_fragments > 0 && pe_mapped_fragments * 10 >= pe_total_fragments * 9;
    hg002_truth.external_oracle_verified && hg002_truth.gate_passed && sgnex_ok && pe_ok
}

type IndexBuildStats = (usize, usize, f64, f64);
type PeCohortSummary = (Vec<PeWholeGenomeSample>, usize, usize);

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn assemble_h9_report(
    index: &VariantSplicedIndex,
    (total_genome_bases, gtf_transcripts, index_build_ms, index_mbp_per_sec): IndexBuildStats,
    hg002_truth: GiabHg002TruthMetrics,
    sgnex_samples: Vec<SgNexWholeGenomeSample>,
    (pe_samples, fraser2_unique_cohort_junctions, fraser2_significant_outliers): PeCohortSummary,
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
    let pass = !index.chroms.is_empty()
        && evaluate_h9_gate(
            &hg002_truth,
            (sgnex_mapped_reads, sgnex_total_reads),
            (pe_mapped_fragments, pe_total_fragments),
        );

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn h9_gate_rejects_unverified_or_low_accuracy_runs() {
        let mut giab = GiabHg002TruthMetrics::default();
        assert!(
            !evaluate_h9_gate(&giab, (950, 1_000), (950, 1_000)),
            "must fail when external hap.py / whatshap oracle is unverified"
        );
        giab.external_oracle_verified = true;
        giab.gate_passed = true;
        assert!(
            !evaluate_h9_gate(&giab, (1, 1_000), (1, 1_000)),
            "must fail when only 1 read maps"
        );
        assert!(evaluate_h9_gate(&giab, (920, 1_000), (950, 1_000)));
        let batches = batch_slices(&[10u32, 20, 500, 30, 40], 4, |&v| v >= 100);
        assert_eq!(batches, vec![&[10, 20][..], &[500][..], &[30, 40][..]]);
        assert!((batch_time_scale(4, 400.0, 100.0) - 0.25).abs() < 1e-9);
    }
}
