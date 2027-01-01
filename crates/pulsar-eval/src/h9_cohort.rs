//! `H9` — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` transcripts)
//! Open RNA-seq Cohort Benchmark (`NIST GIAB HG002/HG004/HG005` + `SG-NEx` ONT + `Geuvadis`/`MAGE` PE).

use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{AlignConfig, VariantSplicedIndex, align_long_batch_with_phasing};
use pulsar_core::aligner_long_seed::LongSeedIndex;
use pulsar_core::phasing::PhasingConfig;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{Fraser2JaccardRow, Fraser2OutlierConfig, drop_unsplit_junctions};
use pulsar_io::fastq::{LongFastqRecord, read_long_fastq};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::h9_giab::{GiabHg002TruthMetrics, INTRON_JACCARD_SCREEN_LABEL};
use crate::h9_giab::{
    build_callable_rna_bed, evaluate_against_giab_truth, parse_bed_intervals,
    recompute_cohort_beta_binomial, run_happy_vcfeval, run_whatshap_compare, write_hg002_artifacts,
};
use crate::h9_shard::{
    batch_slices, effective_pe_batch_size, filter_pe_manifest_for_shard, parse_pe_shard_env,
    partition_cached_pe_manifest, read_or_stage_pe_pairs, save_cached_pe_batch, shard_cache_key,
    use_shard_cache_env, write_h9_outliers_tsv,
};
use crate::long_read::{load_bench_contigs, load_mapped_gtf};
use crate::phasing_eval::align_ont_drna;
use crate::real_data::{EvalError, align_pairs, check_exists};
use crate::smoke::SmokeScale;

/// The three ONT direct RNA files that hold `HG002` reads. Two file names appear swapped: by
/// genotype, "`HG002_GM24385`" is `HG004` and "`HG004_GM24143`" is `HG002` (`results/giab_ont_labels.md`).
const HG002_ONT_FILES: [&str; 3] = [
    "HG004_GM24143_ONT_dRNA.fastq.gz",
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
const LONG_BYTE_BUDGET: u64 = 20_000_000;
const PE_PREFETCH_BATCH: usize = 16;
const PE_BYTE_BUDGET: u64 = 120_000_000;
const MIN_FASTQ_GZ_BYTES: u64 = 1_000;

fn is_valid_fastq_gz(path: &Path) -> bool {
    path.metadata()
        .is_ok_and(|m| m.is_file() && m.len() > MIN_FASTQ_GZ_BYTES)
}

fn split_r1_stem(f: &str) -> Option<(&str, &'static str)> {
    f.strip_suffix("_1.fastq.gz")
        .map(|s| (s, "_2.fastq.gz"))
        .or_else(|| f.strip_suffix("_R1.fastq.gz").map(|s| (s, "_R2.fastq.gz")))
}

fn parse_pe_fastq_entry(h9_dir: &Path, fname: &str) -> Option<(String, PathBuf, PathBuf)> {
    let (stem, r2_suf) = split_r1_stem(fname)?;
    let sid = if let Some(rest) = stem.strip_prefix("GEUV_") {
        let indiv = rest.split('_').next().unwrap_or(rest);
        (!indiv.is_empty()).then(|| format!("GEUV_{indiv}"))?
    } else {
        stem.strip_prefix("MAGE_").filter(|r| !r.is_empty())?;
        stem.to_owned()
    };
    let (r1, r2) = (h9_dir.join(fname), h9_dir.join(format!("{stem}{r2_suf}")));
    (is_valid_fastq_gz(&r1) && is_valid_fastq_gz(&r2)).then_some((sid, r1, r2))
}

fn collect_cached_sample_ids(h9_dir: &Path) -> Vec<String> {
    let mut dirs = vec![h9_dir.join("samples")];
    if use_shard_cache_env() {
        let gp = h9_dir.parent().and_then(Path::parent);
        if let Some(root) = gp.and_then(Path::parent) {
            dirs.push(root.join("results/raw/h9_shards/samples"));
        }
        dirs.push(PathBuf::from("results/raw/h9_shards/samples"));
    }
    dirs.into_iter()
        .filter_map(|d| std::fs::read_dir(d).ok())
        .flatten()
        .flatten()
        .filter_map(|e| {
            let f = e.file_name().into_string().ok()?;
            let s = f
                .strip_suffix("_pe.tsv")
                .or_else(|| f.strip_suffix(".tsv"))?;
            (!s.is_empty()).then(|| s.to_owned())
        })
        .collect()
}

/// Dynamically discover `HG002` + all valid `Geuvadis` / `MAGE` paired-end `FASTQ.gz` samples in `h9_dir`.
#[must_use]
pub fn discover_pe_cohort_samples(h9_dir: &Path) -> Vec<(String, PathBuf, PathBuf)> {
    let mut out = Vec::new();
    let (hg_r1, hg_r2) = (
        h9_dir.join("HG002_GM24385_Illumina_PE_1.fastq.gz"),
        h9_dir.join("HG002_GM24385_Illumina_PE_2.fastq.gz"),
    );
    if is_valid_fastq_gz(&hg_r1) && is_valid_fastq_gz(&hg_r2) {
        out.push(("HG002_GM24385".to_owned(), hg_r1, hg_r2));
    }
    let mut cohort_pairs: Vec<_> = std::fs::read_dir(h9_dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| parse_pe_fastq_entry(h9_dir, e.file_name().to_str()?))
        .collect();
    if use_shard_cache_env() || (out.is_empty() && cohort_pairs.is_empty()) {
        for sid in collect_cached_sample_ids(h9_dir) {
            let r1 = h9_dir.join(format!("{sid}_1.fastq.gz"));
            let r2 = h9_dir.join(format!("{sid}_2.fastq.gz"));
            if sid == "HG002_GM24385" && out.is_empty() {
                out.push((sid, r1, r2));
            } else if sid != "HG002_GM24385" && !cohort_pairs.iter().any(|(s, ..)| s == &sid) {
                cohort_pairs.push((sid, r1, r2));
            }
        }
    }
    cohort_pairs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    cohort_pairs.dedup_by(|a, b| a.0 == b.0);
    out.extend(cohort_pairs);
    out
}

/// Dynamically discover all long-read `SG-NEx` / `1000G` / `LONG_*` cohort FASTQ files in `h9_dir`.
#[must_use]
pub fn discover_long_cohort_samples(h9_dir: &Path) -> Vec<(String, String, PathBuf)> {
    let mut out: Vec<_> = SGNEX_CELL_LINES
        .into_iter()
        .map(|(c, pr, f)| (c.to_owned(), pr.to_owned(), h9_dir.join(f)))
        .filter(|(_, _, p)| is_valid_fastq_gz(p))
        .collect();
    let mut extra: Vec<_> = std::fs::read_dir(h9_dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| {
            let fname = e.file_name().into_string().ok()?;
            let stem = fname.strip_prefix("LONG_")?.strip_suffix(".fastq.gz")?;
            let (cell, proto) = stem.split_once("__").unwrap_or((stem, "ONT long-read"));
            let p = h9_dir.join(&fname);
            (!cell.is_empty() && is_valid_fastq_gz(&p))
                .then(|| (cell.to_owned(), proto.replace('_', " "), p))
        })
        .collect();
    extra.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.2.cmp(&b.2)));
    extra.dedup_by(|a, b| a.0 == b.0);
    out.extend(extra);
    out
}

/// Whole-genome `SG-NEx` single cell-line long-read alignment & phasing metrics (`H9B`).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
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
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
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
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct H9LargeCohortReport {
    pub contigs_indexed: usize,
    pub total_genome_bases: usize,
    pub gtf_transcripts: usize,
    pub virtual_windows: usize,
    pub total_seeds: usize,
    pub primary_buckets: usize,
    pub hash_records: usize,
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
    let is_pe_shard = parse_pe_shard_env()?.is_some();
    let h9_dir = repo_root.join("data/raw/h9_large");
    let (fa_path, gtf_path) = resolve_h9_ref_paths(repo_root, &h9_dir, scale)?;
    let (contigs, cname_map) = load_bench_contigs(&fa_path, true)?;
    let contig_meta: Vec<(String, usize)> = contigs
        .iter()
        .map(|c| (c.name.clone(), c.seq.len()))
        .collect();
    let genome_bp: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let n_tx = txs.len();

    let t_idx = Instant::now();
    let mut index = VariantSplicedIndex::try_build_owned_with_mode(contigs, &[], &txs, false)?;
    let dense = LongSeedIndex::build(&index, &txs);
    index.long_seeds = (!dense.is_empty()).then_some(dense);
    let idx_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;
    drop(txs);
    let idx_mbps = (genome_bp as f64 / 1_000_000.0) / (idx_ms / 1_000.0).max(1e-9);
    let (max_long, max_pe) = (scale == SmokeScale::Quick)
        .then_some((128usize, 512usize))
        .unzip();
    let (dirs, meta) = (
        (h9_dir.as_path(), fa_path.as_path()),
        (&contig_meta[..], &cname_map),
    );
    let hg002_truth = if is_pe_shard {
        GiabHg002TruthMetrics::default()
    } else {
        run_h9a_hg002_giab(repo_root, dirs, &index, meta, max_long)?
    };
    let sgnex_samples = if is_pe_shard {
        Vec::new()
    } else {
        run_h9b_sgnex_cohort(&h9_dir, &index, max_long)?
    };
    let pe_res = run_h9c_pe_cohort(repo_root, &h9_dir, &index, max_pe)?;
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
    let (full_fa, full_gtf) = (h9_dir.join("GRCh38.fa"), h9_dir.join("gencode.v46.gtf"));
    if scale == SmokeScale::Full {
        check_exists(&full_fa)?;
        check_exists(&full_gtf)?;
        return Ok((full_fa, full_gtf));
    }
    let fb_fa =
        repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    let fb_gtf = repo_root.join("data/raw/nanoseq/chr22_1-17500000.gtf");
    if fb_fa.exists() && fb_gtf.exists() {
        return Ok((fb_fa, fb_gtf));
    }
    if full_fa.exists() && full_gtf.exists() {
        return Ok((full_fa, full_gtf));
    }
    Err(EvalError::MissingData(full_fa.display().to_string()))
}

fn load_hg002_ont_reads(
    h9_dir: &Path,
    max_long: Option<usize>,
) -> Result<(usize, Vec<LongFastqRecord>), EvalError> {
    let mut paths = HG002_ONT_FILES.map(|f| h9_dir.join(f)).to_vec();
    if max_long.is_none() {
        paths.iter().try_for_each(|p| check_exists(p))?;
    }
    paths.retain(|p| p.exists());
    let chunks = paths
        .par_iter()
        .map(|p| read_long_fastq(p, max_long))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((paths.len(), chunks.into_iter().flatten().collect()))
}

fn run_h9a_hg002_giab(
    repo_root: &Path,
    (h9_dir, fa_path): (&Path, &Path),
    index: &VariantSplicedIndex,
    (contig_meta, cname_map): (&[(String, usize)], &FxHashMap<String, u8>),
    max_long: Option<usize>,
) -> Result<GiabHg002TruthMetrics, EvalError> {
    let (reps, reads) = load_hg002_ont_reads(h9_dir, max_long)?;
    let (n_reads, total_bases) = (reads.len(), reads.iter().map(|r| r.seq.len()).sum());
    let t0 = Instant::now();
    let (summary, ph) = align_ont_drna(index, reads);
    let align_ms = t0.elapsed().as_secs_f64() * 1_000.0;
    let rna_spans = if ph.exonic_spans.is_empty() {
        summary
            .loci
            .iter()
            .flatten()
            .map(|l| (l.chrom_id, l.start, l.end))
            .collect()
    } else {
        ph.exonic_spans.clone()
    };
    let hc_path = h9_dir.join("HG002_GRCh38_v4.2.1_highconf.bed");
    if max_long.is_none() {
        check_exists(&hc_path)?;
    }
    let giab_hc = std::fs::read_to_string(&hc_path).map_or_else(
        |_| rna_spans.clone(),
        |t| parse_bed_intervals(&t, cname_map),
    );
    let callable = build_callable_rna_bed(&giab_hc, &rna_spans);
    let raw_dir = repo_root.join("results/raw");
    let (query_vcf, callable_bed) =
        write_hg002_artifacts(&raw_dir, contig_meta, &ph, &callable.dp4_intervals)?;
    let p_vcf = h9_dir.join("HG002_GRCh38_v4.2.1_phased.vcf.gz");
    let truth_vcf = if p_vcf.exists() {
        p_vcf
    } else {
        h9_dir.join("HG002_GRCh38_v4.2.1.vcf.gz")
    };
    let happy_out = raw_dir.join("HG002_happy");
    let happy_res = run_happy_vcfeval(&truth_vcf, &query_vcf, &callable_bed, fa_path, &happy_out)?;
    let whatshap_res =
        run_whatshap_compare(&truth_vcf, &query_vcf, &raw_dir.join("HG002_whatshap.tsv"))?;
    let oracles = (happy_res.as_ref(), whatshap_res.as_ref());
    let dp_bases = (callable.dp4_bases, callable.dp10_bases);
    let counts = (reps, n_reads, total_bases);
    let align_stats = (
        summary.mapped_fragments,
        summary.spliced_fragments,
        align_ms,
    );
    Ok(evaluate_against_giab_truth(
        &ph,
        oracles,
        dp_bases,
        counts,
        align_stats,
    ))
}

type PrefetchedLongSample = (String, String, Vec<Vec<u8>>);
type PrefetchedPeSample = Vec<(PackedRead2Bit, PackedRead2Bit)>;

fn batch_time_scale(n: usize, raw_sum: f64, batch_ms: f64) -> f64 {
    if n > 1 && raw_sum > batch_ms && batch_ms > 0.0 {
        batch_ms / raw_sum
    } else {
        1.0
    }
}

fn run_double_buffered<B, P, R>(
    batches: &[&[B]],
    prefetch: impl Fn(&[B]) -> Result<Vec<P>, EvalError> + Sync,
    align: impl Fn(&[B], Vec<P>) -> Vec<R> + Sync,
) -> Result<Vec<R>, EvalError>
where
    B: Sync,
    P: Send,
    R: Send,
{
    let io_pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().ok();
    let run_io = |b: &[B]| {
        io_pool
            .as_ref()
            .map_or_else(|| prefetch(b), |p| p.install(|| prefetch(b)))
    };
    let mut out = Vec::new();
    let mut cur = batches.first().map_or(Ok(Vec::new()), |&b| run_io(b))?;
    for (i, &batch) in batches.iter().enumerate() {
        let next_b = batches.get(i + 1).copied();
        let (aligned, next_res) = rayon::join(|| align(batch, cur), || next_b.map(run_io));
        out.extend(aligned);
        cur = next_res.transpose()?.unwrap_or_default();
    }
    Ok(out)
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
                phased_indels: ph
                    .indels
                    .iter()
                    .filter(|d| d.delta_len != 0 && d.phase_set_1b.is_some())
                    .count(),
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
    let elapsed_ms = t_batch.elapsed().as_secs_f64() * 1_000.0;
    let scale = batch_time_scale(out.len(), raw_sum, elapsed_ms);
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
    let weight = |(_, _, p): &(String, String, PathBuf)| p.metadata().map_or(0, |m| m.len());
    let batches = batch_slices(&manifest, LONG_PREFETCH_BATCH, LONG_BYTE_BUDGET, weight);
    let pcfg = PhasingConfig::default();
    run_double_buffered(
        &batches,
        |b| {
            b.par_iter()
                .map(|(c, pr, p)| {
                    let seqs = read_long_fastq(p, max_long)?
                        .into_iter()
                        .map(|r| r.seq)
                        .collect();
                    Ok((c.clone(), pr.clone(), seqs))
                })
                .collect()
        },
        |_, cur| align_sgnex_batch(index, &pcfg, cur),
    )
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn align_pe_batch(
    index: &VariantSplicedIndex,
    cfg: &AlignConfig,
    batch: &[(String, PathBuf, PathBuf)],
    cur: Vec<PrefetchedPeSample>,
) -> Vec<(PeWholeGenomeSample, Vec<Fraser2JaccardRow>)> {
    let t_batch = Instant::now();
    let mut batch_out: Vec<_> = batch
        .par_iter()
        .zip(cur)
        .map(|((sid, _, _), pairs_2bit)| {
            let n_frags = pairs_2bit.len();
            let t0 = Instant::now();
            let sum = align_pairs(index, &pairs_2bit, cfg);
            let ms = t0.elapsed().as_secs_f64() * 1_000.0;
            drop(pairs_2bit);
            let sample = PeWholeGenomeSample {
                sample_id: sid.clone(),
                total_fragments: n_frags,
                mapped_fragments: sum.mapped_fragments,
                spliced_fragments: sum.spliced_fragments,
                jaccard_junctions: crate::real_data::split_junctions(&sum.jaccard_rows),
                outrigger_se: sum.outrigger_events.skipped_exons.len(),
                outrigger_mxe: sum.outrigger_events.mutually_exclusive_exons.len(),
                align_ms: ms,
                fragments_per_sec: 0.0,
            };
            (sample, sum.jaccard_rows)
        })
        .collect();
    let raw_sum: f64 = batch_out.iter().map(|(s, _)| s.align_ms).sum();
    let elapsed_ms = t_batch.elapsed().as_secs_f64() * 1_000.0;
    let scale = batch_time_scale(batch_out.len(), raw_sum, elapsed_ms);
    for (s, _) in &mut batch_out {
        s.align_ms *= scale;
        s.fragments_per_sec = s.total_fragments as f64 / (s.align_ms / 1_000.0).max(1e-9);
    }
    batch_out
}

fn run_h9c_pe_cohort(
    repo_root: &Path,
    h9_dir: &Path,
    index: &VariantSplicedIndex,
    max_pe: Option<usize>,
) -> Result<(Vec<PeWholeGenomeSample>, usize, usize), EvalError> {
    let shard = parse_pe_shard_env()?;
    let manifest = filter_pe_manifest_for_shard(discover_pe_cohort_samples(h9_dir), shard);
    let cache_dir = repo_root.join("results/raw/h9_shards/samples");
    let use_cache = max_pe.is_none() && use_shard_cache_env();
    let key = if use_cache {
        shard_cache_key(index)?
    } else {
        String::new()
    };
    let cache = (cache_dir.as_path(), key.as_str());
    let (mut combined, uncached) = partition_cached_pe_manifest(cache, manifest, use_cache);
    let max_b = effective_pe_batch_size(PE_PREFETCH_BATCH);
    let batches = batch_slices(&uncached, max_b, PE_BYTE_BUDGET, |(_, r1, _)| {
        r1.metadata().map_or(0, |m| m.len())
    });
    let cfg = AlignConfig::default();
    let aligned = run_double_buffered(
        &batches,
        |b| {
            b.par_iter()
                .map(|(sid, r1, r2)| read_or_stage_pe_pairs(sid, r1, r2, max_pe))
                .collect()
        },
        |batch, cur| {
            let out = align_pe_batch(index, &cfg, batch, cur);
            save_cached_pe_batch(cache, batch, &out, use_cache);
            out
        },
    )?;
    combined.extend(aligned);
    combined.sort_by(|a, b| a.0.sample_id.cmp(&b.0.sample_id));
    let (samples, mut cohort_rows): (Vec<_>, Vec<_>) = combined.into_iter().unzip();
    drop_unsplit_junctions(&mut cohort_rows);
    if shard.is_some() {
        return Ok((samples, 0, 0));
    }
    let fcfg = Fraser2OutlierConfig {
        min_coverage: 15,
        min_delta_jaccard: 0.15,
        max_fdr: 0.05,
        ..Fraser2OutlierConfig::default()
    };
    let (uniq_j, outliers) = recompute_cohort_beta_binomial(&cohort_rows, &fcfg);
    write_h9_outliers_tsv(repo_root, index, &samples, &outliers)?;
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
    let sgnex_pair = (sgnex_mapped_reads, sgnex_total_reads);
    let pe_pair = (pe_mapped_fragments, pe_total_fragments);
    let pass = !index.chroms.is_empty() && evaluate_h9_gate(&hg002_truth, sgnex_pair, pe_pair);
    H9LargeCohortReport {
        contigs_indexed: index.chroms.len(),
        total_genome_bases,
        gtf_transcripts,
        virtual_windows: index.virtual_windows.len(),
        total_seeds: index.total_seeds,
        primary_buckets: index.hash_index.num_buckets(),
        hash_records: index.hash_index.records.len(),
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
#[test]
fn full_h9a_run_needs_all_three_ont_files() {
    let dir = Path::new("no-such-h9-dir");
    let full = load_hg002_ont_reads(dir, None);
    assert!(matches!(full, Err(EvalError::MissingData(p)) if p.contains(HG002_ONT_FILES[0])));
    assert!(matches!(load_hg002_ont_reads(dir, Some(128)), Ok((0, _))));
}
