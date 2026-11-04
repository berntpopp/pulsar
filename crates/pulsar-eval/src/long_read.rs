//! Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`) validation (`H7`).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexContig, VariantSplicedIndex, align_long_batch,
    align_long_batch_with_phasing,
};
use pulsar_core::config::PhasingParams;
use pulsar_core::phasing::NativePhasingReport;
use pulsar_core::splicing::{FragmentObservation, Fraser2JaccardRow};
use pulsar_io::bam_min::read_bam_fragments;
use pulsar_io::fasta::read_fasta;
use pulsar_io::fastq::{LongFastqRecord, read_long_fastq};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::phasing_eval::{
    H8CohortPhasingMetrics, H8NativePhasingReport, run_h8_native_phasing_validation,
};
pub(crate) use crate::phasing_eval::{
    load_bench_contigs, load_mapped_gtf, write_optional_phasing_outputs,
};
use crate::real_data::EvalError;
pub use crate::truth_eval::{
    JunctionSetComparison, LocusAgreementMetrics, compute_junction_set_comparison,
    compute_locus_agreement,
};

const SGNEX_SAMPLES: [(&str, &str); 4] = [
    ("MCF7_directRNA_replicate4", "ONT directRNA"),
    ("MCF7_directcDNA_replicate1", "ONT directcDNA"),
    ("K562_directRNA_replicate6", "ONT directRNA"),
    ("K562_directcDNA_replicate4", "ONT directcDNA"),
];

/// Per-sample `SG-NEx` ONT long-read alignment & splicing metrics vs `minimap2 -ax splice` oracle BAM.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LongReadSampleMetrics {
    pub sample_id: String,
    pub protocol: String,
    pub total_reads: usize,
    pub total_bases: usize,
    pub mean_read_len: usize,
    pub max_read_len: usize,
    pub mapped_reads: usize,
    pub spliced_reads: usize,
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub discordant_loci: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub locus_agreement_tol250bp_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub minimap2_comparable: usize,
    pub minimap2_locus_concordant: usize,
    pub minimap2_concordance_rate: f64,
    pub oracle_unique_junctions: usize,
    pub pulsar_unique_junctions: usize,
    pub exact_junction_matches: usize,
    pub exact_junction_precision: f64,
    pub exact_junction_recall: f64,
    pub exact_junction_f1: f64,
    pub relaxed_tol10bp_matches: usize,
    pub relaxed_tol10bp_precision: f64,
    pub relaxed_tol10bp_recall: f64,
    pub relaxed_tol10bp_f1: f64,
    pub jaccard_junctions: usize,
    pub outrigger_se_events: usize,
    pub outrigger_mxe_events: usize,
    pub align_ms: f64,
    pub reads_per_sec: f64,
    pub mbp_per_sec: f64,
}

/// Complete `H7` Long-Read RNA-seq (`SG-NEx` `MCF7` + `K562` ONT `directRNA` & `directcDNA`) report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H7LongReadReport {
    pub contig_name: String,
    pub contig_bases: usize,
    pub gtf_transcripts: usize,
    pub virtual_windows: usize,
    pub index_ms: f64,
    pub total_reads: usize,
    pub total_bases: usize,
    pub mapped_reads: usize,
    pub spliced_reads: usize,
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub discordant_loci: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub locus_agreement_tol250bp_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub overall_exact_junction_f1: f64,
    pub overall_relaxed_tol10bp_f1: f64,
    pub strict_accuracy_gate_passed: bool,
    pub minimap2_comparable: usize,
    pub minimap2_locus_concordant: usize,
    pub overall_concordance_rate: f64,
    pub differential_junctions: usize,
    pub total_align_ms: f64,
    pub overall_reads_per_sec: f64,
    pub overall_mbp_per_sec: f64,
    pub samples: Vec<LongReadSampleMetrics>,
    pub pass: bool,
}

/// Custom long-read benchmark summary returned by `pulsar bench --long <fq.gz>`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CustomLongBenchReport {
    pub contigs: usize,
    pub gtf_transcripts: usize,
    pub virtual_windows: usize,
    pub index_ms: f64,
    pub total_reads: usize,
    pub total_bases: usize,
    pub mapped_reads: usize,
    pub spliced_reads: usize,
    pub jaccard_junctions: usize,
    pub outrigger_se: usize,
    pub outrigger_mxe: usize,
    pub discovered_het_snps: usize,
    pub rna_edit_atoi_sites: usize,
    pub phase_sets: usize,
    pub phased_reads: usize,
    pub asj_loci: usize,
    pub align_ms: f64,
    pub reads_per_sec: f64,
    pub mbp_per_sec: f64,
}

impl H7LongReadReport {
    /// Render a Markdown summary table for `results/H7_long_read_rnaseq.md`.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(2_048);
        let verd = if self.pass { "PASS" } else { "FAIL" };
        let _ = writeln!(
            s,
            "## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)\n"
        );
        let _ = writeln!(
            s,
            "- **Reference:** `Ensembl GRCh38 chr22` (`{}` bp, `{}` GTF transcripts, `{}` virtual windows, indexed in `{:.2} ms`)",
            self.contig_bases, self.gtf_transcripts, self.virtual_windows, self.index_ms
        );
        let _ = writeln!(
            s,
            "- **Aggregate Cohort (`4` samples):** `{}/{}` mapped (`{}` spliced, `{}` bases), `{}/{}` (`{:.2}%` both-mapped / `{:.2}%` union-mapped) `minimap2` locus agreement (`±250 bp`), `{:.2}%` exact `0 bp` boundary agreement, `{:.2}%` exact `0 bp` SJ F1 (`{:.2}%` `±10 bp` SJ F1), `{:.2} ms` total align (`{:.0} reads/s`, `{:.2} Mbp/s`), `{}` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **{}**\n",
            self.mapped_reads,
            self.total_reads,
            self.spliced_reads,
            self.total_bases,
            self.minimap2_locus_concordant,
            self.both_mapped,
            self.locus_agreement_tol250bp_pct,
            self.agree_among_union_mapped_pct,
            self.exact_boundary_agreement_pct,
            self.overall_exact_junction_f1 * 100.0,
            self.overall_relaxed_tol10bp_f1 * 100.0,
            self.total_align_ms,
            self.overall_reads_per_sec,
            self.overall_mbp_per_sec,
            self.differential_junctions,
            verd
        );
        let _ = writeln!(
            s,
            "| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |"
        );
        let _ = writeln!(
            s,
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
        );
        for m in &self.samples {
            format_sample_row(&mut s, m);
        }
        s
    }
}

fn format_sample_row(s: &mut String, m: &LongReadSampleMetrics) {
    let _ = writeln!(
        s,
        "| `{}` | {} | {} | {} / {} | {} | {} | {}/{} ({:.2}% / {:.2}%) | {}/{} ({:.1}%) | {}/{} | {} | {} / {} | {:.2} | {:.0} r/s ({:.2} Mbp/s) |",
        m.sample_id,
        m.protocol,
        m.total_reads,
        m.mean_read_len,
        m.max_read_len,
        m.mapped_reads,
        m.spliced_reads,
        m.minimap2_locus_concordant,
        m.both_mapped,
        m.locus_agreement_tol250bp_pct,
        m.agree_among_union_mapped_pct,
        m.exact_junction_matches,
        m.oracle_unique_junctions,
        m.exact_junction_f1 * 100.0,
        m.relaxed_tol10bp_matches,
        m.oracle_unique_junctions,
        m.jaccard_junctions,
        m.outrigger_se_events,
        m.outrigger_mxe_events,
        m.align_ms,
        m.reads_per_sec,
        m.mbp_per_sec,
    );
}

/// Run the `H7` Long-Read RNA-seq evaluation across the 4 `SG-NEx` human cancer ONT datasets.
///
/// # Errors
/// Returns [`EvalError`] if the `chr22` FASTA or `nanoseq` files are missing or unreadable.
pub fn run_h7_long_read_validation(
    repo_root: &Path,
    max_reads_per_sample: Option<usize>,
) -> Result<H7LongReadReport, EvalError> {
    let fa_path =
        repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    let gtf_path = repo_root.join("data/raw/nanoseq/chr22_1-17500000.gtf");
    for p in [&fa_path, &gtf_path] {
        if !p.exists() {
            return Err(EvalError::MissingData(p.display().to_string()));
        }
    }

    let contigs_raw = read_fasta(&fa_path)?;
    let first = contigs_raw
        .first()
        .ok_or_else(|| EvalError::MissingData("empty chr22 FASTA".to_owned()))?;
    let contig_name = first.name.clone();
    let contig_bases = first.seq.len();

    let mut cname_map = FxHashMap::default();
    cname_map.insert(contig_name.clone(), 0u8);
    cname_map.insert("chr22".to_owned(), 0u8);
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let contigs = vec![IndexContig {
        name: contig_name.clone(),
        seq: first.seq.clone(),
    }];

    let t_idx = Instant::now();
    let index = VariantSplicedIndex::try_build(&contigs, &[], &txs)?;
    let index_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;

    let cfg = AlignConfig::default();
    let mut samples = Vec::with_capacity(SGNEX_SAMPLES.len());
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> = Vec::new();

    for (sid, proto) in SGNEX_SAMPLES {
        let (m, rows) =
            eval_single_sgnex_sample(repo_root, &index, (sid, proto), max_reads_per_sample, &cfg)?;
        cohort_rows.push(rows);
        samples.push(m);
    }

    Ok(aggregate_h7_report(
        (
            contig_name,
            contig_bases,
            txs.len(),
            index.virtual_windows.len(),
        ),
        index_ms,
        samples,
        &cohort_rows,
    ))
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn eval_single_sgnex_sample(
    repo_root: &Path,
    index: &VariantSplicedIndex,
    meta: (&str, &str),
    max_reads: Option<usize>,
    cfg: &AlignConfig,
) -> Result<(LongReadSampleMetrics, Vec<Fraser2JaccardRow>), EvalError> {
    let (sample_id, protocol) = meta;
    let fq_path = repo_root.join(format!("data/raw/nanoseq/{sample_id}.fastq.gz"));
    let bam_path = repo_root.join(format!("data/raw/nanoseq/{sample_id}.bam"));
    for p in [&fq_path, &bam_path] {
        if !p.exists() {
            return Err(EvalError::MissingData(p.display().to_string()));
        }
    }
    let records = read_long_fastq(&fq_path, max_reads)?;
    let mut bam = read_bam_fragments(&bam_path, 64)?;
    remap_bam_chroms_to_index(index, &records, max_reads.is_some(), &mut bam);
    let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();

    let t_aln = Instant::now();
    let summary = align_long_batch(index, &seqs, cfg);
    let align_ms = t_aln.elapsed().as_secs_f64() * 1_000.0;

    let loc_m = compare_loci_vs_minimap2(&records, &summary, &bam.frag_loci_by_qname);
    let junc_m = compare_junction_sets(&summary.jaccard_rows, &bam.fragments);
    let total_bases: usize = records.iter().map(|r| r.seq.len()).sum();
    let max_read_len = records.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    let mean_read_len = total_bases.checked_div(records.len()).unwrap_or(0);
    let sec = (align_ms / 1_000.0).max(1e-9);

    let metrics = LongReadSampleMetrics {
        sample_id: sample_id.to_owned(),
        protocol: protocol.to_owned(),
        total_reads: records.len(),
        total_bases,
        mean_read_len,
        max_read_len,
        mapped_reads: summary.mapped_fragments,
        spliced_reads: summary.spliced_fragments,
        both_mapped: loc_m.both_mapped,
        pulsar_only_mapped: loc_m.pulsar_only_mapped,
        oracle_only_mapped: loc_m.oracle_only_mapped,
        discordant_loci: loc_m.discordant_loci,
        agree_among_both_mapped_pct: loc_m.agree_among_both_mapped_pct,
        agree_among_union_mapped_pct: loc_m.agree_among_union_mapped_pct,
        locus_agreement_tol250bp_pct: loc_m.locus_agreement_tol250bp_pct,
        exact_boundary_agreement_pct: loc_m.exact_boundary_agreement_pct,
        minimap2_comparable: loc_m.both_mapped,
        minimap2_locus_concordant: loc_m.concordant_loci,
        minimap2_concordance_rate: loc_m.agree_among_both_mapped_pct / 100.0,
        oracle_unique_junctions: junc_m.oracle_unique_junctions,
        pulsar_unique_junctions: junc_m.pulsar_unique_junctions,
        exact_junction_matches: junc_m.exact_junction_matches,
        exact_junction_precision: junc_m.exact_precision,
        exact_junction_recall: junc_m.exact_recall,
        exact_junction_f1: junc_m.exact_f1,
        relaxed_tol10bp_matches: junc_m.relaxed_tol10bp_matches,
        relaxed_tol10bp_precision: junc_m.relaxed_tol10bp_precision,
        relaxed_tol10bp_recall: junc_m.relaxed_tol10bp_recall,
        relaxed_tol10bp_f1: junc_m.relaxed_tol10bp_f1,
        jaccard_junctions: summary.jaccard_rows.len(),
        outrigger_se_events: summary.outrigger_events.skipped_exons.len(),
        outrigger_mxe_events: summary.outrigger_events.mutually_exclusive_exons.len(),
        align_ms,
        reads_per_sec: records.len() as f64 / sec,
        mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
    };
    Ok((metrics, summary.jaccard_rows))
}

pub(crate) fn remap_bam_ref_ids(
    index: &VariantSplicedIndex,
    bam: &mut pulsar_io::bam_min::BamFragmentSummary,
) {
    if bam.ref_names.is_empty() {
        return;
    }
    let map: Vec<u8> = bam
        .ref_names
        .iter()
        .map(|bname| {
            let bare_b = bname.strip_prefix("chr").unwrap_or(bname);
            index
                .chroms
                .iter()
                .position(|c| c.name.strip_prefix("chr").unwrap_or(&c.name) == bare_b)
                .and_then(|idx| u8::try_from(idx).ok())
                .unwrap_or(u8::MAX)
        })
        .collect();
    for val in bam.frag_loci_by_qname.values_mut() {
        val.0 = map.get(usize::from(val.0)).copied().unwrap_or(u8::MAX);
    }
    for frag in &mut bam.fragments {
        frag.chrom_id = map
            .get(usize::from(frag.chrom_id))
            .copied()
            .unwrap_or(u8::MAX);
    }
}

fn remap_bam_chroms_to_index(
    index: &VariantSplicedIndex,
    records: &[LongFastqRecord],
    filter_qnames: bool,
    bam: &mut pulsar_io::bam_min::BamFragmentSummary,
) {
    if filter_qnames {
        let allowed: FxHashSet<&str> = records.iter().map(|r| r.id.as_str()).collect();
        bam.frag_loci_by_qname
            .retain(|qname, _| allowed.contains(qname.as_str()));
        let allowed_loci: FxHashSet<(u8, u32, u32)> =
            bam.frag_loci_by_qname.values().copied().collect();
        bam.fragments.retain(|f| {
            let (Some(s), Some(e)) = (
                f.spans.iter().map(|sp| sp.start).min(),
                f.spans.iter().map(|sp| sp.end).max(),
            ) else {
                return false;
            };
            allowed_loci.contains(&(f.chrom_id, s, e))
        });
    }
    remap_bam_ref_ids(index, bam);
}

/// Compare PULSAR long-read loci against `minimap2` oracle loci with strict chromosome checking (`#7`).
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn compare_loci_vs_minimap2(
    records: &[LongFastqRecord],
    summary: &AlignBatchSummary,
    oracle_loci: &FxHashMap<String, (u8, u32, u32)>,
) -> LocusAgreementMetrics {
    let iter = records
        .iter()
        .zip(&summary.loci)
        .map(|(rec, loc_opt)| (rec.id.as_str(), *loc_opt));
    compute_locus_agreement(iter, oracle_loci, 250)
}

/// Compare predicted long-read splice junctions against `minimap2` oracle junctions (`#7`, `#75`).
#[must_use]
pub fn compare_junction_sets(
    jaccard_rows: &[Fraser2JaccardRow],
    oracle_frags: &[FragmentObservation],
) -> JunctionSetComparison {
    let mut oracle_set: FxHashSet<(u8, u32, u32)> = FxHashSet::default();
    for f in oracle_frags {
        for j in &f.junctions {
            if j.acceptor_pos >= j.donor_pos + 50 {
                oracle_set.insert((f.chrom_id, j.donor_pos, j.acceptor_pos));
            }
        }
    }
    let mut pulsar_set: FxHashSet<(u8, u32, u32)> = FxHashSet::default();
    for r in jaccard_rows {
        if r.split_count > 0 {
            pulsar_set.insert((r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos()));
        }
    }
    compute_junction_set_comparison(&pulsar_set, &oracle_set)
}

#[expect(clippy::cast_precision_loss, reason = "counts fits in f64")]
fn ratio_pct_usize(num: usize, den: usize) -> f64 {
    if den > 0 {
        (num as f64) * 100.0 / (den as f64)
    } else {
        0.0
    }
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn aggregate_h7_report(
    (contig_name, contig_bases, gtf_transcripts, virtual_windows): (String, usize, usize, usize),
    index_ms: f64,
    samples: Vec<LongReadSampleMetrics>,
    cohort_rows: &[Vec<Fraser2JaccardRow>],
) -> H7LongReadReport {
    let total_reads: usize = samples.iter().map(|s| s.total_reads).sum();
    let total_bases: usize = samples.iter().map(|s| s.total_bases).sum();
    let mapped_reads: usize = samples.iter().map(|s| s.mapped_reads).sum();
    let both_mapped: usize = samples.iter().map(|s| s.both_mapped).sum();
    let pulsar_only_mapped: usize = samples.iter().map(|s| s.pulsar_only_mapped).sum();
    let oracle_only_mapped: usize = samples.iter().map(|s| s.oracle_only_mapped).sum();
    let concordant: usize = samples.iter().map(|s| s.minimap2_locus_concordant).sum();
    let total_align_ms: f64 = samples.iter().map(|s| s.align_ms).sum();
    let sec = (total_align_ms / 1_000.0).max(1e-9);
    let agree_both_pct = ratio_pct_usize(concordant, both_mapped);
    let agree_union_pct = ratio_pct_usize(
        concordant,
        both_mapped + pulsar_only_mapped + oracle_only_mapped,
    );
    let n_s = samples.len().max(1) as f64;
    let exact_boundary_pct = samples
        .iter()
        .map(|s| s.exact_boundary_agreement_pct)
        .sum::<f64>()
        / n_s;
    let overall_exact_junction_f1 = samples.iter().map(|s| s.exact_junction_f1).sum::<f64>() / n_s;
    let overall_relaxed_tol10bp_f1 =
        samples.iter().map(|s| s.relaxed_tol10bp_f1).sum::<f64>() / n_s;
    let strict_accuracy_gate_passed =
        agree_union_pct >= 95.0 && overall_exact_junction_f1 >= 0.90 && exact_boundary_pct >= 80.0;
    let pass = mapped_reads * 10 >= total_reads * 9
        && agree_union_pct >= 90.0
        && agree_both_pct >= 90.0
        && overall_relaxed_tol10bp_f1 >= 0.30;
    H7LongReadReport {
        contig_name,
        contig_bases,
        gtf_transcripts,
        virtual_windows,
        index_ms,
        total_reads,
        total_bases,
        mapped_reads,
        spliced_reads: samples.iter().map(|s| s.spliced_reads).sum(),
        both_mapped,
        pulsar_only_mapped,
        oracle_only_mapped,
        discordant_loci: samples.iter().map(|s| s.discordant_loci).sum(),
        agree_among_both_mapped_pct: agree_both_pct,
        agree_among_union_mapped_pct: agree_union_pct,
        locus_agreement_tol250bp_pct: agree_both_pct,
        exact_boundary_agreement_pct: exact_boundary_pct,
        overall_exact_junction_f1,
        overall_relaxed_tol10bp_f1,
        strict_accuracy_gate_passed,
        minimap2_comparable: both_mapped,
        minimap2_locus_concordant: concordant,
        overall_concordance_rate: agree_both_pct / 100.0,
        differential_junctions: count_differential_junctions(cohort_rows),
        total_align_ms,
        overall_reads_per_sec: total_reads as f64 / sec,
        overall_mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
        samples,
        pass,
    }
}

/// Count splice junctions with `>= 2` samples having `split_count >= 2` and `|max_J - min_J| >= 0.20`.
#[must_use]
pub fn count_differential_junctions(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> usize {
    let mut by_junc: FxHashMap<pulsar_core::splicing::PackedJunctionKey, (f64, f64, usize)> =
        FxHashMap::default();
    for rows in cohort_rows {
        for r in rows {
            if r.split_count >= 2 {
                let entry = by_junc.entry(r.key).or_insert((r.jaccard, r.jaccard, 0));
                entry.0 = entry.0.min(r.jaccard);
                entry.1 = entry.1.max(r.jaccard);
                entry.2 += 1;
            }
        }
    }
    by_junc
        .values()
        .filter(|&&(lo, hi, n)| n >= 2 && (hi - lo) >= 0.20)
        .count()
}

/// Benchmark custom long-read FASTQ files against an arbitrary reference FASTA + optional GTF.
///
/// # Errors
/// Returns [`EvalError`] on I/O or parse failure.
pub fn run_custom_long_benchmark(
    fasta: &Path,
    gtf: Option<&Path>,
    long_fastqs: &[PathBuf],
    primary_only: bool,
) -> Result<CustomLongBenchReport, EvalError> {
    run_custom_long_benchmark_with_outputs(fasta, gtf, long_fastqs, primary_only, (None, None))
}

/// Benchmark custom long-read FASTQ files and optionally write native phased VCF v4.3 and `ASJ` TSV outputs.
///
/// # Errors
/// Returns [`EvalError`] on I/O or parse failure.
#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
pub fn run_custom_long_benchmark_with_outputs(
    fasta: &Path,
    gtf: Option<&Path>,
    long_fastqs: &[PathBuf],
    primary_only: bool,
    outputs: (Option<&Path>, Option<&Path>),
) -> Result<CustomLongBenchReport, EvalError> {
    let (out_phased_vcf, out_asj) = outputs;
    let (contigs, cname_map) = load_bench_contigs(fasta, primary_only)?;
    let contig_names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let txs = if let Some(gp) = gtf {
        load_mapped_gtf(gp, &cname_map)?
    } else {
        Vec::new()
    };
    let t_idx = Instant::now();
    let index = VariantSplicedIndex::try_build(&contigs, &[], &txs)?;
    let index_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;

    let mut all_seqs: Vec<Vec<u8>> = Vec::new();
    for fq in long_fastqs {
        for r in read_long_fastq(fq, None)? {
            all_seqs.push(r.seq);
        }
    }
    let total_bases: usize = all_seqs.iter().map(Vec::len).sum();
    let need_phasing = out_phased_vcf.is_some() || out_asj.is_some();
    let t_aln = Instant::now();
    let (summary, ph_rep) = if need_phasing {
        let pcfg = PhasingParams::default().to_phasing_config();
        align_long_batch_with_phasing(&index, &all_seqs, &AlignConfig::default(), &pcfg)
    } else {
        (
            align_long_batch(&index, &all_seqs, &AlignConfig::default()),
            NativePhasingReport::default(),
        )
    };
    let align_ms = t_aln.elapsed().as_secs_f64() * 1_000.0;
    write_optional_phasing_outputs(&contig_names, &ph_rep, out_phased_vcf, out_asj)?;
    let sec = (align_ms / 1_000.0).max(1e-9);

    Ok(CustomLongBenchReport {
        contigs: contigs.len(),
        gtf_transcripts: txs.len(),
        virtual_windows: index.virtual_windows.len(),
        index_ms,
        total_reads: all_seqs.len(),
        total_bases,
        mapped_reads: summary.mapped_fragments,
        spliced_reads: summary.spliced_fragments,
        jaccard_junctions: summary.jaccard_rows.len(),
        outrigger_se: summary.outrigger_events.skipped_exons.len(),
        outrigger_mxe: summary.outrigger_events.mutually_exclusive_exons.len(),
        discovered_het_snps: ph_rep.germline_het_count,
        rna_edit_atoi_sites: ph_rep.rna_edit_atoi_count,
        phase_sets: ph_rep.phase_sets.len(),
        phased_reads: ph_rep.phased_reads,
        asj_loci: ph_rep.asj_rows.len(),
        align_ms,
        reads_per_sec: all_seqs.len() as f64 / sec,
        mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
    })
}

#[cfg(test)]
mod tests {
    use pulsar_core::aligner::FragmentLocus;
    use pulsar_core::splicing::OutriggerEventSummary;

    use super::*;

    fn mk_rec(id: &str) -> LongFastqRecord {
        LongFastqRecord {
            id: id.to_owned(),
            seq: b"ACGT".to_vec(),
            qual: b"IIII".to_vec(),
        }
    }

    fn mk_loc(chrom_id: u8, start: u32, end: u32) -> FragmentLocus {
        FragmentLocus {
            chrom_id,
            start,
            end,
            edit_distance: 0,
            is_spliced: false,
        }
    }

    #[test]
    fn compare_loci_vs_minimap2_rejects_different_chromosomes_and_tracks_unmapped() {
        let records = vec![
            mk_rec("read_diff_chr"),
            mk_rec("read_pulsar_only"),
            mk_rec("read_oracle_only"),
            mk_rec("read_exact_match"),
        ];
        let summary = AlignBatchSummary {
            total_fragments: 4,
            mapped_fragments: 3,
            spliced_fragments: 0,
            tier0_verifications: 0,
            vcf_alt_phased_fragments: 0,
            loci: vec![
                Some(mk_loc(0, 1_000, 2_000)),
                Some(mk_loc(0, 3_000, 4_000)),
                None,
                Some(mk_loc(1, 5_000, 6_000)),
            ],
            jaccard_rows: Vec::new(),
            outrigger_events: OutriggerEventSummary {
                skipped_exons: Vec::new(),
                mutually_exclusive_exons: Vec::new(),
            },
            variant_calls: Vec::new(),
        };
        let mut oracle = FxHashMap::default();
        oracle.insert("read_diff_chr".to_owned(), (1u8, 1_000u32, 2_000u32));
        oracle.insert("read_oracle_only".to_owned(), (0u8, 7_000u32, 8_000u32));
        oracle.insert("read_exact_match".to_owned(), (1u8, 5_000u32, 6_000u32));

        let m = compare_loci_vs_minimap2(&records, &summary, &oracle);
        assert_eq!(m.both_mapped, 2);
        assert_eq!(m.pulsar_only_mapped, 1);
        assert_eq!(m.oracle_only_mapped, 1);
        assert_eq!(m.concordant_loci, 1);
        assert_eq!(m.discordant_loci, 1);
        assert_eq!(m.exact_boundary_matches, 1);
        assert!((m.agree_among_both_mapped_pct - 50.0).abs() < 1e-6);
        assert!((m.agree_among_union_mapped_pct - 25.0).abs() < 1e-6);
        assert!((m.exact_boundary_agreement_pct - 50.0).abs() < 1e-6);
    }
}
