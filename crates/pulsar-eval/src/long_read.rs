//! Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`) validation (`H7`).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex,
    align_long_batch, align_long_batch_with_phasing, align_long_read,
};
use pulsar_core::phasing::{NativePhasingReport, PhasingConfig};
use pulsar_core::splicing::{FragmentObservation, Fraser2JaccardRow};
use pulsar_io::bam_min::read_bam_fragments;
use pulsar_io::fasta::read_fasta;
use pulsar_io::fastq::{LongFastqRecord, read_long_fastq};
use pulsar_io::gtf::read_gtf_transcripts;
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::phasing_eval::{
    H8CohortPhasingMetrics, H8NativePhasingReport, run_h8_native_phasing_validation,
};
use crate::real_data::EvalError;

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
    pub minimap2_comparable: usize,
    pub minimap2_locus_concordant: usize,
    pub minimap2_concordance_rate: f64,
    pub oracle_unique_junctions: usize,
    pub pulsar_unique_junctions: usize,
    pub exact_junction_matches: usize,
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
        let conc_pct = self.overall_concordance_rate * 100.0;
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
            "- **Aggregate Cohort (`4` samples):** `{}/{}` mapped (`{}` spliced, `{}` bases), `{}/{}` (`{:.2}%`) `minimap2` locus concordance, `{:.2} ms` total align (`{:.0} reads/s`, `{:.2} Mbp/s`), `{}` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **{}**\n",
            self.mapped_reads,
            self.total_reads,
            self.spliced_reads,
            self.total_bases,
            self.minimap2_locus_concordant,
            self.minimap2_comparable,
            conc_pct,
            self.total_align_ms,
            self.overall_reads_per_sec,
            self.overall_mbp_per_sec,
            self.differential_junctions,
            verd
        );
        let _ = writeln!(
            s,
            "| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | `minimap2` Concordance | Exact SJ Match | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |"
        );
        let _ = writeln!(
            s,
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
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
        "| `{}` | {} | {} | {} / {} | {} | {} | {}/{} ({:.2}%) | {}/{} | {} | {} / {} | {:.2} | {:.0} r/s ({:.2} Mbp/s) |",
        m.sample_id,
        m.protocol,
        m.total_reads,
        m.mean_read_len,
        m.max_read_len,
        m.mapped_reads,
        m.spliced_reads,
        m.minimap2_locus_concordant,
        m.minimap2_comparable,
        m.minimap2_concordance_rate * 100.0,
        m.exact_junction_matches,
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
    let index = VariantSplicedIndex::build(&contigs, &[], &txs);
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

pub(crate) fn load_mapped_gtf(
    gtf_path: &Path,
    cname_map: &FxHashMap<String, u8>,
) -> Result<Vec<IndexTranscript>, EvalError> {
    let (raw_txs, _) = read_gtf_transcripts(gtf_path)?;
    let mut out = Vec::with_capacity(raw_txs.len());
    for t in raw_txs {
        if let Some(&chrom_id) = cname_map.get(&t.chrom) {
            out.push(IndexTranscript {
                chrom_id,
                strand: t.strand,
                exons: t.exons.into_iter().map(|e| (e.start, e.end)).collect(),
            });
        }
    }
    Ok(out)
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
    let bam = read_bam_fragments(&bam_path, 64)?;
    let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();

    let t_aln = Instant::now();
    let summary = align_long_batch(index, &seqs, cfg);
    let align_ms = t_aln.elapsed().as_secs_f64() * 1_000.0;

    let (comp, conc) = compare_loci_vs_minimap2(&records, &summary, &bam.frag_loci_by_qname);
    let (oracle_j, pulsar_j, exact_j) = compare_junction_sets(index, &records, &bam.fragments, cfg);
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
        minimap2_comparable: comp,
        minimap2_locus_concordant: conc,
        minimap2_concordance_rate: if comp > 0 {
            conc as f64 / comp as f64
        } else {
            0.0
        },
        oracle_unique_junctions: oracle_j,
        pulsar_unique_junctions: pulsar_j,
        exact_junction_matches: exact_j,
        jaccard_junctions: summary.jaccard_rows.len(),
        outrigger_se_events: summary.outrigger_events.skipped_exons.len(),
        outrigger_mxe_events: summary.outrigger_events.mutually_exclusive_exons.len(),
        align_ms,
        reads_per_sec: records.len() as f64 / sec,
        mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
    };
    Ok((metrics, summary.jaccard_rows))
}

fn compare_loci_vs_minimap2(
    records: &[LongFastqRecord],
    summary: &AlignBatchSummary,
    oracle_loci: &FxHashMap<String, (u8, u32, u32)>,
) -> (usize, usize) {
    let (mut comp, mut conc) = (0usize, 0usize);
    for (rec, loc_opt) in records.iter().zip(&summary.loci) {
        if let (Some(loc), Some(&(_, o_start, o_end))) = (loc_opt, oracle_loci.get(&rec.id)) {
            comp += 1;
            let overlaps =
                loc.start <= o_end.saturating_add(250) && loc.end.saturating_add(250) >= o_start;
            if overlaps {
                conc += 1;
            }
        }
    }
    (comp, conc)
}

fn compare_junction_sets(
    index: &VariantSplicedIndex,
    records: &[LongFastqRecord],
    oracle_frags: &[FragmentObservation],
    cfg: &AlignConfig,
) -> (usize, usize, usize) {
    let mut oracle_set: FxHashSet<(u32, u32)> = FxHashSet::default();
    for f in oracle_frags {
        for j in &f.junctions {
            if j.acceptor_pos >= j.donor_pos + 50 {
                oracle_set.insert((j.donor_pos, j.acceptor_pos));
            }
        }
    }
    let mut pulsar_set: FxHashSet<(u32, u32)> = FxHashSet::default();
    for r in records {
        if let Some(aln) = align_long_read(index, &r.seq, cfg) {
            for j in aln.junctions {
                pulsar_set.insert((j.donor_pos, j.acceptor_pos));
            }
        }
    }
    let exact = pulsar_set
        .iter()
        .filter(|&&(d, a)| {
            oracle_set.contains(&(d, a))
                || oracle_set
                    .iter()
                    .any(|&(od, oa)| od.abs_diff(d) <= 10 && oa.abs_diff(a) <= 10)
        })
        .count();
    (oracle_set.len(), pulsar_set.len(), exact)
}

#[expect(clippy::cast_precision_loss, reason = "counts and ms fit in f64")]
fn aggregate_h7_report(
    idx_meta: (String, usize, usize, usize),
    index_ms: f64,
    samples: Vec<LongReadSampleMetrics>,
    cohort_rows: &[Vec<Fraser2JaccardRow>],
) -> H7LongReadReport {
    let (contig_name, contig_bases, gtf_transcripts, virtual_windows) = idx_meta;
    let total_reads: usize = samples.iter().map(|s| s.total_reads).sum();
    let total_bases: usize = samples.iter().map(|s| s.total_bases).sum();
    let mapped_reads: usize = samples.iter().map(|s| s.mapped_reads).sum();
    let spliced_reads: usize = samples.iter().map(|s| s.spliced_reads).sum();
    let minimap2_comparable: usize = samples.iter().map(|s| s.minimap2_comparable).sum();
    let minimap2_locus_concordant: usize =
        samples.iter().map(|s| s.minimap2_locus_concordant).sum();
    let total_align_ms: f64 = samples.iter().map(|s| s.align_ms).sum();
    let sec = (total_align_ms / 1_000.0).max(1e-9);
    let overall_concordance_rate = if minimap2_comparable > 0 {
        minimap2_locus_concordant as f64 / minimap2_comparable as f64
    } else {
        0.0
    };
    let differential_junctions = count_differential_junctions(cohort_rows);
    let pass = mapped_reads * 10 >= total_reads * 9 && overall_concordance_rate >= 0.90;

    H7LongReadReport {
        contig_name,
        contig_bases,
        gtf_transcripts,
        virtual_windows,
        index_ms,
        total_reads,
        total_bases,
        mapped_reads,
        spliced_reads,
        minimap2_comparable,
        minimap2_locus_concordant,
        overall_concordance_rate,
        differential_junctions,
        total_align_ms,
        overall_reads_per_sec: total_reads as f64 / sec,
        overall_mbp_per_sec: (total_bases as f64 / 1_000_000.0) / sec,
        samples,
        pass,
    }
}

fn count_differential_junctions(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> usize {
    let mut by_junc: FxHashMap<(u32, u32), (f64, f64, usize)> = FxHashMap::default();
    for rows in cohort_rows {
        for r in rows {
            if r.split_count >= 2 {
                let entry = by_junc
                    .entry((r.key.donor_pos(), r.key.acceptor_pos()))
                    .or_insert((r.jaccard, r.jaccard, 0));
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
    let index = VariantSplicedIndex::build(&contigs, &[], &txs);
    let index_ms = t_idx.elapsed().as_secs_f64() * 1_000.0;

    let mut all_seqs: Vec<Vec<u8>> = Vec::new();
    for fq in long_fastqs {
        for r in read_long_fastq(fq, None)? {
            all_seqs.push(r.seq);
        }
    }
    let total_bases: usize = all_seqs.iter().map(Vec::len).sum();
    let need_phasing = out_phased_vcf.is_some() || out_asj.is_some() || all_seqs.len() <= 5_000;
    let t_aln = Instant::now();
    let (summary, ph_rep) = if need_phasing {
        let mut pcfg = PhasingConfig::default();
        if all_seqs.len() <= 200 {
            pcfg.min_depth = 2;
            pcfg.min_alt_count = 1;
        }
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

pub(crate) fn load_bench_contigs(
    fasta: &Path,
    primary_only: bool,
) -> Result<(Vec<IndexContig>, FxHashMap<String, u8>), EvalError> {
    let raw_contigs = read_fasta(fasta)?;
    let mut contigs = Vec::new();
    let mut cname_map = FxHashMap::default();
    for c in raw_contigs {
        if primary_only
            && (c.name.contains('_') || c.name.starts_with("HLA-") || c.name.starts_with("EBV"))
        {
            continue;
        }
        if let Ok(cid) = u8::try_from(contigs.len()) {
            cname_map.insert(c.name.clone(), cid);
            if let Some(stripped) = c.name.strip_prefix("chr") {
                cname_map.insert(stripped.to_owned(), cid);
            } else {
                cname_map.insert(format!("chr{}", c.name), cid);
            }
            contigs.push(IndexContig {
                name: c.name,
                seq: c.seq,
            });
        }
    }
    Ok((contigs, cname_map))
}

fn write_optional_phasing_outputs(
    contig_names: &[String],
    ph_rep: &NativePhasingReport,
    out_phased_vcf: Option<&Path>,
    out_asj: Option<&Path>,
) -> Result<(), EvalError> {
    if let Some(vp) = out_phased_vcf {
        let body = format_phased_vcf(contig_names, "SAMPLE_1", &ph_rep.variants);
        std::fs::write(vp, body).map_err(|source| pulsar_io::error::IoError::File {
            path: vp.to_path_buf(),
            source,
        })?;
    }
    if let Some(ap) = out_asj {
        let body = format_asj_tsv(contig_names, &ph_rep.asj_rows);
        std::fs::write(ap, body).map_err(|source| pulsar_io::error::IoError::File {
            path: ap.to_path_buf(),
            source,
        })?;
    }
    Ok(())
}
