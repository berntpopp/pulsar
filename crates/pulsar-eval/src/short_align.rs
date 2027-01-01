//! The short-read `align` pipeline: index, stream the FASTQs, write every output, report.

mod outputs;
mod stream;
mod writers;

use std::path::PathBuf;
use std::time::Instant;

use pulsar_core::aligner::{AlignBatchSummary, AlignConfig, VariantSplicedIndex};
use pulsar_core::quant::{GeneQuantIndex, format_gene_quant_tsv_with_options};
use pulsar_core::short_vcf::ShortVcfConfig;
use pulsar_io::ga4gh::Fraser2SpliceRecord;
use serde::{Deserialize, Serialize};

use self::outputs::{
    build_splicing_records_and_save_index, warn_assumed_ase_rho, write_monorail_coverage_and_qc,
    write_text_file,
};
pub(crate) use self::stream::fastq_inputs;
use self::stream::{reject_non_regular_two_pass_inputs, stream_align_and_write_outputs};
pub use self::writers::{OutputDigests, WrittenDigest};
use crate::fusion_annot::FusionAnnot;
use crate::load_or_build_spliced_index_with_vcf_sample;
use crate::packed_limit::check_first_reads;
use crate::real_data::{EvalError, frags_per_sec};
use crate::sr_fusion::SrFusionEvidence;

/// Input specification for [`run_custom_genome_benchmark`].
#[derive(Debug, Clone, Default)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent on/off CLI switches"
)]
pub struct CustomGenomeBenchSpec {
    pub fasta: PathBuf,
    pub gtf: Option<PathBuf>,
    pub vcf: Option<PathBuf>,
    pub vcf_sample: Option<String>,
    pub prebuilt_pidx: Option<PathBuf>,
    pub fastq_pairs: Vec<(PathBuf, PathBuf)>,
    pub fastq_singles: Vec<PathBuf>,
    pub primary_only: bool,
    pub low_mem: bool,
    pub align_cfg: AlignConfig,
    pub rg_line: Option<String>,
    pub pg_line: Option<String>,
    pub out_sam: Option<PathBuf>,
    pub out_bam: Option<PathBuf>,
    pub write_bai: bool,
    pub out_cram: Option<PathBuf>,
    pub out_fraser: Option<PathBuf>,
    pub out_sj: Option<PathBuf>,
    pub out_counts: Option<PathBuf>,
    /// Gene counts in the format of STAR's `ReadsPerGene.out.tab`.
    pub out_star_counts: Option<PathBuf>,
    /// Summary in the format of STAR's `Log.final.out`.
    pub out_star_log: Option<PathBuf>,
    /// `MAPQ` of uniquely mapped reads in SAM and BAM (`--mapq-unique`).
    pub mapq_unique: Option<u8>,
    /// Emit zero-count genes in `--out-counts` (`--include-zero-genes`, opt-in).
    pub include_zero_genes: bool,
    pub out_bedgraph: Option<PathBuf>,
    pub out_exon_counts: Option<PathBuf>,
    pub out_ir: Option<PathBuf>,
    pub out_dog: Option<PathBuf>,
    pub out_qc: Option<PathBuf>,
    pub out_vcf: Option<PathBuf>,
    pub save_index: Option<PathBuf>,
    /// Two-pass: align every read once to learn novel junctions, then align again with that table fixed.
    pub two_pass: bool,
    /// Learn a canonical novel junction from one fragment (`JunctionLearner::new`); off by default.
    pub learn_single_fragment: bool,
    /// Collect short-read fusion evidence into [`CustomGenomeBenchReport::sr_fusions`] (#364).
    pub fusions: bool,
    /// Explicit scratch directory for unlinked sort spill files (`--tmp-dir`).
    pub tmp_dir: Option<PathBuf>,
    /// Provenance of the outputs about to be replaced: emptied before the first one is published.
    pub old_provenance: Option<PathBuf>,
}

/// Output metrics from [`run_custom_genome_benchmark`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CustomGenomeBenchReport {
    pub contigs_indexed: usize,
    pub total_bases: usize,
    pub gtf_transcripts: usize,
    pub vcf_snps: usize,
    pub virtual_windows: usize,
    pub total_seeds: usize,
    pub primary_buckets: usize,
    pub hash_records: usize,
    pub index_build_ms: f64,
    pub index_mbp_per_sec: f64,
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub vcf_alt_phased_fragments: usize,
    pub ase_informative_sites: usize,
    pub fraser_junctions: usize,
    pub expressed_genes: usize,
    pub align_ms: f64,
    pub fragments_per_sec: f64,
    #[serde(skip)]
    pub out_digests: OutputDigests,
    /// Split-read and discordant-pair fusion evidence, set when [`CustomGenomeBenchSpec::fusions`].
    #[serde(skip)]
    pub sr_fusions: Option<SrFusionEvidence>,
}

fn build_bench_report(
    index: &VariantSplicedIndex,
    (gtf_transcripts, vcf_snps, expressed_genes): (usize, usize, usize),
    (index_build_ms, align_ms): (f64, f64),
    summary: &AlignBatchSummary,
) -> CustomGenomeBenchReport {
    let total_bases: usize = index.chroms.iter().map(|c| c.ref_seq.len()).sum();
    let ase_informative_sites = summary
        .jaccard_rows
        .iter()
        .filter(|r| r.h1_alt_count + r.h2_ref_count > 0)
        .count();
    #[expect(clippy::cast_precision_loss, reason = "bases fit in f64")]
    let index_mbp_per_sec = if index_build_ms > 0.0 {
        (total_bases as f64) / (index_build_ms * 1_000.0)
    } else {
        0.0
    };
    CustomGenomeBenchReport {
        contigs_indexed: index.chroms.len(),
        total_bases,
        gtf_transcripts,
        vcf_snps,
        virtual_windows: index.virtual_windows.len(),
        total_seeds: index.total_seeds,
        primary_buckets: index.hash_index.num_buckets(),
        hash_records: index.hash_index.records.len(),
        index_build_ms,
        index_mbp_per_sec,
        total_fragments: summary.total_fragments,
        mapped_fragments: summary.mapped_fragments,
        spliced_fragments: summary.spliced_fragments,
        vcf_alt_phased_fragments: summary.vcf_alt_phased_fragments,
        ase_informative_sites,
        fraser_junctions: crate::real_data::split_junctions(&summary.jaccard_rows),
        expressed_genes,
        align_ms,
        fragments_per_sec: frags_per_sec(summary.total_fragments, align_ms),
        out_digests: OutputDigests::default(),
        sr_fusions: None,
    }
}

/// Benchmark indexing and paired-end alignment on an arbitrary FASTA (+ optional GTF, VCF, FASTQs).
///
/// # Errors
/// Returns [`EvalError`] if any input path cannot be read or parsed, or if any read is too long
/// for a requested packed-read output (aborting before any output is published).
pub fn run_custom_genome_benchmark(
    spec: &CustomGenomeBenchSpec,
) -> Result<(CustomGenomeBenchReport, Vec<Fraser2SpliceRecord>), EvalError> {
    run_custom_genome_benchmark_with_vcf_config(spec, &ShortVcfConfig::default())
}

/// [`run_custom_genome_benchmark`] using `vcf_cfg` for inline short-read VCF genotyping.
///
/// # Errors
/// Returns [`EvalError`] on any input/output failure or unsupported read length.
pub fn run_custom_genome_benchmark_with_vcf_config(
    spec: &CustomGenomeBenchSpec,
    vcf_cfg: &ShortVcfConfig,
) -> Result<(CustomGenomeBenchReport, Vec<Fraser2SpliceRecord>), EvalError> {
    if spec.two_pass {
        reject_non_regular_two_pass_inputs(spec)?;
    }
    check_first_reads(spec)?;
    let mut loaded = load_or_build_spliced_index_with_vcf_sample(
        &spec.fasta,
        spec.gtf.as_deref(),
        spec.vcf.as_deref().map(|p| (p, spec.vcf_sample.as_deref())),
        spec.prebuilt_pidx.as_deref(),
        (spec.primary_only, spec.low_mem, false),
    )?;
    let quant = GeneQuantIndex::build(loaded.index.chroms.len(), &loaded.q_txs);
    let gtf_transcripts = loaded.txs.len();
    loaded.txs = Vec::new();
    let t1 = Instant::now();
    let ((summary, q_recs), accs, digests, sr_fusions) =
        stream_align_and_write_outputs(spec, (&mut loaded.index, &loaded.snps), quant, vcf_cfg)?;
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let gf_records = build_splicing_records_and_save_index(spec, &loaded, &summary)?;
    let expressed = q_recs.iter().filter(|r| r.raw_fragments > 0).count();
    if let Some(cnt_p) = &spec.out_counts {
        let chr_names: Vec<String> = loaded.index.chroms.iter().map(|c| c.name.clone()).collect();
        write_text_file(
            cnt_p,
            &format_gene_quant_tsv_with_options(&q_recs, &chr_names, spec.include_zero_genes, None),
        )?;
        warn_assumed_ase_rho(&q_recs);
    }
    write_monorail_coverage_and_qc(spec, &loaded.index, &loaded.q_txs, accs)?;
    let mut report = build_bench_report(
        &loaded.index,
        (gtf_transcripts, loaded.snps.len(), expressed),
        (loaded.build_ms, align_ms),
        &summary,
    );
    report.out_digests = digests;
    report.sr_fusions = sr_fusions.map(|mut f| {
        f.annot = FusionAnnot::new(loaded.index.chroms.len(), &loaded.q_txs);
        f
    });
    Ok((report, gf_records))
}
