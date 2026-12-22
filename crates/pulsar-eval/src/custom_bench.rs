//! Custom whole-genome benchmark runner, callable RNA-seq BED interval builder,
//! and `H9` cohort Markdown report formatter.
// loc-allow: custom genome benchmark runner, Monorail coverage/QC writers, and H9 markdown formatter

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexSnp, MateAlignment, PairedStreamState,
    VariantSplicedIndex, align_pair_mates, align_tiled_short_read,
};
use pulsar_core::coverage::{
    CoverageAccumulator, build_disjoint_exons, format_disjoint_exon_tsv, format_region_coverage_tsv,
};
use pulsar_core::junction_learn::JunctionLearner;
use pulsar_core::qc::{FragmentReads, QcAccumulator};
use pulsar_core::quant::{GeneQuantIndex, GeneQuantRecord, QuantTranscript, format_gene_quant_tsv};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{
    GenotypeCall, ShortReadVcfAccumulator, ShortVcfConfig, ShortVcfRecord,
    append_short_read_vcf_rows, short_read_vcf_header,
};
use pulsar_core::splicing::{AlignedSpan, Fraser2CohortOutlier};
use pulsar_io::bam_sort::{DEFAULT_SPILL_PAIRS, SortingBamWriter};
use pulsar_io::cram::write_paired_cram_file_with_rg_and_cl;
use pulsar_io::error::IoError;
use pulsar_io::ga4gh::{
    Fraser2SpliceRecord, append_paired_sam_records_with_rg, build_fraser2_records, extract_rg_id,
    extract_rg_sample, format_fraser2_tsv,
};
use pulsar_io::partial_file::PartialFile;
use pulsar_io::retry_io::RetryIo;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::cohort_screen::{INTRON_JACCARD_SCREEN_LABEL, intron_jaccard_denom};
use crate::fusion_annot::FusionAnnot;
use crate::h9_cohort::{H9LargeCohortReport, PeWholeGenomeSample};
use crate::real_data::{EvalError, frags_per_sec};
use crate::sr_fusion::SrFusionEvidence;
use crate::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
    load_or_build_spliced_index_with_vcf_sample, open_sam_writer,
};

/// Maximum paired-end fragments buffered in RAM for PCRM/CRAM output (`#228`, `#296`). BAM output
/// is an external merge sort whose memory is bounded by [`DEFAULT_SPILL_PAIRS`].
pub const MAX_IN_MEMORY_BAM_PAIRS: usize = 25_000_000;

/// Callable RNA-seq BED regions intersected with GIAB high-confidence intervals (`#6`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallableRnaBed {
    pub dp4_intervals: Vec<(u8, u32, u32)>,
    pub dp10_intervals: Vec<(u8, u32, u32)>,
    pub dp4_bases: usize,
    pub dp10_bases: usize,
}

fn coalesce_intervals(mut ivs: Vec<(u8, u32, u32)>) -> Vec<(u8, u32, u32)> {
    ivs.retain(|&(_, s, e)| s < e);
    ivs.sort_unstable();
    let mut out: Vec<(u8, u32, u32)> = Vec::with_capacity(ivs.len());
    for (c, s, e) in ivs {
        if let Some(last) = out.last_mut()
            && last.0 == c
            && s <= last.2
        {
            last.2 = last.2.max(e);
        } else {
            out.push((c, s, e));
        }
    }
    out
}

fn intersect_interval_sets(
    left: &[(u8, u32, u32)],
    right: &[(u8, u32, u32)],
) -> Vec<(u8, u32, u32)> {
    let (mut idx_a, mut idx_b, mut out) = (0usize, 0usize, Vec::new());
    while idx_a < left.len() && idx_b < right.len() {
        let ((ca, sa, ea), (cb, sb, eb)) = (left[idx_a], right[idx_b]);
        if ca < cb || (ca == cb && ea <= sb) {
            idx_a += 1;
        } else if cb < ca || (ca == cb && eb <= sa) {
            idx_b += 1;
        } else {
            let start = sa.max(sb);
            let end = ea.min(eb);
            if start < end {
                out.push((ca, start, end));
            }
            if ea < eb {
                idx_a += 1;
            } else {
                idx_b += 1;
            }
        }
    }
    coalesce_intervals(out)
}

fn intervals_at_min_dp(rna_spans: &[(u8, u32, u32)], min_dp: u32) -> Vec<(u8, u32, u32)> {
    let mut deltas: BTreeMap<(u8, u32), i32> = BTreeMap::new();
    for &(cid, s, e) in rna_spans {
        if s < e {
            *deltas.entry((cid, s)).or_insert(0) += 1;
            *deltas.entry((cid, e)).or_insert(0) -= 1;
        }
    }
    let mut raw = Vec::new();
    let (mut cur_cid, mut prev_pos, mut dp) = (u8::MAX, 0u32, 0i32);
    let min_dp_i = i32::try_from(min_dp).unwrap_or(i32::MAX);
    for ((cid, pos), d) in deltas {
        if cid != cur_cid {
            cur_cid = cid;
            prev_pos = pos;
            dp = d;
            continue;
        }
        if dp >= min_dp_i && pos > prev_pos {
            raw.push((cid, prev_pos, pos));
        }
        prev_pos = pos;
        dp += d;
    }
    coalesce_intervals(raw)
}

/// Build callable RNA-seq BED intervals (`GIAB_highconf.bed ∩ (RNA_DP >= min_dp)`) for `DP >= 4` and `DP >= 10` (`#6`).
#[must_use]
pub fn build_callable_rna_bed(
    giab_highconf_bed: &[(u8, u32, u32)],
    rna_aligned_spans: &[(u8, u32, u32)],
) -> CallableRnaBed {
    let hc = coalesce_intervals(giab_highconf_bed.to_vec());
    let dp4_raw = intervals_at_min_dp(rna_aligned_spans, 4);
    let dp10_raw = intervals_at_min_dp(rna_aligned_spans, 10);
    let dp4_intervals = intersect_interval_sets(&hc, &dp4_raw);
    let dp10_intervals = intersect_interval_sets(&hc, &dp10_raw);
    let dp4_bases = dp4_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    let dp10_bases = dp10_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    CallableRnaBed {
        dp4_intervals,
        dp10_intervals,
        dp4_bases,
        dp10_bases,
    }
}

/// Convert aligned spans on a single chromosome into `(chrom_id, start, end)` tuples for [`build_callable_rna_bed`].
#[must_use]
pub fn spans_to_bed_tuples(chrom_id: u8, spans: &[AlignedSpan]) -> Vec<(u8, u32, u32)> {
    spans
        .iter()
        .filter(|s| s.end > s.start)
        .map(|s| (chrom_id, s.start, s.end))
        .collect()
}

/// Parse 3-column BED text (`chrom\tstart\tend`) into `(chrom_id, start_0b, end_0b)` intervals.
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn parse_bed_intervals(
    bed_text: &str,
    cname_map: &FxHashMap<String, u8>,
) -> Vec<(u8, u32, u32)> {
    let mut out = Vec::new();
    for line in bed_text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let (Some(chr), Some(st_s), Some(en_s)) = (cols.next(), cols.next(), cols.next()) else {
            continue;
        };
        if let (Some(&cid), Ok(st), Ok(en)) =
            (cname_map.get(chr), st_s.parse::<u32>(), en_s.parse::<u32>())
            && st < en
        {
            out.push((cid, st, en));
        }
    }
    coalesce_intervals(out)
}

/// Format `(chrom_id, start_0b, end_0b)` intervals as standard 3-column BED text.
#[must_use]
pub fn format_callable_bed(intervals: &[(u8, u32, u32)], contig_names: &[String]) -> String {
    let mut out = String::new();
    for &(cid, s, e) in intervals {
        if let Some(name) = contig_names.get(cid as usize) {
            out.push_str(name);
            out.push('\t');
            out.push_str(&s.to_string());
            out.push('\t');
            out.push_str(&e.to_string());
            out.push('\n');
        }
    }
    out
}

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
    pub out_cram: Option<PathBuf>,
    pub out_fraser: Option<PathBuf>,
    pub out_counts: Option<PathBuf>,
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
    /// SHA-256 (hex) and size of `--out-bam`, hashed while it was written (for provenance).
    #[serde(skip)]
    pub out_bam_sha256: Option<(String, u64)>,
    /// Split-read and discordant-pair fusion evidence, set when [`CustomGenomeBenchSpec::fusions`].
    #[serde(skip)]
    pub sr_fusions: Option<SrFusionEvidence>,
}

fn io_file_err(path: &Path, source: std::io::Error) -> EvalError {
    EvalError::Io(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

fn write_text_file(path: &Path, text: &str) -> Result<(), EvalError> {
    pulsar_io::partial_file::write_output(path, text).map_err(|s| io_file_err(path, s))
}

/// [`write_text_file`] for a text produced in pieces: `body` hands them to its argument.
fn stream_text_file(
    path: &Path,
    body: impl FnOnce(&mut dyn FnMut(&str) -> Result<(), EvalError>) -> Result<(), EvalError>,
) -> Result<(), EvalError> {
    let err = |s| io_file_err(path, s);
    let partial = PartialFile::for_output(path);
    let file = File::create(partial.as_ref().map_or(path, PartialFile::path)).map_err(err)?;
    let mut w = BufWriter::with_capacity(1 << 20, RetryIo::new(file));
    body(&mut |text| w.write_all(text.as_bytes()).map_err(err))?;
    w.flush().map_err(err)?;
    drop(w);
    partial.map_or(Ok(()), |p| p.commit().map_err(err))
}

fn write_chunk_to_sam<W: Write>(
    sam_writer: Option<(&Path, &mut W)>,
    sam_buf: &mut String,
    chunk: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    (chr_names, rg_id): (&[&str], Option<&str>),
) -> Result<(), EvalError> {
    let Some((sam_p, w)) = sam_writer else {
        return Ok(());
    };
    sam_buf.clear();
    for (p, (m1, m2)) in chunk.iter().zip(mates) {
        append_paired_sam_records_with_rg(sam_buf, p, (m1.as_ref(), m2.as_ref()), chr_names, rg_id);
    }
    w.write_all(sam_buf.as_bytes())
        .map_err(|s| io_file_err(sam_p, s))
}

/// The PCRM/CRAM pair buffer and the sorting BAM writer.
type BamBatchState = (
    Vec<FastqPair>,
    Vec<(Option<MateAlignment>, Option<MateAlignment>)>,
    Option<SortingBamWriter>,
);

fn open_bam_outputs(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
) -> Result<BamBatchState, EvalError> {
    let rg_and_cl = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
    let bam = spec
        .out_bam
        .as_deref()
        .map(|p| SortingBamWriter::create(p, &index.chroms, rg_and_cl, DEFAULT_SPILL_PAIRS))
        .transpose()?;
    Ok((Vec::new(), Vec::new(), bam))
}

fn append_to_bam_batch(
    spec: &CustomGenomeBenchSpec,
    chunk: &mut Vec<FastqPair>,
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    state: &mut BamBatchState,
) -> Result<(), EvalError> {
    if let Some(cram_p) = &spec.out_cram {
        // ponytail: PCRM/CRAM is written from one in-memory batch (<= 25M pairs); give it BAM's external sort if larger CRAMs are needed.
        if state.2.is_some() {
            state.0.extend_from_slice(chunk);
        } else {
            state.0.append(chunk); // move, not clone: the chunk is not used after this
        }
        state.1.extend_from_slice(mates);
        if state.0.len() > MAX_IN_MEMORY_BAM_PAIRS {
            return Err(EvalError::Io(IoError::Parse {
                path: cram_p.clone(),
                detail: "PCRM/CRAM output requires <= 25M read pairs; use --out-bam or --out-sam for streaming multi-batch datasets"
                    .to_owned(),
            }));
        }
    }
    if let (Some(bam_p), Some(w)) = (&spec.out_bam, &mut state.2) {
        w.push(chunk, mates).map_err(|s| io_file_err(bam_p, s))?;
    }
    Ok(())
}

fn finish_bam_outputs(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    state: BamBatchState,
) -> Result<Option<(String, u64)>, EvalError> {
    let (pairs, mates, bam) = state;
    if let Some(cram_p) = &spec.out_cram {
        let rg_and_cl = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
        write_paired_cram_file_with_rg_and_cl(
            cram_p,
            &index.chroms,
            &pairs,
            &mates,
            Some(rg_and_cl),
        )?;
    }
    let bam_sha = match (&spec.out_bam, bam) {
        (Some(bam_p), Some(w)) => Some(w.finish().map_err(|s| io_file_err(bam_p, s))?),
        _ => None,
    };
    // Freeing up to 25M buffered CRAM pairs (3 heap blocks each) takes seconds; do it off the
    // critical path. If no thread can be spawned the closure is dropped, freeing them here.
    if !pairs.is_empty() {
        let _ = std::thread::Builder::new().spawn(move || drop((pairs, mates)));
    }
    Ok(bam_sha)
}

type StreamAccumulators = (
    Option<CoverageAccumulator>,
    Option<QcAccumulator>,
    Option<ShortReadVcfAccumulator>,
);

/// [`StreamAccumulators`] after the VCF is written.
type FinishedAccumulators = (Option<CoverageAccumulator>, Option<QcAccumulator>);

type StreamOut = (
    (AlignBatchSummary, Vec<GeneQuantRecord>),
    FinishedAccumulators,
    Option<(String, u64)>,
    Option<SrFusionEvidence>,
);

/// `align.ase_from_calls` (`#370`) applies only without `--vcf` het sites.
fn ase_from_calls(spec: &CustomGenomeBenchSpec, snps: &[IndexSnp]) -> bool {
    spec.align_cfg.ase_from_calls && snps.is_empty()
}

fn init_stream_accumulators(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    snps: &[IndexSnp],
) -> StreamAccumulators {
    let need_cov = spec.out_bedgraph.is_some()
        || spec.out_exon_counts.is_some()
        || spec.out_ir.is_some()
        || spec.out_dog.is_some()
        || spec.out_qc.is_some();
    let cov_acc = need_cov.then(|| CoverageAccumulator::new(index.chroms.len()));
    let qc_acc = spec
        .out_qc
        .is_some()
        .then(|| QcAccumulator::new(index.chroms.len()));
    let vcf_acc = (spec.out_vcf.is_some() || ase_from_calls(spec, snps))
        .then(|| ShortReadVcfAccumulator::from_target_snps(&index.chroms, snps));
    (cov_acc, qc_acc, vcf_acc)
}

/// The reads of `p` for QC and ASE.
fn fragment_reads(p: &FastqPair) -> FragmentReads<'_> {
    let long = p.long_seqs.as_deref();
    let (s1, s2) = (long.map(|l| &l.0[..]), long.map(|l| &l.1[..]));
    (
        (p.r1, &p.q1, s1),
        (p.r2, &p.q2, s2.filter(|s| !s.is_empty())),
    )
}

/// Record one chunk into the coverage/QC accumulators and return its VCF shards (observed with
/// `vcf`'s config) for the caller to merge in chunk order; VCF, coverage and QC run in parallel.
fn record_stream_chunk(
    (cov, qc): (&mut Option<CoverageAccumulator>, &mut Option<QcAccumulator>),
    vcf: Option<&ShortReadVcfAccumulator>,
    index: &VariantSplicedIndex,
    chunk: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Vec<ShortReadVcfAccumulator> {
    let observe_vcf = || {
        vcf.map_or_else(Vec::new, |v| {
            v.observe_shards(&index.chroms, chunk.len().min(mates.len()), |i| {
                let (p, (m1, m2)) = (&chunk[i], &mates[i]);
                ((m1.as_ref(), m2.as_ref()), (&p.r1, &p.r2), (&p.q1, &p.q2))
            })
        })
    };
    let record_cov_qc = || {
        if let Some(c) = cov {
            c.record_mates(mates);
        }
        if let Some(q) = qc {
            q.record_chunk(&index.chroms, chunk.len(), mates, |i| {
                fragment_reads(&chunk[i])
            });
        }
    };
    rayon::join(observe_vcf, record_cov_qc).0
}

/// Merge pending VCF shards into `vcf`, in order.
fn merge_vcf_shards(
    vcf: &mut Option<ShortReadVcfAccumulator>,
    shards: &mut Vec<ShortReadVcfAccumulator>,
) {
    if let Some(v) = vcf {
        shards.drain(..).for_each(|s| v.merge(s));
    }
}

type MatePair = (Option<MateAlignment>, Option<MateAlignment>);

/// Align one FASTQ chunk: all-packed chunks take the fused paired-end fast path; chunks holding a
/// `> 192 bp` mate tile those mates via [`align_tiled_short_read`].
fn align_stream_chunk(
    index: &VariantSplicedIndex,
    chunk: &[FastqPair],
    cfg: &AlignConfig,
    (pairs_2bit, mates): (
        &mut Vec<(PackedRead2Bit, PackedRead2Bit)>,
        &mut Vec<MatePair>,
    ),
) {
    let align = |p: &FastqPair| -> MatePair {
        let Some((s1, s2)) = p.long_seqs.as_deref() else {
            return align_pair_mates(index, &p.r1, &p.r2, cfg);
        };
        // ponytail: over-length mates are tiled and aligned independently (no mate rescue/re-anchoring); add pair-aware tiling if PE250 discordance matters
        let m2 = (!p.r2.is_unpaired()).then(|| align_tiled_short_read(index, s2, &p.q2, cfg));
        (align_tiled_short_read(index, s1, &p.q1, cfg), m2.flatten())
    };
    if chunk.iter().all(|p| p.long_seqs.is_none()) {
        pairs_2bit.clear();
        pairs_2bit.extend(chunk.iter().map(|p| (p.r1, p.r2)));
        PairedStreamState::align_chunk(index, pairs_2bit, cfg, mates);
    } else {
        chunk.par_iter().map(align).collect_into_vec(mates);
    }
}

/// Feed every FASTQ chunk of `spec` (pairs, then singles) to `on_chunk` in input order; `on_chunk`
/// may move the pairs out of the chunk (the in-memory BAM buffer does).
fn for_each_spec_chunk(
    spec: &CustomGenomeBenchSpec,
    on_chunk: &mut impl FnMut(&mut Vec<FastqPair>) -> Result<(), EvalError>,
) -> Result<(), EvalError> {
    for (r1_p, r2_p) in &spec.fastq_pairs {
        for_each_paired_fastq_chunk_with_ids(r1_p, r2_p, 16_384, &mut *on_chunk)?;
    }
    for se_p in &spec.fastq_singles {
        for_each_single_fastq_chunk_with_ids(se_p, 16_384, &mut *on_chunk)?;
    }
    Ok(())
}

fn fastq_inputs(spec: &CustomGenomeBenchSpec) -> impl Iterator<Item = &PathBuf> {
    let pairs = spec.fastq_pairs.iter().flat_map(|(r1, r2)| [r1, r2]);
    pairs.chain(&spec.fastq_singles)
}

/// Pass 2 must stream exactly the fragments pass 1 learned from (inputs changed mid-run otherwise).
fn check_two_pass_counts(
    spec: &CustomGenomeBenchSpec,
    pass1: Option<usize>,
    pass2: usize,
) -> Result<(), EvalError> {
    match pass1 {
        Some(n1) if n1 != pass2 => Err(EvalError::Io(IoError::Parse {
            path: fastq_inputs(spec).next().cloned().unwrap_or_default(),
            detail: format!("--two-pass: pass 1 read {n1} fragments but pass 2 read {pass2}"),
        })),
        _ => Ok(()),
    }
}

/// Two-pass streams every FASTQ twice: a pipe, FIFO or `<(..)` (`/dev/fd/N`) would be drained by
/// pass 1 and leave pass 2 with 0 reads, so only regular files (plain or gzip) are accepted.
fn reject_non_regular_two_pass_inputs(spec: &CustomGenomeBenchSpec) -> Result<(), EvalError> {
    match fastq_inputs(spec).find(|p| std::fs::metadata(p).is_ok_and(|m| !m.is_file())) {
        Some(p) => Err(EvalError::Io(IoError::Parse {
            path: p.clone(),
            detail: "--two-pass reads each FASTQ twice and needs a regular file, not a pipe, FIFO \
                     or process substitution; write the reads to a file first"
                .to_owned(),
        })),
        None => Ok(()),
    }
}

/// Two-pass, pass 1: align every read (no outputs) only to learn novel junctions, so pass 2 starts
/// with the final table. Learning stays between chunks, so the table is thread-count independent.
/// Returns the number of fragments read, which pass 2 must match.
fn learn_junctions_first_pass(
    spec: &CustomGenomeBenchSpec,
    index: &mut VariantSplicedIndex,
    ase_calls: bool,
) -> Result<usize, EvalError> {
    let mut learner = JunctionLearner::new(spec.learn_single_fragment);
    let (mut pairs_2bit, mut mates) = (Vec::with_capacity(16_384), Vec::with_capacity(16_384));
    let mut n_frags = 0;
    for_each_spec_chunk(spec, &mut |chunk: &mut Vec<FastqPair>| {
        reject_long_reads_for_packed_outputs(spec, chunk, ase_calls)?;
        n_frags += chunk.len();
        let bufs = (&mut pairs_2bit, &mut mates);
        align_stream_chunk(index, chunk, &spec.align_cfg, bufs);
        learner.learn_chunk(&mut index.chroms, &mates);
        Ok(())
    })?;
    Ok(n_frags)
}

/// Fail fast with the limit and workaround when a `> 192 bp` mate meets a packed-read-only output.
fn reject_long_reads_for_packed_outputs(
    spec: &CustomGenomeBenchSpec,
    chunk: &[FastqPair],
    ase_calls: bool,
) -> Result<(), EvalError> {
    if chunk.iter().all(|p| p.long_seqs.is_none()) {
        return Ok(());
    }
    let outs = [(&spec.out_vcf, "--out-vcf"), (&spec.out_cram, "--out-cram")];
    if let Some((Some(path), flag)) = outs.into_iter().find(|(o, _)| o.is_some()) {
        return Err(EvalError::Io(IoError::Parse {
            path: path.clone(),
            detail: format!(
                "{flag} supports reads <= 192 bp only (packed short-read limit); drop {flag} \
                 (--out-sam/--out-bam/--out-counts/--out-fraser/--out-bedgraph/--out-qc support longer reads) \
                 or trim reads to <= 192 bp"
            ),
        }));
    }
    if ase_calls {
        let path = spec
            .out_counts
            .as_ref()
            .or_else(|| fastq_inputs(spec).next())
            .cloned()
            .unwrap_or_default();
        return Err(EvalError::Io(IoError::Parse {
            path,
            detail: "--ase-from-calls supports reads <= 192 bp only (packed short-read limit); \
                     drop --ase-from-calls, pass --vcf for pre-called SNPs, or trim reads to <= 192 bp"
                .to_owned(),
        }));
    }
    Ok(())
}

/// The SAM, BAM and PCRM/CRAM outputs, written chunk by chunk in input order.
struct ChunkWriters<'a> {
    sam: Option<(&'a Path, BufWriter<RetryIo<File>>)>,
    sam_buf: String,
    chr_names: Vec<String>,
    rg_id: Option<String>,
    bam: BamBatchState,
}

impl<'a> ChunkWriters<'a> {
    fn open(
        spec: &'a CustomGenomeBenchSpec,
        index: &VariantSplicedIndex,
    ) -> Result<Self, EvalError> {
        let (rg, pg) = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
        let sam = (spec.out_sam.as_deref())
            .map(|p| open_sam_writer(p, &index.chroms, rg, pg).map(|w| (p, w)))
            .transpose()?;
        Ok(Self {
            sam,
            sam_buf: String::with_capacity(65_536),
            chr_names: index.chroms.iter().map(|c| c.name.clone()).collect(),
            rg_id: rg.and_then(extract_rg_id),
            bam: open_bam_outputs(spec, index)?,
        })
    }

    fn write(
        &mut self,
        spec: &CustomGenomeBenchSpec,
        chunk: &mut Vec<FastqPair>,
        mates: &[MatePair],
    ) -> Result<(), EvalError> {
        let names: Vec<&str> = self.chr_names.iter().map(String::as_str).collect();
        let sam_target = self.sam.as_mut().map(|(p, w)| (*p, w));
        let names = (&names[..], self.rg_id.as_deref());
        write_chunk_to_sam(sam_target, &mut self.sam_buf, chunk, mates, names)?;
        append_to_bam_batch(spec, chunk, mates, &mut self.bam)
    }

    fn finish(
        self,
        spec: &CustomGenomeBenchSpec,
        index: &VariantSplicedIndex,
    ) -> Result<Option<(String, u64)>, EvalError> {
        if let Some((sam_p, mut w)) = self.sam {
            w.flush().map_err(|s| io_file_err(sam_p, s))?;
        }
        finish_bam_outputs(spec, index, self.bam)
    }
}

fn stream_align_and_write_outputs(
    spec: &CustomGenomeBenchSpec,
    index: &mut VariantSplicedIndex,
    snps: &[IndexSnp],
    quant: GeneQuantIndex,
) -> Result<StreamOut, EvalError> {
    let ase_calls = ase_from_calls(spec, snps);
    let mut writers = ChunkWriters::open(spec, index)?; // before pass 1: a bad -o fails fast
    let pass1_frags = spec
        .two_pass
        .then(|| learn_junctions_first_pass(spec, index, ase_calls))
        .transpose()?;
    let mut n_frags = 0;
    let mut learner = JunctionLearner::new(spec.learn_single_fragment);
    let (mut cov, mut qc, mut vcf) = init_stream_accumulators(spec, index, snps);
    // Shards are observed with an empty copy of the VCF config; chunk k-2's shards merge into
    // `vcf` while chunk k-1 is recorded and chunk k aligns (the merge needs no index).
    let vcf_empty = vcf
        .as_ref()
        .map(|v| ShortReadVcfAccumulator::with_config(v.config()));
    let mut vcf_pending = Vec::new();
    let mut stream = PairedStreamState::with_gene_quant(&spec.align_cfg, quant);
    let mut fusions = spec.fusions.then(|| SrFusionEvidence::new(index));
    let (mut pairs_2bit, mut mates) = (Vec::with_capacity(16_384), Vec::with_capacity(16_384));
    // Splice/gene/coverage/QC/VCF recording and SAM/BAM output of a chunk read only its pairs, its
    // mates and the reference and annotation, never the learned junctions, so chunk k-1 can be
    // recorded while chunk k aligns.
    let mut sink = |index: &VariantSplicedIndex, chunk: &mut Vec<FastqPair>, mates: &[MatePair]| {
        let ((), shards) = rayon::join(
            || stream.record_mates(index, mates, &spec.align_cfg, |i| fragment_reads(&chunk[i])),
            || record_stream_chunk((&mut cov, &mut qc), vcf_empty.as_ref(), index, chunk, mates),
        );
        if let Some(f) = fusions.as_mut() {
            f.record_chunk(index, chunk, mates, &spec.align_cfg);
        }
        writers.write(spec, chunk, mates).map(|()| shards)
    };
    let mut prev: (Vec<FastqPair>, Vec<MatePair>) = (Vec::new(), Vec::new());
    let mut on_chunk = |chunk: &mut Vec<FastqPair>| -> Result<(), EvalError> {
        reject_long_reads_for_packed_outputs(spec, chunk, ase_calls)?;
        n_frags += chunk.len();
        // Chunk k-1's outputs are written while chunk k aligns; each output still sees the chunks in order.
        let (idx, bufs) = (&*index, (&mut pairs_2bit, &mut mates));
        let (written, ((), ())) = rayon::join(
            || sink(idx, &mut prev.0, &prev.1),
            || {
                rayon::join(
                    || align_stream_chunk(idx, chunk, &spec.align_cfg, bufs),
                    || merge_vcf_shards(&mut vcf, &mut vcf_pending),
                )
            },
        );
        vcf_pending = written?;
        // Junctions learned here help later chunks only, so output is thread-count independent.
        // Two-pass keeps the pass-1 table fixed: re-counting the same fragments would double support.
        if !spec.two_pass {
            learner.learn_chunk(&mut index.chroms, &mates);
        }
        std::mem::swap(&mut prev.0, chunk); // the reader clears the returned (old) chunk
        std::mem::swap(&mut prev.1, &mut mates);
        Ok(())
    };
    for_each_spec_chunk(spec, &mut on_chunk)?;
    merge_vcf_shards(&mut vcf, &mut vcf_pending);
    vcf_pending = sink(index, &mut prev.0, &prev.1)?;
    merge_vcf_shards(&mut vcf, &mut vcf_pending);
    check_two_pass_counts(spec, pass1_frags, n_frags)?;
    let bam_sha = writers.finish(spec, index)?;
    let genotyped = match vcf {
        Some(v) => finish_vcf(spec, index, &v, ase_calls)?,
        None => Vec::new(),
    };
    let quant_out = stream.finish_with_gene_quant(index, &spec.align_cfg, &genotyped);
    Ok((quant_out, (cov, qc), bam_sha, fusions))
}

fn bench_sample_name(spec: &CustomGenomeBenchSpec) -> String {
    spec.rg_line
        .as_deref()
        .and_then(extract_rg_sample)
        .unwrap_or_else(|| "SAMPLE_1".to_owned())
}

/// Genotype `acc` and write `--out-vcf` chromosome by chromosome, so that a run never holds all
/// records or the whole text. Returns the records `--ase-from-calls` uses (none unless `keep`).
fn finish_vcf(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    acc: &ShortReadVcfAccumulator,
    keep: bool,
) -> Result<Vec<ShortVcfRecord>, EvalError> {
    let mut ase = Vec::new();
    let mut each_chrom = |write: &mut dyn FnMut(&[ShortVcfRecord]) -> Result<(), EvalError>| {
        acc.finish_chroms(&index.chroms, &ShortVcfConfig::default(), |recs| {
            write(&recs)?;
            let het =
                |r: &ShortVcfRecord| matches!(r.gt, GenotypeCall::Het | GenotypeCall::HetAlts);
            ase.extend(recs.into_iter().filter(|r| keep && het(r)));
            Ok(())
        })
    };
    let Some(vcf_p) = &spec.out_vcf else {
        each_chrom(&mut |_| Ok(()))?;
        return Ok(ase);
    };
    let contigs: Vec<(String, usize)> = (index.chroms.iter())
        .map(|c| (c.name.clone(), c.ref_seq.len()))
        .collect();
    stream_text_file(vcf_p, |w| {
        w(&short_read_vcf_header(&contigs, &bench_sample_name(spec)))?;
        each_chrom(&mut |recs| {
            // one bounded buffer per slice of rows, not per chromosome
            recs.chunks(16_384).try_for_each(|part| {
                let mut text = String::new();
                append_short_read_vcf_rows(&mut text, part, &contigs);
                w(&text)
            })
        })
    })?;
    Ok(ase)
}

fn write_monorail_coverage_and_qc(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    q_txs: &[QuantTranscript],
    (cov_acc, qc_acc): FinishedAccumulators,
) -> Result<(), EvalError> {
    let Some(mut c) = cov_acc else {
        return Ok(());
    };
    let chr_names: Vec<&str> = index.chroms.iter().map(|ch| ch.name.as_str()).collect();
    let need_disjoint = spec.out_exon_counts.is_some()
        || spec.out_ir.is_some()
        || spec.out_dog.is_some()
        || spec.out_qc.is_some();
    let disjoint = if need_disjoint {
        build_disjoint_exons(index.chroms.len(), q_txs)
    } else {
        Vec::new()
    };
    if let Some(bg_p) = &spec.out_bedgraph {
        stream_text_file(bg_p, |w| c.write_bedgraph(&chr_names, w))?;
    }
    let contig_lens: Vec<usize> = index.chroms.iter().map(|ch| ch.ref_seq.len()).collect();
    let cov = c.finish(&disjoint, &contig_lens);
    if let Some(ex_p) = &spec.out_exon_counts {
        write_text_file(
            ex_p,
            &format_disjoint_exon_tsv(&cov.exon_coverage, &chr_names),
        )?;
    }
    if let Some(ir_p) = &spec.out_ir {
        write_text_file(
            ir_p,
            &format_region_coverage_tsv(&cov.intron_retention, &chr_names),
        )?;
    }
    if let Some(dog_p) = &spec.out_dog {
        write_text_file(
            dog_p,
            &format_region_coverage_tsv(&cov.dog_readthrough, &chr_names),
        )?;
    }
    if let (Some(qc_p), Some(q)) = (&spec.out_qc, qc_acc) {
        let meta: Vec<(&str, usize)> = index
            .chroms
            .iter()
            .map(|ch| (ch.name.as_str(), ch.ref_seq.len()))
            .collect();
        let rep = q.finish(&meta, &cov);
        write_text_file(qc_p, &rep.to_pretty_json())?;
    }
    Ok(())
}

fn build_splicing_records_and_save_index(
    spec: &CustomGenomeBenchSpec,
    loaded: &crate::LoadedSplicedIndex,
    summary: &AlignBatchSummary,
) -> Result<Vec<Fraser2SpliceRecord>, EvalError> {
    if let Some(pidx_p) = &spec.save_index {
        crate::save_spliced_index_pidx(pidx_p, &loaded.index, spec.gtf.as_deref(), &loaded.q_txs)
            .map_err(|source| {
            EvalError::Io(IoError::File {
                path: pidx_p.clone(),
                source,
            })
        })?;
    }
    if spec.out_fraser.is_none() {
        return Ok(Vec::new());
    }
    let outliers: Vec<Fraser2CohortOutlier> = summary
        .jaccard_rows
        .iter()
        .map(|r| Fraser2CohortOutlier {
            sample_idx: 0,
            row: *r,
            total_denom: intron_jaccard_denom(r),
            cohort_mean_jaccard: r.jaccard,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        })
        .collect();
    let sample = bench_sample_name(spec);
    let records = build_fraser2_records(&sample, &loaded.index.chroms, &outliers, &loaded.snps);
    if let Some(fr_p) = &spec.out_fraser {
        write_text_file(fr_p, &format_fraser2_tsv(&records))?;
    }
    Ok(records)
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
        out_bam_sha256: None,
        sr_fusions: None,
    }
}

/// Benchmark indexing and paired-end alignment on an arbitrary FASTA (+ optional GTF, VCF, FASTQs).
///
/// # Errors
/// Returns [`EvalError`] if any input path cannot be read or parsed.
pub fn run_custom_genome_benchmark(
    spec: &CustomGenomeBenchSpec,
) -> Result<(CustomGenomeBenchReport, Vec<Fraser2SpliceRecord>), EvalError> {
    if spec.two_pass {
        reject_non_regular_two_pass_inputs(spec)?;
    }
    let mut loaded = load_or_build_spliced_index_with_vcf_sample(
        &spec.fasta,
        spec.gtf.as_deref(),
        spec.vcf.as_deref().map(|p| (p, spec.vcf_sample.as_deref())),
        spec.prebuilt_pidx.as_deref(),
        (spec.primary_only, spec.low_mem, false),
    )?;
    let quant = GeneQuantIndex::build(loaded.index.chroms.len(), &loaded.q_txs);
    let t1 = Instant::now();
    let ((summary, q_recs), accs, bam_sha, sr_fusions) =
        stream_align_and_write_outputs(spec, &mut loaded.index, &loaded.snps, quant)?;
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let gf_records = build_splicing_records_and_save_index(spec, &loaded, &summary)?;
    let expressed = q_recs.iter().filter(|r| r.raw_fragments > 0).count();
    if let Some(cnt_p) = &spec.out_counts {
        let chr_names: Vec<String> = loaded.index.chroms.iter().map(|c| c.name.clone()).collect();
        write_text_file(cnt_p, &format_gene_quant_tsv(&q_recs, &chr_names))?;
    }
    write_monorail_coverage_and_qc(spec, &loaded.index, &loaded.q_txs, accs)?;
    let mut report = build_bench_report(
        &loaded.index,
        (loaded.txs.len(), loaded.snps.len(), expressed),
        (loaded.build_ms, align_ms),
        &summary,
    );
    report.out_bam_sha256 = bam_sha;
    report.sr_fusions = sr_fusions.map(|mut f| {
        f.annot = FusionAnnot::new(loaded.index.chroms.len(), &loaded.q_txs);
        f
    });
    Ok((report, gf_records))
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
             - **Hash Table:** `{}` syncmer seeds (`{}` buckets, `{}` dense records)\n\
             - **Build Speed & Memory:** `{:.2} ms` (`{:.2} Mbp/s`), Peak RSS `{:.1} MiB`\n\n\
             ## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`{}` ONT dRNA Replicates)\n\n\
             | Metric | Value |\n|---|---:|\n\
             | ONT `directRNA` Reads (Mapped / Spliced) | `{}` (`{}` / `{}`) |\n\
             | External `hap.py` + `whatshap` Verified (`Gate`) | `{}` (`{}`) |\n\
             | Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `{}` / `{}` |\n\
             | Throughput (`Align + Refine + Phase`) | `{:.0} reads/s` (`{:.2} Mbp/s`, `{:.2} ms`) |\n\
             | GIAB `hap.py` Truth-Matched / Called SNPs | `{} / {}` |\n\
             | Germline SNP Precision / Recall / `F1` | `{sp:.2}%` / `{sr:.2}%` / `{sf:.2}%` |\n\
             | Phased Indels (`TP / Called`, Precision) | `{} / {}` (`{ip:.2}%`) |\n\
             | `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `{}` / `{}` |\n\
             | Multi-SNP Phase Sets (`PS`) / Phased Reads | `{}` / `{}` |\n\
             | `whatshap compare` Switch Errors (`SER`) | `{} / {}` (`{ser:.2}%`) |\n\
             | `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `{}` / `{}` / `{}` |\n",
            self.contigs_indexed, self.total_genome_bases, self.gtf_transcripts, self.virtual_windows,
            self.total_seeds, self.primary_buckets, self.hash_records,
            self.index_build_ms, self.index_mbp_per_sec, self.peak_rss_mib, g.ont_replicates,
            g.ont_total_reads, g.ont_mapped_reads, g.ont_spliced_reads,
            g.external_oracle_verified, g.gate_passed,
            g.callable_bases_dp4, g.callable_bases_dp10,
            g.ont_reads_per_sec, g.ont_mbp_per_sec, g.ont_align_phase_ms,
            g.true_positive_snps, g.called_germline_snps, g.true_positive_indels, g.called_indels,
            g.rna_edit_atoi_filtered, g.rna_edit_ctou_filtered, g.phase_sets, g.phased_reads,
            g.switch_errors, g.phased_adjacent_pairs, g.snapped_junctions, g.rescued_softclips, g.asj_loci
        );
    }

    #[rustfmt::skip]
    fn write_h9b_table(&self, s: &mut String) {
        let n_sg = self.sgnex_samples.len();
        let _ = writeln!(
            s,
            "## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = {n_sg}`, `{}` Reads, `{:.0} reads/s`, `{:.2} Mbp/s`)\n\n\
             | Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |\n\
             |---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.sgnex_total_reads, self.sgnex_overall_reads_per_sec, self.sgnex_overall_mbp_per_sec
        );
        let iter: Box<dyn Iterator<Item = _>> = if n_sg <= 25 {
            Box::new(self.sgnex_samples.iter())
        } else {
            Box::new(self.sgnex_samples[..15].iter().chain(&self.sgnex_samples[n_sg - 5..]))
        };
        for c in iter {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({} / {}) | {} ({}) | {} | {} ({}) | {} / {} | {} ({}) | {:.1} | {:.0} r/s ({:.2} Mbp/s) |",
                c.cell_line, c.protocol, c.total_reads, c.mapped_reads, c.spliced_reads,
                c.germline_het_snps, c.phased_indels, c.rna_edit_atoi, c.phase_sets, c.phased_reads,
                c.snapped_junctions, c.rescued_softclips, c.asj_junctions, c.cis_asj_count,
                c.align_phase_ms, c.reads_per_sec, c.mbp_per_sec
            );
        }
        if n_sg > 25 {
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_sg}; all {n_sg} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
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
             - **Multi-Sample `{INTRON_JACCARD_SCREEN_LABEL}` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `{}` significant aberrant splicing outliers across `{}` unique splice junctions\n\n\
             ### Population-Stratified Cohort Summary\n\n\
             | Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |\n\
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
        self.write_pe_sample_table(s);
    }

    fn write_pe_sample_table(&self, s: &mut String) {
        let _ = writeln!(
            s,
            "\n### Per-Sample Paired-End Table\n\n\
             | Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |\n\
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
    fn write_pe_stratum_row<F: Fn(&PeWholeGenomeSample) -> bool>(
        &self,
        s: &mut String,
        label: &str,
        pred: F,
    ) {
        let group: Vec<&PeWholeGenomeSample> = self.pe_samples.iter().filter(|p| pred(p)).collect();
        if group.is_empty() {
            return;
        }
        let n_f = group.len() as f64;
        let frags: usize = group.iter().map(|p| p.total_fragments).sum();
        let mapped: usize = group.iter().map(|p| p.mapped_fragments).sum();
        let spliced: usize = group.iter().map(|p| p.spliced_fragments).sum();
        let avg_j = group.iter().map(|p| p.jaccard_junctions).sum::<usize>() as f64 / n_f;
        let avg_se = group.iter().map(|p| p.outrigger_se).sum::<usize>() as f64 / n_f;
        let avg_mxe = group.iter().map(|p| p.outrigger_mxe).sum::<usize>() as f64 / n_f;
        let total_ms: f64 = group.iter().map(|p| p.align_ms).sum();
        let fps = frags as f64 / (total_ms / 1_000.0).max(1e-9);
        let _ = writeln!(
            s,
            "| {label} | {} | {frags} | {mapped} | {spliced} | {avg_j:.1} | {avg_se:.1} / {avg_mxe:.1} | {total_ms:.1} | {fps:.0} |",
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_long_reads_for_ase_from_calls_without_vcf() {
        let mut spec = CustomGenomeBenchSpec::default();
        spec.align_cfg.ase_from_calls = true;
        spec.out_counts = Some(PathBuf::from("counts.tsv"));
        let long_pair = FastqPair {
            id: "r1".to_owned(),
            r1: PackedRead2Bit::unpaired_empty(),
            r2: PackedRead2Bit::unpaired_empty(),
            q1: vec![b'I'; 250],
            q2: Vec::new(),
            long_seqs: Some(Box::new((vec![b'A'; 250], Vec::new()))),
        };
        let short_pair = FastqPair {
            id: "r2".to_owned(),
            r1: PackedRead2Bit::from_ascii(&[b'A'; 100], &[b'I'; 100]),
            r2: PackedRead2Bit::unpaired_empty(),
            q1: vec![b'I'; 100],
            q2: Vec::new(),
            long_seqs: None,
        };
        let dummy_snp = IndexSnp {
            chrom_id: 0,
            pos_0b: 10,
            alt_base: b'G',
        };
        let no_vcf = ase_from_calls(&spec, &[]);
        let with_vcf = ase_from_calls(&spec, &[dummy_snp]);
        assert!(no_vcf && !with_vcf);
        let err =
            reject_long_reads_for_packed_outputs(&spec, std::slice::from_ref(&long_pair), no_vcf)
                .expect_err("> 192 bp read with --ase-from-calls (no --vcf) must fail fast");
        assert!(err.to_string().contains("--ase-from-calls"));
        assert!(
            reject_long_reads_for_packed_outputs(&spec, std::slice::from_ref(&long_pair), with_vcf)
                .is_ok()
        );
        assert!(reject_long_reads_for_packed_outputs(&spec, &[short_pair], no_vcf).is_ok());
    }

    #[test]
    fn two_pass_count_mismatch_is_an_error() {
        let spec = CustomGenomeBenchSpec::default();
        assert!(check_two_pass_counts(&spec, Some(3), 3).is_ok());
        assert!(check_two_pass_counts(&spec, None, 3).is_ok());
        assert!(check_two_pass_counts(&spec, Some(3), 0).is_err());
    }

    #[test]
    fn callable_bed_is_highconf_intersected_with_rna_depth() {
        let names: FxHashMap<String, u8> = [("c1".to_owned(), 0)].into_iter().collect();
        let hc = parse_bed_intervals(
            "track x\n# c\n\nc1\t0\t50\nc1\t40\t100\nc9\t0\t9\nc1\t5\t5\nbad\n",
            &names,
        );
        assert_eq!(
            hc,
            [(0, 0, 100)],
            "merged, unknown contig and empty dropped"
        );
        let span = |s: u32, e: u32| AlignedSpan::new(s, e, 0);
        let mut spans = spans_to_bed_tuples(0, &[span(10, 60), span(70, 70)]);
        spans.extend(std::iter::repeat_n((0, 20, 40), 9));
        let bed = build_callable_rna_bed(&hc, &spans);
        assert_eq!(bed.dp4_intervals, [(0, 20, 40)]);
        assert_eq!(bed.dp10_intervals, [(0, 20, 40)]);
        assert_eq!((bed.dp4_bases, bed.dp10_bases), (20, 20));
        let text = format_callable_bed(&[(0, 20, 40), (5, 1, 2)], &["c1".to_owned()]);
        assert_eq!(text, "c1\t20\t40\n");
    }

    #[test]
    fn h9_markdown_lists_strata_and_trims_long_sample_tables() {
        let pe = |id: String| PeWholeGenomeSample {
            sample_id: id,
            total_fragments: 10,
            align_ms: 5.0,
            ..PeWholeGenomeSample::default()
        };
        let mut r = H9LargeCohortReport {
            sgnex_samples: vec![crate::h9_cohort::SgNexWholeGenomeSample::default()],
            ..H9LargeCohortReport::default()
        };
        for p in ["HG002", "MAGE_FULL-1", "MAGE_A", "GEUV_HG1", "GEUV_NA1"] {
            r.pe_samples.extend((0..6).map(|i| pe(format!("{p}_{i}"))));
        }
        let md = r.markdown_summary();
        assert!(md.contains("## 4. `H9C`") && md.contains("**All PE Cohort Total** | 30 |"));
        assert!(md.contains("_Showing 20 representative samples out of 30"));
        r.pe_samples.truncate(3);
        assert!(!r.markdown_summary().contains("_Showing"));
    }

    #[test]
    fn bench_sample_name_uses_rg_sm_or_falls_back_to_sample_1() {
        let mut spec = CustomGenomeBenchSpec::default();
        assert_eq!(bench_sample_name(&spec), "SAMPLE_1");
        spec.rg_line = Some("ID:rg1\tPL:ILLUMINA".to_owned());
        assert_eq!(bench_sample_name(&spec), "SAMPLE_1");
        spec.rg_line = Some("@RG\\tID:rg1\\tSM:PROBAND_1".to_owned());
        assert_eq!(bench_sample_name(&spec), "PROBAND_1");
        spec.rg_line = Some("ID:rg1 SM:PROBAND_2".to_owned());
        assert_eq!(bench_sample_name(&spec), "PROBAND_2");
    }
}
