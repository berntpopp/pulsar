//! The FASTQ stream: align chunk by chunk (one or two passes) and record each chunk in input order.

use std::path::PathBuf;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexSnp, MateAlignment, PairedStreamState,
    VariantSplicedIndex, align_pair_mates, align_tiled_short_read,
};
use pulsar_core::coverage::CoverageAccumulator;
use pulsar_core::junction_learn::JunctionLearner;
use pulsar_core::qc::{FragmentReads, QcAccumulator};
use pulsar_core::quant::{GeneQuantIndex, GeneQuantRecord};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{ShortReadVcfAccumulator, ShortVcfConfig};
use pulsar_core::star_files::StarTally;
use pulsar_io::error::IoError;
use pulsar_io::partial_file::empty_existing;
use rayon::prelude::*;

use super::CustomGenomeBenchSpec;
use super::outputs::{finish_vcf, write_sj_out, write_star_files};
use super::writers::{ChunkWriters, OutputDigests};
use crate::packed_limit::{RefusedOutputs, has_long_read};
use crate::real_data::EvalError;
use crate::sr_fusion::SrFusionEvidence;
use crate::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
    io_file_err,
};

type StreamAccumulators = (
    Option<CoverageAccumulator>,
    Option<QcAccumulator>,
    Option<ShortReadVcfAccumulator>,
);

/// [`StreamAccumulators`] after the VCF is written.
pub(super) type FinishedAccumulators = (Option<CoverageAccumulator>, Option<QcAccumulator>);

type StreamOut = (
    (AlignBatchSummary, Vec<GeneQuantRecord>),
    FinishedAccumulators,
    OutputDigests,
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
    vcf_cfg: &ShortVcfConfig,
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
    let vcf_acc = (spec.out_vcf.is_some() || ase_from_calls(spec, snps)).then(|| {
        ShortReadVcfAccumulator::with_config(vcf_cfg).with_target_snps(&index.chroms, snps)
    });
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

pub(super) type MatePair = (Option<MateAlignment>, Option<MateAlignment>);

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
        let (mut m1, mut m2) = (align_tiled_short_read(index, s1, &p.q1, cfg), m2.flatten());
        if let (Some(a), Some(b)) = (&mut m1, &mut m2) {
            a.mark_pair(b, cfg.max_intron_len);
        }
        (m1, m2)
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

pub(crate) fn fastq_inputs(spec: &CustomGenomeBenchSpec) -> impl Iterator<Item = &PathBuf> {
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
pub(super) fn reject_non_regular_two_pass_inputs(
    spec: &CustomGenomeBenchSpec,
) -> Result<(), EvalError> {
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
/// Returns the number of fragments read, which pass 2 must match; read lengths are checked in `sink`.
fn learn_junctions_first_pass(
    spec: &CustomGenomeBenchSpec,
    index: &mut VariantSplicedIndex,
    sink: &mut ChunkSink<'_>,
) -> Result<usize, EvalError> {
    let mut learner = JunctionLearner::with_config(spec.learn_single_fragment, &spec.align_cfg);
    let (mut pairs_2bit, mut mates) = (Vec::with_capacity(16_384), Vec::with_capacity(16_384));
    let mut n_frags = 0;
    for_each_spec_chunk(spec, &mut |chunk: &mut Vec<FastqPair>| {
        sink.check_read_lengths(chunk)?;
        n_frags += chunk.len();
        let bufs = (&mut pairs_2bit, &mut mates);
        align_stream_chunk(index, chunk, &spec.align_cfg, bufs);
        learner.learn_chunk(&mut index.chroms, &mates);
        Ok(())
    })?;
    Ok(n_frags)
}

/// Everything the aligned chunks are recorded into, in input order. Recording a chunk reads only its
/// pairs, its mates and the reference and annotation, never the learned junctions, so chunk k-1 can
/// be recorded while chunk k aligns.
struct ChunkSink<'a> {
    spec: &'a CustomGenomeBenchSpec,
    stream: PairedStreamState,
    cov: Option<CoverageAccumulator>,
    qc: Option<QcAccumulator>,
    /// An empty accumulator with the VCF's config, for observing shards.
    vcf_empty: Option<ShortReadVcfAccumulator>,
    fusions: Option<SrFusionEvidence>,
    star: Option<StarTally>,
    writers: ChunkWriters<'a>,
    /// Packed-read outputs that cannot accept reads `> 192 bp`; encountering one aborts atomically.
    limited: Option<RefusedOutputs>,
}

impl ChunkSink<'_> {
    /// Abort before any output is published if `chunk` has a read `> 192 bp` and a packed-read
    /// output was requested (`#416`).
    fn check_read_lengths(&self, chunk: &[FastqPair]) -> Result<(), EvalError> {
        if let Some(refused) = &self.limited
            && has_long_read(chunk)
        {
            return Err(refused.error(None));
        }
        Ok(())
    }

    /// Record one chunk; returns its VCF shards.
    fn record(
        &mut self,
        index: &VariantSplicedIndex,
        chunk: &mut Vec<FastqPair>,
        mates: &[MatePair],
    ) -> Result<Vec<ShortReadVcfAccumulator>, EvalError> {
        let (cfg, stream) = (&self.spec.align_cfg, &mut self.stream);
        let (cov_qc, vcf) = ((&mut self.cov, &mut self.qc), self.vcf_empty.as_ref());
        let ((), shards) = rayon::join(
            || stream.record_mates(index, mates, cfg, |i| fragment_reads(&chunk[i])),
            || record_stream_chunk(cov_qc, vcf, index, chunk, mates),
        );
        if let Some(f) = self.fusions.as_mut() {
            f.record_chunk(index, chunk, mates, cfg);
        }
        if let (Some(star), Some(quant)) = (self.star.as_mut(), self.stream.gene_index()) {
            star.record((index, quant, cfg), mates, |i| {
                let p = &chunk[i];
                let packed = (usize::from(p.r1.len), usize::from(p.r2.len));
                (p.long_seqs.as_deref()).map_or(packed, |(s1, s2)| (s1.len(), s2.len()))
            });
        }
        self.writers.write(self.spec, index, chunk, mates)?;
        Ok(shards)
    }
}

impl<'a> ChunkSink<'a> {
    fn open(
        spec: &'a CustomGenomeBenchSpec,
        (index, snps): (&VariantSplicedIndex, &[IndexSnp]),
        quant: GeneQuantIndex,
        vcf_cfg: &ShortVcfConfig,
        ase_calls: bool,
    ) -> Result<(Self, Option<ShortReadVcfAccumulator>), EvalError> {
        let writers = ChunkWriters::open(spec, index)?; // before pass 1: a bad -o fails fast
        let (cov, qc, vcf) = init_stream_accumulators(spec, index, snps, vcf_cfg);
        let mut stream = PairedStreamState::with_gene_quant(&spec.align_cfg, quant);
        if spec.out_sj.is_some() {
            stream.enable_overhang_tracking();
        }
        let sink = Self {
            spec,
            stream,
            cov,
            qc,
            // Chunk k-2's shards merge into `vcf` while chunk k-1 is recorded and chunk k aligns (the
            // merge needs no index).
            vcf_empty: vcf
                .as_ref()
                .map(|v| ShortReadVcfAccumulator::with_config(v.config())),
            fusions: spec.fusions.then(|| SrFusionEvidence::new(index)),
            star: (spec.out_star_counts.is_some() || spec.out_star_log.is_some())
                .then(StarTally::default),
            writers,
            limited: RefusedOutputs::of(spec, ase_calls),
        };
        Ok((sink, vcf))
    }
}

pub(super) fn stream_align_and_write_outputs(
    spec: &CustomGenomeBenchSpec,
    (index, snps): (&mut VariantSplicedIndex, &[IndexSnp]),
    quant: GeneQuantIndex,
    vcf_cfg: &ShortVcfConfig,
) -> Result<StreamOut, EvalError> {
    let ase_calls = ase_from_calls(spec, snps);
    let (mut sink, mut vcf) = ChunkSink::open(spec, (index, snps), quant, vcf_cfg, ase_calls)?;
    let pass1_frags = spec
        .two_pass
        .then(|| learn_junctions_first_pass(spec, index, &mut sink))
        .transpose()?;
    let mut n_frags = 0;
    let mut learner = JunctionLearner::with_config(spec.learn_single_fragment, &spec.align_cfg);
    let mut vcf_pending = Vec::new();
    let (mut pairs_2bit, mut mates) = (Vec::with_capacity(16_384), Vec::with_capacity(16_384));
    let mut prev: (Vec<FastqPair>, Vec<MatePair>) = (Vec::new(), Vec::new());
    let mut on_chunk = |chunk: &mut Vec<FastqPair>| -> Result<(), EvalError> {
        sink.check_read_lengths(chunk)?;
        n_frags += chunk.len();
        // Chunk k-1's outputs are written while chunk k aligns; each output still sees the chunks in order.
        let (idx, bufs) = (&*index, (&mut pairs_2bit, &mut mates));
        let (written, ((), ())) = rayon::join(
            || sink.record(idx, &mut prev.0, &prev.1),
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
    vcf_pending = sink.record(index, &mut prev.0, &prev.1)?;
    merge_vcf_shards(&mut vcf, &mut vcf_pending);
    check_two_pass_counts(spec, pass1_frags, n_frags)?;
    if let Some(p) = &spec.old_provenance {
        empty_existing(p).map_err(|e| io_file_err(p, e))?;
    }
    let digests = sink.writers.finish(spec)?;
    if let (Some(star), Some(quant)) = (&sink.star, sink.stream.gene_index()) {
        write_star_files(spec, star, quant)?;
    }
    let genotyped = match vcf {
        Some(v) => finish_vcf(spec, index, &v, ase_calls)?,
        None => Vec::new(),
    };
    let (summary, q_recs, raw_sj) =
        (sink.stream).finish_with_gene_quant_and_sj(index, &spec.align_cfg, &genotyped);
    write_sj_out(spec, index, raw_sj.as_deref())?;
    Ok((
        (summary, q_recs),
        (sink.cov, sink.qc),
        digests,
        sink.fusions,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ase_sites_come_from_the_calls_only_without_vcf_snps() {
        let mut spec = CustomGenomeBenchSpec::default();
        spec.align_cfg.ase_from_calls = true;
        let snp = IndexSnp {
            chrom_id: 0,
            pos_0b: 10,
            alt_base: b'G',
        };
        assert!(ase_from_calls(&spec, &[]) && !ase_from_calls(&spec, &[snp]));
    }

    #[test]
    fn two_pass_count_mismatch_is_an_error() {
        let spec = CustomGenomeBenchSpec::default();
        assert!(check_two_pass_counts(&spec, Some(3), 3).is_ok());
        assert!(check_two_pass_counts(&spec, None, 3).is_ok());
        assert!(check_two_pass_counts(&spec, Some(3), 0).is_err());
    }
}
