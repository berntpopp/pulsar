//! The SAM, BAM and PCRM/CRAM outputs of the short-read align stream.

use std::io::Write;
use std::path::{Path, PathBuf};

use pulsar_core::aligner::{MateAlignment, VariantSplicedIndex};
use pulsar_io::bai::check_contigs;
use pulsar_io::bam_sort::{DEFAULT_SPILL_PAIRS, SortingBamWriter};
use pulsar_io::cram_sort::SortingPcrmWriter;
use pulsar_io::ga4gh::{RecordStyle, append_paired_sam_records_with_style};
use pulsar_io::partial_file::OutputFile;
use rayon::prelude::*;

use super::CustomGenomeBenchSpec;
use super::stream::MatePair;
use crate::real_data::EvalError;
use crate::{FastqPair, io_file_err, open_sam_writer};

/// Pairs formatted as SAM text per parallel task.
const SAM_TASK_PAIRS: usize = 512;

/// Format the chunk in parallel into `sam_bufs` (kept for their allocations) and write it in order.
fn write_chunk_to_sam<W: Write>(
    sam_writer: Option<(&Path, &mut W)>,
    sam_bufs: &mut Vec<String>,
    chunk: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    (chr_names, style): (&[&str], &RecordStyle),
) -> Result<(), EvalError> {
    let Some((sam_p, w)) = sam_writer else {
        return Ok(());
    };
    let n = chunk.len().min(mates.len());
    sam_bufs.resize_with(n.div_ceil(SAM_TASK_PAIRS), String::new);
    let parts = chunk
        .par_chunks(SAM_TASK_PAIRS)
        .zip(mates.par_chunks(SAM_TASK_PAIRS));
    sam_bufs
        .par_iter_mut()
        .zip(parts)
        .for_each(|(buf, (c, m))| {
            buf.clear();
            for (p, (m1, m2)) in c.iter().zip(m) {
                append_paired_sam_records_with_style(
                    buf,
                    p,
                    (m1.as_ref(), m2.as_ref()),
                    chr_names,
                    style,
                );
            }
        });
    (sam_bufs.iter().try_for_each(|b| w.write_all(b.as_bytes()))).map_err(|s| io_file_err(sam_p, s))
}

/// SHA-256 (hex) and size of a file, hashed while it was written.
pub type WrittenDigest = Option<(String, u64)>;

/// The coordinate-sorted outputs; both sort externally in bounded memory.
type SortedWriters = (Option<SortingPcrmWriter>, Option<SortingBamWriter>);

fn open_sorted_outputs(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    scratch_dir: Option<&Path>,
) -> Result<SortedWriters, EvalError> {
    if let (true, Some(p)) = (spec.write_bai, spec.out_bam.as_deref()) {
        check_contigs(&index.chroms).map_err(|e| io_file_err(p, e))?;
    }
    let rg_and_cl = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
    let cram = (spec.out_cram.as_deref())
        .map(|p| {
            SortingPcrmWriter::create_with_scratch(
                p,
                &index.chroms,
                rg_and_cl,
                2 * DEFAULT_SPILL_PAIRS, // pairs are smaller here: they are encoded when pushed
                scratch_dir,
            )
            .map_err(|e| io_file_err(p, e))
        })
        .transpose()?;
    let bam = (spec.out_bam.as_deref())
        .map(|p| {
            SortingBamWriter::create_with_scratch(
                p,
                &index.chroms,
                rg_and_cl,
                DEFAULT_SPILL_PAIRS,
                scratch_dir,
            )
            .map(|w| {
                w.with_bai(spec.write_bai)
                    .with_mapq_unique(spec.mapq_unique)
            })
        })
        .transpose()?;
    Ok((cram, bam))
}

/// Feed one chunk to the sorted outputs; the BAM writer takes the pairs out of `chunk`.
fn push_sorted_outputs(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    (chunk, mates): (&mut Vec<FastqPair>, &[MatePair]),
    (cram, bam): &mut SortedWriters,
) -> Result<(), EvalError> {
    if let (Some(p), Some(w)) = (&spec.out_cram, cram) {
        w.push(&index.chroms, chunk, mates)
            .map_err(|s| io_file_err(p, s))?;
    }
    if let (Some(p), Some(w)) = (&spec.out_bam, bam) {
        w.push(chunk, mates).map_err(|s| io_file_err(p, s))?;
    }
    Ok(())
}

/// The SAM, BAM and PCRM/CRAM outputs, written chunk by chunk in input order.
pub(super) struct ChunkWriters<'a> {
    sam: Option<(&'a Path, OutputFile)>,
    sam_bufs: Vec<String>,
    chr_names: Vec<String>,
    style: RecordStyle,
    pub(super) sorted: SortedWriters,
}

impl<'a> ChunkWriters<'a> {
    pub(super) fn open(
        spec: &'a CustomGenomeBenchSpec,
        index: &VariantSplicedIndex,
    ) -> Result<Self, EvalError> {
        let (rg, pg) = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
        let sam = (spec.out_sam.as_deref())
            .map(|p| open_sam_writer(p, &index.chroms, rg, pg).map(|w| (p, w)))
            .transpose()?;
        Ok(Self {
            sam,
            sam_bufs: Vec::new(),
            chr_names: index.chroms.iter().map(|c| c.name.clone()).collect(),
            style: RecordStyle::new(rg, spec.mapq_unique),
            sorted: open_sorted_outputs(spec, index, spec.tmp_dir.as_deref())?,
        })
    }

    pub(super) fn write(
        &mut self,
        spec: &CustomGenomeBenchSpec,
        index: &VariantSplicedIndex,
        chunk: &mut Vec<FastqPair>,
        mates: &[MatePair],
    ) -> Result<(), EvalError> {
        let names: Vec<&str> = self.chr_names.iter().map(String::as_str).collect();
        let sam_target = self.sam.as_mut().map(|(p, w)| (*p, w));
        let names = (&names[..], &self.style);
        write_chunk_to_sam(sam_target, &mut self.sam_bufs, chunk, mates, names)?;
        push_sorted_outputs(spec, index, (chunk, mates), &mut self.sorted)
    }

    /// Complete and publish every output.
    pub(super) fn finish(self, spec: &CustomGenomeBenchSpec) -> Result<OutputDigests, EvalError> {
        let (cram, bam) = self.sorted;
        let err = |p: &Option<PathBuf>, e| io_file_err(p.as_deref().unwrap_or(Path::new("-")), e);
        Ok(OutputDigests {
            sam: (self.sam.map(|(_, w)| w.finish()).transpose())
                .map_err(|e| err(&spec.out_sam, e))?
                .flatten(),
            cram: (cram.map(SortingPcrmWriter::finish).transpose())
                .map_err(|e| err(&spec.out_cram, e))?
                .flatten(),
            bam: (bam.map(SortingBamWriter::finish).transpose())
                .map_err(|e| err(&spec.out_bam, e))?
                .flatten(),
        })
    }
}

/// SHA-256 (hex) and size of the alignment outputs, hashed while they were written (for provenance).
#[derive(Debug, Clone, Default)]
pub struct OutputDigests {
    pub sam: WrittenDigest,
    pub bam: WrittenDigest,
    pub cram: WrittenDigest,
}
