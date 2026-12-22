//! Refuse a `.pidx` that was not built from this run's FASTA and GTF: its seeds are positions in
//! *that* genome, so reads would align with high MAPQ to the wrong place.

use std::path::Path;

use pulsar_core::aligner::{IndexContig, IndexTranscript};
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::quant::QuantTranscript;
use pulsar_io::error::IoError;
use pulsar_io::ga4gh::{SqCurieRecords, ga4gh_sq_curie, split_sq_curies_meta};
use pulsar_io::gtf::decode_quant_transcripts_meta;
use pulsar_io::hugepage::read_pidx_meta_from_file;
use pulsar_io::pidx_meta::{ContigId, FileId, contig_ids, file_id, split_index_sources};
use rustc_hash::FxHashMap;

use crate::io_file_err;
use crate::real_data::{EvalError, load_transcripts};

const REBUILD: &str = "rebuild the index with `pulsar index`";

/// `(transcripts, the contigs' @SQ curies)` stored in a `.pidx` that matches the run's inputs.
pub(crate) type CheckedMeta = (Vec<QuantTranscript>, Vec<String>);

/// Check `pidx` against the FASTA's contigs (order, names, lengths, sequences) and, if given, the
/// GTF; return its cached annotation and `@SQ` digests.
///
/// # Errors
/// If the index is damaged, was built from other inputs, or is too old to tell.
pub(crate) fn check_pidx(
    pidx: &Path,
    (fasta, contigs): (&Path, &[IndexContig]),
    gtf: Option<(&Path, &FxHashMap<String, u8>)>,
) -> Result<CheckedMeta, EvalError> {
    let fail = |detail: String| {
        EvalError::Io(IoError::Parse {
            path: pidx.to_path_buf(),
            detail,
        })
    };
    let meta = read_pidx_meta_from_file(pidx).map_err(|e| io_file_err(pidx, e))?;
    let (head, curies) = split_sq_curies_meta(&meta);
    let (tx_meta, sources) = split_index_sources(head);
    let Some(curies) = curies else {
        return Err(fail(format!(
            "the index does not record what it was built from (old PULSAR version), so it cannot be checked against {}; {REBUILD}",
            fasta.display()
        )));
    };
    let mismatch = match &sources {
        Some(s) => contig_mismatch(&s.contigs, contigs),
        None => legacy_contig_mismatch(&curies, contigs),
    };
    if let Some(why) = mismatch {
        return Err(fail(format!(
            "the index was not built from {}: {why}; {REBUILD} or use the FASTA it was built from",
            fasta.display()
        )));
    }
    let stored = if tx_meta.is_empty() {
        Vec::new()
    } else {
        decode_quant_transcripts_meta(tx_meta)
            .ok_or_else(|| fail(format!("unreadable annotation in the index; {REBUILD}")))?
    };
    if let Some((gtf_p, map)) = gtf {
        let id = sources.and_then(|s| s.gtf);
        if !same_annotation(&stored, id, (gtf_p, map))? {
            return Err(fail(format!(
                "the index was not built with the annotation in {}; {REBUILD}, or omit --gtf to use the annotation in the index",
                gtf_p.display()
            )));
        }
    }
    Ok((stored, curies.into_iter().map(|(_, c)| c).collect()))
}

/// The same file content, or else (recompressed, reordered, new comments, an index without the
/// file's checksum) the same transcripts.
fn same_annotation(
    stored: &[QuantTranscript],
    id: Option<FileId>,
    (gtf, map): (&Path, &FxHashMap<String, u8>),
) -> Result<bool, EvalError> {
    if id.is_some() && id == file_id(gtf).map_err(|e| io_file_err(gtf, e))? {
        return Ok(true);
    }
    Ok(load_gtf(gtf, map)?.1 == stored)
}

/// [`load_transcripts`] that refuses a GTF without one usable transcript on the FASTA's contigs.
pub(crate) fn load_gtf(
    gtf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexTranscript>, Vec<QuantTranscript>), EvalError> {
    let loaded = load_transcripts(gtf, map)?;
    if loaded.1.is_empty() {
        return Err(EvalError::Io(IoError::Parse {
            path: gtf.to_path_buf(),
            detail: "no transcript on any contig of the FASTA: expected tab-separated GTF `exon` rows with a transcript_id (not GFF3) on the FASTA's contig names".to_owned(),
        }));
    }
    Ok(loaded)
}

fn count_mismatch(stored: usize, fasta: usize) -> Option<String> {
    (stored != fasta).then(|| {
        format!("it has {stored} contigs, the FASTA has {fasta} (--primary-only must be the same for both)")
    })
}

fn contig_mismatch(stored: &[ContigId], contigs: &[IndexContig]) -> Option<String> {
    if let Some(why) = count_mismatch(stored.len(), contigs.len()) {
        return Some(why);
    }
    let differs =
        |(s, c): &(&ContigId, &IndexContig)| (&s.name, s.len) != (&c.name, c.seq.len() as u64);
    if let Some((i, (s, c))) = stored
        .iter()
        .zip(contigs)
        .enumerate()
        .find(|(_, p)| differs(p))
    {
        return Some(format!(
            "contig {} is {} ({} bp) in the index and {} ({} bp) in the FASTA",
            i + 1,
            s.name,
            s.len,
            c.name,
            c.seq.len()
        ));
    }
    let ids = contig_ids(contigs);
    let other = stored.iter().zip(&ids).find(|(s, c)| s != c)?.0;
    Some(format!("the sequence of {} differs", other.name))
}

/// An index from before the sources were recorded still has each contig's refget digest: hash the
/// FASTA (SHA-512, ~230 MB/s per core) and compare.
#[expect(clippy::print_stderr, reason = "user-facing hint")]
fn legacy_contig_mismatch(stored: &SqCurieRecords, contigs: &[IndexContig]) -> Option<String> {
    eprintln!(
        "[pulsar::warning] the .pidx is from an older PULSAR version and has no checksums; {REBUILD} for damage detection and a faster start"
    );
    if let Some(why) = count_mismatch(stored.len(), contigs.len()) {
        return Some(why);
    }
    let same = |(s, c): (&(u64, String), &IndexContig)| {
        s.0 == c.seq.len() as u64 && s.1 == ga4gh_sq_curie(&c.seq)
    };
    let pairs = stored.par_iter().zip(contigs).with_max_len(1);
    let (_, c) = pairs.find_first(|&p| !same(p))?;
    Some(format!("the sequence of {} differs", c.name))
}
