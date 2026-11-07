//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`), real-data
//! human RNA-seq + VCF + Intron-Jaccard Beta-Binomial Screen validation (`H5`, `H7`, `H8`), and 20-sample whole-genome cohort benchmarks (`H9`).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{
    IndexContig, IndexSnp, IndexTranscript, PulsarHashIndex, VariantSplicedIndex,
};
use pulsar_core::quant::QuantTranscript;
pub(crate) use pulsar_core::stats::ln_gamma;
use pulsar_io::error::IoError;
use pulsar_io::fasta::{ContigView, read_fasta};
pub use pulsar_io::fastq::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
};
use pulsar_io::ga4gh::format_sam_header_with_rg_and_cl;
use pulsar_io::hugepage::read_pidx_tables;

use crate::real_data::{
    EvalError, build_chrom_lookup, check_exists, is_primary_contig_name, load_snps,
    load_transcripts,
};

pub mod cohort_screen;
pub mod custom_bench;
pub mod h9_cohort;
pub mod h9_giab;
pub mod h9_shard;
pub mod long_read;
pub mod phasing_eval;
pub mod real_data;
pub mod smoke;
mod smoke_realign_splice;
pub mod truth_eval;

/// Loaded reference annotations and [`VariantSplicedIndex`] ready for alignment.
#[derive(Debug)]
pub struct LoadedSplicedIndex {
    pub index: VariantSplicedIndex,
    pub txs: Vec<IndexTranscript>,
    pub q_txs: Vec<QuantTranscript>,
    pub snps: Vec<IndexSnp>,
    pub build_ms: f64,
}

/// Load FASTA contigs, optional GTF transcripts, and optional VCF SNPs, and either
/// load a prebuilt `.pidx` hash index (`pidx_path`) or build a [`VariantSplicedIndex`].
///
/// # Errors
/// Returns [`EvalError`] if any file cannot be read/parsed or if `.pidx` block counts mismatch.
pub fn load_or_build_spliced_index(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<&Path>,
    pidx_path: Option<&Path>,
    primary_only: bool,
) -> Result<LoadedSplicedIndex, EvalError> {
    load_or_build_spliced_index_with_mode(fasta, gtf, vcf, pidx_path, (primary_only, false))
}

/// Load or build a [`VariantSplicedIndex`] with explicit `(primary_only, low_mem)` flags.
///
/// # Errors
/// Returns [`EvalError`] if any file cannot be read/parsed or if `.pidx` block counts mismatch.
pub fn load_or_build_spliced_index_with_mode(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<&Path>,
    pidx_path: Option<&Path>,
    (primary_only, low_mem): (bool, bool),
) -> Result<LoadedSplicedIndex, EvalError> {
    check_exists(fasta)?;
    let mut fa_contigs = read_fasta(fasta)?;
    if primary_only {
        fa_contigs.retain(|c| is_primary_contig_name(&c.name));
    }
    let contigs: Vec<IndexContig> = fa_contigs
        .into_iter()
        .map(|c| IndexContig {
            name: c.name,
            seq: c.seq,
        })
        .collect();
    let map = build_chrom_lookup(&contigs);
    let (txs, q_txs) = gtf.map_or(Ok((Vec::new(), Vec::new())), |p| load_transcripts(p, &map))?;
    let snps = vcf.map_or(Ok(Vec::new()), |p| load_snps(p, &map))?;
    let t0 = Instant::now();
    let index = match pidx_path {
        Some(pidx) => load_index_from_pidx(pidx, contigs, &snps, &txs)?,
        None => VariantSplicedIndex::try_build_owned_with_mode(contigs, &snps, &txs, low_mem)?,
    };
    let build_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(LoadedSplicedIndex {
        index,
        txs,
        q_txs,
        snps,
        build_ms,
    })
}

fn load_index_from_pidx(
    pidx: &Path,
    contigs: Vec<IndexContig>,
    snps: &[IndexSnp],
    txs: &[IndexTranscript],
) -> Result<VariantSplicedIndex, EvalError> {
    let (hdr, primary, overflow, blk) = read_pidx_tables(pidx).map_err(|source| {
        EvalError::Io(IoError::File {
            path: pidx.to_path_buf(),
            source,
        })
    })?;
    let expected_blocks: u64 = contigs
        .iter()
        .map(|c| c.seq.len().div_ceil(128) as u64)
        .sum();
    if hdr.num_blocks != expected_blocks {
        return Err(EvalError::Io(IoError::Parse {
            path: pidx.to_path_buf(),
            detail: format!(
                "pidx block count mismatch: pidx has {}, FASTA has {expected_blocks}",
                hdr.num_blocks
            ),
        }));
    }
    let hash_index = PulsarHashIndex { primary, overflow };
    let total_seeds = usize::try_from(hdr.total_seeds).unwrap_or(usize::MAX);
    let pre_blk = snps.is_empty().then_some(blk.as_slice());
    let index = VariantSplicedIndex::try_from_prebuilt_owned(
        contigs,
        (snps, txs),
        (hash_index, total_seeds),
        pre_blk,
    )?;
    drop(blk);
    let has_vwin_tag = (hdr.reserved[0] & (1u64 << 63)) != 0;
    let stored_vwins = hdr.reserved[0] & !(1u64 << 63);
    if (has_vwin_tag && stored_vwins != index.virtual_windows.len() as u64)
        || (!has_vwin_tag && !index.virtual_windows.is_empty())
    {
        return Err(EvalError::Io(IoError::Parse {
            path: pidx.to_path_buf(),
            detail: "pidx virtual_windows mismatch with GTF".to_owned(),
        }));
    }
    Ok(index)
}

/// Open a buffered SAM writer initialized with a single `@PG` header and optional `@RG` line (`#166`).
///
/// # Errors
/// Returns [`EvalError`] if creating or writing the SAM header fails.
pub fn open_sam_writer<C: ContigView>(
    sam_p: &Path,
    fa_contigs: &[C],
    rg_line: Option<&str>,
    pg_line: Option<&str>,
) -> Result<BufWriter<File>, EvalError> {
    let f = File::create(sam_p).map_err(|source| {
        EvalError::Io(IoError::File {
            path: sam_p.to_path_buf(),
            source,
        })
    })?;
    let mut w = BufWriter::new(f);
    let hdr =
        format_sam_header_with_rg_and_cl(fa_contigs, env!("CARGO_PKG_VERSION"), rg_line, pg_line);
    w.write_all(hdr.as_bytes()).map_err(|source| {
        EvalError::Io(IoError::File {
            path: sam_p.to_path_buf(),
            source,
        })
    })?;
    Ok(w)
}

#[inline]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub(crate) fn ratio_f64(num: usize, den: usize) -> f64 {
    if den > 0 {
        (num as f64) / (den as f64)
    } else {
        0.0
    }
}

#[inline]
pub(crate) fn harmonic_f1(prec: f64, rec: f64) -> f64 {
    if prec + rec > 0.0 {
        2.0 * prec * rec / (prec + rec)
    } else {
        0.0
    }
}
