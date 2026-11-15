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
use pulsar_io::error::IoError;
use pulsar_io::fasta::{ContigView, read_fasta};
pub use pulsar_io::fastq::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
};
use pulsar_io::ga4gh::format_sam_header_with_rg_and_cl;
use pulsar_io::gtf::{decode_quant_transcripts_meta, encode_quant_transcripts_meta};
use pulsar_io::hugepage::{
    read_pidx_chrom_planes, read_pidx_meta_from_file, read_pidx_tables, write_pidx_with_meta,
};

use crate::real_data::{
    EvalError, build_chrom_lookup, check_exists, is_primary_contig_name, load_transcripts,
};

pub mod cohort_screen;
pub mod custom_bench;
pub mod h9_cohort;
pub mod h9_giab;
pub mod h9_shard;
pub mod long_read;
pub mod mem_report;
pub mod phasing_eval;
pub mod real_data;
pub mod smoke;
mod smoke_realign_splice;
pub mod truth_eval;
pub mod vcf_snps;

use crate::vcf_snps::{load_snps, set_het_phasing};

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
    mem_report::log_rss("after fasta");
    let cached_q = pidx_path.and_then(|pidx| {
        let meta = read_pidx_meta_from_file(pidx).ok()?;
        let exp_len = gtf.and_then(|g| std::fs::metadata(g).ok().map(|m| m.len()));
        decode_quant_transcripts_meta(&meta, exp_len)
    });
    let (txs, q_txs) = if let Some(q_txs) = cached_q {
        let txs = q_txs
            .iter()
            .map(|q| IndexTranscript {
                chrom_id: q.chrom_id,
                strand: q.strand,
                exons: q.exons.clone(),
            })
            .collect();
        (txs, q_txs)
    } else {
        gtf.map_or(Ok((Vec::new(), Vec::new())), |p| load_transcripts(p, &map))?
    };
    let (snps, phasing) = vcf.map_or(Ok(Default::default()), |p| load_snps(p, &map))?;
    mem_report::log_rss("after gtf/vcf");
    let t0 = Instant::now();
    let mut index = match pidx_path {
        Some(pidx) => load_index_from_pidx(pidx, contigs, &snps, &txs)?,
        None => VariantSplicedIndex::try_build_owned_with_mode(contigs, &snps, &txs, low_mem)?,
    };
    set_het_phasing(&mut index, phasing);
    let build_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let loaded = LoadedSplicedIndex {
        index,
        txs,
        q_txs,
        snps,
        build_ms,
    };
    mem_report::log_index(&loaded);
    Ok(loaded)
}

/// Save a built [`VariantSplicedIndex`] to `.pidx` along with optional cached [`QuantTranscript`] metadata.
///
/// # Errors
/// Returns [`std::io::Error`] if writing the `.pidx` file fails.
pub fn save_spliced_index_pidx(
    pidx_p: &Path,
    index: &VariantSplicedIndex,
    gtf_p: Option<&Path>,
    q_txs: &[QuantTranscript],
) -> std::io::Result<()> {
    // ponytail: materializes all 64 B blocks (1.55 GB for GRCh38) while saving; stream per contig if index builds get tight
    let blocks: Vec<Vec<_>> = index.chroms.iter().map(|c| c.blocks.to_blocks()).collect();
    let block_slices: Vec<&[_]> = blocks.iter().map(Vec::as_slice).collect();
    let (prim, ovf) = (&index.hash_index.primary, &index.hash_index.overflow);
    let counts = (index.total_seeds as u64, index.virtual_windows.len() as u64);
    let meta = if q_txs.is_empty() {
        Vec::new()
    } else {
        let gtf_len = gtf_p
            .and_then(|p| std::fs::metadata(p).ok())
            .map_or(0, |m| m.len());
        encode_quant_transcripts_meta(gtf_len, q_txs)
    };
    write_pidx_with_meta(pidx_p, (prim, ovf), &block_slices, counts, &meta)
}

fn load_index_from_pidx(
    pidx: &Path,
    contigs: Vec<IndexContig>,
    snps: &[IndexSnp],
    txs: &[IndexTranscript],
) -> Result<VariantSplicedIndex, EvalError> {
    let io_err = |source| {
        EvalError::Io(IoError::File {
            path: pidx.to_path_buf(),
            source,
        })
    };
    let (hdr, primary, overflow) = read_pidx_tables(pidx).map_err(io_err)?;
    let block_counts: Vec<usize> = contigs.iter().map(|c| c.seq.len().div_ceil(128)).collect();
    let expected_blocks = block_counts.iter().sum::<usize>() as u64;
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
    // With a VCF the blocks are re-encoded from it, so the stored ones are not even read.
    let pre_blk = if snps.is_empty() {
        Some(read_pidx_chrom_planes(pidx, &block_counts).map_err(io_err)?)
    } else {
        None
    };
    let index = VariantSplicedIndex::try_from_prebuilt_owned(
        contigs,
        (snps, txs),
        (hash_index, total_seeds),
        pre_blk,
    )?;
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
