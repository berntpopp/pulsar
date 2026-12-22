//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`), real-data
//! human RNA-seq + VCF + Intron-Jaccard Beta-Binomial Screen validation (`H5`, `H7`, `H8`), and 20-sample whole-genome cohort benchmarks (`H9`).

use std::io::Write;
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{
    IndexContig, IndexSnp, IndexTranscript, IndexedChrom, VariantSplicedIndex,
};
use pulsar_core::quant::QuantTranscript;
use pulsar_io::error::IoError;
use pulsar_io::fasta::{ContigView, read_fasta};
pub use pulsar_io::fastq::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
};
use pulsar_io::ga4gh::{
    append_sq_curies_meta, format_sam_header_with_rg_and_cl, split_sq_curies_meta,
};
use pulsar_io::gtf::{decode_quant_transcripts_meta, encode_quant_transcripts_meta};
use pulsar_io::hugepage::{
    read_pidx_chrom_planes, read_pidx_meta_from_file, read_pidx_tables, write_pidx_with_planes,
};
use pulsar_io::partial_file::OutputFile;

use crate::real_data::{
    EvalError, build_chrom_lookup, check_exists, is_primary_contig_name, load_transcripts,
};

pub mod cohort_screen;
pub mod custom_bench;
pub mod fusion_annot;
pub mod h9_cohort;
pub mod h9_giab;
pub mod h9_shard;
pub mod long_read;
pub mod mem_report;
pub mod phasing_eval;
pub mod real_data;
pub mod smoke;
mod smoke_realign_splice;
pub mod sr_fusion;
pub mod truth_eval;
pub mod vcf_snps;

use crate::vcf_snps::{load_snps_for_sample, set_het_phasing};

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
    load_or_build_spliced_index_inner(
        fasta,
        gtf,
        vcf.map(|p| (p, None)),
        pidx_path,
        (primary_only, low_mem, false),
    )
}

/// Load or build a long-read [`VariantSplicedIndex`], skipping unused short-read 2-bit planes
/// (`~775 MiB` RAM / `1.55 GB` `.pidx` read on `GRCh38`).
///
/// # Errors
/// Returns [`EvalError`] if any file cannot be read/parsed or if `.pidx` block counts mismatch.
pub fn load_or_build_long_spliced_index(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<&Path>,
    pidx_path: Option<&Path>,
    (primary_only, low_mem): (bool, bool),
) -> Result<LoadedSplicedIndex, EvalError> {
    load_or_build_spliced_index_inner(
        fasta,
        gtf,
        vcf.map(|p| (p, None)),
        pidx_path,
        (primary_only, low_mem, true),
    )
}

/// Load or build a [`VariantSplicedIndex`] with an optional VCF sample column (`--vcf-sample`).
///
/// # Errors
/// Returns [`EvalError`] if any file cannot be read/parsed or the VCF sample is absent/ambiguous.
pub fn load_or_build_spliced_index_with_vcf_sample(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<(&Path, Option<&str>)>,
    pidx_path: Option<&Path>,
    flags: (bool, bool, bool),
) -> Result<LoadedSplicedIndex, EvalError> {
    load_or_build_spliced_index_inner(fasta, gtf, vcf, pidx_path, flags)
}

fn load_or_build_spliced_index_inner(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<(&Path, Option<&str>)>,
    pidx_path: Option<&Path>,
    (primary_only, low_mem, skip_blocks): (bool, bool, bool),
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
    let meta = pidx_path
        .and_then(|p| read_pidx_meta_from_file(p).ok())
        .unwrap_or_default();
    let (tx_meta, sq_curies) = split_sq_curies_meta(&meta);
    let exp_len = gtf.and_then(|g| std::fs::metadata(g).ok().map(|m| m.len()));
    let cached_q = decode_quant_transcripts_meta(tx_meta, exp_len);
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
    let (snps, phasing) = vcf.map_or(Ok(Default::default()), |(p, sm)| {
        load_snps_for_sample(p, sm, &map)
    })?;
    mem_report::log_rss("after gtf/vcf");
    let t0 = Instant::now();
    let mut index = match (pidx_path, skip_blocks) {
        (Some(pidx), _) => load_index_from_pidx(pidx, contigs, (&snps, &txs), skip_blocks)?,
        (None, true) => VariantSplicedIndex::try_build_owned_long(contigs, &snps, &txs, low_mem)?,
        (None, false) => {
            VariantSplicedIndex::try_build_owned_with_mode(contigs, &snps, &txs, low_mem)?
        }
    };
    set_het_phasing(&mut index, phasing);
    apply_sq_curies(&mut index.chroms, sq_curies.unwrap_or_default());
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
    let planes: Vec<_> = index.chroms.iter().map(|c| &c.blocks).collect();
    let counts = (index.total_seeds as u64, index.virtual_windows.len() as u64);
    let mut meta = if q_txs.is_empty() {
        Vec::new()
    } else {
        let gtf_len = gtf_p
            .and_then(|p| std::fs::metadata(p).ok())
            .map_or(0, |m| m.len());
        encode_quant_transcripts_meta(gtf_len, q_txs)
    };
    // Hash each contig once here so `align` does not re-digest the genome for `@SQ DS:` (#371).
    append_sq_curies_meta(&mut meta, &index.chroms);
    write_pidx_with_planes(pidx_p, index.hash_index.as_view(), &planes, counts, &meta)
}

/// Attach stored `@SQ` curies only when every contig's length matches (else headers recompute).
fn apply_sq_curies(chroms: &mut [IndexedChrom], stored: Vec<(u64, String)>) {
    let fits = stored.len() == chroms.len()
        && chroms
            .iter()
            .zip(&stored)
            .all(|(c, s)| c.ref_seq.len() as u64 == s.0);
    if fits {
        for (c, (_, curie)) in chroms.iter_mut().zip(stored) {
            c.sq_curie = Some(curie);
        }
    }
}

fn load_index_from_pidx(
    pidx: &Path,
    contigs: Vec<IndexContig>,
    (snps, txs): (&[IndexSnp], &[IndexTranscript]),
    skip_blocks: bool,
) -> Result<VariantSplicedIndex, EvalError> {
    let io_err = |source| {
        EvalError::Io(IoError::File {
            path: pidx.to_path_buf(),
            source,
        })
    };
    let (hdr, hash_index) = read_pidx_tables(pidx).map_err(io_err)?;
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
    let total_seeds = usize::try_from(hdr.total_seeds).unwrap_or(usize::MAX);
    let index = if skip_blocks {
        VariantSplicedIndex::try_from_prebuilt_owned_long(
            contigs,
            (snps, txs),
            (hash_index, total_seeds),
        )?
    } else {
        // With a VCF the blocks are re-encoded from it, so the stored ones are not even read.
        let pre_blk = if snps.is_empty() {
            Some(read_pidx_chrom_planes(pidx, &block_counts).map_err(io_err)?)
        } else {
            None
        };
        VariantSplicedIndex::try_from_prebuilt_owned(
            contigs,
            (snps, txs),
            (hash_index, total_seeds),
            pre_blk,
        )?
    };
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
/// The SAM appears under `sam_p` only when [`OutputFile::finish`] succeeds, which also returns its
/// SHA-256 (hex) and size, hashed as it was written (`None` for `/dev/stdout`, a pipe, ...).
///
/// # Errors
/// Returns [`EvalError`] if creating or writing the SAM header fails.
pub fn open_sam_writer<C: ContigView>(
    sam_p: &Path,
    fa_contigs: &[C],
    rg_line: Option<&str>,
    pg_line: Option<&str>,
) -> Result<OutputFile, EvalError> {
    let io_err = |source| {
        EvalError::Io(IoError::File {
            path: sam_p.to_path_buf(),
            source,
        })
    };
    let mut w = OutputFile::create(sam_p, true).map_err(io_err)?;
    let hdr =
        format_sam_header_with_rg_and_cl(fa_contigs, env!("CARGO_PKG_VERSION"), rg_line, pg_line);
    w.write_all(hdr.as_bytes()).map_err(io_err)?;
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

#[cfg(test)]
mod sq_curie_tests {
    use std::path::PathBuf;

    use pulsar_io::ga4gh::format_sam_header;

    use super::*;

    /// Two deterministic contigs (LCG bases) in a fresh temp dir; returns `(dir, fasta, pidx)`.
    fn fixture(tag: &str) -> (PathBuf, PathBuf, PathBuf) {
        let dir = std::env::temp_dir().join(format!("pulsar_sqc_{tag}_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let mut x = 7u32;
        let mut seq = |n: usize| -> String {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                    char::from(b"ACGT"[(x >> 16) as usize & 3])
                })
                .collect()
        };
        let fa = dir.join("ref.fa");
        let _ = std::fs::write(&fa, format!(">chr1\n{}\n>chr2\n{}\n", seq(700), seq(300)));
        (dir.clone(), fa, dir.join("ref.pidx"))
    }

    fn computed_header(fa: &Path) -> String {
        format_sam_header(&read_fasta(fa).unwrap_or_default(), "t")
    }

    #[test]
    fn sq_trailer_round_trips_and_keeps_prefix() {
        let (dir, fa, _) = fixture("trailer");
        let contigs = read_fasta(&fa).unwrap_or_default();
        let mut meta = b"PTXC0001-prefix".to_vec();
        append_sq_curies_meta(&mut meta, &contigs);
        let (head, stored) = split_sq_curies_meta(&meta);
        assert_eq!(head, b"PTXC0001-prefix");
        assert_eq!(stored.map(|v| v.len()), Some(2));
        assert_eq!(split_sq_curies_meta(b"PTXC0001-prefix").1, None);
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn stored_curies_give_byte_identical_header() -> Result<(), EvalError> {
        let (dir, fa, pidx) = fixture("stored");
        let built = load_or_build_spliced_index(&fa, None, None, None, false)?;
        assert!(save_spliced_index_pidx(&pidx, &built.index, None, &[]).is_ok());
        let loaded = load_or_build_spliced_index(&fa, None, None, Some(&pidx), false)?;
        assert!(loaded.index.chroms.iter().all(|c| c.sq_curie.is_some()));
        assert_eq!(
            format_sam_header(&loaded.index.chroms, "t"),
            computed_header(&fa)
        );
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }

    #[test]
    fn legacy_pidx_without_curies_loads_with_same_header() -> Result<(), EvalError> {
        let (dir, fa, pidx) = fixture("legacy");
        let built = load_or_build_spliced_index(&fa, None, None, None, false)?.index;
        let blocks: Vec<Vec<_>> = built.chroms.iter().map(|c| c.blocks.to_blocks()).collect();
        let slices: Vec<&[_]> = blocks.iter().map(Vec::as_slice).collect();
        let counts = (built.total_seeds as u64, built.virtual_windows.len() as u64);
        let view = built.hash_index.as_view();
        assert!(
            pulsar_io::hugepage::write_pidx_with_meta(&pidx, view, &slices, counts, &[]).is_ok()
        );
        let loaded = load_or_build_spliced_index(&fa, None, None, Some(&pidx), false)?;
        assert!(loaded.index.chroms.iter().all(|c| c.sq_curie.is_none()));
        assert_eq!(
            format_sam_header(&loaded.index.chroms, "t"),
            computed_header(&fa)
        );
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }
}
