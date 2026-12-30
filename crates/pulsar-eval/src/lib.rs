//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`), real-data
//! human RNA-seq + VCF + Intron-Jaccard Beta-Binomial Screen validation (`H5`, `H7`, `H8`), and 20-sample whole-genome cohort benchmarks (`H9`).

use std::io::Write;
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex};
use pulsar_core::quant::QuantTranscript;
use pulsar_io::error::IoError;
use pulsar_io::fasta::{ContigView, read_fasta_where};
pub use pulsar_io::fastq::{
    FastqPair, for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
};
use pulsar_io::ga4gh::{append_sq_curies_meta, format_sam_header_with_rg_and_cl};
use pulsar_io::gtf::encode_quant_transcripts_meta;
use pulsar_io::hugepage::{PidxFile, write_pidx_with_chroms};
use pulsar_io::partial_file::OutputFile;
use pulsar_io::pidx_meta::{
    FileId, IndexSources, append_index_sources, contig_ids, file_id, variants_id,
};

use crate::real_data::{EvalError, build_chrom_lookup, check_exists, is_primary_contig_name};

pub mod callable_bed;
pub mod cohort_screen;
pub mod fusion_annot;
pub mod h9_cohort;
pub mod h9_giab;
mod h9_report;
pub mod h9_shard;
pub mod kernels;
pub mod long_read;
pub mod mem_report;
mod packed_limit;
pub mod phasing_eval;
mod pidx_check;
pub mod real_data;
pub mod short_align;
pub mod smoke;
mod smoke_realign_splice;
pub mod sr_fusion;
pub mod truth_eval;
pub mod vcf_snps;

use crate::pidx_check::{check_pidx, check_variants, load_gtf};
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
/// `low_mem` thins the seeds outside annotated exons, which changes some alignments.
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
    let fa_contigs = read_fasta_where(fasta, |c| !primary_only || is_primary_contig_name(c))?;
    let contigs: Vec<IndexContig> = fa_contigs
        .into_iter()
        .map(|c| IndexContig {
            name: c.name,
            seq: c.seq,
        })
        .collect();
    let map = build_chrom_lookup(&contigs);
    mem_report::log_rss("after fasta");
    let gtf = gtf.map(|g| (g, &map));
    // One handle for all parts, so an index replaced during the load is never mixed with the new one.
    let pidx = pidx_path
        .map(|p| PidxFile::open(p).map_err(|e| io_file_err(p, e)))
        .transpose()?;
    let (txs, q_txs, sq_curies, variants) = if let Some(p) = &pidx {
        let (q_txs, curies, variants) = check_pidx(p, (fasta, &contigs), gtf)?;
        let txs = q_txs
            .iter()
            .map(|q| IndexTranscript {
                chrom_id: q.chrom_id,
                strand: q.strand,
                exons: q.exons.clone(),
            })
            .collect();
        (txs, q_txs, curies, variants)
    } else {
        let (txs, q_txs) = gtf.map_or(Ok(Default::default()), |(p, map)| load_gtf(p, map))?;
        (txs, q_txs, Vec::new(), None)
    };
    let (snps, phasing) = vcf.map_or(Ok(Default::default()), |(p, sm)| {
        load_snps_for_sample(p, sm, &map, &contigs)
    })?;
    mem_report::log_rss("after gtf/vcf");
    let t0 = Instant::now();
    let mut index = match (&pidx, skip_blocks) {
        (Some(pidx), _) => {
            load_index_from_pidx((pidx, variants), contigs, (&snps, &txs), skip_blocks)?
        }
        (None, true) => VariantSplicedIndex::try_build_owned_long(contigs, &snps, &txs, low_mem)?,
        (None, false) => {
            VariantSplicedIndex::try_build_owned_with_mode(contigs, &snps, &txs, low_mem)?
        }
    };
    set_het_phasing(&mut index, phasing);
    for (c, curie) in index.chroms.iter_mut().zip(sq_curies) {
        c.sq_curie = Some(curie);
    }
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
/// Returns [`std::io::Error`] if reading the GTF or writing the `.pidx` file fails.
pub fn save_spliced_index_pidx(
    pidx_p: &Path,
    index: &VariantSplicedIndex,
    gtf_p: Option<&Path>,
    q_txs: &[QuantTranscript],
) -> std::io::Result<()> {
    save_spliced_index_pidx_inner(pidx_p, index, gtf_p, q_txs, false).map(drop)
}

/// Like [`save_spliced_index_pidx`], additionally hashing the `.pidx` stream as it is written so
/// provenance sidecars avoid a second multi-GB read.
///
/// # Errors
/// Returns [`std::io::Error`] if reading the GTF or writing the `.pidx` file fails.
pub fn save_spliced_index_pidx_hashed(
    pidx_p: &Path,
    index: &VariantSplicedIndex,
    gtf_p: Option<&Path>,
    q_txs: &[QuantTranscript],
) -> std::io::Result<Option<(String, u64)>> {
    save_spliced_index_pidx_inner(pidx_p, index, gtf_p, q_txs, true)
}

fn save_spliced_index_pidx_inner(
    pidx_p: &Path,
    index: &VariantSplicedIndex,
    gtf_p: Option<&Path>,
    q_txs: &[QuantTranscript],
    hash: bool,
) -> std::io::Result<Option<(String, u64)>> {
    let counts = (index.total_seeds as u64, index.virtual_windows.len() as u64);
    let mut meta = if q_txs.is_empty() {
        Vec::new()
    } else {
        let gtf_len = gtf_p
            .and_then(|p| std::fs::metadata(p).ok())
            .map_or(0, |m| m.len());
        encode_quant_transcripts_meta(gtf_len, q_txs)
    };
    let sources = IndexSources {
        contigs: contig_ids(&index.chroms),
        gtf: gtf_p.map_or(Ok(None), file_id)?,
        variants: Some(variants_id(&index.chroms)),
    };
    append_index_sources(&mut meta, &sources)?;
    // Hash each contig once here so `align` does not re-digest the genome for `@SQ DS:` (#371).
    append_sq_curies_meta(&mut meta, &index.chroms);
    write_pidx_with_chroms(
        pidx_p,
        index.hash_index.as_view(),
        &index.chroms,
        counts,
        (&meta, hash),
    )
}

fn load_index_from_pidx(
    (pidx, variants): (&PidxFile, Option<FileId>),
    contigs: Vec<IndexContig>,
    (snps, txs): (&[IndexSnp], &[IndexTranscript]),
    skip_blocks: bool,
) -> Result<VariantSplicedIndex, EvalError> {
    let io_err = |source| io_file_err(pidx.path(), source);
    let (hdr, hash_index) = pidx.tables().map_err(io_err)?;
    let block_counts: Vec<usize> = contigs.iter().map(|c| c.seq.len().div_ceil(128)).collect();
    let expected_blocks = block_counts.iter().sum::<usize>() as u64;
    if hdr.num_blocks != expected_blocks {
        return Err(EvalError::Io(IoError::Parse {
            path: pidx.path().to_path_buf(),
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
            Some(pidx.chrom_planes(&block_counts).map_err(io_err)?)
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
    check_variants(pidx.path(), variants, &index.chroms, !skip_blocks)?;
    let has_vwin_tag = (hdr.reserved[0] & (1u64 << 63)) != 0;
    let stored_vwins = hdr.reserved[0] & !(1u64 << 63);
    if (has_vwin_tag && stored_vwins != index.virtual_windows.len() as u64)
        || (!has_vwin_tag && !index.virtual_windows.is_empty())
    {
        return Err(EvalError::Io(IoError::Parse {
            path: pidx.path().to_path_buf(),
            detail: "the index holds another number of splice windows than its annotation gives (built by another pulsar version?); rebuild it with `pulsar index`".to_owned(),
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
    let io_err = |source| io_file_err(sam_p, source);
    let mut w = OutputFile::create(sam_p, true).map_err(io_err)?;
    let hdr =
        format_sam_header_with_rg_and_cl(fa_contigs, env!("CARGO_PKG_VERSION"), rg_line, pg_line);
    w.write_all(hdr.as_bytes()).map_err(io_err)?;
    Ok(w)
}

pub(crate) fn io_file_err(path: &Path, source: std::io::Error) -> EvalError {
    EvalError::Io(IoError::File {
        path: path.to_path_buf(),
        source,
    })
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

    use pulsar_io::fasta::read_fasta;
    use pulsar_io::ga4gh::{format_sam_header, split_sq_curies_meta};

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

    /// Write `built` as a pre-v0.25 index with metadata `meta`.
    fn write_legacy(pidx: &Path, built: &VariantSplicedIndex, meta: &[u8]) -> std::io::Result<()> {
        let planes: Vec<_> = built.chroms.iter().map(|c| &c.blocks).collect();
        let counts = (built.total_seeds as u64, built.virtual_windows.len() as u64);
        pulsar_io::hugepage::write_pidx_with_planes(
            pidx,
            built.hash_index.as_view(),
            &planes,
            counts,
            meta,
        )
    }

    #[test]
    fn skip_blocks_hashed_pidx_is_byte_identical_to_full_pidx() -> Result<(), EvalError> {
        let (dir, fa, pidx_full) = fixture("skip_blk");
        let gtf = write(&dir, "a.gtf", TWO_EXONS);
        let ref_c1 = read_fasta(&fa).unwrap_or_default()[0].seq.clone();
        let alt1 = if ref_c1[19] == b'A' { 'C' } else { 'A' };
        let tri_first = if ref_c1[299] == b'G' { 'T' } else { 'G' };
        let tri_second = if ref_c1[299] == b'C' { 'A' } else { 'C' };
        let vcf = write(
            &dir,
            "s.vcf",
            &format!(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
                 chr1\t20\t.\t{}\t{alt1}\t60\tPASS\t.\tGT\t0/1\n\
                 chr1\t300\t.\t{}\t{tri_first},{tri_second}\t60\tPASS\t.\tGT\t1/2\n",
                char::from(ref_c1[19]),
                char::from(ref_c1[299]),
            ),
        );
        let full = load_or_build_spliced_index_with_vcf_sample(
            &fa,
            Some(&gtf),
            Some((&vcf, None)),
            None,
            (false, false, false),
        )?;
        let skipped = load_or_build_spliced_index_with_vcf_sample(
            &fa,
            Some(&gtf),
            Some((&vcf, None)),
            None,
            (false, false, true),
        )?;
        assert!(skipped.index.chroms.iter().all(|c| c.blocks.is_empty()));
        let pidx_skip = dir.join("skip.pidx");
        assert!(save_spliced_index_pidx(&pidx_full, &full.index, Some(&gtf), &full.q_txs).is_ok());
        let digest =
            save_spliced_index_pidx_hashed(&pidx_skip, &skipped.index, Some(&gtf), &skipped.q_txs)
                .ok()
                .flatten();
        let (b_full, b_skip) = (
            std::fs::read(&pidx_full).unwrap_or_default(),
            std::fs::read(&pidx_skip).unwrap_or_default(),
        );
        let _ = std::fs::remove_dir_all(dir);
        assert_eq!(b_skip, b_full);
        assert_eq!(
            digest,
            Some((
                pulsar_core::config::sha256_hex(&b_skip),
                b_skip.len() as u64
            ))
        );
        Ok(())
    }

    fn load_err(r: Result<LoadedSplicedIndex, EvalError>) -> String {
        r.err().map(|e| e.to_string()).unwrap_or_default()
    }

    /// IO-1: an old index is used only if its refget digests prove that the FASTA is the same.
    #[test]
    fn old_pidx_loads_only_if_its_curies_match_the_fasta() -> Result<(), EvalError> {
        let (dir, fa, pidx) = fixture("legacy");
        let built = load_or_build_spliced_index(&fa, None, None, None, false)?.index;
        let load = |fa: &Path| load_or_build_spliced_index(fa, None, None, Some(&pidx), false);
        assert!(write_legacy(&pidx, &built, &[]).is_ok());
        let err = load_err(load(&fa));
        assert!(err.contains("rebuild the index"), "{err}");

        let mut meta = Vec::new();
        append_sq_curies_meta(&mut meta, &built.chroms);
        assert!(write_legacy(&pidx, &built, &meta).is_ok());
        assert_eq!(
            format_sam_header(&load(&fa)?.index.chroms, "t"),
            computed_header(&fa)
        );
        let text = std::fs::read_to_string(&fa).unwrap_or_default();
        let other = dir.join("other.fa");
        let _ = std::fs::write(&other, text.replacen('A', "N", 1)); // one masked base
        let err = load_err(load(&other));
        assert!(err.contains("the sequence of chr1 differs"), "{err}");
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }

    /// Authentic v0.22–v0.24.1 `.pidx` (no `PIDN0001` sources, no `PCRC0001` checksums,
    /// `reserved[1] == 0`, with `PTXC0001` + `PSQC0001`) still loads with a warning and checks
    /// both the FASTA and GTF.
    #[test]
    fn v0241_pidx_without_checksums_loads_with_warning_and_checks_inputs() -> Result<(), EvalError>
    {
        let (dir, fa, pidx) = fixture("v0241");
        let gtf = write(&dir, "a.gtf", TWO_EXONS);
        let built = load_or_build_spliced_index(&fa, Some(&gtf), None, None, false)?;
        let mut meta = encode_quant_transcripts_meta(TWO_EXONS.len() as u64, &built.q_txs);
        append_sq_curies_meta(&mut meta, &built.index.chroms);
        assert!(write_legacy(&pidx, &built.index, &meta).is_ok());
        // Strip the v0.25.0 24-byte `PCRC0001` trailer and clear `reserved[1]` (`HAS_CHECKSUMS`).
        let mut raw = std::fs::read(&pidx).unwrap_or_default();
        raw.truncate(raw.len() - 24);
        raw[40..48].copy_from_slice(&(meta.len() as u64).to_le_bytes());
        raw[56..64].copy_from_slice(&0u64.to_le_bytes());
        let _ = std::fs::write(&pidx, raw);

        let loaded = load_or_build_spliced_index(&fa, Some(&gtf), None, Some(&pidx), false)?;
        assert_eq!(loaded.q_txs.len(), 1);
        assert_eq!(
            format_sam_header(&loaded.index.chroms, "t"),
            computed_header(&fa)
        );
        let bad_gtf = write(&dir, "other.gtf", &TWO_EXONS.replace("G1", "G2"));
        let err = load_err(load_or_build_spliced_index(
            &fa,
            Some(&bad_gtf),
            None,
            Some(&pidx),
            false,
        ));
        assert!(err.contains("not built with the annotation"), "{err}");
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }

    const TWO_EXONS: &str = "chr1\t.\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\nchr1\t.\texon\t401\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\n";

    /// [`fixture`] with an index of the FASTA and [`TWO_EXONS`]; returns `(dir, fasta, pidx, gtf)`.
    fn annotated(tag: &str) -> Result<(PathBuf, PathBuf, PathBuf, PathBuf), EvalError> {
        let (dir, fa, pidx) = fixture(tag);
        let gtf = write(&dir, "a.gtf", TWO_EXONS);
        let built = load_or_build_spliced_index(&fa, Some(&gtf), None, None, false)?;
        assert!(save_spliced_index_pidx(&pidx, &built.index, Some(&gtf), &built.q_txs).is_ok());
        Ok((dir, fa, pidx, gtf))
    }

    fn write(dir: &Path, name: &str, body: &str) -> PathBuf {
        let p = dir.join(name);
        let _ = std::fs::write(&p, body);
        p
    }

    /// IO-1: contig order, names and every base must match.
    #[test]
    fn pidx_of_another_fasta_is_refused() -> Result<(), EvalError> {
        let (dir, fa, pidx, gtf) = annotated("fasta")?;
        let text = std::fs::read_to_string(&fa).unwrap_or_default();
        let (c1, c2) = text.split_at(text.find(">chr2").unwrap_or(0));
        for (name, body, want) in [
            (
                "reordered.fa",
                format!("{c2}{c1}"),
                "contig 1 is chr1 (700 bp) in the index and chr2",
            ),
            (
                "renamed.fa",
                text.replace(">chr2", ">2"),
                "chr2 (300 bp) in the index and 2 (300 bp)",
            ),
            (
                "masked.fa",
                text.replacen('A', "N", 1),
                "the sequence of chr1 differs",
            ),
            (
                "fewer.fa",
                c1.to_owned(),
                "it has 2 contigs, the FASTA has 1",
            ),
        ] {
            let err = load_err(load_or_build_spliced_index(
                &write(&dir, name, &body),
                Some(&gtf),
                None,
                Some(&pidx),
                false,
            ));
            assert!(
                err.contains(want) && err.contains("rebuild the index"),
                "{name}: {err}"
            );
        }
        let soft_masked = write(&dir, "soft.fa", &text.to_lowercase());
        let loaded = load_or_build_spliced_index(&soft_masked, None, None, Some(&pidx), false)?;
        assert_eq!(loaded.q_txs.len(), 1, "the index's own annotation");
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }

    /// IO-6, IO-9: the index must hold the GTF's transcripts, and a GTF must have some.
    #[test]
    fn pidx_of_another_gtf_and_unusable_gtfs_are_refused() -> Result<(), EvalError> {
        let (dir, fa, pidx, _) = annotated("gtf")?;
        let load =
            |gtf: &Path| load_or_build_spliced_index(&fa, Some(gtf), None, Some(&pidx), false);
        for (name, body) in [
            ("renamed_gene.gtf", TWO_EXONS.replace("G1", "G2")),
            ("other_strand.gtf", TWO_EXONS.replace("\t+\t", "\t-\t")),
            ("shifted.gtf", TWO_EXONS.replace("101", "108")),
        ] {
            let err = load_err(load(&write(&dir, name, &body)));
            assert!(
                err.contains("not built with the annotation"),
                "{name}: {err}"
            );
        }
        let commented = write(&dir, "commented.gtf", &format!("# a comment\n{TWO_EXONS}"));
        assert_eq!(load(&commented)?.q_txs.len(), 1);
        for body in [
            String::new(),
            TWO_EXONS.replace('\t', " "),
            TWO_EXONS.replace("chr1", "scaffold9"),
        ] {
            let bad = write(&dir, "unusable.gtf", &body);
            let err = load_err(load_or_build_spliced_index(
                &fa,
                Some(&bad),
                None,
                None,
                false,
            ));
            assert!(err.contains("no transcript on any contig"), "{err}");
        }
        let _ = std::fs::remove_dir_all(dir);
        Ok(())
    }
}
