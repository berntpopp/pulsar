//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`), real-data
//! human RNA-seq + VCF + Intron-Jaccard Beta-Binomial Screen validation (`H5`, `H7`, `H8`), and 20-sample whole-genome cohort benchmarks (`H9`).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, FragmentLocus, IndexContig, IndexSnp, IndexTranscript,
    MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, PulsarHashIndex, VariantSplicedIndex,
};
use pulsar_core::quant::QuantTranscript;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand, SpliceTensorShard,
};
use pulsar_io::error::IoError;
use pulsar_io::fasta::{FastaContig, read_fasta};
pub use pulsar_io::fastq::{FastqPair, for_each_paired_fastq_chunk_with_ids};
use pulsar_io::ga4gh::format_sam_header;
use pulsar_io::hugepage::{MmapFile, view_pidx_tables};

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

/// Loaded reference contigs, annotations, and [`VariantSplicedIndex`] ready for alignment.
#[derive(Debug)]
pub struct LoadedSplicedIndex {
    pub fa_contigs: Vec<FastaContig>,
    pub contigs: Vec<IndexContig>,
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
    check_exists(fasta)?;
    let mut fa_contigs = read_fasta(fasta)?;
    if primary_only {
        fa_contigs.retain(|c| is_primary_contig_name(&c.name));
    }
    let contigs: Vec<IndexContig> = fa_contigs
        .iter()
        .map(|c| IndexContig {
            name: c.name.clone(),
            seq: c.seq.clone(),
        })
        .collect();
    let map = build_chrom_lookup(&contigs);
    let (txs, q_txs) = gtf.map_or(Ok((Vec::new(), Vec::new())), |p| load_transcripts(p, &map))?;
    let snps = vcf.map_or(Ok(Vec::new()), |p| load_snps(p, &map))?;
    let t0 = Instant::now();
    let index = match pidx_path {
        Some(pidx) => load_index_from_pidx(pidx, &contigs, &snps, &txs)?,
        None => VariantSplicedIndex::try_build(&contigs, &snps, &txs)?,
    };
    let build_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(LoadedSplicedIndex {
        fa_contigs,
        contigs,
        index,
        txs,
        q_txs,
        snps,
        build_ms,
    })
}

fn load_index_from_pidx(
    pidx: &Path,
    contigs: &[IndexContig],
    snps: &[IndexSnp],
    txs: &[IndexTranscript],
) -> Result<VariantSplicedIndex, EvalError> {
    let mmap = MmapFile::open_huge(pidx).map_err(|source| {
        EvalError::Io(IoError::File {
            path: pidx.to_path_buf(),
            source,
        })
    })?;
    let (hdr, pri, ov, _) = view_pidx_tables(&mmap).map_err(|source| {
        EvalError::Io(IoError::File {
            path: pidx.to_path_buf(),
            source,
        })
    })?;
    // shortcut: copy mmap slices into owned Vecs until PulsarHashIndex supports borrowed storage
    let hash_index = PulsarHashIndex {
        primary: pri.to_vec(),
        overflow: ov.to_vec(),
    };
    let total_seeds = usize::try_from(hdr.total_seeds).unwrap_or(usize::MAX);
    let index =
        VariantSplicedIndex::try_from_prebuilt_hash(contigs, snps, txs, hash_index, total_seeds)?;
    let expected_blocks: u64 = index.chroms.iter().map(|c| c.blocks.len() as u64).sum();
    if hdr.num_blocks != expected_blocks {
        return Err(EvalError::Io(IoError::Parse {
            path: pidx.to_path_buf(),
            detail: format!(
                "pidx block count mismatch: pidx has {}, FASTA has {expected_blocks}",
                hdr.num_blocks
            ),
        }));
    }
    Ok(index)
}

pub(crate) fn select_chunk_mates<'a>(
    m1: Option<&'a MateAlignment>,
    m2: Option<&'a MateAlignment>,
    cfg: &AlignConfig,
) -> Option<(Option<&'a MateAlignment>, Option<&'a MateAlignment>)> {
    match (m1, m2) {
        (Some(a), Some(b))
            if a.chrom_id == b.chrom_id
                && a.end_pos()
                    .max(b.end_pos())
                    .saturating_sub(a.start_pos().min(b.start_pos()))
                    <= cfg.max_intron_len.saturating_add(4_000) =>
        {
            Some((Some(a), Some(b)))
        }
        (Some(a), Some(b)) => {
            if a.edit_distance <= b.edit_distance {
                Some((Some(a), None))
            } else {
                Some((None, Some(b)))
            }
        }
        (Some(a), None) => Some((Some(a), None)),
        (None, Some(b)) => Some((None, Some(b))),
        (None, None) => None,
    }
}

pub(crate) fn record_mates_into_summary(
    index: &VariantSplicedIndex,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    shard: &mut SpliceTensorShard,
    summary: &mut AlignBatchSummary,
) -> Option<FragmentLocus> {
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
    let mut juncs = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS * 2];
    let (mut s_cnt, mut j_cnt, mut alt_hits, mut best_ed, mut chrom_id) =
        (0usize, 0usize, 0u16, u8::MAX, 0u8);
    for mate in [mates.0, mates.1].into_iter().flatten() {
        chrom_id = mate.chrom_id;
        for &sp in mate.spans_slice() {
            spans[s_cnt] = sp;
            s_cnt += 1;
        }
        for &jn in mate.junctions_slice() {
            juncs[j_cnt] = jn;
            j_cnt += 1;
        }
        alt_hits += u16::from(mate.alt_matches);
        best_ed = best_ed.min(mate.edit_distance);
    }
    if s_cnt == 0 {
        return None;
    }
    let start = spans[..s_cnt].iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans[..s_cnt].iter().map(|s| s.end).max().unwrap_or(start);
    let hap = if alt_hits > 0 {
        HaplotypeTag::AltH1
    } else if index.chroms.get(usize::from(chrom_id)).is_some_and(|c| {
        !c.alt_seq.is_empty()
            && spans[..s_cnt].iter().any(|sp| {
                (sp.start..sp.end).any(|p| c.ref_seq.get(p as usize) != c.alt_seq.get(p as usize))
            })
    }) {
        HaplotypeTag::RefH2
    } else {
        HaplotypeTag::Unknown
    };
    summary.mapped_fragments += 1;
    summary.spliced_fragments += usize::from(j_cnt > 0);
    summary.vcf_alt_phased_fragments += usize::from(hap == HaplotypeTag::AltH1);
    shard.observe_raw(chrom_id, hap, &spans[..s_cnt], &juncs[..j_cnt]);
    Some(FragmentLocus {
        chrom_id,
        start,
        end,
        edit_distance: best_ed,
        is_spliced: j_cnt > 0,
    })
}

pub(crate) fn open_sam_writer(
    sam_p: &Path,
    fa_contigs: &[FastaContig],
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
    let hdr = format_sam_header(fa_contigs, env!("CARGO_PKG_VERSION"));
    w.write_all(hdr.as_bytes()).map_err(|source| {
        EvalError::Io(IoError::File {
            path: sam_p.to_path_buf(),
            source,
        })
    })?;
    if let Some(rg) = rg_line {
        writeln!(w, "{}", rg.replace("\\t", "\t")).map_err(|source| {
            EvalError::Io(IoError::File {
                path: sam_p.to_path_buf(),
                source,
            })
        })?;
    }
    if let Some(pg) = pg_line {
        writeln!(w, "{pg}").map_err(|source| {
            EvalError::Io(IoError::File {
                path: sam_p.to_path_buf(),
                source,
            })
        })?;
    }
    Ok(w)
}
