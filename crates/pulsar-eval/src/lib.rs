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
use pulsar_core::realign::RealignTier;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand, SpliceTensorShard,
};
use pulsar_io::error::IoError;
use pulsar_io::fasta::{FastaContig, read_fasta};
pub use pulsar_io::fastq::{FastqPair, for_each_paired_fastq_chunk_with_ids};
use pulsar_io::ga4gh::format_sam_header_with_rg_and_cl;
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
    let mut contigs: Vec<IndexContig> = fa_contigs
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
    for c in &mut contigs {
        c.seq = Vec::new();
    }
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
    // shortcut: copy mmap slices into owned Vecs until PulsarHashIndex supports borrowed storage
    let hash_index = PulsarHashIndex {
        primary: pri.to_vec(),
        overflow: ov.to_vec(),
    };
    let total_seeds = usize::try_from(hdr.total_seeds).unwrap_or(usize::MAX);
    let index =
        VariantSplicedIndex::try_from_prebuilt_hash(contigs, snps, txs, hash_index, total_seeds)?;
    Ok(index)
}

pub(crate) fn select_chunk_mates<'a>(
    m1: Option<&'a MateAlignment>,
    m2: Option<&'a MateAlignment>,
    cfg: &AlignConfig,
) -> Option<(Option<&'a MateAlignment>, Option<&'a MateAlignment>)> {
    match (m1, m2) {
        (Some(a), Some(b)) if a.is_proper_pair_with_max(b, cfg.max_intron_len as usize) => {
            Some((Some(a), Some(b)))
        }
        (Some(a), Some(b)) => {
            let key_a = (a.edit_distance, a.soft_clipped, !(a.alt_matches & 0x7F));
            let key_b = (b.edit_distance, b.soft_clipped, !(b.alt_matches & 0x7F));
            if key_a <= key_b {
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

fn spans_cover_het_snp(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    spans: &[AlignedSpan],
) -> bool {
    if [mates.0, mates.1]
        .into_iter()
        .flatten()
        .any(|m| (m.alt_matches & 0x80) != 0)
    {
        return true;
    }
    let Some(c) = index
        .chroms
        .get(usize::from(chrom_id))
        .filter(|c| !c.alt_seq.is_empty())
    else {
        return false;
    };
    let mut dedup = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
    let mut d_cnt = 0usize;
    for &sp in spans {
        if sp.start >= sp.end {
            continue;
        }
        if let Some(prev) = dedup[..d_cnt]
            .iter_mut()
            .find(|p| sp.start <= p.end && sp.end >= p.start)
        {
            prev.start = prev.start.min(sp.start);
            prev.end = prev.end.max(sp.end);
        } else {
            dedup[d_cnt] = sp;
            d_cnt += 1;
        }
    }
    let n = c.ref_seq.len().min(c.alt_seq.len());
    dedup[..d_cnt].iter().any(|sp| {
        let (lo, hi) = ((sp.start as usize).min(n), (sp.end as usize).min(n));
        (lo..hi).any(|p| !c.ref_seq[p].eq_ignore_ascii_case(&c.alt_seq[p]))
    })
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
        summary.tier0_verifications += usize::from(mate.tier == RealignTier::Tier0HammingVcf);
        for &sp in mate.spans_slice() {
            spans[s_cnt] = sp;
            s_cnt += 1;
        }
        for &jn in mate.junctions_slice() {
            juncs[j_cnt] = jn;
            j_cnt += 1;
        }
        alt_hits += u16::from(mate.alt_matches & 0x7F);
        best_ed = best_ed.min(mate.edit_distance);
    }
    if s_cnt == 0 {
        return None;
    }
    let start = spans[..s_cnt].iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans[..s_cnt].iter().map(|s| s.end).max().unwrap_or(start);
    let hap = if alt_hits > 0 {
        HaplotypeTag::AltH1
    } else if spans_cover_het_snp(index, chrom_id, mates, &spans[..s_cnt]) {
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

#[expect(clippy::cast_precision_loss, reason = "small index fits in f64")]
pub(crate) fn ln_gamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 1.0 {
        return ln_gamma(x + 1.0) - x.max(1e-300).ln();
    }
    let (z, mut sum) = (x - 1.0, COEFFS[0]);
    for (i, &c) in COEFFS[1..].iter().enumerate() {
        sum += c / (z + ((i + 1) as f64));
    }
    let t = z + 7.5;
    0.5 * (2.0 * core::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

#[inline]
pub(crate) fn log_sum_exp(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    if hi == f64::NEG_INFINITY {
        hi
    } else {
        hi + (-(a - b).abs()).exp().ln_1p()
    }
}
