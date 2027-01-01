//! The long-read half of `pulsar align`: align with an ID/QUAL spill, refine, phase, write the SAM.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Seek, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

use pulsar_core::aligner::{IndexedChrom, VariantSplicedIndex};
use pulsar_core::aligner_long::{LongReadAlignment, align_long_read};
use pulsar_core::aligner_long_cigar::format_long_sam_record_into;
use pulsar_core::aligner_long_seed::LongSeedIndex;
use pulsar_core::config::{CallPreset, LongReadPlatform, PulsarConfig, PulsarPreset};
use pulsar_core::index::rayon::{join, prelude::*};
use pulsar_core::phasing::{
    FlatQualBins, NativePhasingReport, phase_long_alignments_store,
    phase_long_alignments_store_with_quals,
};
use pulsar_core::qc_long::LongReadQcAccumulator;
use pulsar_core::quant::QuantTranscript;
use pulsar_core::splice_refine::{
    FusionCandidate, detect_fusions_and_circrna_store, refine_long_alignments_store,
};
use pulsar_eval::fusion_annot::FusionAnnot;
use pulsar_eval::load_or_build_spliced_index_with_vcf_sample;
use pulsar_eval::phasing_eval::write_optional_phasing_outputs;
use pulsar_eval::real_data::EvalError;
use pulsar_io::bai::check_contigs;
use pulsar_io::bam_sort_long::{
    DEFAULT_LONG_SPILL_BYTES, LongSortingBamWriter, encode_long_primary_record,
    encode_long_supp_record,
};
use pulsar_io::fastq::{LongFastqRecord, stream_long_fastq};
use pulsar_io::ga4gh::{extract_rg_id, extract_rg_sample, format_sam_header_with_rg_and_cl};
use pulsar_io::partial_file::{
    PartialFile, create_unlinked, empty_existing, scratch_path_in, write_output,
};
use pulsar_io::retry_io::RetryIo;
use pulsar_io::sha_writer::Sha256Writer;

use crate::align_args::{AlignOpts, prov_json};
use crate::cmd_align::{Aligned, map_file_err};
use crate::cmd_align_fusion::{
    cluster_fusions, finalize_rows_with_tol, format_fusion_tsv, format_supplementary,
    reported_candidates, sa_tags_by_read,
};
use crate::provenance::{format_sam_pg_line, written_digest_entry};
use crate::spilled_reads::SpilledReads;

#[path = "cmd_align_long_outputs.rs"]
mod outputs;

fn need_long_phasing(opts: &AlignOpts, cfg: &PulsarConfig) -> bool {
    opts.out_phased_vcf.is_some()
        || opts.out_asj.is_some()
        || (opts.out_counts.is_some() && cfg.align.ase_from_calls && opts.vcf.is_none())
}

fn is_ont_drna_preset(cfg: &PulsarConfig) -> bool {
    cfg.phasing
        .to_phasing_config_for_preset(&cfg.preset)
        .platform
        == Some(LongReadPlatform::OntDrna)
}

fn effective_long_config(opts: &AlignOpts, n_reads: usize) -> PulsarConfig {
    let mut eff_cfg = opts.config.clone();
    let preset_ph = PulsarPreset::parse(&eff_cfg.preset)
        .map_or_else(PulsarConfig::default, PulsarConfig::from_preset)
        .phasing;
    if need_long_phasing(opts, &eff_cfg)
        && n_reads <= 200
        && !opts.phasing_customized
        && eff_cfg.call_preset == CallPreset::Balanced
        && eff_cfg.phasing == preset_ph
    {
        eff_cfg.phasing.min_depth = 2;
        eff_cfg.phasing.min_alt_count = 1;
    }
    eff_cfg
}

fn check_long_count_annotations(
    opts: &AlignOpts,
    q_txs: &[QuantTranscript],
) -> Result<(), EvalError> {
    if let Some(cnt_p) = &opts.out_counts
        && q_txs.is_empty()
    {
        return Err(map_file_err(
            cnt_p,
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "--out-counts requires gene annotations: pass --gtf <genes.gtf> or a --index built with --gtf",
            ),
        ));
    }
    Ok(())
}

fn load_long_index(opts: &AlignOpts) -> Result<pulsar_eval::LoadedSplicedIndex, EvalError> {
    let mut loaded = load_or_build_spliced_index_with_vcf_sample(
        &opts.fasta,
        opts.gtf.as_deref(),
        opts.vcf.as_deref().map(|p| (p, opts.vcf_sample.as_deref())),
        opts.index.as_deref(),
        (opts.primary_only, opts.low_mem, true),
    )?;
    check_long_count_annotations(opts, &loaded.q_txs)?;
    if let (true, Some(p)) = (opts.write_bai, opts.out_bam.as_deref()) {
        check_contigs(&loaded.index.chroms).map_err(|e| map_file_err(p, e))?;
    }
    let dense = LongSeedIndex::build(&loaded.index, &loaded.txs);
    loaded.index.long_seeds = (!dense.is_empty()).then_some(dense);
    loaded.txs = Vec::new();
    Ok(loaded)
}

pub(crate) fn execute_long_align(opts: &AlignOpts) -> Result<Aligned, EvalError> {
    let mut loaded = load_long_index(opts)?;
    let (mut reads, mut alns, mut spill, qc_acc) = read_and_align_long(opts, &loaded.index)?;
    if pulsar_eval::mem_report::enabled() {
        let held = long_retained_bytes(&reads, &alns);
        pulsar_eval::mem_report::log_rss(&format!("long: after align ({held} B reads+alns)"));
    }
    // All reads are read; the fusion table below is the first file to be published.
    if let Some(p) = opts.sidecar_output().and_then(prov_json) {
        empty_existing(&p).map_err(|e| map_file_err(&p, e))?;
    }
    let eff_cfg = effective_long_config(opts, alns.len());
    if opts.out_fusions.is_none() {
        loaded.index.release_search_tables();
        pulsar_eval::mem_report::log_rss("long: after release_search_tables (pre-refine)");
        reads.reload()?;
    }
    let (fusions, n_fusion_calls) = refine_long_and_call_fusions(
        opts,
        (&loaded.index, &loaded.q_txs),
        &reads,
        &mut alns,
        spill.as_mut(),
    )?;
    if opts.out_fusions.is_some() {
        loaded.index.release_search_tables();
        pulsar_eval::mem_report::log_rss("long: after release_search_tables");
        reads.reload()?;
    }
    let ph_rep = need_long_phasing(opts, &eff_cfg)
        .then(|| {
            run_long_phasing(
                opts,
                &eff_cfg,
                &loaded.index,
                (&reads, spill.as_mut()),
                &mut alns,
            )
        })
        .transpose()?;
    let out_inputs = outputs::LongOutputInputs {
        index: &loaded.index,
        q_txs: &loaded.q_txs,
        snps: &loaded.snps,
        alns: &alns,
        ph_rep: ph_rep.as_ref(),
        n_fusion_calls,
    };
    outputs::write_long_table_and_qc_outputs(opts, &eff_cfg, &out_inputs, qc_acc)?;
    loaded.q_txs = Vec::new();
    let digests = write_long_alignment_outputs(
        opts,
        &eff_cfg,
        &loaded.index.chroms,
        (&reads, spill.as_mut()),
        (&alns, &sa_tags_by_read(&fusions)),
    )?;
    Ok((eff_cfg, digests))
}

fn run_long_phasing(
    opts: &AlignOpts,
    eff_cfg: &PulsarConfig,
    index: &VariantSplicedIndex,
    (reads, spill): (&SpilledReads, Option<&mut File>),
    alns: &mut [Option<LongReadAlignment>],
) -> Result<NativePhasingReport, EvalError> {
    let pcfg = eff_cfg
        .phasing
        .to_phasing_config_for_preset(&eff_cfg.preset);
    let ph_rep = if pcfg.platform == Some(LongReadPlatform::OntDrna)
        && let Some(sp) = spill
    {
        let quals = load_qual_bins_from_spill(sp, reads.offsets()).map_err(|e| {
            let p = opts
                .out_phased_vcf
                .as_deref()
                .or(opts.out_asj.as_deref())
                .unwrap_or(Path::new("-"));
            map_file_err(p, e)
        })?;
        let rep = phase_long_alignments_store_with_quals(index, reads, alns, Some(&quals), &pcfg);
        drop(quals);
        rep
    } else {
        phase_long_alignments_store(index, reads, alns, &pcfg)
    };
    pulsar_eval::mem_report::log_rss("long: after phasing");
    let contigs: Vec<_> = index
        .chroms
        .iter()
        .map(|c| (c.name.clone(), c.ref_seq.len()))
        .collect();
    let (vcf_p, asj_p) = (opts.out_phased_vcf.as_deref(), opts.out_asj.as_deref());
    let sample = opts
        .rg_line
        .as_deref()
        .and_then(extract_rg_sample)
        .unwrap_or_else(|| "SAMPLE".to_owned());
    write_optional_phasing_outputs(&contigs, &sample, &ph_rep, vcf_p, asj_p)?;
    Ok(ph_rep)
}

fn write_long_alignment_outputs(
    opts: &AlignOpts,
    eff_cfg: &PulsarConfig,
    contigs: &[IndexedChrom],
    (reads, mut spill): (&SpilledReads, Option<&mut File>),
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
) -> Result<Vec<crate::provenance::DigestEntry>, EvalError> {
    let mut digests = Vec::new();
    if let (Some(out_path), Some(sp)) = (&opts.out_sam, spill.as_deref_mut()) {
        let digest = write_long_sam_file(
            out_path,
            contigs,
            (reads, sp),
            (alns, sa_tags),
            (eff_cfg, opts.rg_line.as_deref()),
        )
        .map_err(|e| map_file_err(out_path, e))?;
        digests.extend(written_digest_entry(out_path, digest));
    }
    if let (Some(bam_path), Some(sp)) = (&opts.out_bam, spill) {
        let digest = write_long_bam_file(
            bam_path,
            contigs,
            (reads, sp),
            (alns, sa_tags),
            (eff_cfg, opts.rg_line.as_deref(), opts.write_bai),
        )
        .map_err(|e| map_file_err(bam_path, e))?;
        if let Some(d) = digest {
            digests.extend(written_digest_entry(bam_path, d));
        }
    }
    Ok(digests)
}

/// Stages 1-3 of the long-read refinement; with `--out-fusions` also the fusion detector (#364),
/// whose clustered calls go to the TSV; returns the calls of reads in a reported row (for `SA:Z`).
fn refine_long_and_call_fusions(
    opts: &AlignOpts,
    (index, q_txs): (&VariantSplicedIndex, &[QuantTranscript]),
    reads: &SpilledReads,
    alns: &mut [Option<LongReadAlignment>],
    spill: Option<&mut File>,
) -> Result<(Vec<FusionCandidate>, Option<u64>), EvalError> {
    let (Some(tsv_p), Some(spill)) = (&opts.out_fusions, spill) else {
        // Without --out-fusions skip the read-only fusion re-alignment (#338).
        let _ = refine_long_alignments_store(index, reads, alns);
        return Ok((Vec::new(), None));
    };
    let _ = refine_long_alignments_store(index, reads, alns);
    let spans = transcript_spans_by_chrom(index.chroms.len(), q_txs);
    let spans_opt = (!q_txs.is_empty()).then_some(spans.as_slice());
    let (fusions, _) =
        detect_fusions_and_circrna_store(index, reads, alns, &opts.config.align, spans_opt);
    reads.check()?;
    let names: Vec<&str> = index.chroms.iter().map(|c| c.name.as_str()).collect();
    let annot = FusionAnnot::new(names.len(), q_txs);
    let fcfg = opts.config.fusion;
    let rows = cluster_fusions(&fusions, fcfg.max_stray_anchor, 1);
    let rows = finalize_rows_with_tol(&rows, &annot, &names, fcfg.min_reads, fcfg.max_stray_anchor);
    let n_rows = u64::try_from(rows.len()).unwrap_or(u64::MAX);
    let wanted: BTreeSet<usize> = rows.iter().flat_map(|r| r.reads.iter().copied()).collect();
    let ids = read_spill_ids(spill, &wanted).map_err(|e| map_file_err(tsv_p, e))?;
    let tsv = format_fusion_tsv(&rows, &names, &ids, &annot);
    write_output(tsv_p, tsv).map_err(|e| map_file_err(tsv_p, e))?;
    Ok((reported_candidates(fusions, &rows), Some(n_rows)))
}

fn transcript_spans_by_chrom(n_chroms: usize, q_txs: &[QuantTranscript]) -> Vec<Vec<(u32, u32)>> {
    let mut by_chrom = vec![Vec::new(); n_chroms];
    for tx in q_txs {
        let (Some(&(first_s, _)), Some(&(_, last_e))) = (tx.exons.first(), tx.exons.last()) else {
            continue;
        };
        if let Some(list) = by_chrom.get_mut(usize::from(tx.chrom_id)) {
            list.push((first_s, last_e));
        }
    }
    for list in &mut by_chrom {
        list.sort_unstable();
        list.dedup();
    }
    by_chrom
}

/// Ids of the `wanted` reads (by input index) from one pass over the id/quality spill.
fn read_spill_ids(
    spill: &mut File,
    wanted: &BTreeSet<usize>,
) -> io::Result<BTreeMap<usize, String>> {
    let mut out = BTreeMap::new();
    let Some(&last) = wanted.last() else {
        return Ok(out);
    };
    spill.rewind()?;
    let mut r = BufReader::with_capacity(1 << 20, RetryIo::new(&mut *spill));
    let (mut id, mut qual) = (Vec::new(), Vec::new());
    for i in 0..=last {
        next_spill_field(&mut r, &mut id)?;
        next_spill_field(&mut r, &mut qual)?;
        if wanted.contains(&i) {
            out.insert(i, String::from_utf8_lossy(&id).into_owned());
        }
    }
    Ok(out)
}

type LongAligned = (
    SpilledReads,
    Vec<Option<LongReadAlignment>>,
    Option<File>,
    Option<LongReadQcAccumulator>,
);

/// Read the long-read FASTQs in chunks, aligning each chunk while the next one is parsed (the
/// alignment does not depend on the read count; only the phasing thresholds do). Sequences are
/// 4-bit packed in a flat store (#378); with `--out-sam` ids and qualities go to a spill file (#369).
fn read_and_align_long(
    opts: &AlignOpts,
    index: &VariantSplicedIndex,
) -> Result<LongAligned, EvalError> {
    let mut alns = Vec::new();
    let mut qc_acc = opts.out_qc.is_some().then(LongReadQcAccumulator::new);
    // The spill serves --out-sam, --out-bam, --out-fusions read ids (#364), and OntDrna 2-bit Q-bins.
    let drna_qual_spill = (need_long_phasing(opts, &opts.config)
        && is_ont_drna_preset(&opts.config))
    .then(|| {
        opts.out_phased_vcf
            .as_deref()
            .or(opts.out_asj.as_deref())
            .or(opts.out_counts.as_deref())
    })
    .flatten();
    let need_spill = opts
        .out_sam
        .as_deref()
        .or(opts.out_bam.as_deref())
        .or(opts.out_fusions.as_deref())
        .or(drna_qual_spill);
    let spill_err = |e| map_file_err(need_spill.unwrap_or(Path::new("-")), e);
    let tmp_dir = opts.config.tmp_dir.as_deref();
    let spill = need_spill.map(|out| open_id_qual_spill(out, tmp_dir));
    let mut spill = spill.transpose().map_err(spill_err)?;
    let read_file = need_spill.map(|out| open_spill(out, tmp_dir, "reads"));
    let mut reads = SpilledReads::new(read_file.transpose().map_err(spill_err)?);
    for fq_path in &opts.long_fqs {
        stream_long_fastq(fq_path, 16_384, |chunk| -> Result<(), EvalError> {
            let align = |r: &LongFastqRecord| {
                let mut aln = align_long_read(index, &r.seq, &opts.config.align);
                // held to the end of the run: drop the ~200 B/read of Vec growth slack (#369)
                if let Some(a) = aln.as_mut() {
                    a.cigar.shrink_to_fit();
                    a.spans.shrink_to_fit();
                    a.junctions.shrink_to_fit();
                }
                aln
            };
            let store = || {
                for r in &chunk {
                    if let Some(w) = spill.as_mut() {
                        write_id_qual(w, r).map_err(spill_err)?;
                    }
                    reads.push(&r.seq);
                }
                reads.flush(false)
            };
            // storing is serial: one thread does it while the others align
            let (stored, ()) = join(store, || alns.par_extend(chunk.par_iter().map(align)));
            stored?;
            if let Some(qc) = qc_acc.as_mut() {
                let pairs: Vec<(&[u8], &[u8])> = chunk
                    .iter()
                    .map(|r| (r.seq.as_slice(), r.qual.as_slice()))
                    .collect();
                qc.observe_chunk(&pairs);
            }
            Ok(())
        })?;
    }
    let spill = spill.map(|w| w.into_inner().map(RetryIo::into_inner));
    let spill = spill.transpose().map_err(|e| spill_err(e.into_error()))?;
    reads.flush(true)?;
    Ok((reads, alns, spill, qc_acc))
}

/// One record of the spill file that the SAM writer reads back.
fn write_id_qual(w: &mut impl Write, r: &LongFastqRecord) -> io::Result<()> {
    let rec = [r.id.as_bytes(), b"\n", &r.qual, b"\n"];
    rec.iter().try_for_each(|b| w.write_all(b))
}

static SPILL_SEQ: AtomicU64 = AtomicU64::new(0);

/// An unlinked read-write spill file in `tmp_dir` when set, otherwise next to the output (or the
/// temp dir for `/dev/stdout`).
fn open_spill(out: &Path, tmp_dir: Option<&Path>, kind: &str) -> io::Result<File> {
    let seq = SPILL_SEQ.fetch_add(1, Ordering::Relaxed);
    let tag = format!("pulsar-{kind}.{}.{seq}", std::process::id());
    create_unlinked(&scratch_path_in(out, tmp_dir, &tag))
}

/// The spill file for the SAM-only read ids and qualities.
fn open_id_qual_spill(
    out_sam: &Path,
    tmp_dir: Option<&Path>,
) -> io::Result<BufWriter<RetryIo<File>>> {
    let f = open_spill(out_sam, tmp_dir, "idqual")?;
    Ok(BufWriter::with_capacity(1 << 20, RetryIo::new(f)))
}

/// Reload 2-bit base-quality bins from the id/quality spill, sharing `SpilledReads::offsets`.
fn load_qual_bins_from_spill<'a>(
    spill: &mut File,
    offsets: &'a [u64],
) -> io::Result<FlatQualBins<'a>> {
    let mut bins = FlatQualBins::new(offsets);
    for_each_spill_batch(spill, offsets.len().saturating_sub(1), |base, batch| {
        let quals: Vec<&[u8]> = batch.iter().map(|(_, q)| q.as_slice()).collect();
        bins.set_read_quals(base, &quals);
        Ok(())
    })?;
    Ok(bins)
}

/// The next `\n`-terminated spill field into `buf` (without the `\n`).
fn next_spill_field(r: &mut impl BufRead, buf: &mut Vec<u8>) -> io::Result<()> {
    buf.clear();
    if r.read_until(b'\n', buf)? == 0 || buf.pop() != Some(b'\n') {
        let msg = "truncated read id/quality spill file";
        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
    }
    Ok(())
}

/// Heap and inline bytes held by the long reads and their alignments until SAM output
/// (`PULSAR_MEM_REPORT`, #369).
fn long_retained_bytes(reads: &SpilledReads, alns: &[Option<LongReadAlignment>]) -> usize {
    use pulsar_core::splicing::{AlignedSpan, CandidateJunction};
    let aln_heap = |a: &LongReadAlignment| {
        a.cigar.capacity() * size_of::<u32>()
            + a.spans.capacity() * size_of::<AlignedSpan>()
            + a.junctions.capacity() * size_of::<CandidateJunction>()
    };
    reads.heap_bytes() + size_of_val(alns) + alns.iter().flatten().map(aln_heap).sum::<usize>()
}

const LONG_SAM_BATCH: usize = 4_096;
const LONG_SAM_SUB_CHUNK: usize = 256;

fn format_long_sam_batch(
    base: usize,
    batch: &[(Vec<u8>, Vec<u8>)],
    reads: &SpilledReads,
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
    (contigs, rg): (&[IndexedChrom], &str),
) -> Vec<Vec<u8>> {
    batch
        .par_chunks(LONG_SAM_SUB_CHUNK)
        .enumerate()
        .map_init(
            || (Vec::new(), String::with_capacity(4096)),
            |(seq, line), (chunk_idx, sub)| {
                let mut out = Vec::with_capacity(sub.len() * 512);
                let start = base + chunk_idx * LONG_SAM_SUB_CHUNK;
                for (off, (id, qual)) in sub.iter().enumerate() {
                    let idx = start + off;
                    reads.decode_into(idx, seq);
                    let _ = write_long_sam_line(
                        &mut out,
                        line,
                        (&String::from_utf8_lossy(id), seq, qual),
                        alns[idx].as_ref(),
                        (contigs, rg, sa_tags.get(&idx).copied()),
                    );
                }
                out
            },
        )
        .collect()
}

type SpillBatch = Vec<(Vec<u8>, Vec<u8>)>;

/// The next `len` id/quality records into `batch`, reusing its buffers.
fn read_spill_batch(r: &mut impl BufRead, batch: &mut SpillBatch, len: usize) -> io::Result<()> {
    batch.resize_with(len, Default::default);
    for (id, qual) in batch {
        next_spill_field(r, id)?;
        next_spill_field(r, qual)?;
    }
    Ok(())
}

/// Call `on_batch` for each batch of spilled records in input order, reading the next one meanwhile.
fn for_each_spill_batch(
    spill: &mut File,
    total: usize,
    mut on_batch: impl FnMut(usize, &[(Vec<u8>, Vec<u8>)]) -> io::Result<()> + Send,
) -> io::Result<()> {
    spill.rewind()?;
    let mut r = BufReader::with_capacity(1 << 20, RetryIo::new(&mut *spill));
    let len_at = |base: usize| LONG_SAM_BATCH.min(total.saturating_sub(base));
    let (mut batch, mut next) = (SpillBatch::new(), SpillBatch::new());
    read_spill_batch(&mut r, &mut batch, len_at(0))?;
    for base in (0..total).step_by(LONG_SAM_BATCH) {
        let (done, read) = join(
            || on_batch(base, &batch),
            || read_spill_batch(&mut r, &mut next, len_at(base + LONG_SAM_BATCH)),
        );
        done.and(read)?;
        std::mem::swap(&mut batch, &mut next);
    }
    Ok(())
}

fn write_long_sam_file(
    out_path: &Path,
    contigs: &[IndexedChrom],
    (reads, spill): (&SpilledReads, &mut File),
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
    (cfg, rg_line): (&PulsarConfig, Option<&str>),
) -> io::Result<(String, u64)> {
    // Written to `<out>.partial` and renamed when complete, so a failed run leaves no SAM (#371).
    let partial = PartialFile::for_output(out_path)?;
    let write_to = partial.as_ref().map_or(out_path, PartialFile::path);
    // Hashed while written, so the provenance sidecar does not re-read a multi-GB SAM.
    let mut writer = Sha256Writer::new(BufWriter::with_capacity(
        4 << 20,
        RetryIo::new(File::create(write_to)?),
    ))?;
    let args: Vec<String> = std::env::args().collect();
    let pg_line = format_sam_pg_line(cfg, &args);
    let hdr = format_sam_header_with_rg_and_cl(
        contigs,
        env!("CARGO_PKG_VERSION"),
        rg_line,
        Some(&pg_line),
    );
    writer.write_all(hdr.as_bytes())?;
    let rg = rg_line
        .and_then(extract_rg_id)
        .filter(|s| !s.is_empty())
        .map(|id| format!("\tRG:Z:{id}"))
        .unwrap_or_default();
    for_each_spill_batch(spill, alns.len(), |base, batch| {
        for part in format_long_sam_batch(base, batch, reads, (alns, sa_tags), (contigs, &rg)) {
            writer.write_all(&part)?;
        }
        Ok(())
    })?;
    let (file, sha, bytes) = writer.finish()?; // finish flushes the BufWriter
    drop(file); // closed before the rename
    if let Some(p) = partial {
        p.commit()?;
    }
    Ok((sha, bytes))
}

type EncodedLongRec = ((u8, u32, u64, bool), Vec<u8>);

fn encode_long_bam_batch(
    base: usize,
    batch: &[(Vec<u8>, Vec<u8>)],
    reads: &SpilledReads,
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
    (names, cids, rg_id): (&[&str], &BTreeMap<String, u8>, Option<&str>),
) -> io::Result<Vec<Vec<EncodedLongRec>>> {
    batch
        .par_chunks(LONG_SAM_SUB_CHUNK)
        .enumerate()
        .map_init(
            || (Vec::new(), Vec::new()),
            |(seq, rec), (chunk_idx, sub)| {
                let mut out = Vec::with_capacity(sub.len());
                let start = base + chunk_idx * LONG_SAM_SUB_CHUNK;
                for (off, (id, qual)) in sub.iter().enumerate() {
                    let idx = start + off;
                    let r_idx = u64::try_from(idx).map_err(io::Error::other)?;
                    reads.decode_into(idx, seq);
                    let qname = String::from_utf8_lossy(id);
                    let (aln, sa) = (alns[idx].as_ref(), sa_tags.get(&idx).copied());
                    let key = encode_long_primary_record(
                        rec,
                        (&qname, seq, qual),
                        aln,
                        (sa, rg_id),
                        r_idx,
                    )?;
                    out.push((key, rec.clone()));
                    if let (Some(a), Some(sa_s)) = (aln.filter(|a| !a.spans.is_empty()), sa)
                        && let Some(sk) = encode_long_supp_record(
                            rec,
                            (&qname, a, sa_s),
                            (names, cids),
                            rg_id,
                            r_idx,
                        )?
                    {
                        out.push((sk, rec.clone()));
                    }
                }
                Ok(out)
            },
        )
        .collect()
}

fn write_long_bam_file(
    out_path: &Path,
    contigs: &[IndexedChrom],
    (reads, spill): (&SpilledReads, &mut File),
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
    (cfg, rg_line, write_bai): (&PulsarConfig, Option<&str>, bool),
) -> io::Result<Option<(String, u64)>> {
    let args: Vec<String> = std::env::args().collect();
    let pg_line = format_sam_pg_line(cfg, &args);
    let mut writer = LongSortingBamWriter::create_with_scratch(
        out_path,
        contigs,
        (rg_line, Some(&pg_line)),
        DEFAULT_LONG_SPILL_BYTES,
        cfg.tmp_dir.as_deref(),
    )
    .map_err(io::Error::other)?
    .with_bai(write_bai);
    let names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let cids = writer.contig_ids().clone();
    let rg_id = writer.rg_id().map(str::to_owned);
    for_each_spill_batch(spill, alns.len(), |base, batch| {
        let parts = encode_long_bam_batch(
            base,
            batch,
            reads,
            (alns, sa_tags),
            (&names, &cids, rg_id.as_deref()),
        )?;
        for (key, rec) in parts.into_iter().flatten() {
            writer.push_encoded(key, &rec)?;
        }
        Ok(())
    })?;
    writer.finish()
}

fn write_long_sam_line<W: Write>(
    w: &mut W,
    line: &mut String,
    read: (&str, &[u8], &[u8]),
    aln: Option<&LongReadAlignment>,
    (contigs, rg, sa_tag): (&[IndexedChrom], &str, Option<&str>),
) -> io::Result<()> {
    use std::fmt::Write as _;
    let (qname, seq, qual) = read;
    if let Some(a) = aln {
        let rname = contigs
            .get(usize::from(a.chrom_id))
            .map_or("*", |c| c.name.as_str());
        format_long_sam_record_into(line, read, a, rname, (1, 1));
    } else {
        line.clear();
        let seq_str = String::from_utf8_lossy(if seq.is_empty() { b"*" } else { seq });
        let qual_str = if qual.len() == seq.len() && !qual.is_empty() {
            String::from_utf8_lossy(qual)
        } else {
            std::borrow::Cow::Borrowed("*")
        };
        let _ = write!(
            line,
            "{qname}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq_str}\t{qual_str}\tNH:i:0"
        );
    }
    if let Some(sa) = sa_tag
        && let Some(supp) = format_supplementary(line, sa)
    {
        writeln!(w, "{line}\t{sa}{rg}")?;
        return writeln!(w, "{supp}{rg}");
    }
    writeln!(w, "{line}{rg}")
}

#[cfg(test)]
#[path = "cmd_align_long_tests.rs"]
mod tests;
