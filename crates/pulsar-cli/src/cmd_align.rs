//! Implementation of `pulsar index` and streaming `pulsar align` subcommands (`#16`, `#17`, `#19`).
// loc-allow: align CLI subcommand and argument parser

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Seek, Write};
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{IndexedChrom, VariantSplicedIndex};
use pulsar_core::aligner_long::{LongReadAlignment, align_long_read};
use pulsar_core::aligner_long_cigar::format_long_sam_record_into;
use pulsar_core::aligner_long_seed::LongSeedIndex;
use pulsar_core::config::{PhasingParams, PulsarConfig, PulsarPreset};
use pulsar_core::index::rayon::ThreadPoolBuilder;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::phasing::phase_long_alignments_store;
use pulsar_core::quant::QuantTranscript;
use pulsar_core::seq_flat::FlatSeqStore;
use pulsar_core::splice_refine::{
    FusionCandidate, detect_fusions_and_circrna_store, refine_long_alignments_store,
};
use pulsar_eval::custom_bench::OutputDigests;
use pulsar_eval::fusion_annot::FusionAnnot;
use pulsar_eval::load_or_build_spliced_index_with_vcf_sample;
use pulsar_eval::phasing_eval::write_optional_phasing_outputs;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, EvalError, run_custom_genome_benchmark};
use pulsar_io::error::IoError;
use pulsar_io::fastq::{LongFastqRecord, stream_long_fastq};
use pulsar_io::ga4gh::{extract_rg_id, extract_rg_sample, format_sam_header_with_rg_and_cl};
use pulsar_io::partial_file::{PartialFile, is_special_file, write_output};
use pulsar_io::retry_io::RetryIo;
use pulsar_io::sha_writer::Sha256Writer;

use crate::align_args::{AlignOpts, IndexOpts, create_parents, ext_of};
use crate::cmd_align_fusion::{
    FUSION_BP_TOL, cluster_fusions, finalize_rows, format_fusion_tsv, format_supplementary,
    reported_candidates, sa_tags_by_read, write_sr_fusions,
};

use crate::provenance::{
    DigestEntry, current_unix_secs, format_sam_pg_line, spawn_input_digests,
    write_provenance_sidecars_with_io, written_digest_entry,
};

/// Run `f` inside a Rayon thread pool sized to `threads` (`0` uses global Rayon pool).
pub(crate) fn run_with_threads<R: Send>(
    threads: usize,
    f: impl FnOnce() -> R + Send,
) -> io::Result<R> {
    if threads > 0 {
        let pool = ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(io::Error::other)?;
        Ok(pool.install(f))
    } else {
        Ok(f())
    }
}

fn map_file_err(path: &Path, source: io::Error) -> EvalError {
    EvalError::Io(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

/// Execute `pulsar index` (`#16`, `#17`, `#19`).
pub(crate) fn execute_index(opts: &IndexOpts) -> Result<(), EvalError> {
    let started_unix = current_unix_secs();
    let t0 = Instant::now();
    run_with_threads(opts.threads, || {
        let cfg = PulsarConfig {
            threads: pulsar_core::index::rayon::current_num_threads(),
            ..PulsarConfig::default()
        };
        let loaded = load_or_build_spliced_index_with_vcf_sample(
            &opts.fasta,
            opts.gtf.as_deref(),
            opts.vcf.as_deref().map(|p| (p, opts.vcf_sample.as_deref())),
            None,
            (opts.primary_only, opts.low_mem, false),
        )?;
        create_parents([opts.output.as_path()])?;
        pulsar_eval::save_spliced_index_pidx(
            &opts.output,
            &loaded.index,
            opts.gtf.as_deref(),
            &loaded.q_txs,
        )
        .map_err(|e| map_file_err(&opts.output, e))?;
        let mut inputs: Vec<&Path> = vec![opts.fasta.as_path()];
        inputs.extend(opts.gtf.as_deref());
        inputs.extend(opts.vcf.as_deref());
        write_provenance_sidecars_with_io::<&Path, &Path>(
            &opts.output,
            (&inputs, &[], (&[], &[])),
            "index",
            &cfg,
            (started_unix, t0.elapsed().as_secs_f64()),
        )
        .map_err(|e| map_file_err(&opts.output, e))?;
        Ok(())
    })
    .map_err(|e| map_file_err(&opts.output, e))?
}

/// Tell users of `.cram` names what the file is.
#[expect(clippy::print_stderr, reason = "user-facing warning on CLI")]
fn warn_pcrm_name(opts: &AlignOpts) {
    if let Some(cram_p) = opts.out_cram.as_deref().filter(|p| ext_of(p) == "cram") {
        eprintln!(
            "[pulsar::warning] Writing PULSAR PCRM columnar container to '{}'. \
             Note: PCRM is PULSAR's native reference-compressed format, not GA4GH CRAM 3.0. \
             Use .pcrm extension or output .bam for standard tools.",
            cram_p.display()
        );
    }
}

/// Execute `pulsar align` (`#16`, `#17`, `#19`).
pub(crate) fn execute_align(opts: &AlignOpts) -> Result<(), EvalError> {
    // The sidecars extend the first path.
    let mut output_paths: Vec<&Path> = opts.sidecar_output().into_iter().collect();
    let all = opts.outputs().into_iter().map(|o| o.1);
    output_paths.extend(all.filter(|p| !p.starts_with("/dev")));
    create_parents(output_paths.iter().copied())?;
    warn_pcrm_name(opts);
    let started_unix = current_unix_secs();
    let t0 = Instant::now();
    let input_paths: Vec<&Path> = opts.inputs().into_iter().map(|i| i.1).collect();
    // No output means no sidecar, so nothing to hash; a quarter of --threads hashes (1..=4).
    let workers = opts.config.threads.div_ceil(4).clamp(1, 4);
    let pre_digests = (!output_paths.is_empty())
        .then(|| spawn_input_digests(&input_paths, workers))
        .flatten();
    run_with_threads(opts.config.threads, || {
        let (eff_cfg, out_digests) = if opts.long_fqs.is_empty() {
            execute_short_align(opts)?
        } else {
            execute_long_align(opts)?
        };
        if let Some(&out) = output_paths.first() {
            let wall_s = t0.elapsed().as_secs_f64(); // before waiting for any unfinished prehash
            // A panicked prehash leaves its inputs to the end-of-run digest.
            let pre = pre_digests.and_then(|h| h.join().ok()).unwrap_or_default();
            let pre = (&pre[..], &out_digests[..]);
            write_provenance_sidecars_with_io(
                out,
                (&input_paths, &output_paths, pre),
                "align",
                &eff_cfg,
                (started_unix, wall_s),
            )
            .map_err(|e| map_file_err(out, e))?;
        }
        Ok(())
    })
    .map_err(|e| map_file_err(&opts.fasta, e))?
}

/// The effective config and the alignment outputs' digest entries for the provenance sidecar.
fn execute_short_align(opts: &AlignOpts) -> Result<(PulsarConfig, Vec<DigestEntry>), EvalError> {
    let args: Vec<String> = std::env::args().collect();
    let mut align_cfg = opts.config.align;
    let out_cfg = opts.config.outlier.to_fraser2_config();
    if (align_cfg.jaccard_pseudocount - pulsar_core::splicing::DEFAULT_JACCARD_PSEUDOCOUNT).abs()
        < f64::EPSILON
    {
        align_cfg.jaccard_pseudocount = out_cfg.pseudocount;
    }
    if opts.config.splice_tensor.min_anchor
        != pulsar_core::splicing::SpliceTensorConfig::default().min_anchor
    {
        align_cfg.min_splice_anchor = opts.config.splice_tensor.min_anchor;
    }
    let spec = CustomGenomeBenchSpec {
        align_cfg,
        pg_line: Some(format_sam_pg_line(&opts.config, &args)),
        ..opts.run_spec()
    };
    let (report, mut records) = run_custom_genome_benchmark(&spec)?;
    pulsar_eval::mem_report::log_rss("after align");
    if let (Some(p), Some(ev)) = (&opts.out_fusions, &report.sr_fusions) {
        let min_reads = opts.fusion_min_reads.unwrap_or(2);
        write_sr_fusions(p, ev, min_reads).map_err(|e| map_file_err(p, e))?;
    }
    if let Some(fr_p) = &opts.out_fraser
        && opts.config.outlier != pulsar_core::config::OutlierParams::default()
    {
        records.retain(|r| r.total_denom >= out_cfg.min_coverage);
        write_output(fr_p, pulsar_io::ga4gh::format_fraser2_tsv(&records))
            .map_err(|e| map_file_err(fr_p, e))?;
    }
    Ok((
        opts.config.clone(),
        written_digests(opts, report.out_digests),
    ))
}

/// The digests of the alignment outputs, taken while they were written.
fn written_digests(opts: &AlignOpts, d: OutputDigests) -> Vec<DigestEntry> {
    let written = [
        (&opts.out_sam, d.sam),
        (&opts.out_bam, d.bam),
        (&opts.out_cram, d.cram),
    ];
    written
        .into_iter()
        .filter_map(|(p, d)| written_digest_entry(p.as_deref()?, d?))
        .collect()
}

fn effective_long_config(opts: &AlignOpts, n_reads: usize) -> PulsarConfig {
    let mut eff_cfg = opts.config.clone();
    let def_ph = PhasingParams::default();
    if (opts.out_phased_vcf.is_some() || opts.out_asj.is_some())
        && n_reads <= 200
        && (eff_cfg.phasing.min_depth, eff_cfg.phasing.min_alt_count)
            == (def_ph.min_depth, def_ph.min_alt_count)
    {
        eff_cfg.phasing.min_depth = 2;
        eff_cfg.phasing.min_alt_count = 1;
    }
    eff_cfg
}

fn execute_long_align(opts: &AlignOpts) -> Result<(PulsarConfig, Vec<DigestEntry>), EvalError> {
    let mut loaded = load_or_build_spliced_index_with_vcf_sample(
        &opts.fasta,
        opts.gtf.as_deref(),
        opts.vcf.as_deref().map(|p| (p, opts.vcf_sample.as_deref())),
        opts.index.as_deref(),
        (opts.primary_only, opts.low_mem, true),
    )?;
    let dense = LongSeedIndex::build(&loaded.index, &loaded.txs);
    loaded.index.long_seeds = (!dense.is_empty()).then_some(dense);
    loaded.txs = Vec::new();
    let (reads, mut alns, mut spill) = read_and_align_long(opts, &loaded.index)?;
    if pulsar_eval::mem_report::enabled() {
        let held = long_retained_bytes(&reads, &alns);
        pulsar_eval::mem_report::log_rss(&format!("long: after align ({held} B reads+alns)"));
    }
    let eff_cfg = effective_long_config(opts, reads.len());
    let fusions = refine_long_and_call_fusions(
        opts,
        (&loaded.index, &loaded.q_txs),
        &reads,
        &mut alns,
        spill.as_mut(),
    )?;
    loaded.q_txs = Vec::new();
    loaded.index.release_search_tables();
    pulsar_eval::mem_report::log_rss("long: after release_search_tables");
    if opts.out_phased_vcf.is_some() || opts.out_asj.is_some() {
        let mut pcfg = eff_cfg.phasing.to_phasing_config();
        pcfg.allow_homopolymer_indels = eff_cfg.preset == PulsarPreset::Hifi.as_str();
        let ph_rep = phase_long_alignments_store(&loaded.index, &reads, &mut alns, &pcfg);
        pulsar_eval::mem_report::log_rss("long: after phasing");
        let contigs: Vec<_> = loaded
            .index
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
    }
    let mut sam_digest = None;
    if let (Some(out_path), Some(spill)) = (&opts.out_sam, spill) {
        let digest = write_long_sam_file(
            out_path,
            &loaded.index.chroms,
            (&reads, spill),
            (&alns, &sa_tags_by_read(&fusions)),
            (&eff_cfg, opts.rg_line.as_deref()),
        )
        .map_err(|e| map_file_err(out_path, e))?;
        sam_digest = written_digest_entry(out_path, digest);
    }
    Ok((eff_cfg, sam_digest.into_iter().collect()))
}

/// Stages 1-3 of the long-read refinement; with `--out-fusions` also the fusion detector (#364),
/// whose clustered calls go to the TSV; returns the calls of reads in a reported row (for `SA:Z`).
fn refine_long_and_call_fusions(
    opts: &AlignOpts,
    (index, q_txs): (&VariantSplicedIndex, &[QuantTranscript]),
    reads: &FlatSeqStore,
    alns: &mut [Option<LongReadAlignment>],
    spill: Option<&mut File>,
) -> Result<Vec<FusionCandidate>, EvalError> {
    let (Some(tsv_p), Some(spill)) = (&opts.out_fusions, spill) else {
        // Without --out-fusions skip the read-only fusion re-alignment (#338).
        let _ = refine_long_alignments_store(index, reads, alns);
        return Ok(Vec::new());
    };
    let _ = refine_long_alignments_store(index, reads, alns);
    let spans = transcript_spans_by_chrom(index.chroms.len(), q_txs);
    let spans_opt = (!q_txs.is_empty()).then_some(spans.as_slice());
    let (fusions, _) =
        detect_fusions_and_circrna_store(index, reads, alns, &opts.config.align, spans_opt);
    let names: Vec<&str> = index.chroms.iter().map(|c| c.name.as_str()).collect();
    let annot = FusionAnnot::new(names.len(), q_txs);
    let rows = cluster_fusions(&fusions, FUSION_BP_TOL, 1);
    let rows = finalize_rows(&rows, &annot, &names, opts.fusion_min_reads.unwrap_or(2));
    let wanted: BTreeSet<usize> = rows.iter().flat_map(|r| r.reads.iter().copied()).collect();
    let ids = read_spill_ids(spill, &wanted).map_err(|e| map_file_err(tsv_p, e))?;
    let tsv = format_fusion_tsv(&rows, &names, &ids, &annot);
    write_output(tsv_p, tsv).map_err(|e| map_file_err(tsv_p, e))?;
    Ok(reported_candidates(fusions, &rows))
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

type LongAligned = (FlatSeqStore, Vec<Option<LongReadAlignment>>, Option<File>);

/// Read the long-read FASTQs in chunks, aligning each chunk while the next one is parsed (the
/// alignment does not depend on the read count; only the phasing thresholds do). Sequences are
/// 4-bit packed in a flat store (#378); with `--out-sam` ids and qualities go to a spill file (#369).
fn read_and_align_long(
    opts: &AlignOpts,
    index: &VariantSplicedIndex,
) -> Result<LongAligned, EvalError> {
    let (mut reads, mut alns) = (FlatSeqStore::new(), Vec::new());
    // The spill also serves the --out-fusions read ids (#364).
    let sam = opts.out_sam.as_deref().or(opts.out_fusions.as_deref());
    let spill_err = |e| map_file_err(sam.unwrap_or(Path::new("-")), e);
    let mut spill = sam.map(open_id_qual_spill).transpose().map_err(spill_err)?;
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
            alns.par_extend(chunk.par_iter().map(align));
            for r in chunk {
                if let Some(w) = spill.as_mut() {
                    let rec = [r.id.as_bytes(), b"\n", &r.qual, b"\n"];
                    rec.iter()
                        .try_for_each(|b| w.write_all(b))
                        .map_err(spill_err)?;
                }
                reads.push(&r.seq);
            }
            Ok(())
        })?;
    }
    let spill = spill.map(|w| w.into_inner().map(RetryIo::into_inner));
    let spill = spill.transpose().map_err(|e| spill_err(e.into_error()))?;
    Ok((reads, alns, spill))
}

/// An unlinked read-write spill file for the SAM-only read ids and qualities, next to the SAM so
/// a multi-GB spill lands on the output's filesystem (the temp dir for `/dev/stdout`).
fn open_id_qual_spill(out_sam: &Path) -> io::Result<BufWriter<RetryIo<File>>> {
    let base = if is_special_file(out_sam) {
        std::env::temp_dir().join("pulsar")
    } else {
        out_sam.to_path_buf()
    };
    let mut p = base.into_os_string();
    p.push(format!(".{}.idqual.tmp", std::process::id()));
    let f = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&p)?;
    fs::remove_file(&p)?; // the open handle keeps the data; nothing is left behind on exit
    Ok(BufWriter::with_capacity(1 << 20, RetryIo::new(f)))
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
fn long_retained_bytes(reads: &FlatSeqStore, alns: &[Option<LongReadAlignment>]) -> usize {
    use pulsar_core::splicing::{AlignedSpan, CandidateJunction};
    let aln_heap = |a: &LongReadAlignment| {
        a.cigar.capacity() * size_of::<u32>()
            + a.spans.capacity() * size_of::<AlignedSpan>()
            + a.junctions.capacity() * size_of::<CandidateJunction>()
    };
    reads.heap_bytes() + size_of_val(alns) + alns.iter().flatten().map(aln_heap).sum::<usize>()
}

fn write_long_sam_file(
    out_path: &Path,
    contigs: &[IndexedChrom],
    (reads, mut spill): (&FlatSeqStore, File),
    (alns, sa_tags): (&[Option<LongReadAlignment>], &BTreeMap<usize, &str>),
    (cfg, rg_line): (&PulsarConfig, Option<&str>),
) -> io::Result<(String, u64)> {
    // Written to `<out>.partial` and renamed when complete, so a failed run leaves no SAM (#371).
    let partial = PartialFile::for_output(out_path)?;
    let write_to = partial.as_ref().map_or(out_path, PartialFile::path);
    spill.rewind()?;
    let mut spill = BufReader::with_capacity(1 << 20, RetryIo::new(spill));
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
    let (mut id, mut qual, mut seq, mut line) = (
        Vec::new(),
        Vec::new(),
        Vec::new(),
        String::with_capacity(4096),
    );
    for (i, aln) in alns.iter().enumerate() {
        next_spill_field(&mut spill, &mut id)?;
        next_spill_field(&mut spill, &mut qual)?;
        reads.decode_into(i, &mut seq);
        write_long_sam_line(
            &mut writer,
            &mut line,
            (&String::from_utf8_lossy(&id), &seq, &qual),
            aln.as_ref(),
            (contigs, &rg, sa_tags.get(&i).copied()),
        )?;
    }
    let (file, sha, bytes) = writer.finish()?; // finish flushes the BufWriter
    drop(file); // closed before the rename
    if let Some(p) = partial {
        p.commit()?;
    }
    Ok((sha, bytes))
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
mod tests {
    use super::*;
    use crate::align_args::parse_align_args;
    use std::path::PathBuf;

    #[test]
    fn long_sam_is_published_only_when_complete() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-lr-{}.sam", std::process::id()));
        let spill = open_id_qual_spill(&out)?
            .into_inner()
            .map(RetryIo::into_inner)
            .map_err(io::IntoInnerError::into_error)?;
        let (sha, bytes) = write_long_sam_file(
            &out,
            &[],
            (&FlatSeqStore::new(), spill),
            (&[], &BTreeMap::new()),
            (&PulsarConfig::default(), None),
        )?;
        let partial = PathBuf::from(format!("{}.partial", out.display()));
        assert!(out.exists() && !partial.exists(), "SAM renamed into place");
        assert_eq!(sha, pulsar_core::config::sha256_hex(&fs::read(&out)?));
        assert_eq!(bytes, fs::metadata(&out)?.len());
        fs::remove_file(&out)
    }

    /// IO-14: an unmapped read without bases has `*` in both SEQ and QUAL.
    #[test]
    fn empty_long_read_has_a_placeholder_sequence() -> io::Result<()> {
        let mut out = Vec::new();
        let read = ("r", &b""[..], &b""[..]);
        write_long_sam_line(&mut out, &mut String::new(), read, None, (&[], "", None))?;
        assert_eq!(out, b"r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tNH:i:0\n");
        Ok(())
    }

    #[test]
    fn long_align_single_pass_writes_phased_vcf_asj_sam_and_prov_outputs() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_long_pass_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, fq) = (dir.join("ref.fa"), dir.join("reads.fq"));
        let (vcf_p, asj_p, sam_p) = (
            dir.join("phased.vcf"),
            dir.join("asj.tsv"),
            dir.join("out.sam"),
        );
        let seq = concat!(
            "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
            "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
            "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
            "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
        );
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        let (qual, unmapped) = ("I".repeat(seq.len()), "N".repeat(seq.len()));
        let qual2 = "5".repeat(seq.len());
        fs::write(
            &fq,
            format!("@r1\n{seq}\n+\n{qual}\n@r2_unmapped\n{unmapped}\n+\n{qual2}\n"),
        )?;
        let raw_args = format!(
            "--preset hifi --fasta {} --long {} --rg @RG\\tID:rgL1\\tSM:s1 --out-phased-vcf {} --out-asj {} -o {}",
            fa.display(),
            fq.display(),
            vcf_p.display(),
            asj_p.display(),
            sam_p.display()
        );
        let args: Vec<String> = raw_args.split_whitespace().map(str::to_owned).collect();
        let opts = parse_align_args(&args).map_err(io::Error::other)?;
        execute_align(&opts).map_err(io::Error::other)?;
        assert!(vcf_p.exists() && asj_p.exists() && sam_p.exists());
        let vcf_txt = fs::read_to_string(&vcf_p)?;
        assert!(vcf_txt.contains("##contig=<ID=chr1,length=256>"));
        assert!(vcf_txt.contains("\tFORMAT\ts1\n"), "{vcf_txt}");
        let sam_txt = fs::read_to_string(&sam_p)?;
        assert_eq!(sam_txt.matches("@PG\tID:PULSAR").count(), 1);
        assert!(sam_txt.contains("DS:config_sha256=") && sam_txt.contains("@RG\tID:rgL1\tSM:s1\n"));
        assert_eq!(sam_txt.matches("\tRG:Z:rgL1").count(), 2);
        // ids and qualities come back from the unlinked spill file (#369), which leaves no file
        let r2 = format!("r2_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t{unmapped}\t{qual2}\tNH:i:0");
        let r1_ok = |l: &str| l.starts_with("r1\t") && l.contains(&qual);
        assert!(sam_txt.contains(&r2) && sam_txt.lines().any(r1_ok));
        let names: Vec<_> = fs::read_dir(&dir)?
            .flatten()
            .map(|e| e.file_name())
            .collect();
        assert!(!names.iter().any(|n| n.to_string_lossy().contains("idqual")));
        let cfg_txt = fs::read_to_string(format!("{}.config.toml", sam_p.display()))?;
        assert!(cfg_txt.contains("min_depth = 2") && cfg_txt.contains("min_alt_count = 1"));
        let prov_txt = fs::read_to_string(format!("{}.prov.json", sam_p.display()))?;
        assert!(prov_txt.contains("phased.vcf") && prov_txt.contains("asj.tsv"));
        assert!(prov_txt.contains("reads.fq") && prov_txt.contains("ref.fa"));
        // The SAM digest is hashed while writing (v0.21); it must equal the file's sha256.
        let sam_digest = pulsar_core::config::sha256_hex(sam_txt.as_bytes());
        assert!(
            prov_txt.contains(&sam_digest),
            "prov.json lacks the SAM sha256"
        );
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn single_end_monorail_align_writes_sam_bam_bedgraph_exon_counts_and_qc() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_se_monorail_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, gtf, fq) = (dir.join("ref.fa"), dir.join("genes.gtf"), dir.join("se.fq"));
        let (sam_p, bam_p, bg_p, ex_p, qc_p) = (
            dir.join("se.sam"),
            dir.join("se.bam"),
            dir.join("cov.bedgraph"),
            dir.join("exons.tsv"),
            dir.join("qc.json"),
        );
        let (ir_p, dog_p, vcf_p) = (dir.join("ir.tsv"), dir.join("dog.tsv"), dir.join("sr.vcf"));
        let seq = concat!(
            "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
            "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
            "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
            "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
        );
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        fs::write(
            &gtf,
            "chr1\tENSEMBL\texon\t1\t128\t.\t+\t.\tgene_id \"ENSG1\"; transcript_id \"ENST1\"; gene_name \"G1\";\n",
        )?;
        let r1 = &seq[0..80];
        let q1 = "I".repeat(80);
        fs::write(&fq, format!("@se1\n{r1}\n+\n{q1}\n"))?;
        let raw_args = format!(
            "--fasta {} --gtf {} --single {} --out-sam {} --out-bam {} --out-bedgraph {} --out-exon-counts {} --out-ir {} --out-dog {} --out-qc {} --out-vcf {}",
            fa.display(),
            gtf.display(),
            fq.display(),
            sam_p.display(),
            bam_p.display(),
            bg_p.display(),
            ex_p.display(),
            ir_p.display(),
            dog_p.display(),
            qc_p.display(),
            vcf_p.display()
        );
        let args: Vec<String> = raw_args.split_whitespace().map(str::to_owned).collect();
        let opts = parse_align_args(&args).map_err(io::Error::other)?;
        execute_align(&opts).map_err(io::Error::other)?;
        let sam_txt = fs::read_to_string(&sam_p)?;
        assert!(sam_txt.contains("\nse1\t0\tchr1\t1\t"));
        assert!(bam_p.exists() && bg_p.exists() && ex_p.exists() && qc_p.exists());
        assert!(ir_p.exists() && dog_p.exists() && vcf_p.exists());
        assert!(fs::read_to_string(&vcf_p)?.contains("##fileformat=VCFv4.2"));
        assert!(fs::read_to_string(&bg_p)?.contains("chr1\t0\t80\t1"));
        assert!(fs::read_to_string(&ex_p)?.contains("chr1\t0\t128\t+\tENSG1\tG1\t128\t80\t80"));
        assert!(fs::read_to_string(&qc_p)?.contains("\"total_reads\": 1"));
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    /// `#370`: `--ase-overlap best` (default) writes byte-identical counts; `--ase-from-calls`
    /// without `--vcf` (and without `--out-vcf`) feeds the genotyper's A>C het into gene ASE.
    #[test]
    fn ase_from_calls_feeds_genotyper_het_into_counts_and_defaults_are_unchanged() -> io::Result<()>
    {
        let dir = std::env::temp_dir().join(format!("pulsar_ase370_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, gtf, fq) = (dir.join("ref.fa"), dir.join("genes.gtf"), dir.join("se.fq"));
        let seq = concat!(
            "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
            "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
            "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
            "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
        );
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        fs::write(
            &gtf,
            "chr1\tENSEMBL\texon\t1\t200\t.\t+\t.\tgene_id \"ENSG1\"; transcript_id \"ENST1\"; gene_name \"G1\";\n",
        )?;
        // 12 reads over chr1:41 (A); the odd ones carry C there: a 6/6 het.
        let mut fq_txt = String::new();
        for i in 0..12usize {
            let mut r = seq.as_bytes()[i..i + 80].to_vec();
            if i % 2 == 1 {
                r[40 - i] = b'C';
            }
            let r = String::from_utf8_lossy(&r).into_owned();
            let _ = std::fmt::Write::write_fmt(
                &mut fq_txt,
                format_args!("@r{i}\n{r}\n+\n{}\n", "I".repeat(80)),
            );
        }
        fs::write(&fq, fq_txt)?;
        let counts = |name: &str, extra: &str| -> io::Result<String> {
            let out = dir.join(name);
            let raw = format!(
                "--fasta {} --gtf {} --single {} --out-counts {} {extra}",
                fa.display(),
                gtf.display(),
                fq.display(),
                out.display()
            );
            let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
            let opts = parse_align_args(&args).map_err(io::Error::other)?;
            execute_align(&opts).map_err(io::Error::other)?;
            fs::read_to_string(out)
        };
        let def = counts("def.tsv", "")?;
        assert_eq!(counts("best.tsv", "--ase-overlap best")?, def);
        assert!(
            def.contains("\t12\t0\t") && def.contains("\t0\t0\t"),
            "{def}"
        );
        let calls = counts("calls.tsv", "--ase-from-calls --ase-overlap all")?;
        assert!(calls.contains("\t6\t6\t0.5000\t"), "{calls}");
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn vcf_sample_flag_and_rg_sm_propagate_to_vcf_and_fraser_outputs() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_w1_sm_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, fq, multi_vcf) = (dir.join("ref.fa"), dir.join("se.fq"), dir.join("multi.vcf"));
        let (out_vcf, out_fraser) = (dir.join("calls.vcf"), dir.join("fraser.tsv"));
        let seq = concat!(
            "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
            "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
            "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
            "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
        );
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        fs::write(
            &fq,
            format!("@r1\n{}\n+\n{}\n", &seq[0..80], "I".repeat(80)),
        )?;
        fs::write(
            &multi_vcf,
            "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
             chr1\t20\t.\tC\tA\t60\tPASS\t.\tGT\t0/0\t0/1\n",
        )?;
        let base = format!(
            "--fasta {} --single {} --vcf {} --rg @RG\\tID:rg1\\tSM:PROBAND_1 --out-vcf {} --out-fraser {}",
            fa.display(),
            fq.display(),
            multi_vcf.display(),
            out_vcf.display(),
            out_fraser.display()
        );
        let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
        let opts_no_sm = parse_align_args(&ws(&base)).map_err(io::Error::other)?;
        let err = execute_align(&opts_no_sm).expect_err("multi-sample VCF without --vcf-sample");
        assert!(err.to_string().contains("--vcf-sample"), "{err}");

        let opts =
            parse_align_args(&ws(&format!("{base} --vcf-sample S2"))).map_err(io::Error::other)?;
        assert_eq!(opts.vcf_sample.as_deref(), Some("S2"));
        execute_align(&opts).map_err(io::Error::other)?;
        assert!(fs::read_to_string(&out_vcf)?.contains("\tFORMAT\tPROBAND_1\n"));
        assert!(fs::read_to_string(&out_fraser)?.contains("\tu_donor\tu_acceptor\n"));
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }
}
