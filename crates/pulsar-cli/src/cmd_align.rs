//! Implementation of `pulsar index` and streaming `pulsar align` subcommands (`#16`, `#17`, `#19`).

use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use pulsar_core::aligner::{
    IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::aligner_long::{LongReadAlignment, align_long_read};
use pulsar_core::config::{PulsarConfig, PulsarPreset};
use pulsar_eval::long_read::run_custom_long_benchmark_with_outputs;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, EvalError, run_custom_genome_benchmark};
use pulsar_io::bam_min::write_paired_bam_file;
use pulsar_io::error::IoError;
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::fastq::{read_fastq_pairs, read_long_fastq};
use pulsar_io::ga4gh::{append_paired_sam_records, format_sam_header};
use pulsar_io::gtf::read_gtf_transcripts;
use pulsar_io::hugepage::write_pidx_raw_tables;
use pulsar_io::vcf::read_vcf_variants;

use crate::provenance::{format_sam_pg_line, write_provenance_sidecars};

/// Parsed CLI options for `pulsar index`.
#[derive(Debug)]
pub(crate) struct IndexOpts {
    pub(crate) fasta: PathBuf,
    pub(crate) gtf: Option<PathBuf>,
    pub(crate) vcf: Option<PathBuf>,
    pub(crate) primary_only: bool,
    pub(crate) output: PathBuf,
}

/// Parsed CLI options for `pulsar align`.
#[derive(Debug, Default)]
pub(crate) struct AlignOpts {
    pub(crate) fasta: PathBuf,
    pub(crate) gtf: Option<PathBuf>,
    pub(crate) vcf: Option<PathBuf>,
    pub(crate) primary_only: bool,
    pub(crate) config: PulsarConfig,
    pub(crate) rg_line: Option<String>,
    pub(crate) pairs: Vec<(PathBuf, PathBuf)>,
    pub(crate) long_fqs: Vec<PathBuf>,
    pub(crate) out_alignment: Option<PathBuf>,
    pub(crate) out_fraser: Option<PathBuf>,
    pub(crate) out_counts: Option<PathBuf>,
    pub(crate) out_phased_vcf: Option<PathBuf>,
    pub(crate) out_asj: Option<PathBuf>,
}

fn next_val(args: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    *idx += 1;
    args.get(*idx)
        .cloned()
        .ok_or_else(|| format!("missing value after {flag}"))
}

/// Parse CLI arguments for `pulsar index`.
pub(crate) fn parse_index_args(args: &[String]) -> Result<IndexOpts, String> {
    let (mut fasta, mut gtf, mut vcf, mut output) = (None, None, None, None);
    let mut primary_only = false;
    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--fasta" | "-f" => fasta = Some(PathBuf::from(next_val(args, &mut i, "--fasta")?)),
            "--gtf" | "-g" => gtf = Some(PathBuf::from(next_val(args, &mut i, "--gtf")?)),
            "--vcf" | "-v" => vcf = Some(PathBuf::from(next_val(args, &mut i, "--vcf")?)),
            "--output" | "-o" => output = Some(PathBuf::from(next_val(args, &mut i, "-o")?)),
            "--primary-only" => primary_only = true,
            other => return Err(format!("unknown index argument '{other}'")),
        }
        i += 1;
    }
    Ok(IndexOpts {
        fasta: fasta.ok_or_else(|| "--fasta <ref.fa> is required".to_owned())?,
        gtf,
        vcf,
        primary_only,
        output: output.ok_or_else(|| "-o <out.pidx> is required".to_owned())?,
    })
}

fn is_primary_contig(name: &str) -> bool {
    let bare = name.strip_prefix("chr").unwrap_or(name);
    matches!(bare, "X" | "Y" | "M" | "MT")
        || bare.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n))
}

fn load_index_inputs(
    fasta: &Path,
    gtf: Option<&Path>,
    vcf: Option<&Path>,
    primary_only: bool,
) -> Result<(Vec<FastaContig>, VariantSplicedIndex), EvalError> {
    let mut fa_contigs = read_fasta(fasta)?;
    if primary_only {
        fa_contigs.retain(|c| is_primary_contig(&c.name));
    }
    let idx_contigs: Vec<IndexContig> = fa_contigs
        .iter()
        .map(|c| IndexContig {
            name: c.name.clone(),
            seq: c.seq.clone(),
        })
        .collect();
    let mut lookup = std::collections::HashMap::new();
    for (i, c) in idx_contigs.iter().enumerate() {
        if let Ok(cid) = u8::try_from(i) {
            let bare = c.name.strip_prefix("chr").unwrap_or(&c.name);
            lookup.insert(c.name.clone(), cid);
            lookup.insert(bare.to_owned(), cid);
            lookup.insert(format!("chr{bare}"), cid);
        }
    }
    let txs = load_index_txs(gtf, &lookup)?;
    let snps = load_index_snps(vcf, &lookup)?;
    let index = VariantSplicedIndex::build(&idx_contigs, &snps, &txs);
    Ok((fa_contigs, index))
}

fn load_index_txs(
    gtf: Option<&Path>,
    lookup: &std::collections::HashMap<String, u8>,
) -> Result<Vec<IndexTranscript>, EvalError> {
    let Some(p) = gtf else {
        return Ok(Vec::new());
    };
    let (tx_models, _) = read_gtf_transcripts(p)?;
    Ok(tx_models
        .into_iter()
        .filter_map(|m| {
            lookup.get(&m.chrom).map(|&chrom_id| IndexTranscript {
                chrom_id,
                strand: m.strand,
                exons: m.exons.into_iter().map(|e| (e.start, e.end)).collect(),
            })
        })
        .collect())
}

fn load_index_snps(
    vcf: Option<&Path>,
    lookup: &std::collections::HashMap<String, u8>,
) -> Result<Vec<IndexSnp>, EvalError> {
    let Some(p) = vcf else {
        return Ok(Vec::new());
    };
    let vcf_set = read_vcf_variants(p)?;
    let mut snps = Vec::new();
    for (chrom, list) in vcf_set.snps_by_chrom {
        if let Some(&cid) = lookup.get(&chrom) {
            snps.extend(list.into_iter().map(|(pos_0b, _, alt_base)| IndexSnp {
                chrom_id: cid,
                pos_0b,
                alt_base,
            }));
        }
    }
    Ok(snps)
}

/// Execute `pulsar index` (`#16`, `#17`, `#19`).
pub(crate) fn execute_index(opts: &IndexOpts) -> Result<(), EvalError> {
    let started_unix = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let t0 = Instant::now();
    let (_, index) = load_index_inputs(
        &opts.fasta,
        opts.gtf.as_deref(),
        opts.vcf.as_deref(),
        opts.primary_only,
    )?;
    if let Some(parent) = opts.output.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|source| {
            EvalError::Io(IoError::File {
                path: parent.to_path_buf(),
                source,
            })
        })?;
    }
    let blocks: Vec<_> = index
        .chroms
        .iter()
        .flat_map(|c| c.blocks.iter().copied())
        .collect();
    write_pidx_raw_tables(
        &opts.output,
        &index.hash_index.primary,
        &index.hash_index.overflow,
        &blocks,
        index.total_seeds as u64,
    )
    .map_err(|source| {
        EvalError::Io(IoError::File {
            path: opts.output.clone(),
            source,
        })
    })?;
    let cfg = PulsarConfig::default();
    let _ = write_provenance_sidecars(
        &opts.output,
        "index",
        &cfg,
        started_unix,
        t0.elapsed().as_secs_f64(),
    );
    Ok(())
}

/// Parse CLI arguments for `pulsar align`, applying layered config (`Default` → `--preset` → `--config` → CLI).
pub(crate) fn parse_align_args(args: &[String]) -> Result<AlignOpts, String> {
    let mut cfg = PulsarConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        if args[i] == "--preset" {
            let p_str = next_val(args, &mut i, "--preset")?;
            let preset = PulsarPreset::parse(&p_str).ok_or_else(|| {
                format!("unknown preset '{p_str}' (expected sr|ont-drna|ont-cdna|hifi)")
            })?;
            cfg = PulsarConfig::from_preset(preset);
        }
        i += 1;
    }
    i = 0;
    while i < args.len() {
        if args[i] == "--config" {
            let cfg_path = next_val(args, &mut i, "--config")?;
            let text = fs::read_to_string(&cfg_path)
                .map_err(|e| format!("failed to read --config '{cfg_path}': {e}"))?;
            cfg.apply_toml_str(&text)?;
        }
        i += 1;
    }
    parse_align_cli_overrides(args, cfg)
}

fn parse_align_cli_overrides(args: &[String], cfg: PulsarConfig) -> Result<AlignOpts, String> {
    let mut opts = AlignOpts {
        config: cfg,
        ..AlignOpts::default()
    };
    let mut has_fasta = false;
    let mut i = 0usize;
    while i < args.len() {
        apply_one_align_flag(args, &mut i, &mut opts, &mut has_fasta)?;
        i += 1;
    }
    if !has_fasta {
        return Err("--fasta <ref.fa> is required".to_owned());
    }
    if opts.pairs.is_empty() && opts.long_fqs.is_empty() {
        return Err("at least one --pair <r1> <r2> or --long <reads.fq.gz> is required".to_owned());
    }
    Ok(opts)
}

fn apply_one_align_flag(
    args: &[String],
    i: &mut usize,
    opts: &mut AlignOpts,
    has_fasta: &mut bool,
) -> Result<(), String> {
    let flag = args[*i].clone();
    match flag.as_str() {
        "--preset" | "--config" => {
            let _ = next_val(args, i, &flag)?;
        }
        "--fasta" | "-f" => {
            opts.fasta = PathBuf::from(next_val(args, i, "--fasta")?);
            *has_fasta = true;
        }
        "--gtf" | "-g" => opts.gtf = Some(PathBuf::from(next_val(args, i, "--gtf")?)),
        "--vcf" | "-v" => opts.vcf = Some(PathBuf::from(next_val(args, i, "--vcf")?)),
        "--threads" | "-t" => {
            opts.config.threads = next_val(args, i, "--threads")?
                .parse::<usize>()
                .map_err(|e| format!("invalid --threads: {e}"))?;
        }
        "--seed" => {
            opts.config.seed = next_val(args, i, "--seed")?
                .parse::<u64>()
                .map_err(|e| format!("invalid --seed: {e}"))?;
        }
        "--rg" => opts.rg_line = Some(next_val(args, i, "--rg")?),
        "--pair" => {
            let r1 = PathBuf::from(next_val(args, i, "--pair <r1>")?);
            let r2 = PathBuf::from(next_val(args, i, "--pair <r2>")?);
            opts.pairs.push((r1, r2));
        }
        "--long" => opts
            .long_fqs
            .push(PathBuf::from(next_val(args, i, "--long")?)),
        "--out" | "-o" | "--out-sam" | "--out-bam" | "--out-cram" => {
            opts.out_alignment = Some(PathBuf::from(next_val(args, i, "-o")?));
        }
        "--out-fraser" => opts.out_fraser = Some(PathBuf::from(next_val(args, i, "--out-fraser")?)),
        "--out-counts" => opts.out_counts = Some(PathBuf::from(next_val(args, i, "--out-counts")?)),
        "--out-phased-vcf" | "--out-vcf" => {
            opts.out_phased_vcf = Some(PathBuf::from(next_val(args, i, "--out-vcf")?));
        }
        "--out-asj" => opts.out_asj = Some(PathBuf::from(next_val(args, i, "--out-asj")?)),
        "--primary-only" => opts.primary_only = true,
        other => return Err(format!("unknown align argument '{other}'")),
    }
    Ok(())
}

/// Execute `pulsar align` (`#16`, `#17`, `#19`).
pub(crate) fn execute_align(opts: &AlignOpts) -> Result<(), EvalError> {
    let started_unix = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let t0 = Instant::now();
    if opts.long_fqs.is_empty() {
        execute_short_align(opts)?;
    } else {
        execute_long_align(opts)?;
    }
    if let Some(out) = opts
        .out_alignment
        .as_ref()
        .or(opts.out_phased_vcf.as_ref())
        .or(opts.out_fraser.as_ref())
    {
        write_provenance_sidecars(
            out,
            "align",
            &opts.config,
            started_unix,
            t0.elapsed().as_secs_f64(),
        )
        .map_err(|source| {
            EvalError::Io(IoError::File {
                path: out.clone(),
                source,
            })
        })?;
    }
    Ok(())
}

fn execute_short_align(opts: &AlignOpts) -> Result<(), EvalError> {
    let ext = opts
        .out_alignment
        .as_ref()
        .and_then(|p| p.extension())
        .and_then(|e| e.to_str())
        .unwrap_or("sam");
    if opts.out_fraser.is_some() || opts.out_counts.is_some() || ext == "cram" {
        let spec = CustomGenomeBenchSpec {
            fasta: opts.fasta.clone(),
            gtf: opts.gtf.clone(),
            vcf: opts.vcf.clone(),
            fastq_pairs: opts.pairs.clone(),
            primary_only: opts.primary_only,
            out_sam: (ext == "sam").then(|| opts.out_alignment.clone()).flatten(),
            out_bam: (ext == "bam").then(|| opts.out_alignment.clone()).flatten(),
            out_cram: (ext == "cram")
                .then(|| opts.out_alignment.clone())
                .flatten(),
            out_fraser: opts.out_fraser.clone(),
            out_counts: opts.out_counts.clone(),
            save_index: None,
        };
        let _ = run_custom_genome_benchmark(&spec)?;
        return Ok(());
    }
    let (contigs, index) = load_index_inputs(
        &opts.fasta,
        opts.gtf.as_deref(),
        opts.vcf.as_deref(),
        opts.primary_only,
    )?;
    let out_path = opts
        .out_alignment
        .as_deref()
        .unwrap_or_else(|| Path::new("/dev/stdout"));
    if ext == "bam" {
        write_short_bam(&index, &contigs, opts, out_path)
    } else {
        write_short_sam(&index, &contigs, opts, out_path)
    }
}

fn write_short_sam(
    index: &VariantSplicedIndex,
    contigs: &[FastaContig],
    opts: &AlignOpts,
    out_path: &Path,
) -> Result<(), EvalError> {
    let file = File::create(out_path).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.to_path_buf(),
            source,
        })
    })?;
    let mut writer = BufWriter::new(file);
    let hdr = format_sam_header(contigs, env!("CARGO_PKG_VERSION"));
    writer.write_all(hdr.as_bytes()).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.to_path_buf(),
            source,
        })
    })?;
    if let Some(rg) = &opts.rg_line {
        writeln!(writer, "{}", rg.replace("\\t", "\t")).map_err(|source| {
            EvalError::Io(IoError::File {
                path: out_path.to_path_buf(),
                source,
            })
        })?;
    }
    let args: Vec<String> = std::env::args().collect();
    writeln!(writer, "{}", format_sam_pg_line(&opts.config, &args)).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.to_path_buf(),
            source,
        })
    })?;
    let chr_names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let mut sam_buf = String::with_capacity(64 * 1024);
    for (r1_p, r2_p) in &opts.pairs {
        let pairs = read_fastq_pairs(r1_p, r2_p, None)?;
        for pair in &pairs {
            let (m1, m2) = align_pair_mates(index, &pair.r1, &pair.r2, &opts.config.align);
            sam_buf.clear();
            append_paired_sam_records(&mut sam_buf, pair, (m1.as_ref(), m2.as_ref()), &chr_names);
            writer.write_all(sam_buf.as_bytes()).map_err(|source| {
                EvalError::Io(IoError::File {
                    path: out_path.to_path_buf(),
                    source,
                })
            })?;
        }
    }
    writer.flush().map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.to_path_buf(),
            source,
        })
    })?;
    Ok(())
}

fn write_short_bam(
    index: &VariantSplicedIndex,
    contigs: &[FastaContig],
    opts: &AlignOpts,
    out_path: &Path,
) -> Result<(), EvalError> {
    let mut raw_pairs = Vec::new();
    for (r1_p, r2_p) in &opts.pairs {
        raw_pairs.extend(read_fastq_pairs(r1_p, r2_p, None)?);
    }
    let mates: Vec<_> = raw_pairs
        .iter()
        .map(|p| align_pair_mates(index, &p.r1, &p.r2, &opts.config.align))
        .collect();
    write_paired_bam_file(out_path, contigs, &raw_pairs, &mates).map_err(EvalError::Io)
}

fn execute_long_align(opts: &AlignOpts) -> Result<(), EvalError> {
    if opts.out_phased_vcf.is_some() || opts.out_asj.is_some() {
        let _ = run_custom_long_benchmark_with_outputs(
            &opts.fasta,
            opts.gtf.as_deref(),
            &opts.long_fqs,
            opts.primary_only,
            (opts.out_phased_vcf.as_deref(), opts.out_asj.as_deref()),
        )?;
    }
    let Some(out_path) = &opts.out_alignment else {
        return Ok(());
    };
    let (contigs, index) = load_index_inputs(
        &opts.fasta,
        opts.gtf.as_deref(),
        opts.vcf.as_deref(),
        opts.primary_only,
    )?;
    let file = File::create(out_path).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.clone(),
            source,
        })
    })?;
    let mut writer = BufWriter::new(file);
    let hdr = format_sam_header(&contigs, env!("CARGO_PKG_VERSION"));
    let args: Vec<String> = std::env::args().collect();
    writeln!(writer, "{hdr}{}", format_sam_pg_line(&opts.config, &args)).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.clone(),
            source,
        })
    })?;
    stream_long_reads_to_sam(&mut writer, &index, &contigs, opts).map_err(|source| {
        EvalError::Io(IoError::File {
            path: out_path.clone(),
            source,
        })
    })
}

fn stream_long_reads_to_sam<W: Write>(
    writer: &mut W,
    index: &VariantSplicedIndex,
    contigs: &[FastaContig],
    opts: &AlignOpts,
) -> io::Result<()> {
    for fq_path in &opts.long_fqs {
        let reads = read_long_fastq(fq_path, None).map_err(io::Error::other)?;
        for read in &reads {
            let aln = align_long_read(index, &read.seq, &opts.config.align);
            write_long_sam_line(
                writer,
                (&read.id, &read.seq, &read.qual),
                aln.as_ref(),
                contigs,
            )?;
        }
    }
    writer.flush()
}

fn write_long_sam_line<W: Write>(
    w: &mut W,
    read: (&str, &[u8], &[u8]),
    aln: Option<&LongReadAlignment>,
    contigs: &[FastaContig],
) -> io::Result<()> {
    let (qname, seq, qual) = read;
    let seq_str = String::from_utf8_lossy(seq);
    let qual_str = if qual.len() == seq.len() && !qual.is_empty() {
        String::from_utf8_lossy(qual).into_owned()
    } else {
        "*".to_owned()
    };
    let Some(a) = aln else {
        return writeln!(
            w,
            "{qname}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq_str}\t{qual_str}\tNH:i:0"
        );
    };
    let flag: u16 = if a.is_rc { 16 } else { 0 };
    let rname = contigs
        .get(usize::from(a.chrom_id))
        .map_or("*", |c| c.name.as_str());
    let pos_1b = a.spans.first().map_or(1, |s| s.start.saturating_add(1));
    let cigar = build_long_cigar_from_spans(&a.spans, seq.len());
    writeln!(
        w,
        "{qname}\t{flag}\t{rname}\t{pos_1b}\t{}\t{cigar}\t*\t0\t0\t{seq_str}\t{qual_str}\tNH:i:1\tHI:i:1\tAS:i:{}",
        a.mapq, a.chain_score
    )
}

fn build_long_cigar_from_spans(
    spans: &[pulsar_core::splicing::AlignedSpan],
    read_len: usize,
) -> String {
    if spans.is_empty() {
        return format!("{read_len}M");
    }
    let mut out = String::new();
    let mut consumed = 0usize;
    for (idx, span) in spans.iter().enumerate() {
        if idx > 0 {
            let prev_end = spans[idx - 1].end;
            let intron = span.start.saturating_sub(prev_end);
            if intron > 0 {
                let _ = write!(out, "{intron}N");
            }
        }
        let ex_len =
            (span.end.saturating_sub(span.start) as usize).min(read_len.saturating_sub(consumed));
        if ex_len > 0 {
            let _ = write!(out, "{ex_len}M");
            consumed += ex_len;
        }
    }
    if consumed < read_len {
        let _ = write!(out, "{}S", read_len - consumed);
    }
    if out.is_empty() {
        format!("{read_len}M")
    } else {
        out
    }
}
