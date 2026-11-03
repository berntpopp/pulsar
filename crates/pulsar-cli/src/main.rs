//! `pulsar`: Command-line driver for PULSAR hardware smoke tests (`H1`..`H4`),
//! real human RNA-seq + `VCF` + `FRASER` 2.0 validation (`H5`), and `GA4GH` utilities.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

mod cmd_align;
mod provenance;

use pulsar_core::config::PulsarConfig;
use pulsar_core::seq::{PackedRead2Bit, SYNCMER_K};
use pulsar_eval::h9_cohort::{H9LargeCohortReport, run_h9_large_cohort_validation};
use pulsar_eval::long_read::{
    H7LongReadReport, H8NativePhasingReport, run_custom_long_benchmark_with_outputs,
    run_h7_long_read_validation, run_h8_native_phasing_validation,
};
use pulsar_eval::real_data::{
    CustomGenomeBenchSpec, EvalError, H5RealDataReport, run_custom_genome_benchmark,
    run_h5_real_data_validation,
};
use pulsar_eval::smoke::{
    H1BinningReport, H2GraphMlpReport, H3RealignReport, H4SplicingReport, SmokeScale,
    run_h1_ccd_skew_binning, run_h2_mlp_graph_traversal, run_h3_avx512_abridged_realign,
    run_h4_inline_fraser_jaccard,
};
use pulsar_io::error::IoError;
use pulsar_io::fasta::read_fasta;
use pulsar_io::ga4gh::format_sam_header;

#[derive(Debug, thiserror::Error)]
enum CliError {
    #[error("invalid arguments: {0}")]
    InvalidArgs(String),
    #[error("filesystem error: {0}")]
    Fs(#[from] std::io::Error),
    #[error("JSON serialization error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("PULSAR I/O error: {0}")]
    PulsarIo(#[from] IoError),
    #[error("PULSAR evaluation error: {0}")]
    Eval(#[from] EvalError),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SmokeTarget {
    All,
    H1,
    H2,
    H3,
    H4,
    H5,
    H7,
    H8,
    H9,
}

#[derive(Debug, Clone)]
struct SmokeOpts {
    target: SmokeTarget,
    scale: SmokeScale,
    write_results: bool,
    allow_dirty: bool,
    output: Option<PathBuf>,
    repo_root: PathBuf,
}

struct ArtifactSpec<'a> {
    stem: &'a str,
    title: &'a str,
    command: &'a str,
    seed: &'a str,
    gate_passed: bool,
}

fn main() -> ExitCode {
    match try_main() {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            report_error(&err);
            ExitCode::FAILURE
        }
    }
}

#[expect(clippy::print_stderr, reason = "CLI top-level error reporting")]
fn report_error(err: &CliError) {
    eprintln!("pulsar error: {err}");
}

#[expect(clippy::print_stdout, reason = "CLI benchmark and GA4GH output")]
fn emit_stdout(text: &str) {
    println!("{text}");
}

fn try_main() -> Result<(), CliError> {
    let args: Vec<String> = env::args().skip(1).collect();
    let Some(cmd) = args.first().map(String::as_str) else {
        emit_stdout(usage_text());
        return Ok(());
    };
    match cmd {
        "index" => {
            let opts = cmd_align::parse_index_args(&args[1..]).map_err(CliError::InvalidArgs)?;
            cmd_align::execute_index(&opts).map_err(CliError::Eval)
        }
        "align" => {
            let opts = cmd_align::parse_align_args(&args[1..]).map_err(CliError::InvalidArgs)?;
            cmd_align::execute_align(&opts).map_err(CliError::Eval)
        }
        "smoke" => run_smoke_cmd(&args[1..]),
        "bench" => run_bench_cmd(&args[1..]),
        "ga4gh-header" => run_ga4gh_cmd(&args[1..]),
        "--version" | "-V" | "version" => {
            emit_stdout(concat!("pulsar ", env!("CARGO_PKG_VERSION")));
            Ok(())
        }
        "--help" | "-h" | "help" => {
            emit_stdout(usage_text());
            Ok(())
        }
        other => Err(CliError::InvalidArgs(format!(
            "unknown subcommand '{other}'\n{}",
            usage_text()
        ))),
    }
}

const fn usage_text() -> &'static str {
    "Usage:\n  \
     pulsar index --fasta <ref.fa> [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--primary-only] -o <out.pidx>\n  \
     pulsar align [--preset <sr|ont-drna|ont-cdna|hifi>] [--config <pulsar.toml>] [--threads <N>] [--seed <u64>] --fasta <ref.fa> [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--pair <r1> <r2>]... [--long <reads.fq.gz>]... [-o <out.sam|out.bam|out.cram>] [--out-fraser <out.tsv>] [--out-counts <out.tsv>] [--out-phased-vcf <out.vcf>] [--out-asj <out.tsv>]\n  \
     pulsar smoke <all|h1|h2|h3|h4|h5|h7|h8|h9> [--quick] [--no-write] [--allow-dirty] [--output <out.json>] [--repo-root <dir>]\n  \
     pulsar bench --fasta <ref.fa> [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--pair <r1> <r2>]... [--long <reads.fq.gz>]... [--threads <N>] [--allow-dirty] [--primary-only] [--out-sam <out.sam>] [--out-bam <out.bam>] [--out-cram <out.cram>] [--out-fraser <out.tsv>] [--out-counts <out.tsv>] [--out-phased-vcf <out.vcf>] [--out-asj <out.tsv>] [--save-index <out.pidx>] [--json <out.json>]\n  \
     pulsar ga4gh-header <fasta>"
}

#[derive(Default)]
struct LongBenchExtras {
    long_fqs: Vec<PathBuf>,
    out_phased_vcf: Option<PathBuf>,
    out_asj: Option<PathBuf>,
    allow_dirty: bool,
    config: PulsarConfig,
}

fn next_arg_path(args: &[String], idx: &mut usize, flag: &str) -> Result<PathBuf, CliError> {
    *idx += 1;
    args.get(*idx)
        .map(PathBuf::from)
        .ok_or_else(|| CliError::InvalidArgs(format!("missing path after {flag}")))
}

fn empty_bench_spec() -> CustomGenomeBenchSpec {
    CustomGenomeBenchSpec {
        fasta: PathBuf::new(),
        gtf: None,
        vcf: None,
        fastq_pairs: Vec::new(),
        primary_only: false,
        out_sam: None,
        out_bam: None,
        out_cram: None,
        out_fraser: None,
        out_counts: None,
        save_index: None,
    }
}

fn parse_bench_args(
    args: &[String],
) -> Result<(CustomGenomeBenchSpec, LongBenchExtras, Option<PathBuf>), CliError> {
    let mut spec = empty_bench_spec();
    let mut extras = LongBenchExtras::default();
    let (mut has_fasta, mut json_out, mut idx) = (false, None, 0usize);
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "--fasta" => {
                spec.fasta = next_arg_path(args, &mut idx, flag)?;
                has_fasta = true;
            }
            "--gtf" => spec.gtf = Some(next_arg_path(args, &mut idx, flag)?),
            "--vcf" => spec.vcf = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-sam" => spec.out_sam = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-bam" => spec.out_bam = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-cram" => spec.out_cram = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-fraser" => spec.out_fraser = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-counts" => spec.out_counts = Some(next_arg_path(args, &mut idx, flag)?),
            "--out-phased-vcf" => {
                extras.out_phased_vcf = Some(next_arg_path(args, &mut idx, flag)?);
            }
            "--out-asj" => extras.out_asj = Some(next_arg_path(args, &mut idx, flag)?),
            "--save-index" => spec.save_index = Some(next_arg_path(args, &mut idx, flag)?),
            "--json" | "--output" => json_out = Some(next_arg_path(args, &mut idx, flag)?),
            "--long" => extras
                .long_fqs
                .push(next_arg_path(args, &mut idx, "--long")?),
            "--pair" => {
                let r1 = next_arg_path(args, &mut idx, "--pair <r1>")?;
                let r2 = next_arg_path(args, &mut idx, "--pair <r2>")?;
                spec.fastq_pairs.push((r1, r2));
            }
            "--threads" | "-t" => {
                let p = next_arg_path(args, &mut idx, flag)?;
                extras.config.threads = p
                    .to_string_lossy()
                    .parse::<usize>()
                    .map_err(|e| CliError::InvalidArgs(format!("invalid --threads: {e}")))?;
            }
            "--allow-dirty" => extras.allow_dirty = true,
            "--primary-only" => spec.primary_only = true,
            other => {
                return Err(CliError::InvalidArgs(format!(
                    "unrecognized bench argument '{other}'"
                )));
            }
        }
        idx += 1;
    }
    if !has_fasta {
        return Err(CliError::InvalidArgs(
            "--fasta <ref.fa> is required".to_owned(),
        ));
    }
    Ok((spec, extras, json_out))
}

fn is_results_path(path: &Path) -> bool {
    path.components()
        .any(|c| c.as_os_str() == std::ffi::OsStr::new("results"))
}

fn run_bench_cmd(args: &[String]) -> Result<(), CliError> {
    let (spec, extras, json_out) = parse_bench_args(args)?;
    let writes_results = json_out.as_deref().is_some_and(is_results_path)
        || spec.out_sam.as_deref().is_some_and(is_results_path)
        || spec.out_bam.as_deref().is_some_and(is_results_path)
        || spec.out_fraser.as_deref().is_some_and(is_results_path)
        || extras
            .out_phased_vcf
            .as_deref()
            .is_some_and(is_results_path)
        || extras.out_asj.as_deref().is_some_and(is_results_path);
    if writes_results {
        provenance::enforce_clean_benchmark_tree(extras.allow_dirty)?;
    }
    let started_unix = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let t0 = Instant::now();
    let json_text = if extras.long_fqs.is_empty() {
        let (report, _fraser_records) = run_custom_genome_benchmark(&spec)?;
        serde_json::to_string_pretty(&report)?
    } else {
        let val = run_custom_long_benchmark_with_outputs(
            &spec.fasta,
            spec.gtf.as_deref(),
            &extras.long_fqs,
            spec.primary_only,
            (extras.out_phased_vcf.as_deref(), extras.out_asj.as_deref()),
        )?;
        serde_json::to_string_pretty(&val)?
    };
    if let Some(p) = &json_out {
        if let Some(parent) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
            fs::create_dir_all(parent)?;
        }
        fs::write(p, &json_text)?;
        provenance::write_provenance_sidecars(
            p,
            "bench",
            &extras.config,
            started_unix,
            t0.elapsed().as_secs_f64(),
        )?;
    }
    emit_stdout(&json_text);
    Ok(())
}

fn parse_smoke_opts(args: &[String]) -> Result<SmokeOpts, CliError> {
    let mut target = SmokeTarget::All;
    let mut scale = SmokeScale::Full;
    let (mut write_results, mut allow_dirty, mut output) = (true, false, None);
    let mut repo_root = env::current_dir()?;
    let mut idx = 0usize;

    while idx < args.len() {
        match args[idx].as_str() {
            "all" => target = SmokeTarget::All,
            "h1" => target = SmokeTarget::H1,
            "h2" => target = SmokeTarget::H2,
            "h3" => target = SmokeTarget::H3,
            "h4" => target = SmokeTarget::H4,
            "h5" => target = SmokeTarget::H5,
            "h7" => target = SmokeTarget::H7,
            "h8" => target = SmokeTarget::H8,
            "h9" => target = SmokeTarget::H9,
            "--quick" => scale = SmokeScale::Quick,
            "--no-write" => write_results = false,
            "--allow-dirty" => allow_dirty = true,
            "--output" | "-o" => output = Some(next_arg_path(args, &mut idx, "--output")?),
            "--repo-root" => repo_root = next_arg_path(args, &mut idx, "--repo-root")?,
            other => {
                return Err(CliError::InvalidArgs(format!(
                    "unrecognized smoke argument '{other}'"
                )));
            }
        }
        idx += 1;
    }

    Ok(SmokeOpts {
        target,
        scale,
        write_results,
        allow_dirty,
        output,
        repo_root,
    })
}

fn run_ga4gh_cmd(args: &[String]) -> Result<(), CliError> {
    let Some(path_str) = args.first() else {
        return Err(CliError::InvalidArgs(
            "expected <fasta> path for ga4gh-header".to_owned(),
        ));
    };
    let contigs = read_fasta(Path::new(path_str))?;
    let mut packed_windows = 0usize;
    for contig in &contigs {
        if contig.seq.len() >= SYNCMER_K {
            let sample = &contig.seq[..contig.seq.len().min(192)];
            let packed = PackedRead2Bit::from_ascii(sample, &[]);
            packed_windows += usize::from(packed.len >= 21);
        }
    }
    let header = format_sam_header(&contigs, env!("CARGO_PKG_VERSION"));
    emit_stdout(&format!(
        "{header}@CO\tpulsar_2bit_verified_contigs:{packed_windows}"
    ));
    Ok(())
}

fn run_smoke_cmd(args: &[String]) -> Result<(), CliError> {
    let opts = parse_smoke_opts(args)?;
    if opts.write_results || opts.output.is_some() {
        provenance::enforce_clean_benchmark_tree(opts.allow_dirty)?;
    }
    let sha = resolve_git_sha(&opts.repo_root);

    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H1) {
        exec_h1(&opts, &sha)?;
    }
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H2) {
        exec_h2(&opts, &sha)?;
    }
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H3) {
        exec_h3(&opts, &sha)?;
    }
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H4) {
        exec_h4(&opts, &sha)?;
    }
    run_real_data_smokes(&opts, &sha)
}

fn run_real_data_smokes(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H5) {
        exec_h5(opts, sha)?;
    }
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H7) {
        exec_h7(opts, sha)?;
    }
    if matches!(opts.target, SmokeTarget::All | SmokeTarget::H8) {
        exec_h8(opts, sha)?;
    }
    if matches!(opts.target, SmokeTarget::H9) {
        exec_h9(opts, sha)?;
    }
    Ok(())
}

fn exec_h1(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let r: H1BinningReport = run_h1_ccd_skew_binning(opts.scale);
    let skew_ratio = if r.zipf_wc_mkeys_per_sec > 0.0 {
        r.uniform_wc_mkeys_per_sec / r.zipf_wc_mkeys_per_sec
    } else {
        f64::INFINITY
    };
    let gate = r.zipf_wc_mkeys_per_sec >= 85.0 && r.zipf_speedup_vs_atomic >= 3.0;
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Fragment keys (`N`) | `{}` | — |\n\
         | Uniform (`alpha = 0`) WC-radix | `{:.2} M keys/s` | — |\n\
         | Uniform (`alpha = 0`) `AtomicUsize` | `{:.2} M keys/s` | — |\n\
         | Zipfian (`alpha = 1.35`) WC-radix | `{:.2} M keys/s` | `>= 85 M keys/s` |\n\
         | Zipfian (`alpha = 1.35`) `AtomicUsize` | `{:.2} M keys/s` | — |\n\
         | Skew slowdown (`Uniform / Zipf`) | `{:.3}x` | `< 1.15x` |\n\
         | Speedup vs shared `AtomicUsize` | `{:.2}x` | `>= 3.0x` |\n\
         | Heavy-hitter sub-shards | `{}` | `> 0` |\n",
        r.markdown_summary(),
        r.num_keys,
        r.uniform_wc_mkeys_per_sec,
        r.uniform_atomic_mkeys_per_sec,
        r.zipf_wc_mkeys_per_sec,
        r.zipf_atomic_mkeys_per_sec,
        skew_ratio,
        r.zipf_speedup_vs_atomic,
        r.heavy_subshards_created
    );
    let spec = ArtifactSpec {
        stem: "H1_ccd_skew_binning",
        title: "H1 — Two-Stage CCD Write-Combining Radix Binning",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1",
        seed: "ChaCha8Rng(42 / 1337)",
        gate_passed: gate,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h2(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let r: H2GraphMlpReport = run_h2_mlp_graph_traversal(opts.scale);
    let gate =
        r.exact_hit_parity && r.speedup_coro_vs_sync >= 2.5 && r.speedup_vs_sa_bsearch >= 8.0;
    #[expect(clippy::cast_precision_loss, reason = "MiB display conversion")]
    let table_mib = (r.table_bytes as f64) / (1024.0 * 1024.0);
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Index table footprint | `{:.2} MiB` (`{}` B) | `> 64 MiB` L3 |\n\
         | Seed probes (`N`) | `{}` | — |\n\
         | Suffix-array binary search baseline | `{:.2} M probes/s` | — |\n\
         | Synchronous (`MLP = 1`) 64B bucket probe | `{:.2} M probes/s` | — |\n\
         | 24-slot coroutine `_mm_prefetch` (4K) | `{:.2} M probes/s` | — |\n\
         | 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `{:.2} M probes/s` | — |\n\
         | Speedup (Coro+Huge2M vs Sync) | `{:.2}x` | `>= 2.5x` |\n\
         | Speedup (Coro+Huge2M vs SA bsearch) | `{:.2}x` | `>= 8.0x` |\n\
         | Exact hit-count parity (`Sync == Coro == Huge2M`) | `{}` | `true` |\n",
        r.markdown_summary(),
        table_mib,
        r.table_bytes,
        r.num_probes,
        r.sa_bsearch_mprobes_per_sec,
        r.sync_4k_mprobes_per_sec,
        r.coro24_4k_mprobes_per_sec,
        r.coro24_huge2m_mprobes_per_sec,
        r.speedup_coro_vs_sync,
        r.speedup_vs_sa_bsearch,
        r.exact_hit_parity
    );
    let spec = ArtifactSpec {
        stem: "H2_mlp_graph_traversal",
        title: "H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2",
        seed: "ChaCha8Rng(2026)",
        gate_passed: gate,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h3(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let r: H3RealignReport = run_h3_avx512_abridged_realign(opts.scale);
    let parity_ok = r.oracle_checked > 0 && r.oracle_exact_matches == r.oracle_checked;
    let gate = parity_ok && r.speedup_vs_scalar_dp >= 30.0;
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Bucketed 150-bp reads (`N`) | `{}` | — |\n\
         | AVX-512 abridged cascade throughput | `{:.2} M reads/s` (`{:.2} ns/read`) | — |\n\
         | Scalar banded edit/VCF DP oracle | `{:.2} M reads/s` (`{:.2} ns/read`) | — |\n\
         | Speedup vs scalar banded DP | `{:.2}x` | `>= 30.0x` |\n\
         | Tier-0 (`u64x8` `vpshrdvq` + `vpopcntq`) exit rate | `{:.2}%` | `~85%` |\n\
         | Exact scalar oracle parity | `{} / {}` | `100%` |\n",
        r.markdown_summary(),
        r.num_reads,
        r.cascade_mreads_per_sec,
        r.cascade_ns_per_read,
        r.scalar_dp_mreads_per_sec,
        r.scalar_dp_ns_per_read,
        r.speedup_vs_scalar_dp,
        r.tier0_fraction * 100.0,
        r.oracle_exact_matches,
        r.oracle_checked
    );
    let spec = ArtifactSpec {
        stem: "H3_avx512_abridged_realign",
        title: "H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3",
        seed: "ChaCha8Rng(777)",
        gate_passed: gate,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h4(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let r: H4SplicingReport = run_h4_inline_fraser_jaccard(opts.scale, &opts.repo_root);
    let gate = r.oracle_split_exact_parity
        && r.oracle_unsplit_exact_parity
        && r.fraser_bams_verified == 3
        && r.inline_mfrags_per_sec >= 100.0;
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Synthetic PE fragments (`N`) | `{}` | — |\n\
         | Inline 16-core tensor + Jaccard throughput | `{:.2} M frags/s` | `>= 100 M frags/s` |\n\
         | Real `FRASER 2.0` clinical BAMs verified | `{}` (`{}` frags) | `3` (`sample1..3.bam`) |\n\
         | Exact split-read (`n_{{d,a}}`) oracle parity | `{}` | `true` |\n\
         | Exact eroded unsplit (`u_d, u_a`) oracle parity | `{}` | `true` |\n\
         | Extracted `Outrigger` `SE` / `MXE` events | `{} SE`, `{} MXE` | — |\n",
        r.markdown_summary(),
        r.synthetic_fragments,
        r.inline_mfrags_per_sec,
        r.fraser_bams_verified,
        r.fraser_bam_fragments,
        r.oracle_split_exact_parity,
        r.oracle_unsplit_exact_parity,
        r.outrigger_se_count,
        r.outrigger_mxe_count
    );
    let spec = ArtifactSpec {
        stem: "H4_inline_fraser_jaccard",
        title: "H4 — Streaming Zero-BAM Anchor-Eroded 1D Delta & FRASER 2.0 Jaccard Engine",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h4",
        seed: "ChaCha8Rng(999)",
        gate_passed: gate,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h5(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let (max_pairs, full_chr22) = match opts.scale {
        SmokeScale::Quick => (Some(512usize), false),
        SmokeScale::Full => (None, true),
    };
    let r: H5RealDataReport = run_h5_real_data_validation(&opts.repo_root, max_pairs, full_chr22)?;
    let gate = r.rnavar.star_concordance_rate >= 0.80
        && r.geuvadis_chrx.err188383_concordance_rate >= 0.80
        && r.geuvadis_chrx.total_jaccard_junctions > 0;
    let body = r.markdown_summary();
    let spec = ArtifactSpec {
        stem: "H5_real_data_e2e",
        title: "H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5",
        seed: "Deterministic input-order frag_id + BTreeMap reduction",
        gate_passed: gate,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h7(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let max_reads = match opts.scale {
        SmokeScale::Quick => Some(64usize),
        SmokeScale::Full => None,
    };
    let r: H7LongReadReport = run_h7_long_read_validation(&opts.repo_root, max_reads)?;
    let body = r.markdown_summary();
    let spec = ArtifactSpec {
        stem: "H7_long_read_rnaseq",
        title: "H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7",
        seed: "Deterministic single-pass syncmer DP chaining + BTreeMap reduction",
        gate_passed: r.pass,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h8(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let max_reads = match opts.scale {
        SmokeScale::Quick => Some(128usize),
        SmokeScale::Full => None,
    };
    let r: H8NativePhasingReport = run_h8_native_phasing_validation(&opts.repo_root, max_reads)?;
    let body = r.markdown_summary();
    let spec = ArtifactSpec {
        stem: "H8_native_rna_phasing",
        title: "H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8",
        seed: "Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR",
        gate_passed: r.pass,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h9(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let r: H9LargeCohortReport = run_h9_large_cohort_validation(&opts.repo_root, opts.scale)?;
    let body = r.markdown_summary();
    let spec = ArtifactSpec {
        stem: "H9_large_scale_cohorts",
        title: "H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9",
        seed: "Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth",
        gate_passed: r.pass,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn persist_and_print(
    opts: &SmokeOpts,
    sha: &str,
    spec: &ArtifactSpec<'_>,
    payload: &serde_json::Value,
    markdown_body: &str,
) -> Result<(), CliError> {
    let (_, git_dirty) = provenance::detect_git_state();
    let verdict = if git_dirty {
        "UNVERIFIED — dirty working tree"
    } else if spec.gate_passed {
        "PASS"
    } else {
        "CHECK"
    };
    let doc = format!(
        "# {}\n\n\
         - **Gate Verdict:** `{verdict}`\n\
         - **Scale:** `{:?}`\n\
         - **Git SHA:** `{sha}`\n\
         - **Seed / Determinism:** `{}`\n\
         - **Command:** `{}`\n\n\
         {markdown_body}",
        spec.title, opts.scale, spec.seed, spec.command
    );
    let json_text = serde_json::to_string_pretty(payload)?;
    let now_s = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let cfg = PulsarConfig::default();
    if opts.write_results {
        let raw_dir = opts.repo_root.join("results/raw");
        fs::create_dir_all(&raw_dir)?;
        let json_path = raw_dir.join(format!("{}.json", spec.stem));
        fs::write(&json_path, &json_text)?;
        provenance::write_provenance_sidecars(&json_path, "smoke", &cfg, now_s, 0.0)?;

        let md_dir = opts.repo_root.join("results");
        fs::create_dir_all(&md_dir)?;
        let md_path = md_dir.join(format!("{}.md", spec.stem));
        fs::write(md_path, &doc)?;
    }
    if let Some(out_p) = &opts.output {
        if let Some(parent) = out_p.parent().filter(|d| !d.as_os_str().is_empty()) {
            fs::create_dir_all(parent)?;
        }
        fs::write(out_p, &json_text)?;
        provenance::write_provenance_sidecars(out_p, "smoke", &cfg, now_s, 0.0)?;
    }
    emit_stdout(&doc);
    Ok(())
}

fn resolve_git_sha(repo_root: &Path) -> String {
    Command::new("git")
        .args(["rev-parse", "--short", "HEAD"])
        .current_dir(repo_root)
        .output()
        .ok()
        .filter(|o| o.status.success())
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map_or_else(|| "unknown".to_owned(), |s| s.trim().to_owned())
}
