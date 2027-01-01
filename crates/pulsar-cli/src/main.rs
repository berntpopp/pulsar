//! `pulsar`: Command-line driver for pulsar hardware smoke tests (`H1`..`H4`),
//! real human RNA-seq + `VCF` + `FRASER` 2.0 validation (`H5`), and `GA4GH` utilities.

use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;
use std::{env, fs};

mod align_args;
mod cmd_align;
mod cmd_align_fusion;
mod cmd_align_long;
mod cmd_bench;
mod cmd_outrider;
mod cmd_splice_screen;
mod cohort_out;
mod provenance;
mod spilled_reads;

use pulsar_core::config::PulsarConfig;
use pulsar_eval::h9_cohort::{H9LargeCohortReport, run_h9_large_cohort_validation};
use pulsar_eval::long_read::{
    H7LongReadReport, H8NativePhasingReport, run_h7_long_read_validation,
    run_h8_native_phasing_validation,
};
use pulsar_eval::real_data::{EvalError, H5RealDataReport, run_h5_real_data_validation};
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
    #[error("pulsar I/O error: {0}")]
    PulsarIo(#[from] IoError),
    #[error("smoke gate failed: {0}")]
    GateFailed(String),
    #[error("pulsar evaluation error: {0}")]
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

impl SmokeTarget {
    fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "all" => Some(Self::All),
            "h1" => Some(Self::H1),
            "h2" => Some(Self::H2),
            "h3" => Some(Self::H3),
            "h4" => Some(Self::H4),
            "h5" => Some(Self::H5),
            "h7" => Some(Self::H7),
            "h8" => Some(Self::H8),
            "h9" => Some(Self::H9),
            _ => None,
        }
    }
}

#[derive(Debug, Clone)]
struct SmokeOpts {
    target: SmokeTarget,
    scale: SmokeScale,
    write_results: bool,
    enforce_gate: bool,
    allow_dirty: bool,
    output: Option<PathBuf>,
    repo_root: PathBuf,
    config: PulsarConfig,
}

struct ArtifactSpec<'a> {
    stem: &'a str,
    title: &'a str,
    command: &'a str,
    seed: &'a str,
    gate_passed: bool,
    wall_s: f64,
}

fn main() -> ExitCode {
    pulsar_io::hugepage::return_large_frees_to_system();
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

/// The arguments as text; they are also recorded in the SAM header and the sidecars.
fn utf8_args(args: impl Iterator<Item = OsString>) -> Result<Vec<String>, CliError> {
    let text = |a: OsString| {
        a.into_string().map_err(|a| {
            CliError::InvalidArgs(format!(
                "'{}' is not valid UTF-8; rename the file or use a link with a plain name",
                a.display()
            ))
        })
    };
    args.map(text).collect()
}

fn try_main() -> Result<(), CliError> {
    let args = utf8_args(env::args_os().skip(1))?;
    let Some(cmd) = args.first().map(String::as_str) else {
        emit_stdout(&usage_text());
        return Ok(());
    };
    if args[1..].iter().any(|a| a == "--help" || a == "-h")
        && let Some(usage) = usage_of(cmd)
    {
        emit_stdout(&format!("Usage:\n  {usage}"));
        return Ok(());
    }
    match cmd {
        "index" => {
            let opts = align_args::parse_index_args(&args[1..]).map_err(CliError::InvalidArgs)?;
            cmd_align::execute_index(&opts).map_err(CliError::Eval)
        }
        "align" => {
            let opts = align_args::parse_align_args(&args[1..]).map_err(CliError::InvalidArgs)?;
            cmd_align::execute_align(&opts).map_err(CliError::Eval)
        }
        "outrider" => {
            cmd_outrider::execute_outrider(&cmd_outrider::parse_outrider_args(&args[1..])?)
        }
        "splice-screen" => cmd_splice_screen::execute_splice_screen(
            &cmd_splice_screen::parse_splice_screen_args(&args[1..])?,
        ),
        "smoke" => run_smoke_cmd(&args[1..]),
        "bench" if args.get(1).is_some_and(|a| SmokeTarget::parse(a).is_some()) => {
            run_smoke_cmd(&args[1..])
        }
        "bench" => cmd_bench::run_bench(&args[1..]),
        "ga4gh-header" => run_ga4gh_cmd(&args[1..]),
        "--version" | "-V" | "version" => {
            emit_stdout(concat!("pulsar ", env!("CARGO_PKG_VERSION")));
            if args.iter().any(|a| a == "--verbose") {
                // Build identity, for scripts that record which binary they ran.
                emit_stdout(concat!("git_sha ", env!("PULSAR_GIT_SHA")));
                emit_stdout(concat!("git_dirty ", env!("PULSAR_GIT_DIRTY")));
            }
            Ok(())
        }
        "--help" | "-h" | "help" => {
            emit_stdout(&usage_text());
            Ok(())
        }
        other => Err(CliError::InvalidArgs(format!(
            "unknown subcommand '{other}'\n{}",
            usage_text()
        ))),
    }
}

/// The arguments of each subcommand.
const USAGE: [(&str, &str); 7] = [
    (
        "index",
        "--fasta <ref.fa> [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--vcf-sample <SM>] [--threads <N>] [--primary-only] [--low-mem] -o <out.pidx>",
    ),
    (
        "align",
        "[--preset <sr|ont-drna|ont-cdna|hifi>] [--call-preset <balanced|sensitive|strict>] [--config <pulsar.toml>] [--set <section.key=val>]... [--min-dp <N>] [--min-alt <N>] [--min-af <F>] [--min-gq <N>] [--allow-homopolymer-indels <true|false>] [--threads <N>] [--seed <u64>] [--rg <RG>] [--primary-only] [--low-mem] [--two-pass] [--learn-single-fragment] [--library-strand <none|forward|reverse>] [--ase-overlap <best|all>] [--ase-from-calls] [--count-ambiguous <assign|drop>] [--count-multimappers <all|unique>] --fasta <ref.fa> [--index <ref.pidx>] [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--vcf-sample <SM>] [--pair <r1> <r2>]... [--fq1 <r1> --fq2 <r2>]... [--single <reads.fq.gz>]... [--long <reads.fq.gz>]... [-o <out.sam|out.bam|out.cram|out.pcrm>] [--out-sam <out.sam>] [--out-bam <out.bam>] [--out-cram <out.cram|out.pcrm>] [--write-bai] [--mapq-unique <4-255>] [--tmp-dir <dir>] [--out-fraser <out.tsv>] [--out-sj <out.tab>] [--out-counts <out.tsv> [--include-zero-genes]] [--out-star-counts <ReadsPerGene.out.tab>] [--out-star-log <Log.final.out>] [--out-bedgraph <out.bedgraph>] [--out-exon-counts <out.tsv>] [--out-ir <out.tsv>] [--out-dog <out.tsv>] [--out-qc <out.json>] [--out-vcf <out.vcf>] [--out-phased-vcf <out.vcf>] [--out-asj <out.tsv>] [--out-fusions <out.tsv> [--fusion-min-reads <N>]]",
    ),
    (
        "smoke",
        "<all|h1|h2|h3|h4|h5|h7|h8|h9> [--quick (implies --no-write)] [--no-write] [--no-gate] [--allow-dirty] [--threads <N>] [--seed <u64>] [--output|--json <out.json>] [--repo-root <dir>]",
    ),
    (
        "bench",
        "--fasta <ref.fa> [--index <ref.pidx>] [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--vcf-sample <SM>] [--pair <r1> <r2>]... [--single <reads.fq.gz>]... [--long <reads.fq.gz>]... [--threads <N>] [--allow-dirty] [--primary-only] [--low-mem] [--out-sam <out.sam>] [--out-bam <out.bam>] [--out-cram <out.cram|out.pcrm>] [--out-fraser <out.tsv>] [--out-sj <out.tab>] [--out-counts <out.tsv>] [--out-star-counts <ReadsPerGene.out.tab>] [--out-star-log <Log.final.out>] [--out-bedgraph <out.bedgraph>] [--out-exon-counts <out.tsv>] [--out-ir <out.tsv>] [--out-dog <out.tsv>] [--out-qc <out.json>] [--out-vcf <out.vcf>] [--out-phased-vcf <out.vcf>] [--out-asj <out.tsv>] [--save-index <out.pidx>] [--json <out.json>]",
    ),
    (
        "outrider",
        "[--config <pulsar.toml>] [--set <section.key=val>]... [--max-fdr <f>] [--min-abs-log2fc <f>] [--min-median-count <f>] [--min-samples <n>] [--latent-q <n>] [--null <nb-ae|t>] [--fdr-method <bh|by>] [--all] [--allow-mixed-protocol] [--samplesheet <tsv>]... [--panel <sample>=<--out-counts tsv>]... -o <out.tsv> <sample>=<--out-counts tsv>...",
    ),
    (
        "splice-screen",
        "[--config <pulsar.toml>] [--set <section.key=val>]... [--max-fdr <f>] [--min-delta-jaccard <f>] [--min-coverage <n>] [--paralog-ambig-frac <f>] [--min-samples <n>] [--top-k <n>] [--all] [--null <bb-ae|loo-bb>] [--latent-q <n>] [--fdr-method <bh|by>] [--gtf <genes.gtf>] [--gene-panel <bed>] [--allow-mixed-protocol] [--samplesheet <tsv>]... [--panel <sample>=<--out-fraser tsv>]... -o <out.tsv> <sample>=<--out-fraser tsv>...",
    ),
    ("ga4gh-header", "<fasta>"),
];

fn usage_of(cmd: &str) -> Option<String> {
    let (name, args) = USAGE.iter().find(|u| u.0 == cmd)?;
    Some(format!("pulsar {name} {args}"))
}

fn usage_text() -> String {
    let mut s = String::from("Usage:\n");
    for (name, args) in USAGE {
        for part in ["  pulsar ", name, " ", args, "\n"] {
            s.push_str(part);
        }
    }
    s.push_str(
        "\nNote: .cram / .pcrm outputs use pulsar's PCRM reference-compressed columnar alignment container\n\
         (round-tripped via pulsar_io::cram::read_cram_to_observations).",
    );
    s
}

fn next_arg_path(args: &[String], idx: &mut usize, flag: &str) -> Result<PathBuf, CliError> {
    *idx += 1;
    args.get(*idx)
        .map(PathBuf::from)
        .ok_or_else(|| CliError::InvalidArgs(format!("missing path after {flag}")))
}

fn next_parsed<T: std::str::FromStr>(
    args: &[String],
    idx: &mut usize,
    flag: &str,
) -> Result<T, CliError>
where
    T::Err: std::fmt::Display,
{
    let p = next_arg_path(args, idx, flag)?;
    p.to_string_lossy()
        .parse::<T>()
        .map_err(|e| CliError::InvalidArgs(format!("invalid {flag}: {e}")))
}

fn parse_smoke_opts(args: &[String]) -> Result<SmokeOpts, CliError> {
    let mut o = SmokeOpts {
        target: SmokeTarget::All,
        scale: SmokeScale::Full,
        write_results: true,
        enforce_gate: true,
        allow_dirty: false,
        output: None,
        repo_root: env::current_dir()?,
        config: PulsarConfig {
            threads: 0,
            ..PulsarConfig::default()
        },
    };
    let mut idx = 0;
    while idx < args.len() {
        let flag = args[idx].as_str();
        if let Some(tgt) = SmokeTarget::parse(flag) {
            o.target = tgt;
            idx += 1;
            continue;
        }
        match flag {
            "--quick" => o.scale = SmokeScale::Quick,
            "--no-write" => o.write_results = false,
            "--no-gate" => o.enforce_gate = false,
            "--allow-dirty" => o.allow_dirty = true,
            "--output" | "--out-json" | "--json" | "--out" | "-o" => {
                o.output = Some(next_arg_path(args, &mut idx, flag)?);
                o.write_results = false;
            }
            "--repo-root" => o.repo_root = next_arg_path(args, &mut idx, flag)?,
            "--threads" | "-t" => {
                let n = next_parsed(args, &mut idx, flag)?;
                o.config.threads = align_args::check_threads(n).map_err(CliError::InvalidArgs)?;
            }
            "--seed" => o.config.seed = next_parsed(args, &mut idx, flag)?,
            _ => {
                return Err(CliError::InvalidArgs(format!(
                    "unrecognized smoke argument '{flag}'"
                )));
            }
        }
        idx += 1;
    }
    // A quick run is a sanity check: it must never replace the committed full-scale results.
    o.write_results &= o.scale == SmokeScale::Full;
    Ok(o)
}

fn run_ga4gh_cmd(args: &[String]) -> Result<(), CliError> {
    let [path_str] = args else {
        return Err(CliError::InvalidArgs(match args.get(1) {
            Some(extra) => format!("unexpected ga4gh-header argument '{extra}'"),
            None => "expected <fasta> path for ga4gh-header".to_owned(),
        }));
    };
    let contigs = read_fasta(Path::new(path_str))?;
    let header = format_sam_header(&contigs, env!("CARGO_PKG_VERSION"));
    emit_stdout(header.trim_end());
    Ok(())
}

fn run_smoke_cmd(args: &[String]) -> Result<(), CliError> {
    let opts = parse_smoke_opts(args)?;
    if opts.write_results
        || opts
            .output
            .as_deref()
            .is_some_and(provenance::is_results_path)
    {
        provenance::enforce_clean_benchmark_tree(opts.allow_dirty)?;
    }
    let (sha, _) = provenance::detect_git_state();
    cmd_align::run_with_threads(opts.config.threads, || {
        type SmokeFn = fn(&SmokeOpts, &str) -> Result<(), CliError>;
        let suites: &[(SmokeTarget, SmokeFn)] = &[
            (SmokeTarget::H1, exec_h1),
            (SmokeTarget::H2, exec_h2),
            (SmokeTarget::H3, exec_h3),
            (SmokeTarget::H4, exec_h4),
            (SmokeTarget::H5, exec_h5),
            (SmokeTarget::H7, exec_h7),
            (SmokeTarget::H8, exec_h8),
        ];
        let mut first_err = None;
        for &(tgt, f) in suites {
            if (opts.target == SmokeTarget::All || opts.target == tgt)
                && let Err(e) = f(&opts, &sha)
            {
                first_err.get_or_insert(e);
            }
        }
        if opts.target == SmokeTarget::H9
            && let Err(e) = exec_h9(&opts, &sha)
        {
            first_err.get_or_insert(e);
        }
        first_err.map_or(Ok(()), Err)
    })?
}

fn exec_h1(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let t0 = Instant::now();
    let r: H1BinningReport = run_h1_ccd_skew_binning(opts.scale);
    let wall_s = t0.elapsed().as_secs_f64();
    let skew_ratio = if r.zipf_wc_mkeys_per_sec > 0.0 {
        r.uniform_wc_mkeys_per_sec / r.zipf_wc_mkeys_per_sec
    } else {
        f64::INFINITY
    };
    let full = opts.scale == SmokeScale::Full;
    let min_mkeys = if full { 85.0 } else { 15.0 };
    let timing_ok = r.zipf_wc_mkeys_per_sec >= min_mkeys
        && skew_ratio <= 1.15
        && r.zipf_speedup_vs_atomic >= 3.0;
    let gate = r.heavy_subshards_created > 0 && (!full || timing_ok);
    let note = if full { "" } else { " (print-only at --quick)" };
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Fragment keys (`N`) | `{}` | — |\n\
         | Uniform (`alpha = 0`) WC-radix | `{:.2} M keys/s` | — |\n\
         | Uniform (`alpha = 0`) `AtomicUsize` | `{:.2} M keys/s` | — |\n\
         | Zipfian (`alpha = 1.35`) WC-radix | `{:.2} M keys/s` | `>= {min_mkeys:.0} M keys/s`{note} |\n\
         | Zipfian (`alpha = 1.35`) `AtomicUsize` | `{:.2} M keys/s` | — |\n\
         | Skew slowdown (`Uniform / Zipf`) | `{skew_ratio:.3}x` | `<= 1.15x`{note} |\n\
         | Speedup vs shared `AtomicUsize` | `{:.2}x` | `>= 3.0x`{note} |\n\
         | Heavy-hitter sub-shards | `{}` | `> 0` |\n",
        r.markdown_summary(),
        r.num_keys,
        r.uniform_wc_mkeys_per_sec,
        r.uniform_atomic_mkeys_per_sec,
        r.zipf_wc_mkeys_per_sec,
        r.zipf_atomic_mkeys_per_sec,
        r.zipf_speedup_vs_atomic,
        r.heavy_subshards_created
    );
    let spec = ArtifactSpec {
        stem: "H1_ccd_skew_binning",
        title: "H1 — Two-Stage CCD Write-Combining Radix Binning",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1",
        seed: "0x5055_4C53_4152_0001",
        gate_passed: gate,
        wall_s,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h2(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let t0 = Instant::now();
    let r: H2GraphMlpReport = run_h2_mlp_graph_traversal(opts.scale);
    let wall_s = t0.elapsed().as_secs_f64();
    let full = opts.scale == SmokeScale::Full;
    let timing_ok = r.speedup_coro_vs_sync >= 2.5
        && r.speedup_vs_sa_bsearch >= 8.0
        && r.table_bytes > 64 * 1024 * 1024;
    let gate = r.exact_hit_parity && (!full || timing_ok);
    let note = if full { "" } else { " (print-only at --quick)" };
    #[expect(clippy::cast_precision_loss, reason = "MiB display conversion")]
    let table_mib = (r.table_bytes as f64) / (1024.0 * 1024.0);
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Index table footprint | `{table_mib:.2} MiB` (`{}` B) | `> 64 MiB` L3{note} |\n\
         | Seed probes (`N`) | `{}` | — |\n\
         | Suffix-array binary search baseline | `{:.2} M probes/s` | — |\n\
         | Synchronous (`MLP = 1`) 64B bucket probe | `{:.2} M probes/s` | — |\n\
         | 24-slot coroutine `_mm_prefetch` (4K) | `{:.2} M probes/s` | — |\n\
         | 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `{:.2} M probes/s` | — |\n\
         | Speedup (Coro+Huge2M vs Sync) | `{:.2}x` | `>= 2.5x`{note} |\n\
         | Speedup (Coro+Huge2M vs SA bsearch) | `{:.2}x` | `>= 8.0x`{note} |\n\
         | Exact hit-count parity (`Sync == Coro == Huge2M`) | `{}` | `true` |\n",
        r.markdown_summary(),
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
        seed: "0x5055_4C53_4152_0002",
        gate_passed: gate,
        wall_s,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h3(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let t0 = Instant::now();
    let r: H3RealignReport = run_h3_avx512_abridged_realign(opts.scale);
    let wall_s = t0.elapsed().as_secs_f64();
    let full = opts.scale == SmokeScale::Full;
    let parity_ok = r.oracle_checked > 0 && r.oracle_exact_matches == r.oracle_checked;
    let gate = parity_ok && (!full || r.speedup_vs_scalar_dp >= 30.0);
    let note = if full { "" } else { " (print-only at --quick)" };
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Bucketed 150-bp reads (`N`) | `{}` | — |\n\
         | AVX-512 abridged cascade throughput | `{:.2} M reads/s` (`{:.2} ns/read`) | — |\n\
         | Scalar banded edit/VCF DP oracle | `{:.2} M reads/s` (`{:.2} ns/read`) | — |\n\
         | Speedup vs scalar banded DP | `{:.2}x` | `>= 30.0x`{note} |\n\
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
        seed: "0x5055_4C53_4152_0003",
        gate_passed: gate,
        wall_s,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h4(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let t0 = Instant::now();
    let r: H4SplicingReport = run_h4_inline_fraser_jaccard(opts.scale, &opts.repo_root);
    let wall_s = t0.elapsed().as_secs_f64();
    let full = opts.scale == SmokeScale::Full;
    let min_mfrags = if full { 100.0 } else { 10.0 };
    let gate = r.oracle_split_exact_parity
        && r.oracle_unsplit_exact_parity
        && r.fraser_bams_verified == 3
        && (!full || r.inline_mfrags_per_sec >= min_mfrags);
    let note = if full { "" } else { " (print-only at --quick)" };
    let body = format!(
        "{}\n| Metric | Value | Gate |\n|---|---:|---|\n\
         | Synthetic PE fragments (`N`) | `{}` | — |\n\
         | Inline 16-core tensor + Jaccard throughput | `{:.2} M frags/s` | `>= {min_mfrags:.0} M frags/s`{note} |\n\
         | `FRASER` package example BAMs re-counted | `{}` (`{}` frags) | `3` (`sample1..3.bam`) |\n\
         | Split counts (`n_{{d,a}}`) equal pulsar's brute-force recount (not `FRASER` output) | `{}` | `true` |\n\
         | Eroded unsplit counts (`u_d, u_a`) equal pulsar's brute-force recount | `{}` | `true` |\n\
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
        title: "H4 — Streaming Zero-BAM Anchor-Eroded 1D Delta & Intron-Jaccard Engine",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h4",
        seed: "0x5055_4C53_4152_0003",
        gate_passed: gate,
        wall_s,
    };
    persist_and_print(opts, sha, &spec, &serde_json::to_value(&r)?, &body)
}

fn exec_h5(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let max_pairs = (opts.scale == SmokeScale::Quick).then_some(512usize);
    let t0 = Instant::now();
    let r: H5RealDataReport =
        run_h5_real_data_validation(&opts.repo_root, max_pairs, opts.scale == SmokeScale::Full)?;
    let spec = ArtifactSpec {
        stem: "H5_real_data_e2e",
        title: "H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5",
        seed: "Deterministic input-order frag_id + BTreeMap reduction",
        gate_passed: r.pass,
        wall_s: t0.elapsed().as_secs_f64(),
    };
    let val = serde_json::to_value(&r)?;
    persist_and_print(opts, sha, &spec, &val, &r.markdown_summary())
}

fn exec_h7(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let max_reads = (opts.scale == SmokeScale::Quick).then_some(64usize);
    let t0 = Instant::now();
    let r: H7LongReadReport = run_h7_long_read_validation(&opts.repo_root, max_reads)?;
    let spec = ArtifactSpec {
        stem: "H7_long_read_rnaseq",
        title: "H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7",
        seed: "Deterministic single-pass syncmer DP chaining + BTreeMap reduction",
        gate_passed: r.pass,
        wall_s: t0.elapsed().as_secs_f64(),
    };
    let val = serde_json::to_value(&r)?;
    persist_and_print(opts, sha, &spec, &val, &r.markdown_summary())
}

fn exec_h8(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let max_reads = (opts.scale == SmokeScale::Quick).then_some(128usize);
    let t0 = Instant::now();
    let r: H8NativePhasingReport = run_h8_native_phasing_validation(&opts.repo_root, max_reads)?;
    let spec = ArtifactSpec {
        stem: "H8_native_rna_phasing",
        title: "H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`",
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8",
        seed: "Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR",
        gate_passed: r.pass,
        wall_s: t0.elapsed().as_secs_f64(),
    };
    let val = serde_json::to_value(&r)?;
    persist_and_print(opts, sha, &spec, &val, &r.markdown_summary())
}

fn exec_h9(opts: &SmokeOpts, sha: &str) -> Result<(), CliError> {
    let t0 = Instant::now();
    let r: H9LargeCohortReport = run_h9_large_cohort_validation(&opts.repo_root, opts.scale)?;
    let title = format!(
        "H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` Transcripts) & {}-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `1000G` + `Geuvadis` + `MAGE`)",
        r.total_samples
    );
    let seed = format!(
        "Deterministic single-index cohort ({} HG002 dRNA + {} Long-Read + {} Short-Read) + GIAB HG002 v4.2.1 StrandSeq+Trio truth",
        r.hg002_truth.ont_replicates,
        r.sgnex_samples.len(),
        r.pe_samples.len()
    );
    let spec = ArtifactSpec {
        stem: "H9_large_scale_cohorts",
        title: &title,
        command: "RUSTFLAGS=\"-C target-cpu=native\" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9",
        seed: &seed,
        gate_passed: r.pass,
        wall_s: t0.elapsed().as_secs_f64(),
    };
    let val = serde_json::to_value(&r)?;
    persist_and_print(opts, sha, &spec, &val, &r.markdown_summary())
}

fn resolve_smoke_out_path(out_p: &Path, target: SmokeTarget, stem: &str) -> PathBuf {
    if target != SmokeTarget::All {
        return out_p.to_path_buf();
    }
    let parent = out_p.parent().unwrap_or_else(|| Path::new(""));
    let base = out_p
        .file_stem()
        .map_or_else(|| "smoke".to_owned(), |s| s.to_string_lossy().into_owned());
    parent.join(format!("{base}_{stem}.json"))
}

fn persist_and_print(
    opts: &SmokeOpts,
    sha: &str,
    spec: &ArtifactSpec<'_>,
    payload: &serde_json::Value,
    markdown_body: &str,
) -> Result<(), CliError> {
    let (_, git_dirty) = provenance::detect_git_state();
    let verdict = if !spec.gate_passed {
        "FAIL"
    } else if git_dirty {
        "UNVERIFIED — dirty working tree"
    } else {
        "PASS"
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
    // `scripts/render_results.py` takes the verdict from these two fields only.
    let mut payload = payload.clone();
    payload["gate_passed"] = spec.gate_passed.into();
    payload["scale"] = format!("{:?}", opts.scale).into();
    let json_text = serde_json::to_string_pretty(&payload)?;
    if opts.write_results {
        let json_path = opts
            .repo_root
            .join(format!("results/raw/{}.json", spec.stem));
        provenance::write_smoke_json_with_sidecars(
            &json_path,
            spec.stem,
            &opts.config,
            spec.wall_s,
            &json_text,
        )?;
        let md_dir = opts.repo_root.join("results");
        fs::create_dir_all(&md_dir)?;
        pulsar_io::partial_file::write_output(&md_dir.join(format!("{}.md", spec.stem)), &doc)?;
    }
    if let Some(out_p) = &opts.output {
        let dst = resolve_smoke_out_path(out_p, opts.target, spec.stem);
        provenance::write_smoke_json_with_sidecars(
            &dst,
            spec.stem,
            &opts.config,
            spec.wall_s,
            &json_text,
        )?;
    }
    emit_stdout(&doc);
    if opts.enforce_gate && !spec.gate_passed {
        return Err(CliError::GateFailed(spec.stem.to_owned()));
    }
    Ok(())
}
