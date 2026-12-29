//! Command-line options shared by `pulsar index`, `align` and `bench`. [`PATH_FLAGS`] is the one
//! list of optional input and output paths; parsing, validation, the check that no output replaces
//! an input, directory creation and the provenance record all walk it.

use std::fs;
use std::path::{Path, PathBuf};

use pulsar_core::config::{AlignConfig, LibraryStrand, PulsarConfig, PulsarPreset};
use pulsar_eval::real_data::CustomGenomeBenchSpec;
use pulsar_io::error::IoError;
use pulsar_io::partial_file::is_device_path;
use pulsar_io::path_guard::{Named, check_paths};

use crate::CliError;
use crate::provenance::validate_rg_line;

/// Most worker threads accepted; a larger number is a typo that would only exhaust the system.
const MAX_THREADS: usize = 1024;

/// Parsed CLI options for `pulsar index`.
#[derive(Debug)]
pub(crate) struct IndexOpts {
    pub(crate) fasta: PathBuf,
    pub(crate) gtf: Option<PathBuf>,
    pub(crate) vcf: Option<PathBuf>,
    /// Sample column (`SM`) to load from a multi-sample `--vcf` (`--vcf-sample <SM>`).
    pub(crate) vcf_sample: Option<String>,
    pub(crate) primary_only: bool,
    pub(crate) low_mem: bool,
    pub(crate) threads: usize,
    pub(crate) output: PathBuf,
}

/// Parsed CLI options for `pulsar align` (and the part `pulsar bench` shares with it).
#[derive(Debug, Default)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent on/off CLI switches"
)]
pub(crate) struct AlignOpts {
    pub(crate) fasta: PathBuf,
    pub(crate) index: Option<PathBuf>,
    pub(crate) gtf: Option<PathBuf>,
    pub(crate) vcf: Option<PathBuf>,
    /// Sample column (`SM`) to load from a multi-sample `--vcf` (`--vcf-sample <SM>`).
    pub(crate) vcf_sample: Option<String>,
    pub(crate) primary_only: bool,
    pub(crate) low_mem: bool,
    pub(crate) config: PulsarConfig,
    pub(crate) rg_line: Option<String>,
    pub(crate) pairs: Vec<(PathBuf, PathBuf)>,
    pub(crate) singles: Vec<PathBuf>,
    pub(crate) long_fqs: Vec<PathBuf>,
    pub(crate) two_pass: bool,
    pub(crate) learn_single_fragment: bool,
    /// The alignment output that gets the sidecars; one of the three below.
    pub(crate) out_alignment: Option<PathBuf>,
    pub(crate) out_sam: Option<PathBuf>,
    pub(crate) out_bam: Option<PathBuf>,
    pub(crate) out_cram: Option<PathBuf>,
    pub(crate) out_fraser: Option<PathBuf>,
    pub(crate) out_counts: Option<PathBuf>,
    pub(crate) out_bedgraph: Option<PathBuf>,
    pub(crate) out_exon_counts: Option<PathBuf>,
    pub(crate) out_ir: Option<PathBuf>,
    pub(crate) out_dog: Option<PathBuf>,
    pub(crate) out_qc: Option<PathBuf>,
    pub(crate) out_vcf: Option<PathBuf>,
    pub(crate) out_phased_vcf: Option<PathBuf>,
    pub(crate) out_asj: Option<PathBuf>,
    pub(crate) out_fusions: Option<PathBuf>,
    /// `--fusion-min-reads` (default 2 when unset).
    pub(crate) fusion_min_reads: Option<usize>,
}

impl AlignOpts {
    pub(crate) fn has_short_reads(&self) -> bool {
        !self.pairs.is_empty() || !self.singles.is_empty()
    }

    fn is_long(&self) -> bool {
        !self.long_fqs.is_empty()
    }

    fn set_flags(&self, role: Role) -> impl Iterator<Item = (&'static PathFlag, &Path)> {
        PATH_FLAGS
            .iter()
            .filter(move |f| f.role == role)
            .filter_map(|f| Some((f, (f.get)(self).as_deref()?)))
    }

    /// Every output, with its flag, in the order of [`PATH_FLAGS`].
    pub(crate) fn outputs(&self) -> Vec<Named<'_>> {
        self.set_flags(Role::Output)
            .map(|(f, p)| (f.names[0], p))
            .collect()
    }

    /// Every input file, with its flag; the genome first, the reads last.
    pub(crate) fn inputs(&self) -> Vec<Named<'_>> {
        let mut v = vec![("--fasta", self.fasta.as_path())];
        v.extend(self.set_flags(Role::Input).map(|(f, p)| (f.names[0], p)));
        for (r1, r2) in &self.pairs {
            v.extend([("--pair", r1.as_path()), ("--pair", r2.as_path())]);
        }
        v.extend(self.singles.iter().map(|p| ("--single", p.as_path())));
        v.extend(self.long_fqs.iter().map(|p| ("--long", p.as_path())));
        v
    }

    /// The short-read run described by these options, with the alignment parameters as configured.
    pub(crate) fn run_spec(&self) -> CustomGenomeBenchSpec {
        CustomGenomeBenchSpec {
            fasta: self.fasta.clone(),
            gtf: self.gtf.clone(),
            vcf: self.vcf.clone(),
            vcf_sample: self.vcf_sample.clone(),
            prebuilt_pidx: self.index.clone(),
            fastq_pairs: self.pairs.clone(),
            fastq_singles: self.singles.clone(),
            primary_only: self.primary_only,
            low_mem: self.low_mem,
            align_cfg: self.config.align,
            rg_line: self.rg_line.clone(),
            pg_line: None,
            out_sam: self.out_sam.clone(),
            out_bam: self.out_bam.clone(),
            out_cram: self.out_cram.clone(),
            out_fraser: self.out_fraser.clone(),
            out_counts: self.out_counts.clone(),
            out_bedgraph: self.out_bedgraph.clone(),
            out_exon_counts: self.out_exon_counts.clone(),
            out_ir: self.out_ir.clone(),
            out_dog: self.out_dog.clone(),
            out_qc: self.out_qc.clone(),
            out_vcf: self.out_vcf.clone(),
            save_index: None,
            two_pass: self.two_pass,
            learn_single_fragment: self.learn_single_fragment,
            fusions: self.out_fusions.is_some(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Input,
    Output,
}

/// The reads an option applies to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reads {
    Any,
    Short,
    Long,
}

/// One optional path option of `align` and `bench`.
struct PathFlag {
    names: &'static [&'static str],
    get: fn(&AlignOpts) -> &Option<PathBuf>,
    slot: fn(&mut AlignOpts) -> &mut Option<PathBuf>,
    role: Role,
    reads: Reads,
    needs_gtf: bool,
}

macro_rules! path_flag {
    ($names:expr, $field:ident, $role:ident, $reads:ident, gtf: $gtf:expr) => {
        PathFlag {
            names: &$names,
            get: |o| &o.$field,
            slot: |o| &mut o.$field,
            role: Role::$role,
            reads: Reads::$reads,
            needs_gtf: $gtf,
        }
    };
}

static PATH_FLAGS: [PathFlag; 17] = [
    path_flag!(["--gtf", "-g"], gtf, Input, Any, gtf: false),
    path_flag!(["--vcf", "-v"], vcf, Input, Any, gtf: false),
    path_flag!(["--index"], index, Input, Any, gtf: false),
    path_flag!(["--out-sam"], out_sam, Output, Any, gtf: false),
    path_flag!(["--out-bam"], out_bam, Output, Short, gtf: false),
    path_flag!(["--out-cram", "--out-pcrm"], out_cram, Output, Short, gtf: false),
    path_flag!(["--out-vcf"], out_vcf, Output, Short, gtf: false),
    path_flag!(["--out-phased-vcf"], out_phased_vcf, Output, Long, gtf: false),
    path_flag!(["--out-fraser"], out_fraser, Output, Short, gtf: false),
    path_flag!(["--out-counts"], out_counts, Output, Short, gtf: true),
    path_flag!(["--out-bedgraph"], out_bedgraph, Output, Short, gtf: false),
    path_flag!(["--out-exon-counts"], out_exon_counts, Output, Short, gtf: true),
    path_flag!(["--out-ir"], out_ir, Output, Short, gtf: true),
    path_flag!(["--out-dog"], out_dog, Output, Short, gtf: true),
    path_flag!(["--out-qc"], out_qc, Output, Short, gtf: false),
    path_flag!(["--out-asj"], out_asj, Output, Long, gtf: false),
    path_flag!(["--out-fusions"], out_fusions, Output, Any, gtf: false),
];

pub(crate) fn next_val(args: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    *idx += 1;
    args.get(*idx)
        .cloned()
        .ok_or_else(|| format!("missing value after {flag}"))
}

fn next_non_empty_val(args: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    let val = next_val(args, idx, flag)?;
    if val.trim().is_empty() {
        return Err(format!("{flag} requires a non-empty value"));
    }
    Ok(val)
}

/// The path after `flag`; empty (an unset shell variable) is an error.
pub(crate) fn next_path(args: &[String], idx: &mut usize, flag: &str) -> Result<PathBuf, String> {
    *idx += 1;
    match args.get(*idx) {
        Some(p) if !p.is_empty() => Ok(PathBuf::from(p)),
        _ => Err(format!("missing path after {flag}")),
    }
}

/// Store the path of an option that may be given once.
pub(crate) fn set_once(slot: &mut Option<PathBuf>, flag: &str, p: PathBuf) -> Result<(), String> {
    if slot.is_some() {
        return Err(format!("duplicate {flag}: it can be given only once"));
    }
    *slot = Some(p);
    Ok(())
}

pub(crate) fn check_threads(n: usize) -> Result<usize, String> {
    if n > MAX_THREADS {
        return Err(format!(
            "--threads {n} is too large (at most {MAX_THREADS})"
        ));
    }
    Ok(n)
}

/// The options that `index`, `align` and `bench` share. `false`: not one of them.
fn apply_shared_flag(args: &[String], i: &mut usize, opts: &mut AlignOpts) -> Result<bool, String> {
    let flag = args[*i].as_str();
    match flag {
        "--fasta" | "-f" => {
            let mut slot = (!opts.fasta.as_os_str().is_empty()).then(PathBuf::new);
            set_once(&mut slot, "--fasta", next_path(args, i, "--fasta")?)?;
            opts.fasta = slot.unwrap_or_default();
        }
        "--vcf-sample" => opts.vcf_sample = Some(next_non_empty_val(args, i, flag)?),
        "--threads" | "-t" => {
            let n = next_val(args, i, "--threads")?
                .parse::<usize>()
                .map_err(|e| format!("invalid --threads: {e}"))?;
            opts.config.threads = check_threads(n)?;
        }
        "--primary-only" => opts.primary_only = true,
        "--low-mem" => opts.low_mem = true,
        _ => return Ok(false),
    }
    Ok(true)
}

fn apply_path_flag(args: &[String], i: &mut usize, opts: &mut AlignOpts) -> Result<bool, String> {
    let flag = args[*i].as_str();
    let Some(f) = PATH_FLAGS.iter().find(|f| f.names.contains(&flag)) else {
        return Ok(false);
    };
    let p = next_path(args, i, flag)?;
    set_once((f.slot)(opts), flag, p.clone())?;
    if ["--out-sam", "--out-bam", "--out-cram"].contains(&f.names[0]) {
        opts.out_alignment.get_or_insert(p);
    }
    Ok(true)
}

/// The options of `bench` that it shares with `align`. `false`: not one of them.
pub(crate) fn apply_bench_flag(
    args: &[String],
    i: &mut usize,
    opts: &mut AlignOpts,
) -> Result<bool, String> {
    match args[*i].as_str() {
        "--out-fusions" => Ok(false), // `bench` has no fusion report
        "--pair" => {
            let r1 = next_path(args, i, "--pair <r1>")?;
            opts.pairs.push((r1, next_path(args, i, "--pair <r2>")?));
            Ok(true)
        }
        "--single" | "-U" => {
            opts.singles.push(next_path(args, i, "--single")?);
            Ok(true)
        }
        "--long" => {
            opts.long_fqs.push(next_path(args, i, "--long")?);
            Ok(true)
        }
        _ => Ok(apply_shared_flag(args, i, opts)? || apply_path_flag(args, i, opts)?),
    }
}

/// Parse CLI arguments for `pulsar index`.
pub(crate) fn parse_index_args(args: &[String]) -> Result<IndexOpts, String> {
    let (mut opts, mut output, mut i) = (AlignOpts::default(), None, 0usize);
    opts.config.threads = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--output" | "--out" | "-o" => {
                set_once(&mut output, "-o", next_path(args, &mut i, "-o")?)?;
            }
            "--gtf" | "-g" | "--vcf" | "-v" => _ = apply_path_flag(args, &mut i, &mut opts)?,
            other => {
                if !apply_shared_flag(args, &mut i, &mut opts)? {
                    return Err(format!("unknown index argument '{other}'"));
                }
            }
        }
        i += 1;
    }
    let output = output.ok_or_else(|| "-o <out.pidx> is required".to_owned());
    require_inputs(&opts)?;
    let output = output?;
    let sidecars = sidecars(&output);
    let mut written = vec![("-o", output.as_path())];
    written.extend(sidecars.iter().map(|p| ("the sidecar", p.as_path())));
    check_paths(&opts.inputs(), &written)?;
    Ok(IndexOpts {
        fasta: opts.fasta,
        gtf: opts.gtf,
        vcf: opts.vcf,
        vcf_sample: opts.vcf_sample,
        primary_only: opts.primary_only,
        low_mem: opts.low_mem,
        threads: opts.config.threads,
        output,
    })
}

/// The checks common to every command that reads a genome.
fn require_inputs(opts: &AlignOpts) -> Result<(), String> {
    if opts.fasta.as_os_str().is_empty() {
        return Err("--fasta <ref.fa> is required".to_owned());
    }
    if opts.vcf_sample.is_some() && opts.vcf.is_none() {
        return Err("--vcf-sample requires --vcf <vars.vcf>".to_owned());
    }
    Ok(())
}

/// The files written next to the output `out`.
pub(crate) fn sidecars(out: &Path) -> Vec<PathBuf> {
    if is_device_path(out) {
        return Vec::new();
    }
    [".config.toml", ".prov.json"]
        .iter()
        .map(|ext| PathBuf::from(format!("{}{ext}", out.display())))
        .collect()
}

/// Refuse outputs (`extra` ones included) that would replace an input or each other. The sidecars
/// belong to the first of `extra` or, without one, to the first output of `opts`.
pub(crate) fn check_run_paths(opts: &AlignOpts, extra: &[Named<'_>]) -> Result<(), String> {
    let mut written = extra.to_vec();
    written.extend(opts.outputs());
    let main = extra.first().map(|e| e.1).or_else(|| opts.sidecar_output());
    let side = main.map(sidecars).unwrap_or_default();
    written.extend(side.iter().map(|p| ("the sidecar", p.as_path())));
    check_paths(&opts.inputs(), &written)
}

impl AlignOpts {
    /// The output whose name the sidecars extend; `None` when everything goes to devices.
    pub(crate) fn sidecar_output(&self) -> Option<&Path> {
        let first = self.out_alignment.as_deref().into_iter();
        first
            .chain(self.outputs().into_iter().map(|o| o.1))
            .find(|p| !is_device_path(p))
    }
}

/// [`check_paths`] for a cohort command: `<sample>=<table>` inputs, `-o <out>` and `<out><ext>`.
pub(crate) fn check_cohort_paths<'a>(
    samples: impl IntoIterator<Item = &'a (String, PathBuf)>,
    out: &Path,
    exts: &[&str],
) -> Result<(), CliError> {
    let inputs: Vec<Named<'_>> = samples
        .into_iter()
        .map(|(name, p)| (name.as_str(), p.as_path()))
        .collect();
    let side: Vec<PathBuf> = exts
        .iter()
        .map(|ext| PathBuf::from(format!("{}{ext}", out.display())))
        .collect();
    let mut written = vec![("-o", out)];
    written.extend(side.iter().map(|p| ("the extra table", p.as_path())));
    check_paths(&inputs, &written).map_err(CliError::InvalidArgs)
}

/// Create the directories of the outputs.
pub(crate) fn create_parents<'a>(paths: impl IntoIterator<Item = &'a Path>) -> Result<(), IoError> {
    for parent in paths.into_iter().filter_map(Path::parent) {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|source| IoError::File {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }
    Ok(())
}

/// Parse CLI arguments for `pulsar align`, applying layered config (`Default` → `--preset` → `--config` → CLI).
pub(crate) fn parse_align_args(args: &[String]) -> Result<AlignOpts, String> {
    let mut cfg = PulsarConfig::default();
    let (mut configs, mut i) = (Vec::new(), 0usize);
    while i < args.len() {
        match args[i].as_str() {
            "--preset" => {
                let p_str = next_val(args, &mut i, "--preset")?;
                let preset = PulsarPreset::parse(&p_str).ok_or_else(|| {
                    format!("unknown preset '{p_str}' (expected sr|ont-drna|ont-cdna|hifi)")
                })?;
                cfg = PulsarConfig::from_preset(preset);
            }
            "--config" => configs.push(next_path(args, &mut i, "--config")?),
            _ => {}
        }
        i += 1;
    }
    for path in &configs {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read --config '{}': {e}", path.display()))?;
        cfg.apply_toml_str(&text)?;
    }
    apply_env_switches(&mut cfg.align)?;
    let opts = parse_align_cli_overrides(args, cfg)?;
    // Check `--config` against both outputs and their sidecars (`#416`), so `--config o.sam.config.toml -o o.sam` never overwrites the user's config.
    let configs: Vec<Named<'_>> = configs.iter().map(|p| ("--config", p.as_path())).collect();
    let side = opts.sidecar_output().map(sidecars).unwrap_or_default();
    let mut written = opts.outputs();
    written.extend(side.iter().map(|p| ("the sidecar", p.as_path())));
    check_paths(&configs, &written)?;
    Ok(opts)
}

/// v0.21 overhang approximations (`--config` keys too; env overrides `--config`), `0` = v0.20
/// scans; the effective values land in `<out>.config.toml`.
fn apply_env_switches(align: &mut AlignConfig) -> Result<(), String> {
    for (k, v) in [
        ("PULSAR_OVERHANG_MATE_BOUND", &mut align.overhang_mate_bound),
        (
            "PULSAR_OVERHANG_SINGLE_SCAN",
            &mut align.overhang_single_scan,
        ),
    ] {
        apply_env_switch(k, std::env::var(k).ok().as_deref(), v)?;
    }
    // #365 junction-recall switches, same `0|1` contract (`PULSAR_JUNCTION_EXACT_ANNOT=0` = v0.21).
    for (_, k, v) in align.junction.slots() {
        apply_env_switch(k, std::env::var(k).ok().as_deref(), v)?;
    }
    Ok(())
}

/// `0` / `1` sets the switch, unset leaves it; anything else is an error, not a silent no-op.
fn apply_env_switch(key: &str, raw: Option<&str>, v: &mut bool) -> Result<(), String> {
    match raw {
        None => {}
        Some("0") => *v = false,
        Some("1") => *v = true,
        Some(other) => return Err(format!("{key} must be 0 or 1, got '{other}'")),
    }
    Ok(())
}

const QUANT_FLAGS: [&str; 5] = [
    "--library-strand",
    "--ase-overlap",
    "--ase-from-calls",
    "--count-ambiguous",
    "--count-multimappers",
];

/// [`QUANT_FLAGS`]: `--library-strand`, `--count-ambiguous`, `--count-multimappers` (`#368`),
/// `--ase-overlap` and `--ase-from-calls` (`#370`; genotyper hets minus ADAR and `WCA` APOBEC1
/// editing-pattern sites).
fn apply_quant_flag(args: &[String], i: &mut usize, cfg: &mut AlignConfig) -> Result<(), String> {
    let flag = args[*i].clone();
    if flag == "--ase-from-calls" {
        cfg.ase_from_calls = true;
        return Ok(());
    }
    let v = next_val(args, i, &flag)?;
    match (flag.as_str(), v.as_str()) {
        ("--ase-overlap", "best" | "all") => cfg.ase_overlap_all = v == "all",
        ("--ase-overlap", _) => {
            return Err(format!("invalid --ase-overlap '{v}' (expected best|all)"));
        }
        ("--count-ambiguous", "assign" | "drop") => cfg.count_drop_ambiguous = v == "drop",
        ("--count-multimappers", "all" | "unique") => cfg.count_unique_only = v == "unique",
        ("--count-ambiguous" | "--count-multimappers", _) => {
            return Err(format!(
                "invalid {flag} '{v}' (expected assign|drop or all|unique)"
            ));
        }
        _ => {
            cfg.library_strand = LibraryStrand::parse(&v).ok_or_else(|| {
                format!("invalid --library-strand '{v}' (expected none|forward|reverse)")
            })?;
        }
    }
    Ok(())
}

/// The file extension in lower case (`sam` without one).
pub(crate) fn ext_of(p: &Path) -> String {
    p.extension()
        .map_or_else(|| "sam".to_owned(), |e| e.to_string_lossy().to_lowercase())
}

/// `-o <path>`: the format follows the extension.
fn assign_out_by_ext(opts: &mut AlignOpts, p: PathBuf) -> Result<(), String> {
    let (slot, flag) = match ext_of(&p).as_str() {
        "bam" => (&mut opts.out_bam, "bam alignment output"),
        "cram" | "pcrm" => (&mut opts.out_cram, "cram alignment output"),
        _ => (&mut opts.out_sam, "sam alignment output"),
    };
    set_once(slot, flag, p.clone())?;
    opts.out_alignment = Some(p);
    Ok(())
}

/// What the parser must remember besides the options themselves.
#[derive(Default)]
struct Seen {
    fq1s: Vec<PathBuf>,
    fq2s: Vec<PathBuf>,
    /// Options on the command line that act on short reads only.
    short_only: Vec<String>,
}

fn parse_align_cli_overrides(args: &[String], cfg: PulsarConfig) -> Result<AlignOpts, String> {
    let mut opts = AlignOpts {
        config: cfg,
        ..AlignOpts::default()
    };
    let (mut seen, mut i) = (Seen::default(), 0usize);
    while i < args.len() {
        apply_one_align_flag(args, &mut i, &mut opts, &mut seen)?;
        i += 1;
    }
    if seen.fq1s.len() != seen.fq2s.len() {
        return Err("--fq1 and --fq2 must be specified an equal number of times".to_owned());
    }
    opts.pairs.extend(seen.fq1s.into_iter().zip(seen.fq2s));
    validate_align_opts(&mut opts, &seen.short_only)?;
    if opts.config.threads == 0 {
        opts.config.threads = pulsar_core::index::rayon::current_num_threads();
    }
    Ok(opts)
}

fn apply_one_align_flag(
    args: &[String],
    i: &mut usize,
    opts: &mut AlignOpts,
    seen: &mut Seen,
) -> Result<(), String> {
    let flag = args[*i].as_str();
    match flag {
        "--preset" | "--config" => _ = next_val(args, i, flag)?, // applied before
        "--seed" => {
            opts.config.seed = next_val(args, i, "--seed")?
                .parse::<u64>()
                .map_err(|e| format!("invalid --seed: {e}"))?;
        }
        "--rg" => opts.rg_line = Some(next_val(args, i, "--rg")?),
        f if QUANT_FLAGS.contains(&f) => {
            seen.short_only.push(f.to_owned());
            apply_quant_flag(args, i, &mut opts.config.align)?;
        }
        "--fq1" | "-1" => seen.fq1s.push(next_path(args, i, "--fq1")?),
        "--fq2" | "-2" => seen.fq2s.push(next_path(args, i, "--fq2")?),
        "--out" | "-o" => assign_out_by_ext(opts, next_path(args, i, "-o")?)?,
        "--out-fusions" => _ = apply_path_flag(args, i, opts)?,
        "--fusion-min-reads" => opts.fusion_min_reads = Some(min_reads_arg(args, i)?),
        "--two-pass" => {
            seen.short_only.push(flag.to_owned());
            opts.two_pass = true;
        }
        "--learn-single-fragment" => {
            seen.short_only.push(flag.to_owned());
            opts.learn_single_fragment = true;
        }
        other => {
            if !apply_bench_flag(args, i, opts)? {
                return Err(format!("unknown align argument '{other}'"));
            }
        }
    }
    Ok(())
}

fn min_reads_arg(args: &[String], i: &mut usize) -> Result<usize, String> {
    let v = next_val(args, i, "--fusion-min-reads")?;
    let n = v.parse::<usize>().ok().filter(|&n| n >= 1);
    n.ok_or_else(|| "--fusion-min-reads must be an integer >= 1".to_owned())
}

/// The checks of `align` and `bench`: required inputs, and outputs that fit the kind of reads.
pub(crate) fn validate_run(opts: &AlignOpts) -> Result<(), String> {
    require_inputs(opts)?;
    if opts.has_short_reads() && opts.is_long() {
        return Err(
            "cannot combine short-read (--pair/--fq1/--fq2/--single) and --long in the same invocation"
                .to_owned(),
        );
    }
    for (f, p) in opts.set_flags(Role::Output) {
        let flag = f.names[0];
        if f.reads == Reads::Long && !opts.is_long() {
            return Err(format!("{flag} requires --long reads"));
        }
        if f.reads == Reads::Short && opts.is_long() {
            return Err(format!(
                "{flag} requires short reads (--pair/--single); --long writes SAM, --out-phased-vcf, --out-asj and --out-fusions"
            ));
        }
        if f.needs_gtf && opts.gtf.is_none() {
            return Err(format!("{flag} requires --gtf <genes.gtf>"));
        }
        if flag == "--out-sam" && ext_of(p) == "gz" {
            return Err(format!(
                "'{}': SAM output is not compressed; write .bam, or --out-sam /dev/stdout | gzip",
                p.display()
            ));
        }
    }
    Ok(())
}

fn validate_align_opts(opts: &mut AlignOpts, short_only: &[String]) -> Result<(), String> {
    check_threads(opts.config.threads)?; // `--config` sets it too
    if let Some(rg) = opts.rg_line.as_deref() {
        validate_rg_line(rg)?;
    }
    if opts.is_long() && opts.out_phased_vcf.is_none() {
        opts.out_phased_vcf = opts.out_vcf.take();
    }
    validate_run(opts)?;
    if !opts.has_short_reads() && !opts.is_long() {
        return Err("at least one --pair <r1> <r2>, --single <reads.fq.gz>, or --long <reads.fq.gz> is required".to_owned());
    }
    validate_effect(opts, short_only)?;
    if opts.outputs().is_empty() {
        let stdout_p = PathBuf::from("/dev/stdout");
        opts.out_sam = Some(stdout_p.clone());
        opts.out_alignment = Some(stdout_p);
    }
    check_run_paths(opts, &[])
}

/// Refuse options that contradict the run; warn about gene-table options without a gene table.
#[expect(clippy::print_stderr, reason = "ineffective-option warning")]
fn validate_effect(opts: &AlignOpts, short_only: &[String]) -> Result<(), String> {
    if let Some(flag) = short_only.first().filter(|_| opts.is_long()) {
        return Err(format!(
            "{flag} applies to short reads (--pair/--single) only"
        ));
    }
    let count_flag = short_only
        .iter()
        .find(|f| QUANT_FLAGS.contains(&f.as_str()));
    if let Some(flag) = count_flag.filter(|_| opts.out_counts.is_none()) {
        // Harmless, and pipelines pass these unconditionally: say so instead of failing.
        eprintln!(
            "warning: {flag} changes only the gene table and has no effect without --out-counts"
        );
    }
    if opts.vcf.is_some() && short_only.iter().any(|f| f == "--ase-from-calls") {
        return Err("--ase-from-calls is for runs without --vcf; give only one of them".to_owned());
    }
    if opts.fusion_min_reads.is_some() && opts.out_fusions.is_none() {
        return Err("--fusion-min-reads requires --out-fusions <out.tsv>".to_owned());
    }
    Ok(())
}

#[cfg(test)]
#[path = "align_args_tests.rs"]
mod tests;
