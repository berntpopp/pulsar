//! Command-line options shared by `pulsar index`, `align` and `bench`. [`PATH_FLAGS`] is the one
//! list of optional input and output paths; parsing, validation, the check that no output replaces
//! an input, directory creation and the provenance record all walk it.

use std::fs;
use std::path::{Path, PathBuf};

use pulsar_core::config::{AlignConfig, CallPreset, LibraryStrand, PulsarConfig, PulsarPreset};
use pulsar_eval::real_data::CustomGenomeBenchSpec;
use pulsar_io::partial_file::is_device_path;
use pulsar_io::path_guard::{Named, check_paths};

#[path = "align_args_validate.rs"]
mod validate;

use self::validate::{bai_output, mapq_unique_arg, require_inputs, validate_align_opts};
pub(crate) use self::validate::{
    check_cohort_paths, check_run_paths, create_parents, prov_json, sidecars, validate_run,
};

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
    pub(crate) write_bai: bool,
    pub(crate) out_cram: Option<PathBuf>,
    pub(crate) out_fraser: Option<PathBuf>,
    pub(crate) out_sj: Option<PathBuf>,
    pub(crate) out_counts: Option<PathBuf>,
    pub(crate) out_star_counts: Option<PathBuf>,
    pub(crate) out_star_log: Option<PathBuf>,
    pub(crate) mapq_unique: Option<u8>,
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
    /// True when CLI calling flags or `--set phasing.*` explicitly customized phasing thresholds.
    pub(crate) phasing_customized: bool,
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
            write_bai: self.write_bai,
            out_cram: self.out_cram.clone(),
            out_fraser: self.out_fraser.clone(),
            out_sj: self.out_sj.clone(),
            out_counts: self.out_counts.clone(),
            out_star_counts: self.out_star_counts.clone(),
            out_star_log: self.out_star_log.clone(),
            mapq_unique: self.mapq_unique,
            include_zero_genes: self.config.include_zero_genes,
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
            tmp_dir: self.config.tmp_dir.clone(),
            old_provenance: None,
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

static PATH_FLAGS: [PathFlag; 20] = [
    path_flag!(["--gtf", "-g"], gtf, Input, Any, gtf: false),
    path_flag!(["--vcf", "-v"], vcf, Input, Any, gtf: false),
    path_flag!(["--index"], index, Input, Any, gtf: false),
    path_flag!(["--out-sam"], out_sam, Output, Any, gtf: false),
    path_flag!(["--out-bam"], out_bam, Output, Any, gtf: false),
    path_flag!(["--out-cram", "--out-pcrm"], out_cram, Output, Short, gtf: false),
    path_flag!(["--out-vcf"], out_vcf, Output, Short, gtf: false),
    path_flag!(["--out-phased-vcf"], out_phased_vcf, Output, Long, gtf: false),
    path_flag!(["--out-fraser"], out_fraser, Output, Any, gtf: false),
    path_flag!(["--out-sj"], out_sj, Output, Short, gtf: false),
    path_flag!(["--out-counts"], out_counts, Output, Any, gtf: true),
    path_flag!(["--out-star-counts"], out_star_counts, Output, Short, gtf: true),
    path_flag!(["--out-star-log"], out_star_log, Output, Short, gtf: false),
    path_flag!(["--out-bedgraph"], out_bedgraph, Output, Short, gtf: false),
    path_flag!(["--out-exon-counts"], out_exon_counts, Output, Short, gtf: true),
    path_flag!(["--out-ir"], out_ir, Output, Short, gtf: true),
    path_flag!(["--out-dog"], out_dog, Output, Short, gtf: true),
    path_flag!(["--out-qc"], out_qc, Output, Any, gtf: false),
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

impl AlignOpts {
    /// The output whose name the sidecars extend; `None` when everything goes to devices.
    pub(crate) fn sidecar_output(&self) -> Option<&Path> {
        let first = self.out_alignment.as_deref().into_iter();
        first
            .chain(self.outputs().into_iter().map(|o| o.1))
            .find(|p| !is_device_path(p))
    }
}

/// Pass-1 layered config inputs collected before applying CLI flag overrides.
#[derive(Default)]
struct LayeredInputs {
    preset: Option<PulsarPreset>,
    call_preset: Option<CallPreset>,
    configs: Vec<PathBuf>,
    sets: Vec<String>,
    phasing_customized: bool,
}

fn collect_layered_inputs(args: &[String]) -> Result<LayeredInputs, String> {
    let (mut inp, mut i) = (LayeredInputs::default(), 0usize);
    while i < args.len() {
        match args[i].as_str() {
            "--preset" => {
                let p_str = next_val(args, &mut i, "--preset")?;
                inp.preset = Some(PulsarPreset::parse(&p_str).ok_or_else(|| {
                    format!("unknown preset '{p_str}' (expected sr|ont-drna|ont-cdna|hifi)")
                })?);
            }
            "--call-preset" => {
                let cp_str = next_val(args, &mut i, "--call-preset")?;
                inp.call_preset = Some(CallPreset::parse(&cp_str).ok_or_else(|| {
                    format!("invalid --call-preset '{cp_str}' (expected balanced|sensitive|strict)")
                })?);
            }
            "--config" => inp.configs.push(next_path(args, &mut i, "--config")?),
            "--set" => {
                let kv = next_val(args, &mut i, "--set")?;
                if kv.trim_start().starts_with("phasing.") {
                    inp.phasing_customized = true;
                }
                inp.sets.push(kv);
            }
            _ => {}
        }
        i += 1;
    }
    Ok(inp)
}

/// Parse CLI arguments for `pulsar align`, applying layered config
/// (`Default` → `--preset` → `--call-preset` → `--config` → env → `--set` → CLI).
pub(crate) fn parse_align_args(args: &[String]) -> Result<AlignOpts, String> {
    let inp = collect_layered_inputs(args)?;
    let mut cfg = inp
        .preset
        .map_or_else(PulsarConfig::default, PulsarConfig::from_preset);
    if let Some(cp) = inp.call_preset {
        cp.apply_to_config(&mut cfg);
    }
    for path in &inp.configs {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read --config '{}': {e}", path.display()))?;
        cfg.apply_toml_str(&text)?;
    }
    apply_env_switches(&mut cfg.align)?;
    for kv in &inp.sets {
        cfg.apply_set_override(kv)
            .map_err(|e| format!("invalid --set '{kv}': {e}"))?;
    }
    let opts = parse_align_cli_overrides(args, cfg, inp.phasing_customized)?;
    // Check `--config` against both outputs and their sidecars (`#416`), so `--config o.sam.config.toml -o o.sam` never overwrites the user's config.
    let configs: Vec<Named<'_>> = inp
        .configs
        .iter()
        .map(|p| ("--config", p.as_path()))
        .collect();
    let side = opts.sidecar_output().map(sidecars).unwrap_or_default();
    let bai = bai_output(&opts);
    let mut written = opts.outputs();
    if let Some(p) = bai.as_deref() {
        written.push(("--write-bai", p));
    }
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

fn parse_align_cli_overrides(
    args: &[String],
    cfg: PulsarConfig,
    phasing_customized: bool,
) -> Result<AlignOpts, String> {
    let mut opts = AlignOpts {
        config: cfg,
        phasing_customized,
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

/// Apply everyday variant-calling CLI flags (`--min-dp`, `--min-alt`, `--min-af`, `--min-gq`,
/// `--allow-homopolymer-indels`) to both SR `short_vcf` and LR `phasing` sections.
fn apply_calling_flag(
    args: &[String],
    i: &mut usize,
    opts: &mut AlignOpts,
) -> Result<bool, String> {
    let flag = args[*i].as_str();
    match flag {
        "--min-dp" => {
            let n = parse_pos_u32(args, i, flag)?;
            (
                opts.config.short_vcf.min_depth,
                opts.config.phasing.min_depth,
            ) = (n, n);
        }
        "--min-alt" => {
            let n = parse_pos_u32(args, i, flag)?;
            (
                opts.config.short_vcf.min_alt_count,
                opts.config.phasing.min_alt_count,
            ) = (n, n);
        }
        "--min-af" => {
            let raw = next_val(args, i, flag)?;
            let f = raw
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite() && (0.0..=1.0).contains(x))
                .ok_or_else(|| format!("{flag} must be a finite number in [0, 1], got '{raw}'"))?;
            (opts.config.short_vcf.min_af, opts.config.phasing.min_af) = (f, f);
        }
        "--min-gq" => {
            let gq = next_val(args, i, flag)?
                .parse::<u8>()
                .map_err(|e| format!("invalid {flag}: {e}"))?;
            (opts.config.short_vcf.min_gq, opts.config.phasing.min_gq) = (gq, gq);
        }
        "--allow-homopolymer-indels" => {
            let raw = next_val(args, i, flag)?;
            let allow = match raw.as_str() {
                "true" => true,
                "false" => false,
                _ => {
                    return Err(format!("invalid {flag} '{raw}' (expected true|false)"));
                }
            };
            opts.config.short_vcf.hp_indel_filter = !allow;
            opts.config.phasing.allow_homopolymer_indels = Some(allow);
        }
        _ => return Ok(false),
    }
    opts.phasing_customized = true;
    Ok(true)
}

fn parse_pos_u32(args: &[String], i: &mut usize, flag: &str) -> Result<u32, String> {
    let raw = next_val(args, i, flag)?;
    raw.parse::<u32>()
        .ok()
        .filter(|&n| n >= 1)
        .ok_or_else(|| format!("{flag} must be an integer >= 1"))
}

fn apply_one_align_flag(
    args: &[String],
    i: &mut usize,
    opts: &mut AlignOpts,
    seen: &mut Seen,
) -> Result<(), String> {
    let flag = args[*i].as_str();
    match flag {
        "--preset" | "--call-preset" | "--config" | "--set" => _ = next_val(args, i, flag)?,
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
        "--tmp-dir" => set_once(&mut opts.config.tmp_dir, flag, next_path(args, i, flag)?)?,
        "--include-zero-genes" => opts.config.include_zero_genes = true,
        "--mapq-unique" => opts.mapq_unique = Some(mapq_unique_arg(args, i)?),
        "--write-bai" => opts.write_bai = true,
        "--out-fusions" => _ = apply_path_flag(args, i, opts)?,
        "--fusion-min-reads" => {
            let n = min_reads_arg(args, i)?;
            opts.fusion_min_reads = Some(n);
            opts.config.fusion.min_reads = n;
        }
        "--two-pass" => {
            seen.short_only.push(flag.to_owned());
            opts.two_pass = true;
        }
        "--learn-single-fragment" => {
            seen.short_only.push(flag.to_owned());
            opts.learn_single_fragment = true;
        }
        other => {
            if !apply_calling_flag(args, i, opts)? && !apply_bench_flag(args, i, opts)? {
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

#[cfg(test)]
#[path = "align_args_tests.rs"]
mod tests;
