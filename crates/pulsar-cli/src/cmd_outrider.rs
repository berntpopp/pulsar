//! `pulsar outrider`: cohort expression-outlier calls (`pulsar_core::quant_outrider`) from per-sample
//! `--out-counts` gene tables.

use std::fmt::Write as _;
use std::fs;
use std::io::{BufWriter, Read as _, Write as _};
use std::path::{Path, PathBuf};

use pulsar_core::index::rayon::prelude::*;
use pulsar_core::quant::GeneQuantRecord;
use pulsar_core::quant_outrider::{
    FdrMethod, OutriderConfig, OutriderNull, OutriderScreen, auto_nb_ae_latent_q,
    detect_outliers_and_aberrant_samples, detect_outliers_panel,
};
use pulsar_core::splicing::SpliceStrand;
use pulsar_io::error::{IoError, open_maybe_gzip};
use pulsar_io::partial_file::{PartialFile, write_output};
use pulsar_io::retry_io::RetryIo;

#[cfg(test)]
use crate::cohort_out::MIN_COHORT;
use crate::cohort_out::{
    check_min_samples, check_output, extra_table, file_err, next_number, resolve_outrider_cfg,
    stands_apart_messages, warn_low_min_samples,
};
use crate::{CliError, next_arg_path, next_parsed};

#[path = "cohort_protocol.rs"]
pub(crate) mod protocol;
#[path = "cmd_samplesheet.rs"]
pub(crate) mod samplesheet;

use protocol::{check_cohort_protocols, detect_table_protocol};
use samplesheet::{check_unique_paths, load_samplesheet, parse_sample_spec, sort_by_name};

/// Parsed `pulsar outrider` arguments.
pub(crate) struct OutriderArgs {
    /// Cohort samples: cases first (`0..n_cases`), then optional `--panel` controls (`n_cases..`),
    /// each sorted by name.
    pub(crate) samples: Vec<(String, PathBuf)>,
    /// Number of reported case samples (`<= samples.len()`, always `>= 1`).
    pub(crate) n_cases: usize,
    /// Position of each case on the command line.
    pub(crate) rank: Vec<usize>,
    pub(crate) out: PathBuf,
    pub(crate) cfg: OutriderConfig,
    /// `--all`: emit every tested `(sample, gene)` cell for cases without FDR or `|log2_fc|` cuts.
    pub(crate) all: bool,
    /// Minimum cohort size (`--min-samples`, default 25).
    pub(crate) min_samples: usize,
    /// `--allow-mixed-protocol`: allow mixing distinct protocols (e.g. `sr` and `ont-drna`).
    pub(crate) allow_mixed_protocol: bool,
}

fn parse_null_arg(v: &str) -> Result<OutriderNull, CliError> {
    match v {
        "t" => Ok(OutriderNull::T),
        "nb-ae" => Ok(OutriderNull::NbAe),
        _ => Err(CliError::InvalidArgs(format!(
            "invalid --null '{v}' (expected t | nb-ae)"
        ))),
    }
}

fn parse_fdr_arg(v: &str) -> Result<FdrMethod, CliError> {
    match v {
        "bh" => Ok(FdrMethod::Bh),
        "by" => Ok(FdrMethod::By),
        _ => Err(CliError::InvalidArgs(format!(
            "invalid --fdr-method '{v}' (expected bh | by)"
        ))),
    }
}

fn parse_positional_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    if spec.starts_with('-') {
        return Err(CliError::InvalidArgs(format!(
            "unknown outrider argument '{spec}'"
        )));
    }
    parse_sample_spec(spec, "genes.tsv")
}

#[derive(Default)]
struct OutriderOverrides {
    configs: Vec<PathBuf>,
    sets: Vec<String>,
    sheets: Vec<PathBuf>,
    max_fdr: Option<f64>,
    min_median_count: Option<f64>,
    min_samples: Option<usize>,
}

fn parse_outrider_flag(
    args: &[String],
    idx: &mut usize,
    ov: &mut OutriderOverrides,
    cfg: &mut OutriderConfig,
) -> Result<bool, CliError> {
    let flag = args[*idx].as_str();
    match flag {
        "--config" => ov.configs.push(next_arg_path(args, idx, flag)?),
        "--set" => ov.sets.push(next_parsed(args, idx, flag)?),
        "--max-fdr" => {
            let range = ("> 0 and <= 1", (|v| v > 0.0 && v <= 1.0) as fn(f64) -> bool);
            ov.max_fdr = Some(next_number(args, idx, flag, range)?);
        }
        "--min-abs-log2fc" => {
            cfg.min_abs_log2_fc = next_number(args, idx, flag, (">= 0", |v| v >= 0.0))?;
        }
        "--min-median-count" => {
            ov.min_median_count = Some(next_number(args, idx, flag, (">= 0", |v| v >= 0.0))?);
        }
        "--min-samples" => {
            ov.min_samples = Some(check_min_samples(next_parsed(args, idx, flag)?)?);
        }
        "--latent-q" => cfg.latent_q = Some(next_parsed(args, idx, flag)?),
        "--null" => cfg.null = parse_null_arg(&next_parsed::<String>(args, idx, flag)?)?,
        "--fdr-method" => {
            cfg.fdr_method = parse_fdr_arg(&next_parsed::<String>(args, idx, flag)?)?;
        }
        _ => return Ok(false),
    }
    Ok(true)
}

fn append_sheet(
    sheet: PathBuf,
    cases: &mut Vec<(String, PathBuf)>,
    panel: &mut Vec<(String, PathBuf)>,
    sheets: &mut Vec<PathBuf>,
) -> Result<(), CliError> {
    let (sc, sp) = load_samplesheet(&sheet)?;
    cases.extend(sc);
    panel.extend(sp);
    sheets.push(sheet);
    Ok(())
}

fn check_outrider_sheets(
    samples: &[(String, PathBuf)],
    sheets: &[PathBuf],
    out: &Path,
) -> Result<(), CliError> {
    check_unique_paths(samples)?;
    if sheets.is_empty() {
        return Ok(());
    }
    let sheet_ins: Vec<_> = sheets
        .iter()
        .map(|p| (String::from("--samplesheet"), p.clone()))
        .collect();
    crate::align_args::check_cohort_paths(&sheet_ins, out, &[".aberrant.tsv", ".latent_q.tsv"])
}

pub(crate) fn parse_outrider_args(args: &[String]) -> Result<OutriderArgs, CliError> {
    let (mut cases, mut panel, mut out) = (Vec::new(), Vec::new(), None);
    let (mut cfg, mut all, mut allow_mixed) = (OutriderConfig::default(), false, false);
    let (mut ov, mut idx) = (OutriderOverrides::default(), 0);
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--all" => all = true,
            "--allow-mixed-protocol" => allow_mixed = true,
            "--panel" => {
                let spec = next_arg_path(args, &mut idx, flag)?;
                panel.push(parse_sample_spec(&spec.to_string_lossy(), "genes.tsv")?);
            }
            "--samplesheet" => {
                let sheet = next_arg_path(args, &mut idx, flag)?;
                append_sheet(sheet, &mut cases, &mut panel, &mut ov.sheets)?;
            }
            _ if parse_outrider_flag(args, &mut idx, &mut ov, &mut cfg)? => {}
            spec => cases.push(parse_positional_spec(spec)?),
        }
        idx += 1;
    }
    let out = out.ok_or_else(|| CliError::InvalidArgs(String::from("missing -o <out.tsv>")))?;
    if cases.is_empty() {
        return Err(CliError::InvalidArgs(String::from(
            "need >= 1 <sample>=<genes.tsv>",
        )));
    }
    let n_cases = cases.len();
    let rank = sort_by_name(&mut cases);
    sort_by_name(&mut panel);
    let mut samples = cases;
    samples.extend(panel);
    check_outrider_sheets(&samples, &ov.sheets, &out)?;
    let min_samples = resolve_outrider_cfg(
        &samples,
        &ov.configs,
        &ov.sets,
        (ov.max_fdr, ov.min_median_count, ov.min_samples),
        (&out, &mut cfg),
    )?;
    Ok(OutriderArgs {
        samples,
        n_cases,
        rank,
        out,
        cfg,
        all,
        min_samples,
        allow_mixed_protocol: allow_mixed,
    })
}

fn parse_genes_tsv(text: &str, chroms: &mut Vec<String>) -> Result<Vec<GeneQuantRecord>, CliError> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let col = |name: &str| {
        head.iter()
            .position(|h| *h == name)
            .ok_or_else(|| CliError::InvalidArgs(format!("genes table lacks column '{name}'")))
    };
    let (gid, gname, chrom, strand) = (
        col("gene_id")?,
        col("gene_name")?,
        col("chrom")?,
        col("strand")?,
    );
    let (raw, tpm, fdr) = (col("raw_fragments")?, col("tpm")?, col("ase_padj_fdr")?);
    let num = |v: &str| {
        v.parse::<f64>()
            .map_err(|e| CliError::InvalidArgs(format!("'{v}': {e}")))
    };
    let mut out = Vec::new();
    for line in lines.filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| f.get(i).copied().unwrap_or_default();
        let c = chroms
            .iter()
            .position(|x| x == get(chrom))
            .unwrap_or_else(|| {
                chroms.push(get(chrom).to_owned());
                chroms.len() - 1
            });
        out.push(GeneQuantRecord {
            gene_id: get(gid).to_owned(),
            gene_name: get(gname).to_owned(),
            chrom_id: u8::try_from(c).unwrap_or(u8::MAX),
            strand: if get(strand) == "-" {
                SpliceStrand::Reverse
            } else {
                SpliceStrand::Forward
            },
            exonic_length: 0,
            raw_fragments: get(raw)
                .parse()
                .map_err(|e| CliError::InvalidArgs(format!("'{}': {e}", get(raw))))?,
            spliced_fragments: 0,
            cpm: 0.0,
            tpm: num(get(tpm))?,
            h1_alt_count: 0,
            h2_ref_count: 0,
            ase_alt_fraction: 0.5,
            ase_p_value: 1.0,
            ase_padj_fdr: num(get(fdr)).unwrap_or(1.0),
        });
    }
    Ok(out)
}

/// `--null nb-ae` without `--latent-q`: choose `q` automatically, log it, and set it in `cfg` (the
/// aberrant-sample refit reuses it). Returns the `<out>.latent_q.tsv` row.
#[expect(clippy::print_stderr, reason = "user-facing log of the chosen q")]
fn resolve_latent_q(cohort: &[Vec<GeneQuantRecord>], cfg: &mut OutriderConfig) -> Option<String> {
    if let Some(q) = cfg.latent_q {
        return Some(format!("{q}\tcli\n"));
    }
    if cfg.null != OutriderNull::NbAe {
        return None;
    }
    let c = auto_nb_ae_latent_q(cohort, cfg)?;
    let tried: Vec<String> = c
        .scores
        .iter()
        .map(|(q, a)| format!("q{q}={a:.4}"))
        .collect();
    let how = format!(
        "Gavish-Donoho rank {}; injected-outlier AUPRC {}",
        c.gd_rank,
        tried.join(" ")
    );
    eprintln!("pulsar outrider: nb-ae latent q = {} (auto: {how})", c.q);
    if let Some(warn) = c.cap_warning() {
        eprintln!("pulsar outrider: {warn}");
    }
    cfg.latent_q = Some(c.q);
    Some(format!("{}\tauto ({how})\n", c.q))
}

#[cfg(test)]
fn check_cohort_size(n: usize) -> Result<(), CliError> {
    check_cohort_size_with_min(n, MIN_COHORT)
}

fn check_cohort_size_with_min(n: usize, min_samples: usize) -> Result<(), CliError> {
    if n >= min_samples {
        warn_low_min_samples("outrider", min_samples, n);
        return Ok(());
    }
    Err(CliError::InvalidArgs(format!(
        "outrider needs >= {min_samples} samples (got {n}): in smaller cohorts even a complete loss \
         of expression is not significant, so an empty table would not mean \"no outliers\"; add \
         samples of the same tissue and protocol"
    )))
}

type LoadedSample = (Vec<GeneQuantRecord>, Vec<String>, Option<String>);

fn load_one_sample(path: &Path) -> Result<LoadedSample, CliError> {
    let at = path.display();
    let mut reader = open_maybe_gzip(path)?;
    let mut text = String::new();
    reader
        .read_to_string(&mut text)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
    let proto = detect_table_protocol(&text).map_err(|e| match e {
        CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
        other => other,
    })?;
    let mut local_chroms = Vec::new();
    let recs = parse_genes_tsv(&text, &mut local_chroms).map_err(|e| match e {
        CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
        other => other,
    })?;
    Ok((recs, local_chroms, proto))
}

fn load_cohort(a: &OutriderArgs) -> Result<Vec<Vec<GeneQuantRecord>>, CliError> {
    let parsed: Vec<Result<_, CliError>> = a
        .samples
        .par_iter()
        .map(|(_, path)| load_one_sample(path))
        .collect();
    let mut chroms: Vec<String> = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len());
    let mut protos = Vec::with_capacity(a.samples.len());
    for ((name, _), res) in a.samples.iter().zip(parsed) {
        let (mut recs, local_chroms, proto) = res?;
        protos.push((name.clone(), proto));
        let remap: Vec<u8> = local_chroms
            .into_iter()
            .map(|name| {
                let idx = chroms.iter().position(|c| c == &name).unwrap_or_else(|| {
                    chroms.push(name);
                    chroms.len() - 1
                });
                u8::try_from(idx).unwrap_or(u8::MAX)
            })
            .collect();
        if remap.iter().enumerate().any(|(i, &g)| usize::from(g) != i) {
            for r in &mut recs {
                if let Some(&g) = remap.get(usize::from(r.chrom_id)) {
                    r.chrom_id = g;
                }
            }
        }
        cohort.push(recs);
    }
    check_cohort_protocols(&protos, a.allow_mixed_protocol, "outrider")?;
    Ok(cohort)
}

/// `<out>.aberrant.tsv`: failed case samples (`calls = removed`), dysregulated probands in panel
/// mode (`MANY_OUTLIERS_KEPT`, `calls = kept`), and cases standing apart (`kept`), by sample.
fn aberrant_table(a: &OutriderArgs, screen: &OutriderScreen) -> String {
    let n_cases = a.n_cases;
    let mut rows: Vec<(usize, &str)> = (screen.aberrant.iter())
        .filter(|&&s| s < n_cases)
        .map(|&s| {
            let empty = screen.no_reads.contains(&s);
            (
                s,
                if empty {
                    "NO_READS\tremoved"
                } else {
                    "MANY_OUTLIERS\tremoved"
                },
            )
        })
        .collect();
    rows.extend(
        screen
            .kept_aberrant
            .iter()
            .filter(|&&s| s < n_cases)
            .map(|&s| (s, "MANY_OUTLIERS_KEPT\tkept")),
    );
    let apart = screen
        .standing_apart
        .groups
        .iter()
        .flatten()
        .filter(|&&s| s < n_cases);
    rows.extend(apart.map(|&s| (s, "STANDS_APART\tkept")));
    rows.sort_unstable_by_key(|&(s, state)| (a.rank[s], state));
    let mut out = String::from("sample\treason\tcalls\n");
    for (s, state) in rows {
        let _ = writeln!(
            out,
            "{}\t{state}",
            a.samples.get(s).map_or("?", |x| x.0.as_str())
        );
    }
    out
}

/// Name every aberrant sample, and warn when too few samples are left without the removed ones.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
fn warn_aberrant(a: &OutriderArgs, screen: &OutriderScreen) {
    let name = |s: usize| a.samples.get(s).map_or("?", |x| x.0.as_str());
    for &s in &screen.aberrant {
        let why = if screen.no_reads.contains(&s) {
            "has no reads in the tested genes"
        } else {
            "has outliers in too many genes, so it probably failed; its calls are removed"
        };
        eprintln!("pulsar outrider: warning: sample '{}' {why}", name(s));
    }
    for &s in &screen.kept_aberrant {
        eprintln!(
            "pulsar outrider: warning: case sample '{}' has outliers in too many genes; excluded \
             from refit and scored against refit (MANY_OUTLIERS_KEPT)",
            name(s)
        );
    }
    for message in stands_apart_messages(&screen.standing_apart, a.samples.len(), name) {
        eprintln!("pulsar outrider: warning: {message}");
    }
    let excluded = screen.aberrant.len() + screen.kept_aberrant.len();
    let left = a.samples.len().saturating_sub(excluded);
    if left < a.min_samples {
        eprintln!(
            "pulsar outrider: warning: {excluded} aberrant samples (see {}.aberrant.tsv) leave \
             only {left} of >= {} needed samples; missing calls are not evidence of normal \
             expression",
            a.out.display(),
            a.min_samples
        );
    }
}

fn write_table(path: &Path, text: String) -> Result<(), CliError> {
    write_output(path, text).map_err(|e| file_err(path, e))
}

/// Stream the main outrider TSV directly through a buffered writer (keeps `--all` memory bounded).
fn stream_calls_table(a: &OutriderArgs, screen: &OutriderScreen) -> Result<(), CliError> {
    let partial = PartialFile::for_output(&a.out).map_err(|e| file_err(&a.out, e))?;
    let dst = partial.as_ref().map_or(a.out.as_path(), PartialFile::path);
    let file = RetryIo::new(fs::File::create(dst).map_err(|e| file_err(&a.out, e))?);
    let mut w = BufWriter::with_capacity(1 << 20, file);
    writeln!(
        w,
        "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\traw_count\texpected_count"
    )
    .map_err(|e| file_err(&a.out, e))?;
    for c in screen.calls.iter().filter(|c| c.sample_idx < a.n_cases) {
        let name = a.samples.get(c.sample_idx).map_or("?", |s| s.0.as_str());
        writeln!(
            w,
            "{name}\t{}\t{}\t{:.4}\t{:.4}\t{:.6}\t{:.6}\t{:.6e}\t{:.6e}\t{}\t{:.0}\t{:.4}",
            c.gene_id,
            c.gene_name,
            c.observed_tpm,
            c.expected_tpm,
            c.log2_fc,
            c.z_score,
            c.p_value,
            c.padj_fdr,
            c.nmd_mae_coupled,
            c.raw_count,
            c.expected_count
        )
        .map_err(|e| file_err(&a.out, e))?;
    }
    w.flush().map_err(|e| file_err(&a.out, e))?;
    partial
        .map_or(Ok(()), PartialFile::commit)
        .map_err(|e| file_err(&a.out, e))
}

pub(crate) fn execute_outrider(a: &OutriderArgs) -> Result<(), CliError> {
    if a.n_cases == 0 {
        return Err(CliError::InvalidArgs(String::from(
            "need >= 1 <sample>=<genes.tsv>",
        )));
    }
    check_cohort_size_with_min(a.samples.len(), a.min_samples)?;
    check_output(&a.out)?;
    let cohort = load_cohort(a)?;
    let mut cfg = a.cfg;
    if a.all {
        cfg.max_fdr = 1.0;
        cfg.min_abs_log2_fc = 0.0;
    }
    let q_line = resolve_latent_q(&cohort, &mut cfg);
    let screen = if a.n_cases < a.samples.len() {
        detect_outliers_panel(&cohort, &cfg, a.n_cases)
    } else {
        detect_outliers_and_aberrant_samples(&cohort, &cfg)
    };
    stream_calls_table(a, &screen)?;
    warn_aberrant(a, &screen);
    if let Some(path) = extra_table(&a.out, ".aberrant.tsv") {
        write_table(&path, aberrant_table(a, &screen))?;
    }
    // The latent dimension used (`<out>.latent_q.tsv`; `--latent-q <q>` reproduces the run).
    if let Some(line) = q_line
        && let Some(path) = extra_table(&a.out, ".latent_q.tsv")
    {
        write_table(&path, format!("latent_q\tsource\n{line}"))?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "cmd_outrider_tests.rs"]
mod tests;
