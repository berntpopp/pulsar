//! Path collision checks, sidecar naming, and mode validation for `pulsar align`, `index`, `bench`.

use std::fs::{self, OpenOptions};
use std::io::ErrorKind;
use std::os::unix::fs::MetadataExt as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use pulsar_io::bai::bai_path;
use pulsar_io::error::IoError;
use pulsar_io::partial_file::is_device_path;
use pulsar_io::path_guard::{Named, check_paths};

use super::{AlignOpts, QUANT_FLAGS, Reads, Role, check_threads, ext_of, next_val};
use crate::CliError;
use crate::provenance::validate_rg_line;

/// The checks common to every command that reads a genome.
pub(super) fn require_inputs(opts: &AlignOpts) -> Result<(), String> {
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

/// The provenance file of the output `out`; the last file a run writes.
pub(crate) fn prov_json(out: &Path) -> Option<PathBuf> {
    sidecars(out).pop()
}

/// Optional `.bai` index path if `--write-bai` is active with a file `--out-bam`.
pub(super) fn bai_output(opts: &AlignOpts) -> Option<PathBuf> {
    opts.write_bai
        .then(|| opts.out_bam.as_deref().map(bai_path))
        .flatten()
}

/// Refuse outputs (`extra` ones included) that would replace an input or each other. The sidecars
/// belong to the first of `extra` or, without one, to the first output of `opts`.
pub(crate) fn check_run_paths(opts: &AlignOpts, extra: &[Named<'_>]) -> Result<(), String> {
    let mut written = extra.to_vec();
    written.extend(opts.outputs());
    let bai = bai_output(opts);
    if let Some(p) = bai.as_deref() {
        written.push(("--write-bai", p));
    }
    let main = extra.first().map(|e| e.1).or_else(|| opts.sidecar_output());
    let side = main.map(sidecars).unwrap_or_default();
    written.extend(side.iter().map(|p| ("the sidecar", p.as_path())));
    check_unique_reads(opts)?;
    check_paths(&opts.inputs(), &written)
}

/// Refuse a read file given twice (R1 as R2, a lane twice): it would be counted twice.
fn check_unique_reads(opts: &AlignOpts) -> Result<(), String> {
    let mut seen = std::collections::BTreeSet::new();
    let reads = opts.inputs().into_iter();
    for (flag, p) in reads.filter(|(f, _)| ["--pair", "--single", "--long"].contains(f)) {
        let file = fs::metadata(p).ok().filter(fs::Metadata::is_file);
        if file.is_some_and(|m| !seen.insert((m.dev(), m.ino()))) {
            return Err(format!(
                "{flag} '{}' is given twice; its reads would be counted twice",
                p.display()
            ));
        }
    }
    Ok(())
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
                "{flag} requires short reads (--pair/--single); --long writes SAM, BAM, --out-counts, --out-fraser, --out-qc, --out-phased-vcf, --out-asj and --out-fusions"
            ));
        }
        if f.needs_gtf && opts.gtf.is_none() && !(opts.is_long() && opts.index.is_some()) {
            return Err(if opts.is_long() {
                format!("{flag} with --long requires --gtf <genes.gtf> or --index <genome.pidx>")
            } else {
                format!("{flag} requires --gtf <genes.gtf>")
            });
        }
        if flag == "--out-sam" && ext_of(p) == "gz" {
            return Err(format!(
                "'{}': SAM output is not compressed; write .bam, or --out-sam /dev/stdout | gzip",
                p.display()
            ));
        }
    }
    if opts.write_bai {
        match opts.out_bam.as_deref() {
            None => {
                return Err("--write-bai requires --out-bam <out.bam> (or -o <out.bam>)".to_owned());
            }
            Some(p) if is_device_path(p) => {
                return Err(
                    "--write-bai requires a regular file --out-bam <out.bam>, not a device/stream"
                        .to_owned(),
                );
            }
            Some(_) => {}
        }
    }
    if opts.mapq_unique.is_some() {
        if opts.is_long() {
            return Err("--mapq-unique applies to short reads (--pair/--single) only".to_owned());
        }
        if opts.out_sam.is_none() && opts.out_bam.is_none() && !opts.outputs().is_empty() {
            return Err("--mapq-unique requires a SAM or BAM output".to_owned());
        }
    }
    validate_long_preset(opts)?;
    validate_tmp_dir(opts.config.tmp_dir.as_deref())?;
    Ok(())
}

/// `--mapq-unique`: an integer above 3, the highest `MAPQ` of a multi-mapped read.
pub(super) fn mapq_unique_arg(args: &[String], i: &mut usize) -> Result<u8, String> {
    let v = next_val(args, i, "--mapq-unique")?;
    (v.parse().ok().filter(|q| *q > 3))
        .ok_or_else(|| format!("--mapq-unique must be an integer from 4 to 255, got '{v}'"))
}

/// Require an explicit long-read `--preset` when `--long` writes `--out-counts` or `--out-fraser`.
fn validate_long_preset(opts: &AlignOpts) -> Result<(), String> {
    if !opts.is_long() {
        return Ok(());
    }
    let table_flag = opts
        .out_counts
        .as_ref()
        .map(|_| "--out-counts")
        .or_else(|| opts.out_fraser.as_ref().map(|_| "--out-fraser"));
    if let Some(flag) = table_flag
        && !matches!(
            opts.config.preset.as_str(),
            "hifi" | "ont-cdna" | "ont-drna"
        )
    {
        return Err(format!(
            "{flag} with --long requires an explicit long-read --preset (hifi|ont-cdna|ont-drna), got '{}'",
            opts.config.preset
        ));
    }
    Ok(())
}

static TMP_DIR_PROBE_SEQ: AtomicU64 = AtomicU64::new(0);

/// Validate that an explicit `--tmp-dir` exists, is a directory, and accepts new files.
fn validate_tmp_dir(tmp_dir: Option<&Path>) -> Result<(), String> {
    let Some(dir) = tmp_dir else {
        return Ok(());
    };
    let meta = fs::metadata(dir).map_err(|e| format!("--tmp-dir '{}': {e}", dir.display()))?;
    if !meta.is_dir() {
        return Err(format!("--tmp-dir '{}' is not a directory", dir.display()));
    }
    let pid = std::process::id();
    for _ in 0..16 {
        let seq = TMP_DIR_PROBE_SEQ.fetch_add(1, Ordering::Relaxed);
        let probe = dir.join(format!(".pulsar-tmpdir-probe.{pid}.{seq}"));
        match OpenOptions::new().write(true).create_new(true).open(&probe) {
            Ok(file) => {
                drop(file);
                let _ = fs::remove_file(&probe);
                return Ok(());
            }
            Err(e) if e.kind() == ErrorKind::AlreadyExists => {}
            Err(e) => {
                return Err(format!(
                    "--tmp-dir '{}' is not writable: {e}",
                    dir.display()
                ));
            }
        }
    }
    Err(format!(
        "--tmp-dir '{}' could not be probed for writability",
        dir.display()
    ))
}

pub(super) fn validate_align_opts(
    opts: &mut AlignOpts,
    short_only: &[String],
) -> Result<(), String> {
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

/// Refuse options that contradict the run; warn about options without effect.
#[expect(clippy::print_stderr, reason = "ineffective-option warning")]
fn validate_effect(opts: &AlignOpts, short_only: &[String]) -> Result<(), String> {
    if let Some(flag) = short_only
        .iter()
        .find(|f| !QUANT_FLAGS.contains(&f.as_str()))
        .filter(|_| opts.is_long())
    {
        return Err(format!(
            "{flag} applies to short reads (--pair/--single) only"
        ));
    }
    let count_flag = short_only
        .iter()
        .find(|f| QUANT_FLAGS.contains(&f.as_str()))
        .map(String::as_str)
        .or(opts
            .config
            .include_zero_genes
            .then_some("--include-zero-genes"));
    if let Some(flag) = count_flag.filter(|_| opts.out_counts.is_none()) {
        // Harmless, and pipelines pass these unconditionally: say so instead of failing.
        eprintln!(
            "warning: {flag} changes only the gene table and has no effect without --out-counts"
        );
    }
    if opts.low_mem && opts.index.is_some() {
        eprintln!(
            "warning: --low-mem has no effect with --index; give it to `pulsar index` instead"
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
