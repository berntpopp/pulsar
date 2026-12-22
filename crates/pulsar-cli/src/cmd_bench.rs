//! `pulsar bench`: one alignment run that prints its timings and counts as JSON.

use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_eval::long_read::run_custom_long_benchmark_with_outputs;
use pulsar_eval::packed_limit::RefusedOutputs;
use pulsar_eval::real_data::run_custom_genome_benchmark;
use pulsar_io::path_guard::Named;

use crate::align_args::{
    AlignOpts, apply_bench_flag, check_run_paths, create_parents, next_path, set_once, validate_run,
};
use crate::{CliError, cmd_align, emit_stdout, provenance};

/// Parsed `pulsar bench` options: those shared with `align`, and its own.
#[derive(Debug, Default)]
pub(crate) struct BenchOpts {
    pub(crate) run: AlignOpts,
    save_index: Option<PathBuf>,
    json: Option<PathBuf>,
    allow_dirty: bool,
}

impl BenchOpts {
    /// The outputs `align` does not have; the JSON report comes first and carries the sidecars.
    fn own_outputs(&self) -> Vec<Named<'_>> {
        let own = [("--json", &self.json), ("--save-index", &self.save_index)];
        own.into_iter()
            .filter_map(|(f, p)| Some((f, p.as_deref()?)))
            .collect()
    }

    fn validate(&self) -> Result<(), String> {
        let run = &self.run;
        validate_run(run)?;
        if !run.long_fqs.is_empty() {
            let ignored = [
                ("--vcf", run.vcf.is_some()),
                ("--index", run.index.is_some()),
                ("--low-mem", run.low_mem),
                ("--out-sam", run.out_sam.is_some()),
                ("--save-index", self.save_index.is_some()),
            ];
            if let Some((flag, _)) = ignored.iter().find(|f| f.1) {
                return Err(format!("{flag} is not supported by bench --long"));
            }
        }
        check_run_paths(run, &self.own_outputs())
    }
}

pub(crate) fn parse_bench_args(args: &[String]) -> Result<BenchOpts, String> {
    let (mut o, mut i) = (BenchOpts::default(), 0usize);
    o.run.config.threads = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "--json" | "--out-json" | "--output" => {
                set_once(&mut o.json, "--json", next_path(args, &mut i, flag)?)?;
            }
            "--save-index" => set_once(&mut o.save_index, flag, next_path(args, &mut i, flag)?)?,
            "--allow-dirty" => o.allow_dirty = true,
            other => {
                if !apply_bench_flag(args, &mut i, &mut o.run)? {
                    return Err(format!("unrecognized bench argument '{other}'"));
                }
            }
        }
        i += 1;
    }
    o.validate()?;
    Ok(o)
}

/// Run the benchmark; the report as JSON text, and the outputs that could not be written.
fn report(o: &BenchOpts) -> Result<(String, Option<RefusedOutputs>), CliError> {
    let run = &o.run;
    if run.long_fqs.is_empty() {
        let mut spec = run.run_spec();
        spec.save_index.clone_from(&o.save_index);
        let (report, _) = run_custom_genome_benchmark(&spec)?;
        return Ok((serde_json::to_string_pretty(&report)?, report.refused));
    }
    let val = run_custom_long_benchmark_with_outputs(
        &run.fasta,
        run.gtf.as_deref(),
        &run.long_fqs,
        run.primary_only,
        (run.out_phased_vcf.as_deref(), run.out_asj.as_deref()),
    )?;
    Ok((serde_json::to_string_pretty(&val)?, None))
}

/// `outputs` without the `refused` ones.
pub(crate) fn written<'a>(outputs: &[&'a Path], refused: Option<&RefusedOutputs>) -> Vec<&'a Path> {
    let ok = |p: &&Path| refused.is_none_or(|r| !r.contains(p));
    outputs.iter().copied().filter(ok).collect()
}

pub(crate) fn run_bench(args: &[String]) -> Result<(), CliError> {
    let o = parse_bench_args(args).map_err(CliError::InvalidArgs)?;
    let outputs: Vec<&Path> = o
        .own_outputs()
        .into_iter()
        .chain(o.run.outputs())
        .map(|n| n.1)
        .collect();
    if outputs.iter().any(|p| provenance::is_results_path(p)) {
        provenance::enforce_clean_benchmark_tree(o.allow_dirty)?;
    }
    create_parents(outputs.iter().copied())?;
    let started_unix = provenance::current_unix_secs();
    let t0 = Instant::now();
    let config = &o.run.config;
    let (json_text, refused) =
        cmd_align::run_with_threads(config.threads, || -> Result<_, CliError> {
            let (txt, refused) = report(&o)?;
            if let Some(p) = &o.json {
                let elapsed = t0.elapsed().as_secs_f64();
                let inputs: Vec<&Path> = o.run.inputs().into_iter().map(|n| n.1).collect();
                provenance::write_json_with_sidecars(
                    p,
                    "bench",
                    config,
                    ((started_unix, elapsed, i32::from(refused.is_some())), &txt),
                    (&inputs, &written(&outputs, refused.as_ref())),
                )?;
            }
            Ok((txt, refused))
        })??;
    emit_stdout(&json_text);
    refused.map_or(Ok(()), |r| Err(r.after_run().into()))
}
