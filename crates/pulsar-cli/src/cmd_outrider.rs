//! `pulsar outrider`: cohort expression-outlier calls (`pulsar_core::quant_outrider`) from per-sample
//! `--out-counts` gene tables.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use pulsar_core::quant::GeneQuantRecord;
use pulsar_core::quant_outrider::{OutriderConfig, detect_outliers_and_aberrant_samples};
use pulsar_core::splicing::SpliceStrand;

use crate::{CliError, next_arg_path, next_parsed};

/// Parsed `pulsar outrider` arguments.
pub(crate) struct OutriderArgs {
    samples: Vec<(String, PathBuf)>,
    out: PathBuf,
    cfg: OutriderConfig,
}

pub(crate) fn parse_outrider_args(args: &[String]) -> Result<OutriderArgs, CliError> {
    let (mut samples, mut out, mut cfg) = (Vec::new(), None, OutriderConfig::default());
    let mut idx = 0;
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--max-fdr" => cfg.max_fdr = next_parsed(args, &mut idx, flag)?,
            "--min-abs-log2fc" => cfg.min_abs_log2_fc = next_parsed(args, &mut idx, flag)?,
            "--min-median-count" => cfg.min_median_count = next_parsed(args, &mut idx, flag)?,
            "--latent-q" => cfg.latent_q = Some(next_parsed(args, &mut idx, flag)?),
            spec => {
                let (name, path) = spec.split_once('=').ok_or_else(|| {
                    CliError::InvalidArgs(format!("expected <sample>=<genes.tsv>, got '{spec}'"))
                })?;
                samples.push((name.to_owned(), PathBuf::from(path)));
            }
        }
        idx += 1;
    }
    let out = out.ok_or_else(|| CliError::InvalidArgs(String::from("missing -o <out.tsv>")))?;
    Ok(OutriderArgs { samples, out, cfg })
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
            raw_fragments: get(raw).parse().unwrap_or(0),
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

pub(crate) fn execute_outrider(a: &OutriderArgs) -> Result<(), CliError> {
    let mut chroms = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len());
    for (_, path) in &a.samples {
        cohort.push(parse_genes_tsv(&fs::read_to_string(path)?, &mut chroms)?);
    }
    let (calls, aberrant) = detect_outliers_and_aberrant_samples(&cohort, &[], &a.cfg);
    let mut out = String::from("sample\tgene_id\tlog2_fc\tz_score\tp_value\tpadj_fdr\n");
    for c in &calls {
        let name = a.samples.get(c.sample_idx).map_or("?", |s| s.0.as_str());
        let _ = writeln!(
            out,
            "{name}\t{}\t{:.6}\t{:.6}\t{:.6e}\t{:.6e}",
            c.gene_id, c.log2_fc, c.z_score, c.p_value, c.padj_fdr
        );
    }
    fs::write(&a.out, out)?;
    // Aberrant samples (no gene calls; excluded from the fit): `<out>.aberrant.tsv`.
    let mut bad = String::from("sample\n");
    for s in aberrant {
        let _ = writeln!(bad, "{}", a.samples.get(s).map_or("?", |x| x.0.as_str()));
    }
    let mut path = a.out.clone().into_os_string();
    path.push(".aberrant.tsv");
    fs::write(path, bad)?;
    Ok(())
}
