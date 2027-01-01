//! Implementation of `pulsar index` and streaming `pulsar align` subcommands (`#16`, `#17`, `#19`).

use std::io;
use std::path::Path;
use std::time::Instant;

use pulsar_core::config::PulsarConfig;
use pulsar_core::index::rayon::ThreadPoolBuilder;
use pulsar_core::short_vcf::ShortVcfConfig;
use pulsar_eval::load_or_build_spliced_index_with_vcf_sample;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, EvalError};
use pulsar_eval::short_align::{OutputDigests, run_custom_genome_benchmark_with_vcf_config};
use pulsar_io::error::IoError;
use pulsar_io::partial_file::{empty_existing, is_device_path, write_output};

use crate::align_args::{AlignOpts, IndexOpts, create_parents, ext_of, prov_json};
use crate::cmd_align_fusion::write_sr_fusions;
use crate::cmd_align_long::execute_long_align;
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

pub(crate) fn map_file_err(path: &Path, source: io::Error) -> EvalError {
    EvalError::Io(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

/// Execute `pulsar index` (`#16`, `#17`, `#19`).
pub(crate) fn execute_index(opts: &IndexOpts) -> Result<(), EvalError> {
    let started_unix = current_unix_secs();
    let t0 = Instant::now();
    let mut inputs: Vec<&Path> = vec![opts.fasta.as_path()];
    inputs.extend(opts.gtf.as_deref());
    inputs.extend(opts.vcf.as_deref());
    let workers = if opts.threads == 0 {
        inputs.len()
    } else {
        opts.threads.div_ceil(4).clamp(1, 4)
    };
    let pre_digests = (!is_device_path(&opts.output))
        .then(|| spawn_input_digests(&inputs, workers))
        .flatten();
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
            (opts.primary_only, opts.low_mem, true),
        )?;
        create_parents([opts.output.as_path()])?;
        let out_digest = pulsar_eval::save_spliced_index_pidx_hashed(
            &opts.output,
            &loaded.index,
            opts.gtf.as_deref(),
            &loaded.q_txs,
        )
        .map_err(|e| map_file_err(&opts.output, e))?;
        // After the only data file: until here the old index and its provenance belong together.
        if let Some(p) = prov_json(&opts.output) {
            empty_existing(&p).map_err(|e| map_file_err(&p, e))?;
        }
        let wall_s = t0.elapsed().as_secs_f64();
        let in_pre = pre_digests.and_then(|h| h.join().ok()).unwrap_or_default();
        let out_pre: Vec<DigestEntry> = out_digest
            .and_then(|d| written_digest_entry(&opts.output, d))
            .into_iter()
            .collect();
        write_provenance_sidecars_with_io::<&Path, &Path>(
            &opts.output,
            (&inputs, &[], (&in_pre, &out_pre)),
            "index",
            &cfg,
            (started_unix, wall_s, 0),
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
            "[pulsar::warning] Writing pulsar PCRM columnar container to '{}'. \
             Note: PCRM is pulsar's native reference-compressed format, not GA4GH CRAM 3.0. \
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
    output_paths.extend(all.filter(|p| !is_device_path(p)));
    create_parents(output_paths.iter().copied())?;
    warn_pcrm_name(opts);
    let started_unix = current_unix_secs();
    let t0 = Instant::now();
    let input_paths: Vec<&Path> = opts.inputs().into_iter().map(|i| i.1).collect();
    // No output means no sidecar, so nothing to hash; cap pre-hash to <= 2 threads so even
    // BAM-less runs stay <= 21 threads, while BAM/SAM/CRAM runs drain pre-digests in Sha256Writer.
    let workers = opts.config.threads.div_ceil(4).clamp(1, 2);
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
                (started_unix, wall_s, 0),
            )
            .map_err(|e| map_file_err(out, e))?;
        }
        Ok(())
    })
    .map_err(|e| map_file_err(&opts.fasta, e))?
}

/// The effective config and the alignment outputs' digest entries for the provenance sidecar.
pub(crate) type Aligned = (PulsarConfig, Vec<DigestEntry>);

fn execute_short_align(opts: &AlignOpts) -> Result<Aligned, EvalError> {
    let args: Vec<String> = std::env::args().collect();
    let align_cfg = opts.config.align;
    let out_cfg = opts.config.outlier.to_fraser2_config();
    let spec = CustomGenomeBenchSpec {
        align_cfg,
        pg_line: Some(format_sam_pg_line(&opts.config, &args)),
        old_provenance: opts.sidecar_output().and_then(prov_json),
        ..opts.run_spec()
    };
    let vcf_cfg = ShortVcfConfig::from(opts.config.short_vcf);
    let (report, mut records) = run_custom_genome_benchmark_with_vcf_config(&spec, &vcf_cfg)?;
    pulsar_eval::mem_report::log_rss("after align");
    if let (Some(p), Some(ev)) = (&opts.out_fusions, &report.sr_fusions) {
        write_sr_fusions(p, ev, &opts.config.fusion).map_err(|e| map_file_err(p, e))?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align_args::parse_align_args;
    use std::fs;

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
        assert!(
            fs::read_to_string(&out_fraser)?
                .contains("\tu_donor\tu_acceptor\tn_split_ambiguous\tparalog_group\n")
        );
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn execute_index_streams_sha256_and_prehashes_inputs_into_provenance() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_idx_prov_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, gtf, out) = (dir.join("ref.fa"), dir.join("g.gtf"), dir.join("ref.pidx"));
        let seq = "ACGTTGCAAGCCGGTTAATTCCGGCTAGCTGATCGATCGAGGCCAATT".repeat(8);
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        fs::write(
            &gtf,
            "chr1\t.\texon\t1\t120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\t.\texon\t201\t320\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )?;
        let opts = IndexOpts {
            fasta: fa.clone(),
            gtf: Some(gtf.clone()),
            vcf: None,
            vcf_sample: None,
            output: out.clone(),
            threads: 2,
            primary_only: false,
            low_mem: false,
        };
        execute_index(&opts).map_err(io::Error::other)?;
        let pidx_bytes = fs::read(&out)?;
        let prov: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(dir.join("ref.pidx.prov.json"))?)
                .map_err(io::Error::other)?;
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(
            prov["outputs"][0]["sha256"].as_str(),
            Some(pulsar_core::config::sha256_hex(&pidx_bytes).as_str())
        );
        assert_eq!(
            prov["outputs"][0]["bytes"].as_u64(),
            Some(pidx_bytes.len() as u64)
        );
        assert!(prov["digest_s"].as_f64().is_some_and(|d| d < 1.0));
        assert_eq!(prov["inputs"].as_array().map_or(0, Vec::len), 2);
        Ok(())
    }

    #[test]
    fn calling_flags_wire_through_short_vcf_and_suppress_long_small_sample_auto_relax()
    -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_w3_call_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, fq, lr_fq) = (dir.join("ref.fa"), dir.join("se.fq"), dir.join("lr.fq"));
        let seq = concat!(
            "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
            "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
            "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
            "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
        );
        fs::write(&fa, format!(">chr1\n{seq}\n"))?;
        let mut fq_txt = String::new();
        for i in 0..12usize {
            let mut r = seq.as_bytes()[i..i + 80].to_vec();
            if i % 2 == 1 {
                r[40 - i] = b'C';
            }
            let _ = std::fmt::Write::write_fmt(
                &mut fq_txt,
                format_args!(
                    "@r{i}\n{}\n+\n{}\n",
                    String::from_utf8_lossy(&r),
                    "I".repeat(80)
                ),
            );
        }
        fs::write(&fq, fq_txt)?;
        let run = |raw: String| -> io::Result<()> {
            let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
            let opts = parse_align_args(&args).map_err(io::Error::other)?;
            execute_align(&opts).map_err(io::Error::other)
        };
        let (def_p, strict_p, lr_vcf) = (dir.join("d.vcf"), dir.join("s.vcf"), dir.join("l.vcf"));
        let sr = format!("--fasta {} --single {}", fa.display(), fq.display());
        run(format!("{sr} --out-vcf {}", def_p.display()))?;
        run(format!(
            "{sr} --out-vcf {} --min-dp 20 --min-gq 35",
            strict_p.display()
        ))?;
        assert!(fs::read_to_string(&def_p)?.contains("\"GQ is below 20: "));
        assert!(fs::read_to_string(&strict_p)?.contains("\"GQ is below 35: "));
        assert!(fs::read_to_string(&def_p)?.contains("\nchr1\t41\t.\tA\tC\t"));
        assert!(!fs::read_to_string(&strict_p)?.contains("\nchr1\t41\t"));

        fs::write(
            &lr_fq,
            format!("@l1\n{seq}\n+\n{}\n", "I".repeat(seq.len())),
        )?;
        let lr = format!(
            "--preset hifi --call-preset strict --fasta {} --long {} --out-phased-vcf {}",
            fa.display(),
            lr_fq.display(),
            lr_vcf.display()
        );
        run(lr)?;
        let cfg = fs::read_to_string(format!("{}.config.toml", lr_vcf.display()))?;
        assert!(cfg.contains("call_preset = \"strict\"") && cfg.contains("min_depth = 12"));
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    fn mock_fusion_evidence() -> pulsar_eval::sr_fusion::SrFusionEvidence {
        use pulsar_core::quant::QuantTranscript;
        use pulsar_core::splice_refine::FusionCandidate;
        use pulsar_core::splicing::SpliceStrand::Forward;
        use pulsar_eval::fusion_annot::FusionAnnot;
        use pulsar_eval::sr_fusion::SrFusionEvidence;
        let tx = |g: &str, chrom_id, exons| QuantTranscript {
            transcript_id: format!("{g}.1"),
            gene_id: g.to_owned(),
            gene_name: g.to_owned(),
            chrom_id,
            strand: Forward,
            exons,
        };
        let cand = |read_idx, breakpoint_a_0b, breakpoint_b_0b| FusionCandidate {
            read_idx,
            chrom_a: 0,
            breakpoint_a_0b,
            strand_a: Forward,
            chrom_b: 1,
            breakpoint_b_0b,
            strand_b: Forward,
            split_query_offset: 50,
            sa_tag: String::new(),
        };
        let mut ev = SrFusionEvidence::default();
        ev.splits = vec![
            cand(0, 1075, 5000),
            cand(1, 1075, 5000),
            cand(2, 1075, 5508),
            cand(3, 1075, 5508),
        ];
        ev.ids = (0..4usize).map(|i| (i, format!("r{i}"))).collect();
        ev.contigs = vec!["chr1".into(), "chr2".into()];
        let txs = [
            tx("BCR", 0, vec![(800, 1075), (2000, 2200)]),
            tx("ABL1", 1, vec![(4000, 4200), (5000, 6000)]),
        ];
        ev.annot = FusionAnnot::new(2, &txs);
        ev
    }

    #[test]
    fn sr_fusions_respect_fusion_params_merge_shadows_and_min_reads() -> io::Result<()> {
        use pulsar_core::config::FusionParams;
        let dir = std::env::temp_dir().join(format!("pulsar_w3_fus_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let ev = mock_fusion_evidence();
        let def = FusionParams::default();
        let cases = [
            (dir.join("merged.tsv"), def, 2),
            (
                dir.join("raw.tsv"),
                FusionParams {
                    merge_shadows: false,
                    ..def
                },
                3,
            ),
            (
                dir.join("strict.tsv"),
                FusionParams {
                    min_reads: 5,
                    ..def
                },
                1,
            ),
        ];
        for (p, cfg, want) in cases {
            write_sr_fusions(&p, &ev, &cfg)?;
            assert_eq!(fs::read_to_string(&p)?.lines().count(), want);
        }
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn short_align_tmp_dir_routes_sort_spills_and_keeps_partial_beside_out() -> io::Result<()> {
        let root = std::env::temp_dir().join(format!("pulsar_sr_tmpdir_{}", std::process::id()));
        let (out_dir, tmp_dir) = (root.join("out"), root.join("scratch"));
        fs::create_dir_all(&out_dir)?;
        fs::create_dir_all(&tmp_dir)?;
        let (fa, fq) = (root.join("ref.fa"), root.join("se.fq"));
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
        let run = |tag: &str, extra: &str| -> io::Result<(Vec<u8>, Vec<u8>)> {
            let (bam_p, pcrm_p) = (
                out_dir.join(format!("{tag}.bam")),
                out_dir.join(format!("{tag}.pcrm")),
            );
            let raw = format!(
                "--fasta {} --single {} -t 1 --out-bam {} --out-cram {} {extra}",
                fa.display(),
                fq.display(),
                bam_p.display(),
                pcrm_p.display(),
            );
            let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
            execute_align(&parse_align_args(&args).map_err(io::Error::other)?)
                .map_err(io::Error::other)?;
            Ok((fs::read(bam_p)?, fs::read(pcrm_p)?))
        };
        let (bam_a, pcrm_a) = run("a", "")?;
        let (bam_b, pcrm_b) = run("b", &format!("--tmp-dir {}", tmp_dir.display()))?;
        assert_eq!(bam_a, bam_b, "SR BAM bit-exact with --tmp-dir");
        assert_eq!(pcrm_a, pcrm_b, "SR PCRM bit-exact with --tmp-dir");
        assert!(fs::read_dir(&tmp_dir)?.next().is_none());

        let bam_s = out_dir.join("spilled.bam");
        let partial = pulsar_io::partial_file::PartialFile::for_output(&bam_s)?.expect("partial");
        assert_eq!(partial.path().parent(), Some(out_dir.as_path()));
        drop(partial);
        let _ = fs::remove_dir_all(&root);
        Ok(())
    }

    #[test]
    fn short_align_out_sj_emits_9col_star_tab_and_is_1t_4t_deterministic() -> io::Result<()> {
        let root = std::env::temp_dir().join(format!("pulsar_sr_out_sj_{}", std::process::id()));
        fs::create_dir_all(&root)?;
        let (fa, gtf, fq) = (root.join("ref.fa"), root.join("g.gtf"), root.join("se.fq"));
        // Exon1 [0..100), Intron1 [100..220) GT..AG (annotated), Exon2 [220..320),
        // Intron2 [320..440) GT..AG (annotated, unobserved -> must NOT appear in SJ.out.tab),
        // Exon3 [440..540).
        let bases = *b"ACGT";
        let mut seq: Vec<u8> = (0..540usize)
            .map(|i| bases[(i * 7 + (i >> 4) * 3) & 3])
            .collect();
        seq[100] = b'G';
        seq[101] = b'T';
        seq[218] = b'A';
        seq[219] = b'G';
        seq[320] = b'G';
        seq[321] = b'T';
        seq[438] = b'A';
        seq[439] = b'G';
        let seq_s = String::from_utf8_lossy(&seq);
        fs::write(&fa, format!(">chr1\n{seq_s}\n"))?;
        fs::write(
            &gtf,
            "chr1\t.\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\t.\texon\t221\t320\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\t.\texon\t441\t540\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )?;
        // 4 spliced reads spanning Intron1 [100..220) with overhangs 20, 35, 30, 15 (max = 35).
        let mut fq_txt = String::new();
        for (idx, (l_ov, r_ov)) in [(20usize, 60usize), (35, 45), (30, 50), (15, 65)]
            .into_iter()
            .enumerate()
        {
            let mut r = Vec::with_capacity(l_ov + r_ov);
            r.extend_from_slice(&seq[100 - l_ov..100]);
            r.extend_from_slice(&seq[220..220 + r_ov]);
            let r_s = String::from_utf8_lossy(&r);
            let _ = std::fmt::Write::write_fmt(
                &mut fq_txt,
                format_args!("@sj{idx}\n{r_s}\n+\n{}\n", "I".repeat(r.len())),
            );
        }
        fs::write(&fq, fq_txt)?;
        let run = |threads: usize, name: &str| -> io::Result<String> {
            let sj_p = root.join(name);
            let raw = format!(
                "--fasta {} --gtf {} --single {} -t {threads} --out-sj {}",
                fa.display(),
                gtf.display(),
                fq.display(),
                sj_p.display(),
            );
            let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
            execute_align(&parse_align_args(&args).map_err(io::Error::other)?)
                .map_err(io::Error::other)?;
            fs::read_to_string(sj_p)
        };
        let sj_1t = run(1, "sj_1t.tab")?;
        let sj_4t = run(4, "sj_4t.tab")?;
        let _ = fs::remove_dir_all(&root);
        assert_eq!(sj_1t, sj_4t, "1T == 4T determinism on --out-sj");
        assert_eq!(sj_1t, "chr1\t101\t220\t1\t1\t1\t4\t0\t35\n");
        Ok(())
    }
}
