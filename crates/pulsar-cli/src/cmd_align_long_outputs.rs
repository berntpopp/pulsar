//! Long-read table and QC outputs (`--out-counts`, `--out-fraser`, `--out-qc`) for `pulsar align --long`.

use std::fmt::Write as _;

use pulsar_core::aligner::{AlignBatchSummary, CalledVariant, IndexSnp, VariantSplicedIndex};
use pulsar_core::aligner_long::LongReadAlignment;
use pulsar_core::aligner_long_summary::summarize_long_with_gene_quant;
use pulsar_core::config::{OutlierParams, PulsarConfig, PulsarPreset};
use pulsar_core::phasing::{NativePhasingReport, VariantClass};
use pulsar_core::qc_long::{LongReadQcAccumulator, LongReadQcOptionalCounts};
use pulsar_core::quant::{
    GeneQuantIndex, GeneQuantRecord, QuantTranscript, assumed_ase_rho_warning,
    format_gene_quant_tsv_with_options,
};
use pulsar_core::splicing::{Fraser2CohortOutlier, intron_jaccard_denom};
use pulsar_eval::real_data::EvalError;
use pulsar_io::ga4gh::{build_fraser2_records, extract_rg_sample, format_fraser2_tsv};
use pulsar_io::partial_file::write_output;

use crate::align_args::AlignOpts;
use crate::cmd_align::map_file_err;

/// Context for optional long-read table and QC outputs.
pub(super) struct LongOutputInputs<'a> {
    pub(super) index: &'a VariantSplicedIndex,
    pub(super) q_txs: &'a [QuantTranscript],
    pub(super) snps: &'a [IndexSnp],
    pub(super) alns: &'a [Option<LongReadAlignment>],
    pub(super) ph_rep: Option<&'a NativePhasingReport>,
    pub(super) n_fusion_calls: Option<u64>,
}

/// Write LR `--out-counts`, `--out-fraser`, and `--out-qc` before `q_txs` is released.
pub(super) fn write_long_table_and_qc_outputs(
    opts: &AlignOpts,
    eff_cfg: &PulsarConfig,
    inputs: &LongOutputInputs<'_>,
    qc_acc: Option<LongReadQcAccumulator>,
) -> Result<(), EvalError> {
    let need_summary = opts.out_counts.is_some() || opts.out_fraser.is_some();
    let preset = PulsarPreset::parse(&eff_cfg.preset).unwrap_or(PulsarPreset::Hifi);
    let protocol = preset.as_str();
    let (mut n_expressed_genes, mut n_fraser_introns) = (None, None);
    if need_summary {
        let quant = opts.out_counts.is_some().then(|| {
            let mut q = GeneQuantIndex::build(inputs.index.chroms.len(), inputs.q_txs);
            q.ase_overlap_all = eff_cfg.align.ase_overlap_all;
            q.drop_ambiguous = eff_cfg.align.count_drop_ambiguous;
            q
        });
        let vcalls = if eff_cfg.align.ase_from_calls && opts.vcf.is_none() {
            inputs
                .ph_rep
                .map_or_else(Vec::new, CalledVariant::from_phasing_report)
        } else {
            Vec::new()
        };
        let (summary, recs) = summarize_long_with_gene_quant(
            inputs.index,
            inputs.alns,
            (&eff_cfg.align, preset),
            quant.as_ref(),
            &vcalls,
        );
        if let Some(cnt_p) = &opts.out_counts {
            n_expressed_genes = Some(write_lr_counts(
                cnt_p,
                &recs,
                inputs.index,
                eff_cfg,
                protocol,
            )?);
        }
        if let Some(fr_p) = &opts.out_fraser {
            n_fraser_introns = Some(write_lr_fraser(
                fr_p,
                opts,
                eff_cfg,
                inputs,
                (&summary, protocol),
            )?);
        }
    }
    if let (Some(qc_p), Some(acc)) = (&opts.out_qc, qc_acc) {
        let optional = build_optional_qc_counts(
            opts,
            inputs.ph_rep,
            inputs.n_fusion_calls,
            n_expressed_genes,
            n_fraser_introns,
        );
        let report = acc.finish(&eff_cfg.preset, &inputs.index.chroms, inputs.alns, optional);
        write_output(qc_p, report.to_pretty_json()).map_err(|e| map_file_err(qc_p, e))?;
    }
    Ok(())
}

#[expect(clippy::print_stderr, reason = "user-facing ASE warning matching SR")]
fn write_lr_counts(
    path: &std::path::Path,
    recs: &[GeneQuantRecord],
    index: &VariantSplicedIndex,
    eff_cfg: &PulsarConfig,
    protocol: &str,
) -> Result<u64, EvalError> {
    let chr_names: Vec<String> = index.chroms.iter().map(|c| c.name.clone()).collect();
    let tsv = format_gene_quant_tsv_with_options(
        recs,
        &chr_names,
        eff_cfg.include_zero_genes,
        Some(protocol),
    );
    write_output(path, tsv).map_err(|e| map_file_err(path, e))?;
    if let Some(msg) = assumed_ase_rho_warning(recs) {
        eprintln!("[pulsar::warning] {msg}");
    }
    let expressed = recs.iter().filter(|r| r.raw_fragments > 0).count();
    Ok(u64::try_from(expressed).unwrap_or(u64::MAX))
}

fn write_lr_fraser(
    path: &std::path::Path,
    opts: &AlignOpts,
    eff_cfg: &PulsarConfig,
    inputs: &LongOutputInputs<'_>,
    (summary, protocol): (&AlignBatchSummary, &str),
) -> Result<u64, EvalError> {
    let outliers: Vec<Fraser2CohortOutlier> = summary
        .jaccard_rows
        .iter()
        .map(|r| Fraser2CohortOutlier {
            sample_idx: 0,
            row: *r,
            total_denom: intron_jaccard_denom(r),
            cohort_mean_jaccard: r.jaccard,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        })
        .collect();
    let sample = opts
        .rg_line
        .as_deref()
        .and_then(extract_rg_sample)
        .unwrap_or_else(|| "SAMPLE_1".to_owned());
    let mut records = build_fraser2_records(&sample, &inputs.index.chroms, &outliers, inputs.snps);
    if eff_cfg.outlier != OutlierParams::default() {
        let min_cov = eff_cfg.outlier.to_fraser2_config().min_coverage;
        records.retain(|r| r.total_denom >= min_cov);
    }
    let tsv = append_protocol_column(&format_fraser2_tsv(&records), protocol);
    write_output(path, tsv).map_err(|e| map_file_err(path, e))?;
    Ok(u64::try_from(records.len()).unwrap_or(u64::MAX))
}

fn append_protocol_column(tsv: &str, protocol: &str) -> String {
    let mut out = String::with_capacity(tsv.len() + 64);
    for (idx, line) in tsv.lines().enumerate() {
        if idx == 0 {
            let _ = writeln!(out, "{line}\tprotocol");
        } else {
            let _ = writeln!(out, "{line}\t{protocol}");
        }
    }
    out
}

fn build_optional_qc_counts(
    opts: &AlignOpts,
    ph_rep: Option<&NativePhasingReport>,
    n_fusion_calls: Option<u64>,
    n_expressed_genes: Option<u64>,
    n_fraser_introns: Option<u64>,
) -> LongReadQcOptionalCounts {
    let to_u64 = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    let phasing_requested = opts.out_phased_vcf.is_some() || opts.out_asj.is_some();
    let (n_pass_snvs, n_pass_indels, n_rna_edit_sites, n_phase_sets, n_phased_reads, n_asj_events) =
        if let Some(ph) = ph_rep.filter(|_| phasing_requested) {
            let pass_snvs = ph
                .variants
                .iter()
                .filter(|v| {
                    matches!(
                        v.class,
                        VariantClass::GermlineHet | VariantClass::GermlineHomAlt
                    )
                })
                .count();
            let edits = ph.rna_edit_atoi_count + ph.rna_edit_ctou_count;
            let asj = opts.out_asj.is_some().then(|| to_u64(ph.asj_rows.len()));
            (
                Some(to_u64(pass_snvs)),
                Some(to_u64(ph.indels.len())),
                Some(to_u64(edits)),
                Some(to_u64(ph.phase_sets.len())),
                Some(to_u64(ph.phased_reads)),
                asj,
            )
        } else {
            (None, None, None, None, None, None)
        };
    LongReadQcOptionalCounts {
        pass_snvs: n_pass_snvs,
        pass_indels: n_pass_indels,
        rna_edit_sites: n_rna_edit_sites,
        phase_sets: n_phase_sets,
        phased_reads: n_phased_reads,
        asj_events: n_asj_events,
        fusion_calls: n_fusion_calls,
        expressed_genes: n_expressed_genes,
        fraser_introns: n_fraser_introns,
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::fs;
    use std::io;
    use std::path::{Path, PathBuf};

    use crate::align_args::parse_align_args;
    use crate::cmd_align::{execute_align, run_with_threads};
    use crate::cmd_align_long::execute_long_align;

    fn synthetic_chrom(len: usize) -> Vec<u8> {
        let mut s = 0x5EED_CAFE_1234_5678u64;
        let bases = b"ACGT";
        let mut seq = Vec::with_capacity(len);
        for _ in 0..len {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            seq.push(bases[((s >> 32) as usize) & 3]);
        }
        // Canonical GT..AG intron at [600, 1200)
        seq[600] = b'G';
        seq[601] = b'T';
        seq[1198] = b'A';
        seq[1199] = b'G';
        seq
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect()
    }

    fn write_fixture(tag: &str) -> io::Result<(PathBuf, PathBuf, PathBuf, Vec<u8>)> {
        let dir = std::env::temp_dir().join(format!("pulsar_lr_out_{tag}_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, gtf) = (dir.join("ref.fa"), dir.join("genes.gtf"));
        let seq = synthetic_chrom(2_600);
        fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8_lossy(&seq)))?;
        let gtf_txt = concat!(
            "chr1\tSIM\texon\t201\t600\t.\t+\t.\tgene_id \"G_PLUS\"; transcript_id \"T_P\"; gene_name \"PLUS\";\n",
            "chr1\tSIM\texon\t1201\t1600\t.\t+\t.\tgene_id \"G_PLUS\"; transcript_id \"T_P\"; gene_name \"PLUS\";\n",
            "chr1\tSIM\texon\t201\t1600\t.\t-\t.\tgene_id \"G_MINUS\"; transcript_id \"T_M\"; gene_name \"MINUS\";\n",
            "chr1\tSIM\texon\t1801\t2200\t.\t+\t.\tgene_id \"G_ZERO\"; transcript_id \"T_Z\"; gene_name \"ZERO\";\n",
        );
        fs::write(&gtf, gtf_txt)?;
        Ok((dir, fa, gtf, seq))
    }

    fn run_cli(raw: &str) -> io::Result<()> {
        let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
        let opts = parse_align_args(&args).map_err(io::Error::other)?;
        execute_align(&opts).map_err(io::Error::other)
    }

    fn parse_count_row(tsv: &str, gene_id: &str) -> Option<(u32, f64, f64, Option<String>)> {
        let mut lines = tsv.lines();
        let hdr: Vec<&str> = lines.next()?.split('\t').collect();
        let has_proto = hdr.last().is_some_and(|&h| h == "protocol");
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.first() == Some(&gene_id) {
                let raw = cols[5].parse().ok()?;
                let cpm = cols[7].parse().ok()?;
                let tpm = cols[8].parse().ok()?;
                let proto = has_proto.then(|| cols[14].to_owned());
                return Some((raw, cpm, tpm, proto));
            }
        }
        None
    }

    fn assert_ir_fraser_and_qc(fr_p: &Path, qc_p: &Path) -> io::Result<()> {
        let fr_txt = fs::read_to_string(fr_p)?;
        let fr_hdr = fr_txt.lines().next().unwrap_or("");
        assert!(!fr_hdr.starts_with('#') && fr_hdr.ends_with("\tprotocol"));
        let ir_row: Vec<&str> = fr_txt
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|c| c[2] == "600" && c[3] == "1200")
            .expect("zero-split retained intron row");
        let (n_split, u_d, u_a): (u32, u32, u32) = (
            ir_row[5].parse().unwrap(),
            ir_row[16].parse().unwrap(),
            ir_row[17].parse().unwrap(),
        );
        assert_eq!((n_split, u_d, u_a), (0, 35, 35));
        assert_eq!(ir_row[19], "ont-drna");
        let qc_val: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(qc_p)?).map_err(io::Error::other)?;
        assert_eq!(qc_val["protocol"], "ont-drna");
        assert_eq!(
            (&qc_val["total_reads"], &qc_val["mapped_reads"]),
            (&35.into(), &35.into())
        );
        assert!(qc_val["n_pass_snvs"].is_null() && qc_val["n_fusion_calls"].is_null());
        assert_eq!(qc_val["n_expressed_genes"], 2);
        assert_eq!(qc_val["n_fraser_introns"], 1);
        Ok(())
    }

    #[test]
    fn lr_complete_ir_antisense_tpm_eq_cpm_zero_genes_and_qc() -> io::Result<()> {
        let (dir, fa, gtf, seq) = write_fixture("ir_anti")?;
        let fq = dir.join("drna.fq");
        let mut fq_txt = String::new();
        let (fwd, rev) = (&seq[250..1550], revcomp(&seq[250..1550]));
        let qual = "I".repeat(fwd.len());
        for i in 0..20 {
            let _ = write!(
                fq_txt,
                "@fwd_{i}\n{}\n+\n{qual}\n",
                String::from_utf8_lossy(fwd)
            );
        }
        for i in 0..15 {
            let _ = write!(
                fq_txt,
                "@rev_{i}\n{}\n+\n{qual}\n",
                String::from_utf8_lossy(&rev)
            );
        }
        fs::write(&fq, fq_txt)?;
        let (cnt_def, cnt_zero, fr_p, qc_p) = (
            dir.join("counts.tsv"),
            dir.join("counts_zero.tsv"),
            dir.join("fraser.tsv"),
            dir.join("qc.json"),
        );
        run_cli(&format!(
            "--preset ont-drna --fasta {} --gtf {} --long {} --out-counts {} --out-fraser {} --out-qc {}",
            fa.display(),
            gtf.display(),
            fq.display(),
            cnt_def.display(),
            fr_p.display(),
            qc_p.display()
        ))?;
        run_cli(&format!(
            "--preset ont-drna --fasta {} --gtf {} --long {} --out-counts {} --include-zero-genes",
            fa.display(),
            gtf.display(),
            fq.display(),
            cnt_zero.display()
        ))?;
        assert_ir_fraser_and_qc(&fr_p, &qc_p)?;
        let c_def = fs::read_to_string(&cnt_def)?;
        assert!(parse_count_row(&c_def, "G_ZERO").is_none());
        let plus = parse_count_row(&c_def, "G_PLUS").expect("G_PLUS");
        let minus = parse_count_row(&c_def, "G_MINUS").expect("G_MINUS");
        assert_eq!((plus.0, minus.0), (20, 15), "0% cross-strand misassignment");
        assert!((plus.1 - plus.2).abs() < 1e-4 && (minus.1 - minus.2).abs() < 1e-4);
        assert_eq!(
            (plus.3.as_deref(), minus.3.as_deref()),
            (Some("ont-drna"), Some("ont-drna"))
        );
        let c_zero = fs::read_to_string(&cnt_zero)?;
        let (z_raw, _, _, z_proto) = parse_count_row(&c_zero, "G_ZERO").expect("G_ZERO");
        assert_eq!((z_raw, z_proto.as_deref()), (0, Some("ont-drna")));
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn lr_qc_only_works_without_spill() -> io::Result<()> {
        let (dir, fa, _, seq) = write_fixture("qc_only")?;
        let lr_fq = dir.join("lr.fq");
        let lr_r = &seq[250..1550];
        fs::write(
            &lr_fq,
            format!(
                "@lr1\n{}\n+\n{}\n",
                String::from_utf8_lossy(lr_r),
                "I".repeat(lr_r.len())
            ),
        )?;
        let qc_p = dir.join("qc_only.json");
        run_cli(&format!(
            "--preset hifi --fasta {} --long {} --out-qc {}",
            fa.display(),
            lr_fq.display(),
            qc_p.display()
        ))?;
        let qc: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&qc_p)?).map_err(io::Error::other)?;
        assert_eq!(qc["total_reads"], 1);
        for k in [
            "n_pass_snvs",
            "n_pass_indels",
            "n_fusion_calls",
            "n_expressed_genes",
            "n_fraser_introns",
        ] {
            assert!(qc[k].is_null(), "{k} should be null");
        }
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn sr_include_zero_genes_is_opt_in_and_default_has_no_protocol_col() -> io::Result<()> {
        let (dir, fa, gtf, seq) = write_fixture("sr_zero")?;
        let sr_fq = dir.join("sr.fq");
        let sr_r = &seq[250..350];
        fs::write(
            &sr_fq,
            format!(
                "@sr1\n{}\n+\n{}\n",
                String::from_utf8_lossy(sr_r),
                "I".repeat(sr_r.len())
            ),
        )?;
        let (sr_def, sr_zero) = (dir.join("sr_def.tsv"), dir.join("sr_zero.tsv"));
        run_cli(&format!(
            "--fasta {} --gtf {} --single {} --out-counts {}",
            fa.display(),
            gtf.display(),
            sr_fq.display(),
            sr_def.display()
        ))?;
        run_cli(&format!(
            "--fasta {} --gtf {} --single {} --out-counts {} --include-zero-genes",
            fa.display(),
            gtf.display(),
            sr_fq.display(),
            sr_zero.display()
        ))?;
        let (d_txt, z_txt) = (fs::read_to_string(&sr_def)?, fs::read_to_string(&sr_zero)?);
        assert!(!d_txt.lines().next().unwrap_or("").contains("protocol"));
        assert!(!z_txt.lines().next().unwrap_or("").contains("protocol"));
        assert!(parse_count_row(&d_txt, "G_ZERO").is_none());
        assert_eq!(parse_count_row(&z_txt, "G_ZERO").map(|r| r.0), Some(0));
        let non_zero: Vec<&str> = z_txt
            .lines()
            .enumerate()
            .filter(|&(i, l)| i == 0 || l.split('\t').nth(5) != Some("0"))
            .map(|(_, l)| l)
            .collect();
        assert_eq!(d_txt.lines().collect::<Vec<_>>(), non_zero);
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn lr_outputs_are_deterministic_across_1t_3t_16t() -> io::Result<()> {
        let (dir, fa, gtf, seq) = write_fixture("det")?;
        let fq = dir.join("reads.fq");
        let mut fq_txt = String::new();
        let r = &seq[250..1550];
        let q = "I".repeat(r.len());
        for i in 0..16 {
            let _ = write!(fq_txt, "@r{i}\n{}\n+\n{q}\n", String::from_utf8_lossy(r));
        }
        fs::write(&fq, fq_txt)?;
        let run_t = |t: usize| -> io::Result<(Vec<u8>, Vec<u8>, Vec<u8>)> {
            let (c, f, qj) = (
                dir.join(format!("c_{t}.tsv")),
                dir.join(format!("f_{t}.tsv")),
                dir.join(format!("q_{t}.json")),
            );
            let raw = format!(
                "--preset ont-drna -t 1 --fasta {} --gtf {} --long {} --out-counts {} --out-fraser {} --out-qc {}",
                fa.display(),
                gtf.display(),
                fq.display(),
                c.display(),
                f.display(),
                qj.display()
            );
            let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
            let opts = parse_align_args(&args).map_err(io::Error::other)?;
            run_with_threads(t, || execute_long_align(&opts))?.map_err(io::Error::other)?;
            Ok((fs::read(c)?, fs::read(f)?, fs::read(qj)?))
        };
        let (t1, t3, t16) = (run_t(1)?, run_t(3)?, run_t(16)?);
        assert_eq!(t1, t3, "1T == 3T");
        assert_eq!(t1, t16, "1T == 16T");
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    fn parse_ase_counts(tsv: &str, gene_id: &str) -> Option<(u32, u32)> {
        tsv.lines().skip(1).find_map(|line| {
            let cols: Vec<&str> = line.split('\t').collect();
            (cols.first() == Some(&gene_id))
                .then(|| Some((cols[9].parse().ok()?, cols[10].parse().ok()?)))
                .flatten()
        })
    }

    fn write_het_lr_fastq(path: &Path, seq: &[u8]) -> io::Result<()> {
        let ref_r = seq[250..1550].to_vec();
        let mut alt_r = ref_r.clone();
        alt_r[150] = if alt_r[150] == b'A' { b'C' } else { b'A' };
        let q = "I".repeat(ref_r.len());
        let (r_s, a_s) = (
            String::from_utf8_lossy(&ref_r),
            String::from_utf8_lossy(&alt_r),
        );
        let mut fq_txt = String::new();
        for i in 0..10 {
            let _ = write!(
                fq_txt,
                "@r_ref_{i}\n{r_s}\n+\n{q}\n@r_alt_{i}\n{a_s}\n+\n{q}\n"
            );
        }
        fs::write(path, fq_txt)
    }

    #[test]
    fn lr_ase_from_calls_is_gated_and_internal_phasing_keeps_qc_null() -> io::Result<()> {
        let (dir, fa, gtf, seq) = write_fixture("ase_gate")?;
        let fq = dir.join("het.fq");
        write_het_lr_fastq(&fq, &seq)?;
        let (c_no, vcf_p, c_ase, qc_p) = (
            dir.join("c_no.tsv"),
            dir.join("p.vcf"),
            dir.join("c_ase.tsv"),
            dir.join("qc_ase.json"),
        );
        run_cli(&format!(
            "--preset ont-drna --fasta {} --gtf {} --long {} --out-counts {} --out-phased-vcf {}",
            fa.display(),
            gtf.display(),
            fq.display(),
            c_no.display(),
            vcf_p.display()
        ))?;
        assert_eq!(
            parse_ase_counts(&fs::read_to_string(&c_no)?, "G_PLUS"),
            Some((0, 0))
        );
        run_cli(&format!(
            "--preset ont-drna --fasta {} --gtf {} --long {} --out-counts {} --ase-from-calls --out-qc {}",
            fa.display(),
            gtf.display(),
            fq.display(),
            c_ase.display(),
            qc_p.display()
        ))?;
        let (h1, h2) = parse_ase_counts(&fs::read_to_string(&c_ase)?, "G_PLUS").expect("G_PLUS");
        assert!(h1 > 0 && h2 > 0, "expected ASE counts, got ({h1}, {h2})");
        let qc: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&qc_p)?).map_err(io::Error::other)?;
        for k in [
            "n_pass_snvs",
            "n_pass_indels",
            "n_phase_sets",
            "n_phased_reads",
            "n_asj_events",
        ] {
            assert!(qc[k].is_null(), "{k} must stay null");
        }
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn lr_out_counts_rejects_unannotated_index() -> io::Result<()> {
        let (dir, fa, _, seq) = write_fixture("unannot_idx")?;
        let (pidx, fq, cnt_p) = (dir.join("no_gtf.pidx"), dir.join("r.fq"), dir.join("c.tsv"));
        let idx_args = vec![
            "--fasta".to_owned(),
            fa.display().to_string(),
            "-o".to_owned(),
            pidx.display().to_string(),
        ];
        let idx_opts = crate::align_args::parse_index_args(&idx_args).map_err(io::Error::other)?;
        crate::cmd_align::execute_index(&idx_opts).map_err(io::Error::other)?;
        let r = &seq[250..1550];
        fs::write(
            &fq,
            format!(
                "@r1\n{}\n+\n{}\n",
                String::from_utf8_lossy(r),
                "I".repeat(r.len())
            ),
        )?;
        let err = run_cli(&format!(
            "--preset hifi --fasta {} --index {} --long {} --out-counts {}",
            fa.display(),
            pidx.display(),
            fq.display(),
            cnt_p.display()
        ))
        .expect_err("unannotated index must fail for --out-counts");
        assert!(
            err.to_string()
                .contains("--out-counts requires gene annotations"),
            "{err}"
        );
        assert!(!cnt_p.exists());
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }
}
