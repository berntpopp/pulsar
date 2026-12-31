//! `splice-screen --gtf`: GTF loading with chromosome aliasing, per-sample gene aggregation
//! (`Holm`-within-gene + `BH`/`BY` across genes or top-`k` ranking), and `<out>.genes.tsv` output.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use pulsar_core::index::rayon::prelude::*;
use pulsar_core::quant::GeneQuantIndex;
use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{
    CohortScreen, Fraser2CohortOutlier, Fraser2OutlierConfig, SpliceStrand,
};
use pulsar_core::splicing_gene::{Fraser2GeneOutlier, GeneAggregator, build_chrom_alias_map};
use pulsar_io::gtf::{TranscriptModel, read_gtf_transcripts, to_quant_transcripts};

use super::Mode;
use super::write::output_order;
use crate::CliError;

/// Read GTF transcript models early (before cohort loading/fitting).
pub(super) fn load_gtf_models(gtf: &Path) -> Result<Vec<TranscriptModel>, CliError> {
    read_gtf_transcripts(gtf).map_err(CliError::PulsarIo)
}

/// Build a cohort-aligned [`GeneQuantIndex`] with `chr1`-vs-`1` and `chrM`/`MT` aliasing;
/// fails cleanly if zero GTF genes map onto the cohort's contigs.
pub(super) fn build_gene_index(
    gtf: &Path,
    models: &[TranscriptModel],
    chroms: &[String],
) -> Result<GeneQuantIndex, CliError> {
    let chrom_map = build_chrom_alias_map(chroms);
    let q_txs = to_quant_transcripts(models, &chrom_map);
    let index = GeneQuantIndex::build(chroms.len(), &q_txs);
    if index.genes.is_empty() {
        return Err(CliError::InvalidArgs(format!(
            "--gtf {}: 0 genes matched cohort contigs ({} transcripts in GTF, {} cohort contigs)",
            gtf.display(),
            models.len(),
            chroms.len()
        )));
    }
    Ok(index)
}

/// Configuration for [`GeneCollector`].
pub(super) struct GeneScreenOpts {
    pub(super) cfg: Fraser2OutlierConfig,
    pub(super) mode: Mode,
    pub(super) fdr: FdrMethod,
    pub(super) top_k: usize,
    pub(super) all: bool,
}

/// Streaming per-sample gene-level collector for `<out>.genes.tsv`.
pub(super) struct GeneCollector<'a> {
    agg: GeneAggregator<'a>,
    opts: GeneScreenOpts,
    rows: Vec<(Fraser2GeneOutlier, usize)>,
}

impl<'a> GeneCollector<'a> {
    pub(super) fn new(index: &'a GeneQuantIndex, opts: GeneScreenOpts) -> Self {
        Self {
            agg: GeneAggregator::new(index),
            opts,
            rows: Vec::new(),
        }
    }

    /// Aggregate one reported sample's full tested junction slice and retain its gene rows.
    pub(super) fn observe_sample(&mut self, sample_idx: usize, cells: &[Fraser2CohortOutlier]) {
        let opts = &self.opts;
        let mut genes =
            self.agg
                .aggregate_sample(sample_idx, cells, opts.cfg.min_delta_jaccard, opts.fdr);
        if opts.all {
            self.rows.extend(genes.into_iter().map(|g| (g, 0)));
            return;
        }
        let min_dj = opts.cfg.min_delta_jaccard;
        if opts.mode == Mode::Rank {
            genes.retain(|g| g.lead_junction.delta_jaccard.abs() >= min_dj);
            genes.sort_by(|a, b| {
                a.p_gene_holm
                    .total_cmp(&b.p_gene_holm)
                    .then_with(|| a.lead_junction.p_value.total_cmp(&b.lead_junction.p_value))
                    .then_with(|| a.gene_id.cmp(&b.gene_id))
            });
            for (rank0, g) in genes.into_iter().take(opts.top_k).enumerate() {
                self.rows.push((g, rank0 + 1));
            }
            return;
        }
        let max_fdr = opts.cfg.max_fdr;
        self.rows.extend(
            genes
                .into_iter()
                .filter(|g| {
                    g.padjust_gene <= max_fdr && g.lead_junction.delta_jaccard.abs() >= min_dj
                })
                .map(|g| (g, 0)),
        );
    }

    /// Return a clear error when `--gtf` was provided but zero tested junctions matched any gene.
    pub(super) fn check_matched(&self, gtf: &Path) -> Result<(), CliError> {
        if self.agg.matched_junctions() == 0 {
            return Err(CliError::InvalidArgs(format!(
                "--gtf {}: 0 tested junctions matched any GTF gene (check genome build, \
                 coordinates, and chromosome naming)",
                gtf.display()
            )));
        }
        Ok(())
    }

    /// Format `<out>.genes.tsv` deterministically.
    pub(super) fn format_tsv(&self, samples: &[(String, PathBuf)], chroms: &[String]) -> String {
        let padj = self.opts.mode == Mode::Calls || self.opts.all;
        let last = if padj { "padjust_gene" } else { "rank" };
        let mut out = format!(
            "sample\tgene_id\tgene_name\tconsequence\tchrom\tdonor_0b\tacceptor_0b\tstrand\t\
             delta_jaccard\tp_value\tn_tested_junctions\tp_gene_holm\t{last}\n"
        );
        for (g, rank) in &self.rows {
            let lead = &g.lead_junction;
            let k = lead.row.key;
            let strand = match k.strand() {
                SpliceStrand::Forward => '+',
                SpliceStrand::Reverse => '-',
                SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
            };
            let chrom = chroms
                .get(usize::from(k.chrom_id()))
                .map_or("?", String::as_str);
            let _ = write!(
                out,
                "{}\t{}\t{}\t{}\t{chrom}\t{}\t{}\t{strand}\t{:.6}\t{:.6e}\t{}\t{:.6e}\t",
                samples[g.sample_idx].0,
                g.gene_id,
                g.gene_name,
                g.consequence.as_str(),
                k.donor_pos(),
                k.acceptor_pos(),
                lead.delta_jaccard,
                lead.p_value,
                g.num_tested_junctions,
                g.p_gene_holm,
            );
            if padj {
                let _ = writeln!(out, "{:.6e}", g.padjust_gene);
            } else {
                let _ = writeln!(out, "{rank}");
            }
        }
        out
    }
}

/// Stream all tested cells of the samples in output order from a prepared `loo-bb` screen into `gene`.
pub(super) fn collect_loo_genes(
    screen: &CohortScreen<'_>,
    rank: &[usize],
    batch: usize,
    gene: &mut GeneCollector<'_>,
) {
    for samples in output_order(rank).chunks(batch) {
        let mut cells = screen.cells(|s| samples.contains(&s), 1.0, |c| *c).1;
        cells.par_sort_unstable_by(|a, b| {
            rank[a.sample_idx]
                .cmp(&rank[b.sample_idx])
                .then(a.p_value.total_cmp(&b.p_value))
                .then(a.row.key.cmp(&b.row.key))
        });
        for block in cells.chunk_by(|a, b| a.sample_idx == b.sample_idx) {
            gene.observe_sample(block[0].sample_idx, block);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::fs;
    use std::path::{Path, PathBuf};

    use pulsar_core::index::rayon::ThreadPoolBuilder;

    use crate::CliError;
    use crate::cmd_splice_screen::{execute_splice_screen, parse_splice_screen_args};

    fn write_gene_fixture(
        dir: &Path,
        n_samples: u32,
        cohort_chr: (&str, &str, &str),
    ) -> Vec<String> {
        let head = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
        let (c1, c2, cm) = cohort_chr;
        let mut rng = 0x5eed_u64;
        let mut next = |modulo: u32| {
            rng = rng
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            u32::try_from((rng >> 33) % u64::from(modulo)).unwrap_or(0)
        };
        (0..n_samples)
            .map(|sample| {
                let mut tsv = String::from(head);
                for gene_i in 0..6u32 {
                    let chr = match gene_i {
                        0..=3 => c1,
                        4 => c2,
                        _ => cm,
                    };
                    let base = 10_000 + gene_i * 10_000;
                    for exon_i in 0..3u32 {
                        let (don, acc) = (base + exon_i * 1_000 + 200, base + (exon_i + 1) * 1_000);
                        let drop_j = (sample == 0 && gene_i == 0 && exon_i == 0)
                            || (sample == 1 && gene_i == 1 && exon_i == 0);
                        let split = if drop_j { 8 } else { 70 + next(20) };
                        let unsplit = if drop_j { 82 } else { 10 + next(10) };
                        let jac = f64::from(split) / f64::from(split + unsplit);
                        let _ =
                            writeln!(tsv, "{chr}\t{don}\t{acc}\t+\t{split}\t{unsplit}\t{jac:.6}");
                    }
                }
                let (rt_sp, rt_u) = if sample == 0 { (65, 25) } else { (1, 89) };
                let rt_j = f64::from(rt_sp) / f64::from(rt_sp + rt_u);
                let _ = writeln!(tsv, "{c1}\t100200\t121000\t+\t{rt_sp}\t{rt_u}\t{rt_j:.6}");
                let path = dir.join(format!("S{sample:03}.fraser.tsv"));
                let _ = fs::write(&path, tsv);
                format!("S{sample:03}={}", path.display())
            })
            .collect()
    }

    fn format_fixture_gtf(gtf_chr: (&str, &str, &str), reverse_order: bool) -> String {
        let (c1, c2, cm) = gtf_chr;
        let mut blocks = Vec::new();
        for g in 0..6u32 {
            let chr = match g {
                0..=3 => c1,
                4 => c2,
                _ => cm,
            };
            let base = 10_000 + g * 10_000;
            let mut blk = String::new();
            for e in 0..4u32 {
                let (s1, e1) = (base + e * 1_000 + 1, base + e * 1_000 + 200);
                let _ = writeln!(
                    blk,
                    "{chr}\ttest\texon\t{s1}\t{e1}\t.\t+\t.\tgene_id \"ENSG{g:03}\"; gene_name \"G{g}\"; transcript_id \"T{g}\";"
                );
            }
            blocks.push(blk);
        }
        blocks.push(format!(
            "{c1}\ttest\texon\t100001\t100200\t.\t+\t.\tgene_id \"ENSG_UP\"; gene_name \"UP\"; transcript_id \"T_UP\";\n\
             {c1}\ttest\texon\t101001\t101200\t.\t+\t.\tgene_id \"ENSG_UP\"; gene_name \"UP\"; transcript_id \"T_UP\";\n"
        ));
        blocks.push(format!(
            "{c1}\ttest\texon\t120001\t120200\t.\t+\t.\tgene_id \"ENSG_DN\"; gene_name \"DN\"; transcript_id \"T_DN\";\n\
             {c1}\ttest\texon\t121001\t121200\t.\t+\t.\tgene_id \"ENSG_DN\"; gene_name \"DN\"; transcript_id \"T_DN\";\n"
        ));
        if reverse_order {
            blocks.reverse();
        }
        blocks.concat()
    }

    fn run_cli(args: &[String]) -> Result<(), CliError> {
        execute_splice_screen(&parse_splice_screen_args(args)?)
    }

    fn build_args(
        specs: &[String],
        out: &Path,
        extra: &[&str],
        (n_rep, n_tot): (usize, usize),
    ) -> Vec<String> {
        let mut a = vec![String::from("-o"), out.display().to_string()];
        a.extend(extra.iter().map(|s| (*s).to_owned()));
        a.extend_from_slice(&specs[..n_rep]);
        for p in &specs[n_rep..n_tot] {
            a.extend([String::from("--panel"), p.clone()]);
        }
        a
    }

    fn parse_gene_padj(p: PathBuf) -> Vec<(String, f64)> {
        let mut v: Vec<(String, f64)> = fs::read_to_string(p)
            .expect("read")
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (
                    format!("{}:{}", f[0], f[1]),
                    f[12].parse::<f64>().expect("f64"),
                )
            })
            .collect();
        v.sort_by(|a, b| a.0.cmp(&b.0));
        v
    }

    #[test]
    fn gtf_calls_and_non_gtf_byte_identity_for_bb_ae_and_loo_bb() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gtf_calls_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let _ = fs::create_dir_all(&dir);
        let specs = write_gene_fixture(&dir, 100, ("chr1", "chr2", "chrM"));
        let gtf = dir.join("alias.gtf");
        let _ = fs::write(&gtf, format_fixture_gtf(("1", "2", "MT"), false));
        let gtf_s = gtf.display().to_string();

        for null in ["bb-ae", "loo-bb"] {
            let out_plain = dir.join(format!("plain_{null}.tsv"));
            let out_gtf = dir.join(format!("gtf_{null}.tsv"));
            let base: Vec<&str> = if null == "bb-ae" {
                vec!["--null", "bb-ae", "--latent-q", "2"]
            } else {
                vec!["--null", "loo-bb"]
            };
            let mut with_gtf = base.clone();
            with_gtf.extend(["--gtf", &gtf_s]);
            assert!(run_cli(&build_args(&specs, &out_plain, &base, (5, 100))).is_ok());
            assert!(run_cli(&build_args(&specs, &out_gtf, &with_gtf, (5, 100))).is_ok());
            assert!(!dir.join(format!("plain_{null}.tsv.genes.tsv")).exists());
            assert_eq!(
                fs::read(&out_plain).expect("plain"),
                fs::read(&out_gtf).expect("gtf"),
                "{null}: --gtf must not alter junction table bytes"
            );
            let genes =
                fs::read_to_string(dir.join(format!("gtf_{null}.tsv.genes.tsv"))).expect("genes");
            assert!(
                genes
                    .lines()
                    .next()
                    .is_some_and(|h| h.ends_with("\tp_gene_holm\tpadjust_gene"))
            );
            assert!(
                genes
                    .lines()
                    .any(|l| l.starts_with("S000\tENSG000\tG0\tAnnotated\tchr1\t"))
            );
            assert!(genes.lines().any(|l| {
                l.starts_with("S000\tENSG_UP::ENSG_DN\tUP::DN\tConjoinedReadThrough\t")
            }));
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn gtf_rank_mode_top_k_for_bb_ae_and_loo_bb() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gtf_rank_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let _ = fs::create_dir_all(&dir);
        let specs = write_gene_fixture(&dir, 30, ("chr1", "chr2", "chrM"));
        let gtf = dir.join("alias.gtf");
        let _ = fs::write(&gtf, format_fixture_gtf(("1", "2", "MT"), false));
        let gtf_s = gtf.display().to_string();

        for null in ["bb-ae", "loo-bb"] {
            let out_r = dir.join(format!("rank_{null}.tsv"));
            let mut extra = vec!["--null", null, "--top-k", "2", "--gtf", &gtf_s];
            if null == "bb-ae" {
                extra.extend(["--latent-q", "2"]);
            }
            assert!(run_cli(&build_args(&specs, &out_r, &extra, (3, 30))).is_ok());
            let genes =
                fs::read_to_string(dir.join(format!("rank_{null}.tsv.genes.tsv"))).expect("rank");
            assert!(
                genes
                    .lines()
                    .next()
                    .is_some_and(|h| h.ends_with("\tp_gene_holm\trank"))
            );
            let s0: Vec<&str> = genes.lines().filter(|l| l.starts_with("S000\t")).collect();
            assert_eq!(s0.len(), 2, "{null}: {genes}");
            assert!(s0[0].ends_with("\t1") && s0[1].ends_with("\t2"), "{s0:?}");
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn gtf_all_mode_and_fdr_method_bh_vs_by_for_bb_ae_and_loo_bb() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gtf_fdr_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let _ = fs::create_dir_all(&dir);
        let specs = write_gene_fixture(&dir, 100, ("chr1", "chr2", "chrM"));
        let gtf = dir.join("alias.gtf");
        let _ = fs::write(&gtf, format_fixture_gtf(("1", "2", "MT"), false));
        let gtf_s = gtf.display().to_string();

        let cases = [
            (
                dir.join("all_by.tsv"),
                vec![
                    "--latent-q",
                    "2",
                    "--all",
                    "--fdr-method",
                    "by",
                    "--gtf",
                    &gtf_s,
                ],
            ),
            (
                dir.join("all_bh.tsv"),
                vec![
                    "--latent-q",
                    "2",
                    "--all",
                    "--fdr-method",
                    "bh",
                    "--gtf",
                    &gtf_s,
                ],
            ),
            (
                dir.join("all_loo.tsv"),
                vec!["--null", "loo-bb", "--all", "--gtf", &gtf_s],
            ),
        ];
        for (out, extra) in &cases {
            assert!(run_cli(&build_args(&specs, out, extra, (3, 100))).is_ok());
        }
        let yekutieli = parse_gene_padj(dir.join("all_by.tsv.genes.tsv"));
        let hochberg = parse_gene_padj(dir.join("all_bh.tsv.genes.tsv"));
        assert_eq!((yekutieli.len(), hochberg.len()), (21, 21));
        assert!(yekutieli.iter().any(|(k, _)| k.ends_with(":ENSG005")));
        assert!(
            yekutieli
                .iter()
                .zip(&hochberg)
                .all(|(y, h)| y.0 == h.0 && h.1 <= y.1)
        );
        assert!(yekutieli.iter().zip(&hochberg).any(|(y, h)| h.1 < y.1));
        let loo_all = fs::read_to_string(dir.join("all_loo.tsv.genes.tsv")).expect("loo all");
        assert_eq!(loo_all.lines().count(), 1 + 21);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn gtf_zero_gene_match_returns_clear_error_and_leaves_no_output() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gtf_zero_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let _ = fs::create_dir_all(&dir);
        let specs = write_gene_fixture(&dir, 30, ("chr1", "chr2", "chrM"));
        let gtf_bad_chr = dir.join("bad_chr.gtf");
        let _ = fs::write(
            &gtf_bad_chr,
            "chr99\ttest\texon\t1001\t1200\t.\t+\t.\tgene_id \"G99\"; transcript_id \"T99\";\n",
        );
        let gtf_far = dir.join("far.gtf");
        let _ = fs::write(
            &gtf_far,
            "chr1\ttest\texon\t9000001\t9000200\t.\t+\t.\tgene_id \"GFAR\"; transcript_id \"TFAR\";\n",
        );
        for (tag, gtf) in [("bad_chr", &gtf_bad_chr), ("far", &gtf_far)] {
            for null in ["bb-ae", "loo-bb"] {
                let out = dir.join(format!("{tag}_{null}.tsv"));
                let gtf_s = gtf.display().to_string();
                let mut extra = vec!["--null", null, "--gtf", &gtf_s];
                if null == "bb-ae" {
                    extra.extend(["--latent-q", "2"]);
                }
                let err = run_cli(&build_args(&specs, &out, &extra, (30, 30)))
                    .expect_err("must fail on 0 matched genes")
                    .to_string();
                assert!(
                    err.contains("--gtf") && err.contains("0 "),
                    "{tag}/{null}: {err}"
                );
                assert!(!out.exists() && !dir.join(format!("{tag}_{null}.tsv.partial")).exists());
                assert!(!dir.join(format!("{tag}_{null}.tsv.genes.tsv")).exists());
            }
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn gtf_chrom_shuffle_and_thread_count_16t_eq_3t_are_byte_identical() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gtf_det_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let _ = fs::create_dir_all(&dir);
        let specs = write_gene_fixture(&dir, 30, ("1", "2", "MT"));
        let (gtf_fwd, gtf_rev) = (dir.join("fwd.gtf"), dir.join("rev.gtf"));
        let _ = fs::write(
            &gtf_fwd,
            format_fixture_gtf(("chr1", "chr2", "chrM"), false),
        );
        let _ = fs::write(&gtf_rev, format_fixture_gtf(("chr1", "chr2", "chrM"), true));

        let run_in_pool = |threads: usize, gtf: &Path, name: &str| -> (Vec<u8>, Vec<u8>) {
            let out = dir.join(name);
            let gtf_s = gtf.display().to_string();
            let args = build_args(
                &specs,
                &out,
                &["--latent-q", "2", "--all", "--gtf", &gtf_s],
                (30, 30),
            );
            let pool = ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("rayon pool");
            pool.install(|| run_cli(&args).expect("run"));
            (
                fs::read(&out).expect("jx"),
                fs::read(dir.join(format!("{name}.genes.tsv"))).expect("genes"),
            )
        };

        let (jx_3t_fwd, gn_3t_fwd) = run_in_pool(3, &gtf_fwd, "t3_fwd.tsv");
        let (jx_16t_rev, gn_16t_rev) = run_in_pool(16, &gtf_rev, "t16_rev.tsv");
        assert_eq!(jx_3t_fwd, jx_16t_rev);
        assert_eq!(gn_3t_fwd, gn_16t_rev);
        let _ = fs::remove_dir_all(&dir);
    }
}
