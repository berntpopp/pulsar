//! Markdown report of the `H9` large-cohort benchmark.

use std::fmt::Write as _;

use crate::cohort_screen::INTRON_JACCARD_SCREEN_LABEL;
use crate::h9_cohort::{H9LargeCohortReport, PeWholeGenomeSample};

impl H9LargeCohortReport {
    /// Render a Markdown summary table for `results/H9_large_scale_cohorts.md`.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(4_096);
        self.write_header_and_h9a(&mut s);
        self.write_h9b_table(&mut s);
        self.write_h9c_table(&mut s);
        s
    }

    #[rustfmt::skip]
    fn write_header_and_h9a(&self, s: &mut String) {
        let g = &self.hg002_truth;
        let (sp, sr, sf) = (g.snp_precision * 100.0, g.snp_recall * 100.0, g.snp_f1 * 100.0);
        let (ip, ser) = (g.indel_precision * 100.0, g.switch_error_rate * 100.0);
        let _ = writeln!(
            s,
            "## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index\n\n\
             - **Reference:** `{}` chromosomes (`{}` bp), `{}` GTF transcripts, `{}` virtual splice windows\n\
             - **Hash Table:** `{}` syncmer seeds (`{}` buckets, `{}` dense records)\n\
             - **Build Speed & Memory:** `{:.2} ms` (`{:.2} Mbp/s`), Peak RSS `{:.1} MiB`\n\n\
             ## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`{}` ONT dRNA Replicates)\n\n\
             | Metric | Value |\n|---|---:|\n\
             | ONT `directRNA` Reads (Mapped / Spliced) | `{}` (`{}` / `{}`) |\n\
             | External `hap.py` + `whatshap` Verified (`Gate`) | `{}` (`{}`) |\n\
             | Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `{}` / `{}` |\n\
             | Throughput (`Align + Refine + Phase`) | `{:.0} reads/s` (`{:.2} Mbp/s`, `{:.2} ms`) |\n\
             | GIAB `hap.py` Truth-Matched / Called SNPs | `{} / {}` |\n\
             | Germline SNP Precision / Recall / `F1` | `{sp:.2}%` / `{sr:.2}%` / `{sf:.2}%` |\n\
             | Phased Indels (`TP / Called`, Precision) | `{} / {}` (`{ip:.2}%`) |\n\
             | `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `{}` / `{}` |\n\
             | Multi-SNP Phase Sets (`PS`) / Phased Reads | `{}` / `{}` |\n\
             | `whatshap compare` Switch Errors (`SER`) | `{} / {}` (`{ser:.2}%`) |\n\
             | `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `{}` / `{}` / `{}` |\n",
            self.contigs_indexed, self.total_genome_bases, self.gtf_transcripts, self.virtual_windows,
            self.total_seeds, self.primary_buckets, self.hash_records,
            self.index_build_ms, self.index_mbp_per_sec, self.peak_rss_mib, g.ont_replicates,
            g.ont_total_reads, g.ont_mapped_reads, g.ont_spliced_reads,
            g.external_oracle_verified, g.gate_passed,
            g.callable_bases_dp4, g.callable_bases_dp10,
            g.ont_reads_per_sec, g.ont_mbp_per_sec, g.ont_align_phase_ms,
            g.true_positive_snps, g.called_germline_snps, g.true_positive_indels, g.called_indels,
            g.rna_edit_atoi_filtered, g.rna_edit_ctou_filtered, g.phase_sets, g.phased_reads,
            g.switch_errors, g.phased_adjacent_pairs, g.snapped_junctions, g.rescued_softclips, g.asj_loci
        );
    }

    #[rustfmt::skip]
    fn write_h9b_table(&self, s: &mut String) {
        let n_sg = self.sgnex_samples.len();
        let _ = writeln!(
            s,
            "## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = {n_sg}`, `{}` Reads, `{:.0} reads/s`, `{:.2} Mbp/s`)\n\n\
             | Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |\n\
             |---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.sgnex_total_reads, self.sgnex_overall_reads_per_sec, self.sgnex_overall_mbp_per_sec
        );
        let iter: Box<dyn Iterator<Item = _>> = if n_sg <= 25 {
            Box::new(self.sgnex_samples.iter())
        } else {
            Box::new(self.sgnex_samples[..15].iter().chain(&self.sgnex_samples[n_sg - 5..]))
        };
        for c in iter {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({} / {}) | {} ({}) | {} | {} ({}) | {} / {} | {} ({}) | {:.1} | {:.0} r/s ({:.2} Mbp/s) |",
                c.cell_line, c.protocol, c.total_reads, c.mapped_reads, c.spliced_reads,
                c.germline_het_snps, c.phased_indels, c.rna_edit_atoi, c.phase_sets, c.phased_reads,
                c.snapped_junctions, c.rescued_softclips, c.asj_junctions, c.cis_asj_count,
                c.align_phase_ms, c.reads_per_sec, c.mbp_per_sec
            );
        }
        if n_sg > 25 {
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_sg}; all {n_sg} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
            );
        }
        let _ = writeln!(s);
    }

    fn write_h9c_table(&self, s: &mut String) {
        let geuv_cnt = self
            .pe_samples
            .iter()
            .filter(|p| p.sample_id.starts_with("GEUV_"))
            .count();
        let _ = writeln!(
            s,
            "## 4. `H9C` — `Geuvadis` {geuv_cnt}-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = {}`, `{}` PE Frags, `{:.0} frags/s`)\n\n\
             - **Multi-Sample `{INTRON_JACCARD_SCREEN_LABEL}` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `{}` significant aberrant splicing outliers across `{}` unique splice junctions\n\n\
             ### Population-Stratified Cohort Summary\n\n\
             | Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.pe_samples.len(),
            self.pe_total_fragments,
            self.pe_overall_fragments_per_sec,
            self.fraser2_significant_outliers,
            self.fraser2_unique_cohort_junctions
        );
        self.write_pe_stratum_row(s, "`HG002` (GIAB Reference)", |p| {
            p.sample_id.starts_with("HG002")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth)", |p| {
            p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops)", |p| {
            p.sample_id.starts_with("MAGE_") && !p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/African `HG00*`", |p| {
            p.sample_id.starts_with("GEUV_HG")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/Yoruba `NA*`", |p| {
            p.sample_id.starts_with("GEUV_NA")
        });
        self.write_pe_stratum_row(s, "**All PE Cohort Total**", |_| true);
        self.write_pe_sample_table(s);
    }

    fn write_pe_sample_table(&self, s: &mut String) {
        let _ = writeln!(
            s,
            "\n### Per-Sample Paired-End Table\n\n\
             | Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|"
        );
        let n_pe = self.pe_samples.len();
        if n_pe <= 25 {
            for p in &self.pe_samples {
                Self::write_pe_sample_row(s, p);
            }
        } else {
            for p in self.pe_samples[..15]
                .iter()
                .chain(&self.pe_samples[n_pe - 5..])
            {
                Self::write_pe_sample_row(s, p);
            }
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_pe}; all {n_pe} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
            );
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn write_pe_stratum_row<F: Fn(&PeWholeGenomeSample) -> bool>(
        &self,
        s: &mut String,
        label: &str,
        pred: F,
    ) {
        let group: Vec<&PeWholeGenomeSample> = self.pe_samples.iter().filter(|p| pred(p)).collect();
        if group.is_empty() {
            return;
        }
        let n_f = group.len() as f64;
        let frags: usize = group.iter().map(|p| p.total_fragments).sum();
        let mapped: usize = group.iter().map(|p| p.mapped_fragments).sum();
        let spliced: usize = group.iter().map(|p| p.spliced_fragments).sum();
        let avg_j = group.iter().map(|p| p.jaccard_junctions).sum::<usize>() as f64 / n_f;
        let avg_se = group.iter().map(|p| p.outrigger_se).sum::<usize>() as f64 / n_f;
        let avg_mxe = group.iter().map(|p| p.outrigger_mxe).sum::<usize>() as f64 / n_f;
        let total_ms: f64 = group.iter().map(|p| p.align_ms).sum();
        let fps = frags as f64 / (total_ms / 1_000.0).max(1e-9);
        let _ = writeln!(
            s,
            "| {label} | {} | {frags} | {mapped} | {spliced} | {avg_j:.1} | {avg_se:.1} / {avg_mxe:.1} | {total_ms:.1} | {fps:.0} |",
            group.len()
        );
    }

    fn write_pe_sample_row(s: &mut String, p: &PeWholeGenomeSample) {
        let _ = writeln!(
            s,
            "| `{}` | {} | {} | {} | {} | {} / {} | {:.1} | {:.0} |",
            p.sample_id,
            p.total_fragments,
            p.mapped_fragments,
            p.spliced_fragments,
            p.jaccard_junctions,
            p.outrigger_se,
            p.outrigger_mxe,
            p.align_ms,
            p.fragments_per_sec
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn h9_markdown_lists_strata_and_trims_long_sample_tables() {
        let pe = |id: String| PeWholeGenomeSample {
            sample_id: id,
            total_fragments: 10,
            align_ms: 5.0,
            ..PeWholeGenomeSample::default()
        };
        let mut r = H9LargeCohortReport {
            sgnex_samples: vec![crate::h9_cohort::SgNexWholeGenomeSample::default()],
            ..H9LargeCohortReport::default()
        };
        for p in ["HG002", "MAGE_FULL-1", "MAGE_A", "GEUV_HG1", "GEUV_NA1"] {
            r.pe_samples.extend((0..6).map(|i| pe(format!("{p}_{i}"))));
        }
        let md = r.markdown_summary();
        assert!(md.contains("## 4. `H9C`") && md.contains("**All PE Cohort Total** | 30 |"));
        assert!(md.contains("_Showing 20 representative samples out of 30"));
        r.pe_samples.truncate(3);
        assert!(!r.markdown_summary().contains("_Showing"));
    }
}
