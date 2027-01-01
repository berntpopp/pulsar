//! What is written after the last chunk: VCF, coverage, QC, splicing records and the index.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;

use pulsar_core::aligner::{AlignBatchSummary, VariantSplicedIndex};
use pulsar_core::coverage::{
    build_disjoint_exons, format_disjoint_exon_tsv, format_region_coverage_tsv,
};
use pulsar_core::quant::{
    GeneQuantIndex, GeneQuantRecord, QuantTranscript, assumed_ase_rho_warning,
};
use pulsar_core::short_vcf::{
    GenotypeCall, ShortReadVcfAccumulator, ShortVcfRecord, append_short_read_vcf_rows,
    short_read_vcf_header,
};
use pulsar_core::splicing::{Fraser2CohortOutlier, RawSjEntry, format_sj_out_tab};
use pulsar_core::star_files::StarTally;
use pulsar_io::error::IoError;
use pulsar_io::ga4gh::{
    Fraser2SpliceRecord, build_fraser2_records, extract_rg_sample, format_fraser2_tsv,
};
use pulsar_io::gtf::read_gtf_gene_order;
use pulsar_io::partial_file::TextOutput;

use super::CustomGenomeBenchSpec;
use super::stream::FinishedAccumulators;
use crate::cohort_screen::intron_jaccard_denom;
use crate::io_file_err;
use crate::real_data::EvalError;

pub(super) fn write_text_file(path: &Path, text: &str) -> Result<(), EvalError> {
    pulsar_io::partial_file::write_output(path, text).map_err(|s| io_file_err(path, s))
}

#[expect(clippy::print_stderr, reason = "user-facing warning")]
pub(super) fn warn_assumed_ase_rho(records: &[GeneQuantRecord]) {
    if let Some(msg) = assumed_ase_rho_warning(records) {
        eprintln!("[pulsar::warning] {msg}");
    }
}

/// [`write_text_file`] for a text produced in pieces: `body` hands them to its argument.
fn stream_text_file(
    path: &Path,
    body: impl FnOnce(&mut dyn FnMut(&str) -> Result<(), EvalError>) -> Result<(), EvalError>,
) -> Result<(), EvalError> {
    let err = |s| io_file_err(path, s);
    let mut out = TextOutput::create(path).map_err(err)?;
    body(&mut |text| out.write_all(text.as_bytes()).map_err(err))?;
    out.finish().map_err(err)
}

fn bench_sample_name(spec: &CustomGenomeBenchSpec) -> String {
    spec.rg_line
        .as_deref()
        .and_then(extract_rg_sample)
        .unwrap_or_else(|| "SAMPLE_1".to_owned())
}

/// Genotype `acc` and write `--out-vcf` chromosome by chromosome, so that a run never holds all
/// records or the whole text. Returns the records `--ase-from-calls` uses (none unless `keep`).
pub(super) fn finish_vcf(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    acc: &ShortReadVcfAccumulator,
    keep: bool,
) -> Result<Vec<ShortVcfRecord>, EvalError> {
    let mut ase = Vec::new();
    let mut each_chrom = |write: &mut dyn FnMut(&[ShortVcfRecord]) -> Result<(), EvalError>| {
        acc.finish_chroms(&index.chroms, acc.config(), |recs| {
            write(&recs)?;
            let het =
                |r: &ShortVcfRecord| matches!(r.gt, GenotypeCall::Het | GenotypeCall::HetAlts);
            ase.extend(recs.into_iter().filter(|r| keep && het(r)));
            Ok(())
        })
    };
    let Some(vcf_p) = &spec.out_vcf else {
        each_chrom(&mut |_| Ok(()))?;
        return Ok(ase);
    };
    let contigs: Vec<(String, usize)> = (index.chroms.iter())
        .map(|c| (c.name.clone(), c.ref_seq.len()))
        .collect();
    stream_text_file(vcf_p, |w| {
        let min_gq = acc.config().min_gq;
        w(&short_read_vcf_header(
            &contigs,
            &bench_sample_name(spec),
            min_gq,
        ))?;
        each_chrom(&mut |recs| {
            // one bounded buffer per slice of rows, not per chromosome
            recs.chunks(16_384).try_for_each(|part| {
                let mut text = String::new();
                append_short_read_vcf_rows(&mut text, part, &contigs);
                w(&text)
            })
        })
    })?;
    Ok(ase)
}

pub(super) fn write_monorail_coverage_and_qc(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    q_txs: &[QuantTranscript],
    (cov_acc, qc_acc): FinishedAccumulators,
) -> Result<(), EvalError> {
    let Some(mut c) = cov_acc else {
        return Ok(());
    };
    let chr_names: Vec<&str> = index.chroms.iter().map(|ch| ch.name.as_str()).collect();
    let need_disjoint = spec.out_exon_counts.is_some()
        || spec.out_ir.is_some()
        || spec.out_dog.is_some()
        || spec.out_qc.is_some();
    let disjoint = if need_disjoint {
        build_disjoint_exons(index.chroms.len(), q_txs)
    } else {
        Vec::new()
    };
    if let Some(bg_p) = &spec.out_bedgraph {
        stream_text_file(bg_p, |w| c.write_bedgraph(&chr_names, w))?;
    }
    let contig_lens: Vec<usize> = index.chroms.iter().map(|ch| ch.ref_seq.len()).collect();
    let cov = c.finish(&disjoint, &contig_lens);
    if let Some(ex_p) = &spec.out_exon_counts {
        write_text_file(
            ex_p,
            &format_disjoint_exon_tsv(&cov.exon_coverage, &chr_names),
        )?;
    }
    if let Some(ir_p) = &spec.out_ir {
        write_text_file(
            ir_p,
            &format_region_coverage_tsv(&cov.intron_retention, &chr_names),
        )?;
    }
    if let Some(dog_p) = &spec.out_dog {
        write_text_file(
            dog_p,
            &format_region_coverage_tsv(&cov.dog_readthrough, &chr_names),
        )?;
    }
    if let (Some(qc_p), Some(q)) = (&spec.out_qc, qc_acc) {
        let meta: Vec<(&str, usize)> = index
            .chroms
            .iter()
            .map(|ch| (ch.name.as_str(), ch.ref_seq.len()))
            .collect();
        let rep = q.finish(&meta, &cov);
        write_text_file(qc_p, &rep.to_pretty_json())?;
    }
    Ok(())
}

pub(super) fn write_sj_out(
    spec: &CustomGenomeBenchSpec,
    index: &VariantSplicedIndex,
    raw_sj: Option<&[RawSjEntry]>,
) -> Result<(), EvalError> {
    if let Some(sj_p) = &spec.out_sj {
        let text = format_sj_out_tab(&index.chroms, raw_sj.unwrap_or(&[]));
        write_text_file(sj_p, &text)?;
    }
    Ok(())
}

pub(super) fn write_star_files(
    spec: &CustomGenomeBenchSpec,
    star: &StarTally,
    quant: &GeneQuantIndex,
) -> Result<(), EvalError> {
    if let Some(p) = &spec.out_star_counts {
        // A pipe was drained when the annotation was read; its genes stay in genome order.
        let gtf = spec.gtf.as_deref().filter(|g| g.is_file());
        let order = gtf.map_or_else(|| Ok(BTreeMap::new()), read_gtf_gene_order)?;
        write_text_file(p, &star.format_reads_per_gene(quant, &order))?;
    }
    if let Some(p) = &spec.out_star_log {
        write_text_file(p, &star.format_log())?;
    }
    Ok(())
}

pub(super) fn build_splicing_records_and_save_index(
    spec: &CustomGenomeBenchSpec,
    loaded: &crate::LoadedSplicedIndex,
    summary: &AlignBatchSummary,
) -> Result<Vec<Fraser2SpliceRecord>, EvalError> {
    if let Some(pidx_p) = &spec.save_index {
        crate::save_spliced_index_pidx(pidx_p, &loaded.index, spec.gtf.as_deref(), &loaded.q_txs)
            .map_err(|source| {
            EvalError::Io(IoError::File {
                path: pidx_p.clone(),
                source,
            })
        })?;
    }
    if spec.out_fraser.is_none() {
        return Ok(Vec::new());
    }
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
    let sample = bench_sample_name(spec);
    let records = build_fraser2_records(&sample, &loaded.index.chroms, &outliers, &loaded.snps);
    if let Some(fr_p) = &spec.out_fraser {
        write_text_file(fr_p, &format_fraser2_tsv(&records))?;
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bench_sample_name_uses_rg_sm_or_falls_back_to_sample_1() {
        let mut spec = CustomGenomeBenchSpec::default();
        assert_eq!(bench_sample_name(&spec), "SAMPLE_1");
        spec.rg_line = Some("ID:rg1\tPL:ILLUMINA".to_owned());
        assert_eq!(bench_sample_name(&spec), "SAMPLE_1");
        spec.rg_line = Some("@RG\\tID:rg1\\tSM:PROBAND_1".to_owned());
        assert_eq!(bench_sample_name(&spec), "PROBAND_1");
        spec.rg_line = Some("ID:rg1 SM:PROBAND_2".to_owned());
        assert_eq!(bench_sample_name(&spec), "PROBAND_2");
    }
}
