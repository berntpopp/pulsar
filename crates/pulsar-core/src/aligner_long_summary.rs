//! Long-read splicing tensor & gene-quantification summarizer (`#422`, ID-12B).
//!
//! Runs after long-read refinement (and phasing, if enabled) and before `q_txs` is released:
//! - Counts one primary alignment per read, never supplementaries (`0x800`) or secondaries.
//! - Honors `num_hits > 1` under `AlignConfig::count_unique_only`.
//! - Reuses `GeneQuantIndex::lookup_blocks_gene` and the shared SR zero-split intron path
//!   (`annotated_intron_keys` -> `compute_fraser2_jaccard_with_keys` -> `pool_paralog_rows`).

use std::borrow::Cow;

use rayon::prelude::*;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::{
    AlignBatchSummary, AlignConfig, CalledVariant, FragmentLocus, annotated_intron_keys,
};
use crate::aligner_long::LongReadAlignment;
use crate::config::{LibraryStrand, PulsarPreset};
use crate::junction_learn::pool_paralog_rows;
use crate::quant::{AssignedLocus, GeneFragmentCounts, GeneQuantIndex, GeneQuantRecord};
use crate::splicing::{
    AlignedSpan, HaplotypeTag, SpliceStrand, SpliceTensorConfig, SpliceTensorShard,
    compute_fraser2_jaccard_with_keys, extract_outrigger_se_mxe, reduce_splice_shards,
};

const SUMMARY_PAR_CHUNK: usize = 1_024;

/// Transcript strand of a primary long-read alignment for gene counting:
/// - `ont-drna`: `is_rc ? Reverse : Forward` (direct RNA reads are sense to the transcript).
/// - `ont-cdna`: majority canonical junction strand, else `Unknown`.
/// - `hifi` (and fallback): explicit `--library-strand` only, else `Unknown`.
#[must_use]
pub fn long_read_strand(
    aln: &LongReadAlignment,
    preset: PulsarPreset,
    library_strand: LibraryStrand,
) -> SpliceStrand {
    match preset {
        PulsarPreset::OntDrna => {
            if aln.is_rc {
                SpliceStrand::Reverse
            } else {
                SpliceStrand::Forward
            }
        }
        PulsarPreset::OntCdna => {
            let (mut n_fwd, mut n_rev) = (0usize, 0usize);
            for j in &aln.junctions {
                match j.strand {
                    SpliceStrand::Forward => n_fwd += 1,
                    SpliceStrand::Reverse => n_rev += 1,
                    SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
                }
            }
            match n_fwd.cmp(&n_rev) {
                std::cmp::Ordering::Greater => SpliceStrand::Forward,
                std::cmp::Ordering::Less => SpliceStrand::Reverse,
                std::cmp::Ordering::Equal => SpliceStrand::Unknown,
            }
        }
        PulsarPreset::Hifi | PulsarPreset::Sr => library_strand.transcript_strand(aln.is_rc),
    }
}

/// Summarize primary long-read alignments into an [`AlignBatchSummary`] using the shared SR
/// zero-split GTF intron and paralog-pooling pipeline.
#[must_use]
pub fn summarize_long_alignments(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
    preset: PulsarPreset,
) -> AlignBatchSummary {
    summarize_long_with_gene_quant(index, alignments, (cfg, preset), None, &[]).0
}

/// Summarize primary long-read alignments and optionally compute LR gene counts (`TPM == CPM`).
/// Optional `variant_calls` (from native phasing) are attached before gene-level ASE scoring.
#[must_use]
pub fn summarize_long_with_gene_quant(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
    (cfg, preset): (&AlignConfig, PulsarPreset),
    quant: Option<&GeneQuantIndex>,
    variant_calls: &[CalledVariant],
) -> (AlignBatchSummary, Vec<GeneQuantRecord>) {
    let partials: Vec<_> = alignments
        .par_chunks(SUMMARY_PAR_CHUNK)
        .map(|chunk| summarize_chunk(chunk, cfg, preset, quant))
        .collect();
    let mut shards = Vec::with_capacity(partials.len());
    let (mut mapped, mut spliced, mut alt_phased) = (0usize, 0usize, 0usize);
    let mut loci = Vec::with_capacity(alignments.len());
    let mut counts = GeneFragmentCounts::default();
    for (shard, (m, s, a), assigned) in partials {
        shards.push(shard);
        mapped += m;
        spliced += s;
        alt_phased += a;
        if let Some(q) = quant {
            q.fold_assigned(&mut counts, assigned);
        } else {
            loci.extend(assigned.into_iter().map(|f| f.map(|(loc, _)| loc)));
        }
    }
    let tensor = reduce_splice_shards(shards);
    let (jaccard_rows, outrigger_events) = rayon::join(
        || {
            let keys = annotated_intron_keys(index, &tensor);
            let mut rows =
                compute_fraser2_jaccard_with_keys(&tensor, cfg.jaccard_pseudocount, &keys, 1);
            pool_paralog_rows(&index.chroms, &mut rows, cfg.jaccard_pseudocount);
            rows
        },
        || extract_outrigger_se_mxe(&tensor, 5_000),
    );
    let summary = AlignBatchSummary {
        total_fragments: alignments.len(),
        mapped_fragments: mapped,
        spliced_fragments: spliced,
        tier0_verifications: mapped,
        vcf_alt_phased_fragments: alt_phased,
        loci,
        jaccard_rows,
        outrigger_events,
        variant_calls: variant_calls.to_vec(),
    };
    let recs = quant.map_or_else(Vec::new, |q| q.quantify_counts_long(counts, &summary));
    (summary, recs)
}

type ChunkSummary = (
    SpliceTensorShard,
    (usize, usize, usize),
    Vec<Option<AssignedLocus>>,
);

fn summarize_chunk(
    chunk: &[Option<LongReadAlignment>],
    cfg: &AlignConfig,
    preset: PulsarPreset,
    quant: Option<&GeneQuantIndex>,
) -> ChunkSummary {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig {
        min_anchor: cfg.min_splice_anchor,
    });
    let (mut mapped, mut spliced, mut alt_phased) = (0usize, 0usize, 0usize);
    let mut assigned = Vec::with_capacity(chunk.len());
    let mut blocks = Vec::new();
    for aln_opt in chunk {
        let Some(aln) = aln_opt.as_ref().filter(|a| !a.is_secondary) else {
            assigned.push(None);
            continue;
        };
        let is_spliced = !aln.junctions.is_empty();
        mapped += 1;
        spliced += usize::from(is_spliced);
        alt_phased += usize::from(aln.haplotype == HaplotypeTag::AltH1);
        let mut junctions = Cow::Borrowed(&aln.junctions);
        if (aln.mapq == 0 || aln.num_hits > 1) && is_spliced {
            for j in junctions.to_mut() {
                j.ambiguous = true;
            }
        }
        shard.observe_raw(aln.chrom_id, aln.haplotype, &aln.spans, &junctions);
        let loc = FragmentLocus {
            chrom_id: aln.chrom_id,
            start: aln.start,
            end: aln.end,
            edit_distance: u8::try_from(aln.nm).unwrap_or(u8::MAX),
            is_spliced,
            strand: long_read_strand(aln, preset, cfg.library_strand),
        };
        let skip_multi = cfg.count_unique_only && aln.num_hits > 1;
        let gene = if skip_multi {
            None
        } else {
            quant.and_then(|q| {
                merged_span_blocks(&aln.spans, &mut blocks);
                q.lookup_blocks_gene(&loc, &blocks)
            })
        };
        assigned.push(Some((loc, gene)));
    }
    (shard, (mapped, spliced, alt_phased), assigned)
}

fn merged_span_blocks(spans: &[AlignedSpan], out: &mut Vec<(u32, u32)>) {
    out.clear();
    out.extend(
        spans
            .iter()
            .filter(|s| s.end > s.start)
            .map(|s| (s.start, s.end)),
    );
    if out.len() <= 1 {
        return;
    }
    out.sort_unstable();
    let mut m = 0usize;
    for i in 0..out.len() {
        if m > 0 && out[i].0 <= out[m - 1].1 {
            out[m - 1].1 = out[m - 1].1.max(out[i].1);
        } else {
            out[m] = out[i];
            m += 1;
        }
    }
    out.truncate(m);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::quant::QuantTranscript;
    use crate::splicing::CandidateJunction;

    fn make_aln(is_rc: bool, juncs: Vec<SpliceStrand>, num_hits: u8) -> LongReadAlignment {
        LongReadAlignment {
            chrom_id: 0,
            is_rc,
            start: 100,
            end: 500,
            num_hits,
            spans: vec![AlignedSpan::new(100, 500, 400)],
            junctions: juncs
                .into_iter()
                .map(|st| CandidateJunction::new(200, 300, 20, 20, st))
                .collect(),
            ..LongReadAlignment::default()
        }
    }

    #[test]
    fn long_read_strand_follows_protocol_rules() {
        let fwd_unspliced = make_aln(false, vec![], 1);
        let rev_unspliced = make_aln(true, vec![], 1);
        assert_eq!(
            long_read_strand(
                &fwd_unspliced,
                PulsarPreset::OntDrna,
                LibraryStrand::Unstranded
            ),
            SpliceStrand::Forward
        );
        assert_eq!(
            long_read_strand(
                &rev_unspliced,
                PulsarPreset::OntDrna,
                LibraryStrand::Unstranded
            ),
            SpliceStrand::Reverse
        );
        // cDNA: junction motif else Unknown
        assert_eq!(
            long_read_strand(
                &rev_unspliced,
                PulsarPreset::OntCdna,
                LibraryStrand::Unstranded
            ),
            SpliceStrand::Unknown
        );
        let cdna_rev = make_aln(false, vec![SpliceStrand::Reverse], 1);
        assert_eq!(
            long_read_strand(&cdna_rev, PulsarPreset::OntCdna, LibraryStrand::Unstranded),
            SpliceStrand::Reverse
        );
        // HiFi: only explicit library-strand flag else Unknown
        assert_eq!(
            long_read_strand(
                &rev_unspliced,
                PulsarPreset::Hifi,
                LibraryStrand::Unstranded
            ),
            SpliceStrand::Unknown
        );
        assert_eq!(
            long_read_strand(&rev_unspliced, PulsarPreset::Hifi, LibraryStrand::Forward),
            SpliceStrand::Reverse
        );
    }

    #[test]
    fn summarizes_zero_split_intron_and_honors_unique_and_tpm_eq_cpm() {
        let contig = IndexContig {
            name: "chr1".to_owned(),
            seq: vec![b'A'; 1_000],
        };
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 250), (400, 600)],
        };
        let index = VariantSplicedIndex::build(&[contig], &[], &[tx]);
        let qtx = |id: &str, strand, exons| QuantTranscript {
            transcript_id: format!("T_{id}"),
            gene_id: id.to_owned(),
            gene_name: id.to_owned(),
            chrom_id: 0,
            strand,
            exons,
        };
        let quant = GeneQuantIndex::build(
            1,
            &[
                qtx("G1", SpliceStrand::Forward, vec![(100, 250), (400, 600)]),
                qtx("G2", SpliceStrand::Reverse, vec![(100, 600)]),
            ],
        );
        let mk = |num_hits| {
            Some(LongReadAlignment {
                chrom_id: 0,
                start: 120,
                end: 580,
                num_hits,
                spans: vec![AlignedSpan::new(120, 580, 460)],
                ..LongReadAlignment::default()
            })
        };
        let mut alns: Vec<Option<LongReadAlignment>> = (0..12).map(|_| mk(1)).collect();
        alns.push(mk(2));
        let cfg = AlignConfig {
            count_unique_only: true,
            ..AlignConfig::default()
        };
        let (summary, recs) = summarize_long_with_gene_quant(
            &index,
            &alns,
            (&cfg, PulsarPreset::OntDrna),
            Some(&quant),
            &[],
        );
        assert_eq!(summary.jaccard_rows.len(), 1);
        let row = &summary.jaccard_rows[0];
        assert_eq!(
            (row.split_count, row.unsplit_donor, row.unsplit_acceptor),
            (0, 13, 13)
        );
        assert_eq!(recs[0].raw_fragments, 12, "unique-only skips num_hits > 1");
        assert_eq!(recs[1].raw_fragments, 0, "ont-drna blocks antisense G2");
        assert!((recs[0].tpm - recs[0].cpm).abs() < 1e-12);
    }
}
