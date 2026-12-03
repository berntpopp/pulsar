//! Native VCF-free RNA-seq heterozygous SNP discovery, `ADAR` `A-to-I` editing discrimination,
//! read-backed bipartite `MEC`/Max-Cut haplotype phasing (`PS:i`, `HP:i`), and `ASJ`/`ASE` calling.
use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::find_9mer_in_window;
use crate::phasing_indel::{
    DiscoveredRnaIndel, discover_and_phase_rna_indels_store, infer_gtf_site_strand,
    infer_read_tx_strand,
};
#[cfg(test)]
pub(crate) use crate::phasing_indel_cigar::upsert_singleton_phase_set;
use crate::phasing_indel_cigar::{link_indel_phase_sets, mask_indel_adjacent_snps};
use crate::phasing_mec::{
    compute_asj_table, prune_unlinked_read_tags, solve_phase_sets_and_tag_reads,
};
use crate::phasing_sites::genotype_and_collect_observations;
pub use crate::quant_diff::{CalledVariant, VariantClassification};
use crate::seq_flat::ReadSeqs;
use crate::splice_refine::SpliceRefineReport;
use crate::splicing::{AlignedSpan, SpliceStrand};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
/// Mechanistic classification of a discovered transcriptomic variant site.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum VariantClass {
    /// Diploid germline heterozygous SNP (`0|1`, `1|0`, or unlinked `0/1`).
    GermlineHet,
    /// Diploid germline homozygous alternate SNP (`1/1`).
    GermlineHomAlt,
    /// Canonical `ADAR`-mediated `A-to-I` (`A>G` on `+` strand, `T>C` on `-` strand) RNA editing.
    RnaEditAtoI,
    /// Canonical `APOBEC`-mediated `C-to-U` (`C>T` on `+` strand, `G>A` on `-` strand) RNA editing.
    RnaEditCtoU,
}

impl VariantClass {
    /// Standard VCF `INFO/VC` string representation.
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        match self {
            Self::GermlineHet => "GERMLINE_HET",
            Self::GermlineHomAlt => "GERMLINE_HOM",
            Self::RnaEditAtoI => "RNA_EDIT_ATOI",
            Self::RnaEditCtoU => "RNA_EDIT_CTOU",
        }
    }
}

/// Mechanistic classification of an Allele-Specific Splicing Junction (`ASJ`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum AsjClass {
    /// True cis-acting allele-specific splicing (`|delta_psi| >= 0.20` and `padj_fdr <= 0.05`).
    CisAlleleSpecific,
    /// Driven by gene/haplotype-level Allele-Specific Expression (`ASE`) imbalance (`|H1_frac - 0.5| >= 0.20`).
    AseDriven,
    /// Balanced bi-allelic splicing and expression across `H1` and `H2`.
    BiAllelic,
}

impl AsjClass {
    /// Standard TSV string representation for `--out-asj`.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::CisAlleleSpecific => "CIS_ALLELE_SPECIFIC",
            Self::AseDriven => "ASE_DRIVEN",
            Self::BiAllelic => "BI_ALLELIC",
        }
    }
}

/// Thresholds for native VCF-free RNA variant calling, phasing, and `ASJ` discovery.
#[derive(Debug, Copy, Clone)]
pub struct PhasingConfig {
    pub min_depth: u32,
    pub min_alt_count: u32,
    pub min_af: f64,
    pub max_af: f64,
    pub sj_margin: u32,
    /// Allow calling indels inside homopolymer runs (`true` on `PacBio` `HiFi`, `false` on ONT; `#381`).
    pub allow_homopolymer_indels: bool,
}

impl Default for PhasingConfig {
    fn default() -> Self {
        Self {
            min_depth: 4,
            min_alt_count: 2,
            min_af: 0.25,
            max_af: 0.78,
            sj_margin: 5,
            allow_homopolymer_indels: false,
        }
    }
}

/// A natively discovered exonic variant site with haplotype phase and `R^2` linkage metrics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiscoveredRnaVariant {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub ref_count: u32,
    pub alt_count: u32,
    pub depth: u32,
    pub af: f64,
    pub gq: u8,
    pub strand: SpliceStrand,
    pub class: VariantClass,
    /// `Some(ps_pos_1b)` if linked into a multi-SNP Phase Set (`|PS| >= 2`).
    pub phase_set_1b: Option<u32>,
    /// True if `ALT` resides on `H1` (`1|0`), false if `REF` resides on `H1` (`0|1`).
    pub alt_on_hap1: bool,
    /// Pairwise haplotype linkage concordance `R^2 in [0.0, 1.0]` with neighboring SNPs in `PS`.
    pub linkage_r2: f64,
}

/// Summary of a contiguous multi-SNP read-backed Phase Set (`PS`).
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhaseSetSummary {
    pub chrom_id: u8,
    pub phase_set_1b: u32,
    pub end_pos_1b: u32,
    pub genomic_span_bp: u32,
    pub num_snps: usize,
    pub h1_reads: u32,
    pub h2_reads: u32,
    pub mec_conflicts: u32,
}

/// Allele-Specific Splicing Junction (`ASJ`) quantification row.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AlleleSpecificJunction {
    pub chrom_id: u8,
    pub donor_pos: u32,
    pub acceptor_pos: u32,
    pub strand: SpliceStrand,
    pub phase_set_1b: u32,
    pub anchor_snp_1b: u32,
    pub h1_inc: u32,
    pub h1_exc: u32,
    pub h2_inc: u32,
    pub h2_exc: u32,
    pub psi_h1: f64,
    pub psi_h2: f64,
    pub delta_psi: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    pub classification: AsjClass,
}

/// Complete native VCF-free phasing, `A-to-I` editing, `ASE`, and `ASJ` report.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct NativePhasingReport {
    pub variants: Vec<DiscoveredRnaVariant>,
    pub indels: Vec<DiscoveredRnaIndel>,
    pub germline_het_count: usize,
    pub rna_edit_atoi_count: usize,
    pub rna_edit_ctou_count: usize,
    pub phase_sets: Vec<PhaseSetSummary>,
    pub phased_reads: usize,
    pub asj_rows: Vec<AlleleSpecificJunction>,
    pub cis_asj_count: usize,
    pub ase_driven_count: usize,
    pub refine_report: SpliceRefineReport,
    #[serde(skip)]
    pub exonic_spans: Vec<(u8, u32, u32)>,
}

#[derive(Default, Copy, Clone)]
struct RawAltCounter {
    counts: [u32; 4],
    pair_counts: [u32; 4],
    fwd_reads: u32,
    rev_reads: u32,
}
pub(crate) type ReadVarObs = Vec<Vec<(usize, bool)>>;

/// Execute native VCF-free variant discovery, `ADAR` `A-to-I` filtering, bipartite `MEC` phasing,
/// read haplotagging (updating `aln.haplotype` and `aln.phase_set` in-place), and `ASJ`/`ASE` calling.
pub fn phase_long_alignments<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &PhasingConfig,
) -> NativePhasingReport {
    phase_long_alignments_store(index, reads, alignments, cfg)
}

/// [`phase_long_alignments`] over any [`ReadSeqs`] store (including [`crate::seq_flat::FlatSeqStore`])
/// without holding a reverse-complemented copy of every read (`#369`, `#378`).
pub fn phase_long_alignments_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &PhasingConfig,
) -> NativePhasingReport {
    let mut reads_by_chrom = vec![Vec::<u32>::new(); index.chroms.len()];
    for (r_idx, aln_opt) in alignments.iter().enumerate() {
        if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15)
            && let Some(slot) = reads_by_chrom.get_mut(usize::from(aln.chrom_id))
            && let Ok(ri) = u32::try_from(r_idx)
        {
            slot.push(ri);
        }
    }
    let cands = discover_candidate_sites(index, reads, alignments, &reads_by_chrom, cfg);
    let (mut variants, read_obs) = if cands.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        genotype_and_collect_observations(index, reads, alignments, (&cands, &reads_by_chrom), cfg)
    };
    let (mut phase_sets, mut read_ps_tags) = if variants.is_empty() {
        (Vec::new(), vec![None; reads.len()])
    } else {
        solve_phase_sets_and_tag_reads(index, reads.len(), &mut variants, &read_obs)
    };
    drop(read_obs);
    let mut indels =
        discover_and_phase_rna_indels_store(index, reads, alignments, &read_ps_tags, cfg);
    mask_indel_adjacent_snps(&mut variants, &indels);
    link_indel_phase_sets(&mut variants, &mut indels, &mut phase_sets);
    phase_sets.sort_by_key(|s| (s.chrom_id, s.phase_set_1b));
    prune_unlinked_read_tags(&phase_sets, &mut read_ps_tags, alignments);
    variants.retain_mut(|v| {
        v.phase_set_1b = v.phase_set_1b.or(v.alt_on_hap1.then_some(v.pos_0b + 1));
        v.gq > 0
    });
    let asj_rows = compute_asj_table(&variants, &read_ps_tags, alignments);
    let exonic_spans: Vec<(u8, u32, u32)> = alignments
        .iter()
        .flatten()
        .filter(|a| a.mapq >= 15)
        .flat_map(|a| a.spans.iter().map(move |s| (a.chrom_id, s.start, s.end)))
        .filter(|&(_, s, e)| e > s)
        .collect();
    let count_cls = |c| variants.iter().filter(|v| v.class == c).count();
    let count_asj = |c| asj_rows.iter().filter(|r| r.classification == c).count();
    NativePhasingReport {
        germline_het_count: count_cls(VariantClass::GermlineHet),
        rna_edit_atoi_count: count_cls(VariantClass::RnaEditAtoI),
        rna_edit_ctou_count: count_cls(VariantClass::RnaEditCtoU),
        phased_reads: read_ps_tags.iter().filter(|t| t.is_some()).count(),
        cis_asj_count: count_asj(AsjClass::CisAlleleSpecific),
        ase_driven_count: count_asj(AsjClass::AseDriven),
        variants,
        indels,
        phase_sets,
        asj_rows,
        refine_report: SpliceRefineReport::default(),
        exonic_spans,
    }
}

/// Legacy alias kept for tests; [`phase_long_alignments_store`] now orients per-read in scratch.
pub fn phase_long_alignments_in_place(
    index: &VariantSplicedIndex,
    reads: &mut [Vec<u8>],
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &PhasingConfig,
) -> NativePhasingReport {
    phase_long_alignments_store(index, reads, alignments, cfg)
}

/// Per-chromosome candidate discovery (`#378`): builds one `FxHashMap<u32, RawAltCounter>` per
/// chromosome instead of duplicating full-genome maps across all Rayon threads.
fn discover_candidate_sites<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    reads_by_chrom: &[Vec<u32>],
    cfg: &PhasingConfig,
) -> Vec<(u8, u32, u8, SpliceStrand)> {
    // Process one chromosome at a time (bounded RAM) while parallelizing read chunks inside each
    // chromosome so 2-chrom pilots and large chromosomes (`chr1`) use all threads without stragglers.
    let mut out = Vec::new();
    for (cid, r_list) in reads_by_chrom.iter().enumerate() {
        out.extend(discover_chrom_candidates(
            index,
            (reads, alignments),
            (cid, r_list),
            cfg,
        ));
    }
    out
}

fn collect_chrom_alt_map<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments): (&R, &[Option<LongReadAlignment>]),
    r_list: &[u32],
    (sj_margin, allow_pairs): (u32, bool),
) -> FxHashMap<u32, RawAltCounter> {
    let chunk_size = r_list.len().div_ceil(32).max(4_096);
    let maps: Vec<FxHashMap<u32, RawAltCounter>> = r_list
        .par_chunks(chunk_size)
        .map(|chunk| {
            let (mut local, mut seq_buf) = (FxHashMap::<u32, RawAltCounter>::default(), Vec::new());
            for &r_u32 in chunk {
                let r_idx = r_u32 as usize;
                if let Some(aln) = alignments[r_idx].as_ref() {
                    let st = infer_read_tx_strand(chr, aln);
                    reads.with_oriented_seq(r_idx, aln.is_rc, &mut seq_buf, |seq| {
                        scan_read_exon_mismatches(
                            chr,
                            seq,
                            aln,
                            (st, sj_margin, allow_pairs),
                            &mut local,
                        );
                    });
                }
            }
            local
        })
        .collect();
    let mut map = FxHashMap::<u32, RawAltCounter>::default();
    for part in maps {
        for (pos, c) in part {
            let e = map.entry(pos).or_default();
            for i in 0..4 {
                (e.counts[i], e.pair_counts[i]) = (
                    e.counts[i] + c.counts[i],
                    e.pair_counts[i] + c.pair_counts[i],
                );
            }
            (e.fwd_reads, e.rev_reads) = (e.fwd_reads + c.fwd_reads, e.rev_reads + c.rev_reads);
        }
    }
    map
}

fn discover_chrom_candidates<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    (reads, alignments): (&R, &[Option<LongReadAlignment>]),
    (cid_us, r_list): (usize, &[u32]),
    cfg: &PhasingConfig,
) -> Vec<(u8, u32, u8, SpliceStrand)> {
    let Ok(cid) = u8::try_from(cid_us) else {
        return Vec::new();
    };
    let Some(chr) = index.chroms.get(cid_us).filter(|_| !r_list.is_empty()) else {
        return Vec::new();
    };
    let wg = index.is_whole_genome();
    let map = collect_chrom_alt_map(chr, (reads, alignments), r_list, (cfg.sj_margin, !wg));
    let has_pair = |pos: u32, d: u32| {
        !wg && [pos.wrapping_sub(d), pos.saturating_add(d)]
            .into_iter()
            .filter_map(|p| map.get(&p))
            .any(|c| (0..4).any(|i| c.counts[i] + c.pair_counts[i] >= cfg.min_alt_count))
    };
    let mut out = Vec::new();
    for (&pos, ctr) in &map {
        let r_b = chr.ref_seq[pos as usize].to_ascii_uppercase();
        let near = (3..=4).any(|d| has_pair(pos, d));
        let (mut best_b, mut best_cnt) = (b'N', 0u32);
        for (idx, &b) in b"ACGT".iter().enumerate() {
            let cnt = ctr.counts[idx] + if near { ctr.pair_counts[idx] } else { 0 };
            if b != r_b && cnt > best_cnt {
                (best_cnt, best_b) = (cnt, b);
            }
        }
        if best_cnt >= cfg.min_alt_count && !is_homopolymer_flank(&chr.ref_seq, pos as usize) {
            let low_st = !chr.annotated_donors.is_empty()
                && ctr.fwd_reads + ctr.rev_reads < cfg.min_alt_count;
            let st = if low_st || ctr.fwd_reads == ctr.rev_reads {
                infer_gtf_site_strand(index, cid, pos)
            } else {
                [SpliceStrand::Reverse, SpliceStrand::Forward]
                    [usize::from(ctr.fwd_reads > ctr.rev_reads)]
            };
            out.push((cid, pos, best_b, st));
        }
    }
    out.sort_unstable_by_key(|&(_, pos, _, _)| pos);
    out
}

fn scan_read_exon_mismatches(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (strand, sj_margin, allow_pair): (SpliceStrand, u32, bool),
    map: &mut FxHashMap<u32, RawAltCounter>,
) {
    let (mut q_est, n_spans, sj_m) = (aln.q_start as usize, aln.spans.len(), sj_margin as usize);
    for (sp_idx, sp) in aln.spans.iter().enumerate() {
        let (sp_len, is_first) = (sp.q_len() as usize, sp_idx == 0);
        let Some(q0) = anchor_exon_start(chr, seq, sp, q_est, is_first) else {
            q_est = q_est.saturating_add(sp_len);
            continue;
        };
        let (lo_m, hi_m) = (
            [sj_m, 4][usize::from(sp_idx == 0)],
            [sj_m, 4][usize::from(sp_idx + 1 == n_spans)],
        );
        let q_end = scan_anchored_exon(chr, seq, (strand, allow_pair), (sp, q0, lo_m, hi_m), map);
        q_est = q_end;
    }
}

fn scan_anchored_exon(
    chr: &IndexedChrom,
    seq: &[u8],
    (strand, allow_pair): (SpliceStrand, bool),
    (sp, q_start, lo_m, hi_m): (&AlignedSpan, usize, usize, usize),
    map: &mut FxHashMap<u32, RawAltCounter>,
) -> usize {
    let (mut q, mut g, g_end) = (
        q_start,
        sp.start as usize,
        (sp.end as usize).min(chr.ref_seq.len()),
    );
    while g + 4 < g_end && q + 4 < seq.len() {
        let (rb, qb) = (chr.ref_seq[g].to_ascii_uppercase(), seq[q]);
        if qb == rb {
            (q, g) = (q + 1, g + 1);
            continue;
        }
        let mm: usize = (0..4)
            .map(|i| {
                usize::from(
                    g >= 4
                        && q >= 4
                        && !seq[q - 4 + i].eq_ignore_ascii_case(&chr.ref_seq[g - 4 + i]),
                ) + usize::from(!seq[q + 1 + i].eq_ignore_ascii_case(&chr.ref_seq[g + 1 + i]))
            })
            .sum();
        let in_bounds = g >= (sp.start as usize) + lo_m && g + hi_m < g_end && g >= 4 && q >= 4;
        let is_1bp_indel = g + 7 <= g_end
            && q + 7 <= seq.len()
            && (seq[q..q + 6].eq_ignore_ascii_case(&chr.ref_seq[g + 1..g + 7])
                || seq[q + 1..q + 7].eq_ignore_ascii_case(&chr.ref_seq[g..g + 6]));
        if in_bounds && (mm == 0 || (allow_pair && mm == 1 && !is_1bp_indel)) {
            record_alt_obs(map, g, (qb, mm == 1), strand);
            (q, g) = (q + 1, g + 1);
        } else if let Some((nq, ng)) = try_indel_resync(chr, seq, q, g, g_end)
            .or_else(|| reanchor_ahead(chr, seq, q, g, g_end))
        {
            (q, g) = (nq, ng);
        } else {
            break;
        }
    }
    (q + g_end.saturating_sub(g)).min(seq.len())
}

fn reanchor_ahead(
    chr: &IndexedChrom,
    seq: &[u8],
    q: usize,
    g: usize,
    g_end: usize,
) -> Option<(usize, usize)> {
    (12..=96usize)
        .step_by(12)
        .take_while(|&s| g + s + 9 <= g_end)
        .find_map(|s| {
            let win = ((q + s).saturating_sub(24), q + s + 24);
            find_9mer_in_window(&chr.ref_seq, seq, g + s, win).map(|nq| (nq, g + s))
        })
}

fn anchor_exon_start(
    chr: &IndexedChrom,
    seq: &[u8],
    sp: &AlignedSpan,
    q_est: usize,
    is_first: bool,
) -> Option<usize> {
    let (g_start, g_end) = (sp.start as usize, (sp.end as usize).min(chr.ref_seq.len()));
    let (lo, hi) = (
        q_est.saturating_sub(96),
        (q_est + [160, 320][usize::from(is_first)]).min(seq.len().saturating_sub(8)),
    );
    if g_end.saturating_sub(g_start) < 8 || seq.len() < 8 || lo > hi {
        return None;
    }
    for d in (0..=60usize)
        .step_by(6)
        .take_while(|&d| g_start + d + 8 <= g_end)
    {
        let (target, qe) = (&chr.ref_seq[g_start + d..g_start + d + 8], q_est + d);
        if qe + 8 <= seq.len() && seq[qe..qe + 8].eq_ignore_ascii_case(target) {
            return Some(q_est);
        }
        if let Some(q) = (lo..=hi).find(|&q| q >= d && seq[q..q + 8].eq_ignore_ascii_case(target)) {
            return Some(q - d);
        }
    }
    None
}

fn try_indel_resync(
    chr: &IndexedChrom,
    seq: &[u8],
    q: usize,
    g: usize,
    g_end: usize,
) -> Option<(usize, usize)> {
    let (r, eq) = (&chr.ref_seq, |a: &[u8], b: &[u8]| a.eq_ignore_ascii_case(b));
    if let Some(s) = (1..=5usize).find(|&s| {
        g + s + 5 <= g_end
            && q + s + 5 <= seq.len()
            && eq(&seq[q + s..q + s + 5], &r[g + s..g + s + 5])
    }) {
        return Some((q + s, g + s));
    }
    for h in 1..=8usize {
        if g + h + 6 <= g_end && q + 6 <= seq.len() && eq(&seq[q..q + 6], &r[g + h..g + h + 6]) {
            return Some((q, g + h));
        }
        if q + h + 6 <= seq.len() && g + 6 <= g_end && eq(&seq[q + h..q + h + 6], &r[g..g + 6]) {
            return Some((q + h, g));
        }
    }
    None
}

fn record_alt_obs(
    map: &mut FxHashMap<u32, RawAltCounter>,
    g: usize,
    (qb, is_pair): (u8, bool),
    strand: SpliceStrand,
) {
    if let (Some(idx), Ok(pos)) = (b"ACGT".iter().position(|&b| b == qb), u32::try_from(g)) {
        let e = map.entry(pos).or_default();
        (e.counts[idx], e.pair_counts[idx]) = (
            e.counts[idx] + u32::from(!is_pair),
            e.pair_counts[idx] + u32::from(is_pair),
        );
        e.fwd_reads += u32::from(strand == SpliceStrand::Forward);
        e.rev_reads += u32::from(strand == SpliceStrand::Reverse);
    }
}

fn is_homopolymer_flank(ref_seq: &[u8], pos: usize) -> bool {
    let (l_lo, r_hi) = (pos.saturating_sub(4), (pos + 5).min(ref_seq.len()));
    let has_run = |s: &[u8]| {
        s.windows(4)
            .any(|w| w[1..].iter().all(|b| b.eq_ignore_ascii_case(&w[0])))
    };
    has_run(&ref_seq[l_lo..pos]) || has_run(&ref_seq[(pos + 1).min(r_hi)..r_hi])
}

pub(crate) fn probe_read_at_candidates(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (cand_sites, sj_margin): (&[(u8, u32, u8, SpliceStrand)], u32),
    emit: &mut dyn FnMut(usize, bool),
) {
    let (mut q_est, n_spans) = (aln.q_start as usize, aln.spans.len());
    for (sp_idx, sp) in aln.spans.iter().enumerate() {
        let (sp_len, is_first) = (sp.q_len() as usize, sp_idx == 0);
        let Some(q_start) = anchor_exon_start(chr, seq, sp, q_est, is_first) else {
            q_est = q_est.saturating_add(sp_len);
            continue;
        };
        let (lo, hi) = (
            sp.start + if sp_idx == 0 { 4 } else { sj_margin },
            sp.end
                .saturating_sub(if sp_idx + 1 == n_spans { 4 } else { sj_margin }),
        );
        let (mut q_drift, i0) = (
            0isize,
            cand_sites.partition_point(|&(c, p, _, _)| (c, p) < (aln.chrom_id, lo)),
        );
        for (s, &(cid, pos, alt_b, _)) in cand_sites[i0..].iter().enumerate() {
            if lo >= hi || cid != aln.chrom_id || pos >= hi {
                break;
            }
            let i = i0 + s;
            let near = (i > 0 && cand_sites[i - 1].0 == cid && pos - cand_sites[i - 1].1 <= 4)
                || cand_sites
                    .get(i + 1)
                    .is_some_and(|&(c, p, _, _)| c == cid && p - pos <= 4);
            let qc = (q_start + (pos - sp.start) as usize).saturating_add_signed(q_drift);
            if let Some((a, dq)) =
                probe_9mer_allele(&chr.ref_seq, seq, (pos as usize, qc), (alt_b, near.into()))
            {
                q_drift += [0, dq][usize::from(sp_len >= 1_000)];
                emit(i, a);
            }
        }
        q_est = q_start.saturating_add(sp_len);
    }
}

fn pack_acgt4(s: &[u8]) -> Option<u32> {
    let b = [s[0] & 0xDF, s[1] & 0xDF, s[2] & 0xDF, s[3] & 0xDF];
    b.iter()
        .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
        .then(|| u32::from_ne_bytes(b))
}

#[inline]
fn probe_9mer_at(
    seq: &[u8],
    q_pos: usize,
    (l_flank, r_flank, fast): (&[u8], &[u8], Option<(u32, u32)>),
    (ref_b, alt_b, max_mm): (u8, u8, usize),
) -> Option<(usize, bool)> {
    let base = seq[q_pos].to_ascii_uppercase();
    if base != alt_b && base != ref_b {
        return None;
    }
    if let Some((lf, rf)) = fast {
        let u4 = |s: &[u8]| u32::from_ne_bytes([s[0], s[1], s[2], s[3]]) & 0xDFDF_DFDF;
        if u4(&seq[q_pos - 4..q_pos]) == lf && u4(&seq[q_pos + 1..q_pos + 5]) == rf {
            return Some((0, base == alt_b));
        }
        if max_mm == 0 {
            return None;
        }
    }
    let mm: usize = (0..4)
        .map(|i| {
            let (lb, rb) = (seq[q_pos - 4 + i], seq[q_pos + 1 + i]);
            let has_n = lb.eq_ignore_ascii_case(&b'N') || rb.eq_ignore_ascii_case(&b'N');
            usize::from(!lb.eq_ignore_ascii_case(&l_flank[i]))
                + usize::from(!rb.eq_ignore_ascii_case(&r_flank[i]))
                + 2 * usize::from(has_n)
        })
        .sum();
    (mm <= max_mm).then_some((mm, base == alt_b))
}

pub(crate) fn probe_9mer_allele(
    ref_seq: &[u8],
    seq: &[u8],
    (g_pos, q_center): (usize, usize),
    (alt_b, max_mm): (u8, usize),
) -> Option<(bool, isize)> {
    if g_pos < 4 || g_pos + 5 > ref_seq.len() || seq.len() < 9 {
        return None;
    }
    let (lo, hi) = (
        q_center.saturating_sub(48).max(4),
        (q_center + 48).min(seq.len() - 5),
    );
    if lo > hi {
        return None;
    }
    let (l_flank, r_flank) = (&ref_seq[g_pos - 4..g_pos], &ref_seq[g_pos + 1..g_pos + 5]);
    let flanks = (
        l_flank,
        r_flank,
        pack_acgt4(l_flank).zip(pack_acgt4(r_flank)),
    );
    let alleles = (ref_seq[g_pos].to_ascii_uppercase(), alt_b, max_mm);
    let mut best: Option<((usize, usize), (bool, isize))> = None;
    let mut step = |q: usize| -> Option<(bool, isize)> {
        let (mm, is_alt) = probe_9mer_at(seq, q, flanks, alleles)?;
        if mm == 0 {
            return Some((is_alt, q.cast_signed() - q_center.cast_signed()));
        }
        let key = (mm, q.abs_diff(q_center));
        if best.is_none_or(|(k, _)| key < k) {
            best = Some((key, (is_alt, 0)));
        }
        None
    };
    let qc = q_center.clamp(lo, hi);
    let (dl, dr) = (qc - lo, hi - qc);
    for d in 0..=dl.max(dr) {
        if d <= dl
            && let Some(h) = step(qc - d)
        {
            return Some(h);
        }
        if d > 0
            && d <= dr
            && let Some(h) = step(qc + d)
        {
            return Some(h);
        }
    }
    best.map(|(_, hit)| hit)
}
