//! Native VCF-free RNA-seq heterozygous SNP discovery, `ADAR` `A-to-I` editing discrimination,
//! read-backed bipartite `MEC`/Max-Cut haplotype phasing (`PS:i`, `HP:i`), and Allele-Specific
//! Splicing (`ASJ`) & Expression (`ASE`) calling.

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::phasing_mec::{compute_asj_table, solve_phase_sets_and_tag_reads};
use crate::splicing::{AlignedSpan, SpliceStrand};

/// Mechanistic classification of a discovered transcriptomic variant site.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum VariantClass {
    /// Diploid germline heterozygous SNP (`0|1`, `1|0`, or unlinked `0/1`).
    GermlineHet,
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
    /// Minimum clean informative read depth (`ref + alt`) to call a site.
    pub min_depth: u32,
    /// Minimum alternate allele read support.
    pub min_alt_count: u32,
    /// Minimum alternate allele fraction (`VAF`) for ASE-tolerant het calling.
    pub min_af: f64,
    /// Maximum alternate allele fraction (`VAF`) for ASE-tolerant het calling.
    pub max_af: f64,
    /// Minimum base distance from any splice donor/acceptor exon boundary (`>= 5 bp`).
    pub sj_margin: u32,
}

impl Default for PhasingConfig {
    fn default() -> Self {
        Self {
            min_depth: 4,
            min_alt_count: 2,
            min_af: 0.15,
            max_af: 0.85,
            sj_margin: 5,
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
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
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
    pub germline_het_count: usize,
    pub rna_edit_atoi_count: usize,
    pub rna_edit_ctou_count: usize,
    pub phase_sets: Vec<PhaseSetSummary>,
    pub phased_reads: usize,
    pub asj_rows: Vec<AlleleSpecificJunction>,
    pub cis_asj_count: usize,
    pub ase_driven_count: usize,
}

#[derive(Default, Copy, Clone)]
struct RawAltCounter {
    counts: [u32; 4],
    fwd_reads: u32,
    rev_reads: u32,
}

/// Per-read observation `(variant_idx, is_alt)` across discovered variants.
pub(crate) type ReadVarObs = Vec<Vec<(usize, bool)>>;

/// Execute native VCF-free variant discovery, `ADAR` `A-to-I` filtering, bipartite `MEC` phasing,
/// read haplotagging (updating `aln.haplotype` in-place), and `ASJ`/`ASE` calling.
pub fn phase_long_alignments<S: AsRef<[u8]>>(
    index: &VariantSplicedIndex,
    reads: &[S],
    alignments: &mut [Option<LongReadAlignment>],
    cfg: &PhasingConfig,
) -> NativePhasingReport {
    let oriented_cache = build_oriented_reads(reads, alignments);
    let cand_sites = discover_candidate_sites(index, &oriented_cache, alignments, cfg);
    if cand_sites.is_empty() {
        return NativePhasingReport::default();
    }
    let (mut variants, read_obs) =
        genotype_and_collect_observations(index, &oriented_cache, alignments, &cand_sites, cfg);
    if variants.is_empty() {
        return NativePhasingReport::default();
    }
    let (phase_sets, read_ps_tags) =
        solve_phase_sets_and_tag_reads(reads.len(), &mut variants, &read_obs, alignments);
    let asj_rows = compute_asj_table(&variants, &read_ps_tags, alignments);

    let germline_het_count = variants
        .iter()
        .filter(|v| v.class == VariantClass::GermlineHet)
        .count();
    let rna_edit_atoi_count = variants
        .iter()
        .filter(|v| v.class == VariantClass::RnaEditAtoI)
        .count();
    let rna_edit_ctou_count = variants
        .iter()
        .filter(|v| v.class == VariantClass::RnaEditCtoU)
        .count();
    let phased_reads = read_ps_tags.iter().filter(|t| t.is_some()).count();
    let cis_asj_count = asj_rows
        .iter()
        .filter(|r| r.classification == AsjClass::CisAlleleSpecific)
        .count();
    let ase_driven_count = asj_rows
        .iter()
        .filter(|r| r.classification == AsjClass::AseDriven)
        .count();

    NativePhasingReport {
        variants,
        germline_het_count,
        rna_edit_atoi_count,
        rna_edit_ctou_count,
        phase_sets,
        phased_reads,
        asj_rows,
        cis_asj_count,
        ase_driven_count,
    }
}

fn build_oriented_reads<S: AsRef<[u8]>>(
    reads: &[S],
    alignments: &[Option<LongReadAlignment>],
) -> Vec<Vec<u8>> {
    reads
        .iter()
        .zip(alignments.iter())
        .map(|(r, aln)| {
            let seq = r.as_ref();
            if aln.as_ref().is_some_and(|a| a.is_rc) {
                seq.iter()
                    .rev()
                    .map(|&b| match b.to_ascii_uppercase() {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        b'T' | b'U' => b'A',
                        _ => b'N',
                    })
                    .collect()
            } else {
                seq.iter().map(u8::to_ascii_uppercase).collect()
            }
        })
        .collect()
}

fn discover_candidate_sites(
    index: &VariantSplicedIndex,
    oriented_reads: &[Vec<u8>],
    alignments: &[Option<LongReadAlignment>],
    cfg: &PhasingConfig,
) -> Vec<(u8, u32, u8, SpliceStrand)> {
    let mut map: FxHashMap<(u8, u32), RawAltCounter> = FxHashMap::default();
    for (seq, aln_opt) in oriented_reads.iter().zip(alignments.iter()) {
        let Some(aln) = aln_opt else { continue };
        let Some(chr) = index.chroms.get(aln.chrom_id as usize) else {
            continue;
        };
        let strand = infer_read_tx_strand(aln);
        scan_read_exon_mismatches(chr, seq, aln, (strand, cfg.sj_margin), &mut map);
    }
    let mut out = Vec::new();
    for ((cid, pos), ctr) in map {
        let Some(chr) = index.chroms.get(cid as usize) else {
            continue;
        };
        let r_b = chr.ref_seq[pos as usize].to_ascii_uppercase();
        let (mut best_b, mut best_cnt) = (b'N', 0u32);
        for (idx, &b) in b"ACGT".iter().enumerate() {
            if b != r_b && ctr.counts[idx] > best_cnt {
                best_cnt = ctr.counts[idx];
                best_b = b;
            }
        }
        if best_cnt >= cfg.min_alt_count && !is_homopolymer_flank(&chr.ref_seq, pos as usize) {
            let st = if ctr.fwd_reads >= ctr.rev_reads {
                SpliceStrand::Forward
            } else {
                SpliceStrand::Reverse
            };
            out.push((cid, pos, best_b, st));
        }
    }
    out.sort_unstable_by_key(|&(cid, pos, _, _)| (cid, pos));
    out
}

fn infer_read_tx_strand(aln: &LongReadAlignment) -> SpliceStrand {
    for j in &aln.junctions {
        if j.strand != SpliceStrand::Unknown {
            return j.strand;
        }
    }
    if aln.is_rc {
        SpliceStrand::Reverse
    } else {
        SpliceStrand::Forward
    }
}

fn scan_read_exon_mismatches(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (strand, sj_margin): (SpliceStrand, u32),
    map: &mut FxHashMap<(u8, u32), RawAltCounter>,
) {
    let mut q_est = find_first_exon_offset(chr, seq, &aln.spans);
    for sp in &aln.spans {
        let sp_len = sp.end.saturating_sub(sp.start) as usize;
        if sp_len < (sj_margin as usize) * 2 + 7 {
            q_est = q_est.saturating_add(sp_len);
            continue;
        }
        let mut q = resync_exon_start(chr, seq, sp.start as usize, q_est);
        let mut g = sp.start as usize;
        let g_end = (sp.end as usize).min(chr.ref_seq.len());
        while g + 3 < g_end && q + 3 < seq.len() {
            let rb = chr.ref_seq[g].to_ascii_uppercase();
            let qb = seq[q];
            if qb == rb {
                q += 1;
                g += 1;
                continue;
            }
            if g >= (sp.start + sj_margin) as usize
                && g + (sj_margin as usize) < g_end
                && g >= 3
                && q >= 3
                && seq[q - 3..q].eq_ignore_ascii_case(&chr.ref_seq[g - 3..g])
                && seq[q + 1..q + 4].eq_ignore_ascii_case(&chr.ref_seq[g + 1..g + 4])
            {
                let g_u32 = u32::try_from(g).unwrap_or(u32::MAX);
                record_alt_obs(map, (aln.chrom_id, g_u32), qb, strand);
                q += 1;
                g += 1;
            } else if let Some((nq, ng)) = try_indel_resync(chr, seq, q, g, g_end) {
                q = nq;
                g = ng;
            } else {
                q += 1;
                g += 1;
            }
        }
        q_est = q_est.saturating_add(sp_len);
    }
}

fn find_first_exon_offset(chr: &IndexedChrom, seq: &[u8], spans: &[AlignedSpan]) -> usize {
    let Some(first) = spans.first() else {
        return 0;
    };
    let g0 = first.start as usize;
    if g0 + 8 > chr.ref_seq.len() || seq.len() < 8 {
        return 0;
    }
    let target = &chr.ref_seq[g0..g0 + 8];
    let lim = seq.len().min(96).saturating_sub(8);
    for q in 0..=lim {
        if seq[q..q + 8].eq_ignore_ascii_case(target) {
            return q;
        }
    }
    0
}

fn resync_exon_start(chr: &IndexedChrom, seq: &[u8], g_start: usize, q_est: usize) -> usize {
    if g_start + 7 > chr.ref_seq.len() || seq.len() < 7 {
        return q_est.min(seq.len());
    }
    let target = &chr.ref_seq[g_start..g_start + 7];
    let lo = q_est.saturating_sub(32);
    let hi = (q_est + 32).min(seq.len().saturating_sub(7));
    for q in lo..=hi {
        if seq[q..q + 7].eq_ignore_ascii_case(target) {
            return q;
        }
    }
    q_est.min(seq.len())
}

fn try_indel_resync(
    chr: &IndexedChrom,
    seq: &[u8],
    q: usize,
    g: usize,
    g_end: usize,
) -> Option<(usize, usize)> {
    for hop in 1..=6usize {
        if g + hop + 4 <= g_end
            && q + 4 <= seq.len()
            && seq[q..q + 4].eq_ignore_ascii_case(&chr.ref_seq[g + hop..g + hop + 4])
        {
            return Some((q, g + hop));
        }
        if q + hop + 4 <= seq.len()
            && g + 4 <= g_end
            && seq[q + hop..q + hop + 4].eq_ignore_ascii_case(&chr.ref_seq[g..g + 4])
        {
            return Some((q + hop, g));
        }
    }
    None
}

fn record_alt_obs(
    map: &mut FxHashMap<(u8, u32), RawAltCounter>,
    key: (u8, u32),
    qb: u8,
    strand: SpliceStrand,
) {
    let idx = match qb {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => return,
    };
    let entry = map.entry(key).or_default();
    entry.counts[idx] += 1;
    if strand == SpliceStrand::Reverse {
        entry.rev_reads += 1;
    } else {
        entry.fwd_reads += 1;
    }
}

fn is_homopolymer_flank(ref_seq: &[u8], pos: usize) -> bool {
    let lo = pos.saturating_sub(4);
    let hi = (pos + 4).min(ref_seq.len().saturating_sub(1));
    let mut run = 1usize;
    for i in (lo + 1)..=hi {
        if ref_seq[i].eq_ignore_ascii_case(&ref_seq[i - 1]) {
            run += 1;
            if run >= 4 {
                return true;
            }
        } else {
            run = 1;
        }
    }
    false
}

fn genotype_and_collect_observations(
    index: &VariantSplicedIndex,
    oriented_reads: &[Vec<u8>],
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[(u8, u32, u8, SpliceStrand)],
    cfg: &PhasingConfig,
) -> (Vec<DiscoveredRnaVariant>, ReadVarObs) {
    let mut site_reads: Vec<Vec<(usize, bool)>> = vec![Vec::new(); cand_sites.len()];
    for (r_idx, (seq, aln_opt)) in oriented_reads.iter().zip(alignments.iter()).enumerate() {
        if let Some(aln) = aln_opt
            && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
        {
            probe_read_at_candidates(
                chr,
                seq,
                aln,
                (cand_sites, cfg.sj_margin),
                &mut |s_idx, alt| site_reads[s_idx].push((r_idx, alt)),
            );
        }
    }

    let mut variants = Vec::new();
    let mut read_obs: ReadVarObs = vec![Vec::new(); oriented_reads.len()];
    for (s_idx, &(cid, pos, alt_b, strand)) in cand_sites.iter().enumerate() {
        let obs = &site_reads[s_idx];
        let alt_cnt =
            u32::try_from(obs.iter().filter(|&&(_, is_alt)| is_alt).count()).unwrap_or(u32::MAX);
        let ref_cnt = u32::try_from(obs.len())
            .unwrap_or(u32::MAX)
            .saturating_sub(alt_cnt);
        let dp = ref_cnt + alt_cnt;
        let af = f64::from(alt_cnt) / f64::from(dp.max(1));
        let gq = compute_het_gq(ref_cnt, alt_cnt);
        if dp < cfg.min_depth
            || alt_cnt < cfg.min_alt_count
            || !(cfg.min_af..=cfg.max_af).contains(&af)
            || gq < 12
        {
            continue;
        }
        let ref_b = index.chroms[cid as usize].ref_seq[pos as usize].to_ascii_uppercase();
        let v_idx = variants.len();
        for &(r_idx, is_alt) in obs {
            read_obs[r_idx].push((v_idx, is_alt));
        }
        variants.push(DiscoveredRnaVariant {
            chrom_id: cid,
            pos_0b: pos,
            ref_base: ref_b,
            alt_base: alt_b,
            ref_count: ref_cnt,
            alt_count: alt_cnt,
            depth: dp,
            af,
            gq,
            strand,
            class: VariantClass::GermlineHet,
            phase_set_1b: None,
            alt_on_hap1: false,
            linkage_r2: 0.0,
        });
    }
    (variants, read_obs)
}

fn probe_read_at_candidates(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (cand_sites, sj_margin): (&[(u8, u32, u8, SpliceStrand)], u32),
    emit: &mut dyn FnMut(usize, bool),
) {
    let mut q_est = find_first_exon_offset(chr, seq, &aln.spans);
    for sp in &aln.spans {
        let sp_len = sp.end.saturating_sub(sp.start) as usize;
        let lo_pos = sp.start + sj_margin;
        let hi_pos = sp.end.saturating_sub(sj_margin);
        if lo_pos < hi_pos {
            let start_idx =
                cand_sites.partition_point(|&(c, p, _, _)| (c, p) < (aln.chrom_id, lo_pos));
            for (s_idx, &(cid, pos, alt_b, _)) in cand_sites[start_idx..].iter().enumerate() {
                if cid != aln.chrom_id || pos >= hi_pos {
                    break;
                }
                let q_center = q_est + (pos - sp.start) as usize;
                if let Some(is_alt) =
                    probe_7mer_allele(&chr.ref_seq, seq, pos as usize, q_center, alt_b)
                {
                    emit(start_idx + s_idx, is_alt);
                }
            }
        }
        q_est = q_est.saturating_add(sp_len);
    }
}

fn probe_7mer_allele(
    ref_seq: &[u8],
    seq: &[u8],
    g_pos: usize,
    q_center: usize,
    alt_b: u8,
) -> Option<bool> {
    if g_pos < 3 || g_pos + 4 > ref_seq.len() || seq.len() < 7 {
        return None;
    }
    let l_flank = &ref_seq[g_pos - 3..g_pos];
    let r_flank = &ref_seq[g_pos + 1..g_pos + 4];
    let ref_b = ref_seq[g_pos].to_ascii_uppercase();
    let lo = q_center.saturating_sub(36).max(3);
    let hi = (q_center + 36).min(seq.len().saturating_sub(4));
    for q in lo..=hi {
        if seq[q - 3..q].eq_ignore_ascii_case(l_flank)
            && seq[q + 1..q + 4].eq_ignore_ascii_case(r_flank)
        {
            let b = seq[q].to_ascii_uppercase();
            if b == alt_b {
                return Some(true);
            }
            if b == ref_b {
                return Some(false);
            }
        }
    }
    None
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
fn compute_het_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (r, k) = (f64::from(ref_cnt), f64::from(alt_cnt));
    let n = (r + k).max(1.0);
    let f_hat = (k / n).clamp(0.20, 0.80);
    let eps = 0.015_f64;
    let ll_het = k * f_hat.ln() + r * (1.0 - f_hat).ln();
    let ll_hom_ref = k * eps.ln() + r * (1.0 - eps).ln();
    let ll_hom_alt = k * (1.0 - eps).ln() + r * eps.ln();
    let llr = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    (llr * 4.342_944_8).round().min(99.0) as u8
}
