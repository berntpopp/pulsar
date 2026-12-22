//! Dual-flank cryptic pseudoexons: an annotated donor joined to a novel acceptor and a novel donor
//! joined to an annotated acceptor of the same gene, `25..=500 bp` apart inside an intron.

use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

use super::motif::to_mrna;
use crate::quant::{GeneQuantIndex, exon_overlap};
use crate::splicing::SpliceStrand::{self, Forward, Reverse, Unknown};
use crate::splicing::{Fraser2JaccardRow, PackedJunctionKey};
use crate::splicing_gene::{JunctionAnnotator, SpliceConsequence};

pub const MIN_CRYPTIC_PSEUDOEXON_BP: u32 = 25;
pub const MAX_CRYPTIC_PSEUDOEXON_BP: u32 = 500;

/// Predicted reading-frame consequence of an inserted pseudoexon, assuming that its host intron lies
/// in the coding sequence (gene models here carry exons but no `CDS`, so `UTR`s are not recognised).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum ReadingFrameConsequence {
    /// Length not a multiple of 3: the downstream frame shifts.
    FrameshiftNmd,
    /// Length a multiple of 3 with a stop codon in the reading frame (in all three frames when the
    /// frame is not known).
    InFramePtcNmd,
    /// Length a multiple of 3 without a stop codon in the reading frame (in any frame when unknown).
    InFrameInsertion,
    /// Length a multiple of 3, but whether it reads into a stop codon depends on the unknown frame,
    /// or no sequence was given.
    InFramePhaseUnknown,
}

/// Dual-flank cryptic intronic pseudoexon assembled from co-expressed flanking split junctions.
///
/// All coordinates are 0-based in genomic order: on the minus strand `upstream_donor` and
/// `cryptic_acceptor` are the left ends/starts in the genome, not in the transcript.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CrypticPseudoexon {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub cryptic_acceptor: u32,
    pub cryptic_donor: u32,
    pub downstream_acceptor: u32,
    pub pseudoexon_len: u32,
    pub frame_class: ReadingFrameConsequence,
    /// `(sample_idx, up_reads, down_reads)` for samples co-expressing both flanking junctions.
    pub carrier_samples: Vec<(usize, u32, u32)>,
    pub total_cohort_reads: u32,
}

/// Reading-frame consequence of a pseudoexon.
///
/// `context` is, in genomic order, the 2 nearest bases of the left flanking exon, the pseudoexon and
/// the 2 nearest bases of the right flanking exon, so that codons split across its junctions are
/// read too. `phase` is the number of bases (0-2) of a split codon that the transcript's upstream
/// exon contributes; with `None` all three frames are tried.
#[must_use]
pub fn classify_pseudoexon_reading_frame(
    context: &[u8],
    strand: SpliceStrand,
    phase: Option<u8>,
) -> ReadingFrameConsequence {
    let Some(len) = context.len().checked_sub(4).filter(|&n| n > 0) else {
        return ReadingFrameConsequence::InFramePhaseUnknown;
    };
    if !len.is_multiple_of(3) {
        return ReadingFrameConsequence::FrameshiftNmd;
    }
    let mrna = to_mrna(context, strand);
    // A codon belongs to the pseudoexon if it has at least one base in `mrna[2..2 + len]`.
    let has_stop = |phase: usize| {
        (2 - phase..2 + len)
            .step_by(3)
            .filter_map(|i| mrna.get(i..i + 3))
            .any(|c| matches!(c, b"TAA" | b"TAG" | b"TGA"))
    };
    let stops = match phase {
        Some(p) => [0, 3][usize::from(has_stop(usize::from(p.min(2))))],
        None => (0..3).filter(|&p| has_stop(p)).count(),
    };
    match stops {
        0 => ReadingFrameConsequence::InFrameInsertion,
        3 => ReadingFrameConsequence::InFramePtcNmd,
        _ => ReadingFrameConsequence::InFramePhaseUnknown,
    }
}

/// Annotated left and right intron ends by strand; `Unknown` holds the sites of every gene.
#[derive(Default)]
struct AnnotatedSites {
    left: FxHashSet<(u8, SpliceStrand, u32)>,
    right: FxHashSet<(u8, SpliceStrand, u32)>,
}

impl AnnotatedSites {
    fn new(gidx: &GeneQuantIndex) -> Self {
        let mut me = Self::default();
        for g in &gidx.genes {
            let strands = match g.strand {
                Forward | Reverse => &[Unknown, g.strand][..],
                _ => &[Unknown, Forward, Reverse][..],
            };
            for &st in strands {
                let at = |&p: &u32| (g.chrom_id, st, p);
                me.left.extend(g.annotated_donors.iter().map(at));
                me.right.extend(g.annotated_acceptors.iter().map(at));
            }
        }
        me
    }

    /// Whether the junction's `(left, right)` ends are annotated on its strand.
    fn known(&self, k: PackedJunctionKey) -> (bool, bool) {
        let st = match k.strand() {
            st @ (Forward | Reverse) => st,
            _ => Unknown,
        };
        (
            self.left.contains(&(k.chrom_id(), st, k.donor_pos())),
            self.right.contains(&(k.chrom_id(), st, k.acceptor_pos())),
        )
    }
}

/// A half-novel junction and its reads per sample, in ascending sample order.
type FlankReads = (PackedJunctionKey, Vec<(usize, u32)>);

/// Junctions with only a known left end and with only a known right end, sorted by key, with the
/// per-sample reads gathered in one pass over the cohort (rows need not be sorted).
fn half_novel_junctions(
    rows: &[Vec<Fraser2JaccardRow>],
    gidx: &GeneQuantIndex,
) -> (Vec<FlankReads>, Vec<FlankReads>) {
    let sites = AnnotatedSites::new(gidx);
    let (mut up, mut dn) = (Vec::new(), Vec::new());
    for (s_idx, s_rows) in rows.iter().enumerate() {
        for r in s_rows.iter().filter(|r| r.split_count > 0) {
            match sites.known(r.key) {
                (true, false) => up.push((r.key, s_idx, r.split_count)),
                (false, true) => dn.push((r.key, s_idx, r.split_count)),
                _ => {}
            }
        }
    }
    (group_by_junction(up), group_by_junction(dn))
}

fn group_by_junction(mut obs: Vec<(PackedJunctionKey, usize, u32)>) -> Vec<FlankReads> {
    obs.sort_unstable();
    obs.chunk_by(|a, b| a.0 == b.0)
        .map(|junction| {
            let reads = junction
                .chunk_by(|a, b| a.1 == b.1)
                .map(|s| {
                    (
                        s[0].1,
                        s.iter().fold(0u32, |acc, x| acc.saturating_add(x.2)),
                    )
                })
                .collect();
            (junction[0].0, reads)
        })
        .collect()
}

/// Samples with at least `min_r` reads on both flanks, and all reads of both flanks in the cohort.
fn carriers(up: &[(usize, u32)], dn: &[(usize, u32)], min_r: u32) -> (Vec<(usize, u32, u32)>, u32) {
    let total = up
        .iter()
        .chain(dn)
        .fold(0u32, |acc, &(_, n)| acc.saturating_add(n));
    let both = up
        .iter()
        .filter(|&&(_, n)| n >= min_r)
        .filter_map(|&(s, n_up)| {
            let i = dn.binary_search_by_key(&s, |&(s, _)| s).ok()?;
            (dn[i].1 >= min_r).then_some((s, n_up, dn[i].1))
        })
        .collect();
    (both, total)
}

/// Assemble cryptic intronic pseudoexons whose two flanking junctions are co-expressed with at least
/// `min_r` reads each in one or more samples.
#[must_use]
pub fn detect_dual_flank_pseudoexons(
    rows: &[Vec<Fraser2JaccardRow>],
    gidx: &GeneQuantIndex,
    seqs: &[&[u8]],
    min_r: u32,
) -> Vec<CrypticPseudoexon> {
    let (up, dn) = half_novel_junctions(rows, gidx);
    let annotator = JunctionAnnotator::new(gidx);
    let mut out = Vec::new();
    for (ku, up_reads) in &up {
        let (cid, start) = (ku.chrom_id(), ku.acceptor_pos());
        let lo = (cid, start.saturating_add(MIN_CRYPTIC_PSEUDOEXON_BP));
        let hi = (cid, start.saturating_add(MAX_CRYPTIC_PSEUDOEXON_BP));
        let first = dn.partition_point(|(k, _)| (k.chrom_id(), k.donor_pos()) < lo);
        for (kd, dn_reads) in dn[first..]
            .iter()
            .take_while(|(k, _)| (k.chrom_id(), k.donor_pos()) <= hi)
            .filter(|(k, _)| k.strand() == ku.strand())
        {
            let (carrier_samples, total) = carriers(up_reads, dn_reads, min_r.max(1));
            if carrier_samples.is_empty() {
                continue;
            }
            let Some(strand) = host_strand(&annotator, gidx, *ku, *kd) else {
                continue;
            };
            let pe = CrypticPseudoexon {
                chrom_id: cid,
                strand,
                upstream_donor: ku.donor_pos(),
                cryptic_acceptor: start,
                cryptic_donor: kd.donor_pos(),
                downstream_acceptor: kd.acceptor_pos(),
                pseudoexon_len: kd.donor_pos() - start,
                frame_class: ReadingFrameConsequence::InFramePhaseUnknown,
                carrier_samples,
                total_cohort_reads: total,
            };
            let frame_class = reading_frame(&pe, seqs.get(usize::from(cid)).copied());
            out.push(CrypticPseudoexon { frame_class, ..pe });
        }
    }
    out.sort_by_key(|p| {
        let outer = (p.upstream_donor, p.downstream_acceptor, p.strand);
        (p.chrom_id, p.cryptic_acceptor, p.cryptic_donor, outer)
    });
    out
}

/// Transcript strand of the pseudoexon if one gene annotates both outer sites and has no exon inside
/// it; otherwise the flanks are alternative sites of a known exon or belong to different genes.
fn host_strand(
    annotator: &JunctionAnnotator<'_>,
    gidx: &GeneQuantIndex,
    ku: PackedJunctionKey,
    kd: PackedJunctionKey,
) -> Option<SpliceStrand> {
    let intron = (ku.donor_pos(), kd.acceptor_pos());
    let (host, _, consequence) = annotator.classify(ku.chrom_id(), intron, ku.strand())?;
    let g = &gidx.genes[host as usize];
    let one_gene = matches!(
        consequence,
        SpliceConsequence::Annotated | SpliceConsequence::ExonSkip
    );
    let intronic = exon_overlap(&g.union_exons, ku.acceptor_pos(), kd.donor_pos()) == 0;
    (one_gene && intronic).then_some(match ku.strand() {
        st @ (Forward | Reverse) => st,
        _ => g.strand,
    })
}

fn reading_frame(pe: &CrypticPseudoexon, seq: Option<&[u8]>) -> ReadingFrameConsequence {
    if !pe.pseudoexon_len.is_multiple_of(3) {
        return ReadingFrameConsequence::FrameshiftNmd;
    }
    let bases = |lo: u32, hi: u32| seq?.get(lo as usize..hi as usize);
    let context = || {
        let left = bases(pe.upstream_donor.checked_sub(2)?, pe.upstream_donor)?;
        let body = bases(pe.cryptic_acceptor, pe.cryptic_donor)?;
        let right = bases(pe.downstream_acceptor, pe.downstream_acceptor + 2)?;
        Some([left, body, right].concat())
    };
    context().map_or(ReadingFrameConsequence::InFramePhaseUnknown, |c| {
        classify_pseudoexon_reading_frame(&c, pe.strand, None)
    })
}
