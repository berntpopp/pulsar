//! Long-read indel candidates: compact event collection, homozygosity evidence, and genotypes.

use rayon::prelude::*;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::phasing::PhasingConfig;
use crate::phasing::phasing_error::{
    compute_indel_het_gq, compute_indel_hom_qual, effective_platform, evaluate_indel_haplotype,
    fails_indel_allele_purity, fails_indel_strand_bias, indel_context_error,
};
use crate::phasing_alleles::{AlleleSite, AlleleTally, tally_alleles};
use crate::phasing_indel::{DiscoveredRnaIndel, IndelKey, resolve_indel_phase};
use crate::phasing_indel_cigar::{IndelCand, max_flank_mismatches};
use crate::phasing_model::HomModel;
use crate::phasing_rivals::RivalCounts;
use crate::seq_flat::ReadSeqs;
use crate::splicing::{HaplotypeTag, SpliceStrand};

/// One read's indel, packed: 24 bytes instead of two heap-allocated alleles per (mostly singleton)
/// indel. The REF allele is the reference itself; ALT bases are 4-bit codes, first base highest.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct IndelEvent {
    pos: u32,
    ref_len: u8,
    alt_len: u8,
    alt: u64,
    read: u32,
    strand: u8,
}

/// Codes keep the byte order of the alleles; anything else is stored as `N`.
const ALLELE_CODES: &[u8; 16] = b"-ABCDGHKMNRSTVWY";
const _: () = assert!(size_of::<IndelEvent>() == 24);

impl IndelEvent {
    /// `None` for alleles beyond the indel length limit (`1 + 15` bases).
    pub(crate) fn new(key: &IndelKey, read: u32, strand: SpliceStrand) -> Option<Self> {
        let code = |b: u8| ALLELE_CODES.iter().position(|&c| c == b).unwrap_or(9);
        let alt = key
            .alt_allele
            .iter()
            .fold(0u64, |a, &b| (a << 4) | code(b) as u64);
        let len = |v: &[u8]| u8::try_from(v.len()).ok().filter(|&n| n <= 16);
        Some(Self {
            pos: key.pos_0b,
            ref_len: len(&key.ref_allele)?,
            alt_len: len(&key.alt_allele)?,
            alt,
            read,
            strand: strand as u8,
        })
    }

    const fn allele(&self) -> (u32, u8, u8, u64) {
        (self.pos, self.ref_len, self.alt_len, self.alt)
    }

    fn key(&self, chrom_id: u8, ref_seq: &[u8]) -> Option<IndelKey> {
        let p = self.pos as usize;
        let alt = (0..self.alt_len).rev();
        Some(IndelKey {
            chrom_id,
            pos_0b: self.pos,
            ref_allele: ref_seq
                .get(p..p + usize::from(self.ref_len))?
                .to_ascii_uppercase(),
            alt_allele: alt
                .map(|i| ALLELE_CODES[((self.alt >> (4 * i)) & 0xF) as usize])
                .collect(),
        })
    }

    const fn strand(&self) -> SpliceStrand {
        match self.strand {
            1 => SpliceStrand::Forward,
            2 => SpliceStrand::Reverse,
            _ => SpliceStrand::Unknown,
        }
    }
}

/// Alleles seen in `>= min_alt` reads, by position and allele, with their reads in read order.
pub(crate) fn group_indel_events(
    mut events: Vec<IndelEvent>,
    (chrom_id, ref_seq): (u8, &[u8]),
    min_alt: usize,
) -> Vec<IndelCand> {
    events.par_sort_unstable();
    events.dedup_by_key(|e| (e.allele(), e.read));
    events
        .chunk_by(|a, b| a.allele() == b.allele())
        .filter(|g| g.len() >= min_alt)
        .filter_map(|g| {
            let reads = g.iter().map(|e| (e.read as usize, e.strand())).collect();
            Some((g.first()?.key(chrom_id, ref_seq)?, reads))
        })
        .collect()
}

/// Read counts that decide between `0/1` and `1/1` at one candidate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HomEvidence {
    /// Reads over the site.
    cover: u32,
    /// Reads nearest to the ALT allele.
    alt: u32,
    /// Reads nearest to the REF allele.
    reference: u32,
    /// Reads of the best supported other allele.
    other: u32,
    /// What the reads that show neither allele share, if they were compared.
    rivals: Option<RivalCounts>,
}

impl HomEvidence {
    #[cfg(test)]
    pub(crate) const fn from_counts(cover: u32, alt: u32, reference: u32, other: u32) -> Self {
        Self {
            cover,
            alt,
            reference,
            other,
            rivals: None,
        }
    }

    fn is_hom(&self, model: &HomModel) -> bool {
        model.supports(self.other, self.alt)
            && (self.rivals).is_none_or(|r| !r.second_haplotype(self.alt, model))
    }

    /// Phred quality of a heterozygous call, `gq` by its read counts.
    fn het_gq(&self, gq: u8, model: &HomModel) -> u8 {
        // Reads of another allele that was compared itself need no further evidence.
        let rivals = self.rivals.filter(|_| model.supports(self.other, self.alt));
        rivals.map_or(gq, |r| r.het_gq((gq, self.alt), model))
    }

    fn hom_gq(&self, model: &HomModel) -> u8 {
        let gq = model.hom_gq(self.other, self.alt);
        self.rivals.map_or(gq, |r| r.hom_gq((gq, self.alt), model))
    }
}

/// The allele every read over a candidate shows ([`tally_alleles`]), for the candidates that can
/// be called at all. ALT is the candidate, so reads of REF and of another candidate at the same
/// place are other alleles; the latter only if frequent enough to be called themselves.
/// `coverage - ALT` for alignments without `CIGAR`.
pub(crate) fn hom_evidence<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments, r_list): (&R, &[Option<LongReadAlignment>], &[u32]),
    (cands, covs): (&[IndelCand], &[u32]),
    (cfg, pre_oriented): (&PhasingConfig, bool),
) -> Vec<Option<HomEvidence>> {
    let aln_of = |r: u32| alignments.get(r as usize).and_then(Option::as_ref);
    let mut r_all = r_list.iter();
    if !r_all.any(|&r| aln_of(r).is_some_and(|a| !a.cigar.is_empty())) {
        let by_cov = |(c, &cov): (&IndelCand, &u32)| {
            let (alt, cover) = (n_alt(c), cov.max(n_alt(c)));
            let other = cover - alt;
            Some(HomEvidence {
                cover,
                alt,
                reference: other,
                other,
                rivals: None,
            })
        };
        return cands.iter().zip(covs).map(by_cov).collect();
    }
    let max_mm = max_flank_mismatches(cfg);
    let (idx, sites): (Vec<usize>, Vec<AlleleSite>) = cands
        .iter()
        .zip(covs)
        .enumerate()
        .filter(|(_, (c, cov))| f64::from(n_alt(c)) >= cfg.min_af.min(0.15) * f64::from(**cov))
        .filter_map(|(i, (c, _))| Some((i, AlleleSite::indel(&chr.ref_seq, &c.0, max_mm)?)))
        .unzip();
    let tallies = tally_alleles(chr, (reads, alignments, r_list), &sites, pre_oriented);
    let evidence = |((i, site), mut tally): ((usize, &AlleleSite), AlleleTally)| {
        let (rival, alt) = (
            other_allele_reads(cands, site.window(), i),
            n_alt(&cands[i]),
        );
        let share = f64::from(rival) / f64::from(rival.saturating_add(alt).max(1));
        let is_allele = rival >= cfg.min_indel_alt && share >= cfg.min_af;
        let third = if is_allele {
            share_of(tally.alt(), share)
        } else {
            0
        };
        let evidence = HomEvidence {
            cover: tally.cover,
            alt: tally.alt(),
            reference: tally.reference(),
            other: tally.best_other().max(third),
            rivals: Some(tally.take_rivals(site)),
        };
        (i, evidence)
    };
    let found: Vec<(usize, HomEvidence)> = idx
        .into_par_iter()
        .zip(&sites)
        .zip(tallies)
        .map(evidence)
        .collect();
    let mut out = vec![None; cands.len()];
    for (i, e) in found {
        out[i] = Some(e);
    }
    out
}

fn n_alt(c: &IndelCand) -> u32 {
    u32::try_from(c.1.len()).unwrap_or(u32::MAX)
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "a share of a u32"
)]
fn share_of(n: u32, share: f64) -> u32 {
    (f64::from(n) * share).round() as u32
}

/// Reads of the most frequent other candidate allele inside the window of candidate `i`.
fn other_allele_reads(cands: &[IndelCand], (lo, hi): (u32, u32), i: usize) -> u32 {
    let from = cands.partition_point(|c| c.0.pos_0b < lo);
    let nearby = cands[from..].iter().zip(from..);
    nearby
        .take_while(|(c, _)| c.0.pos_0b < hi)
        .filter(|&(_, k)| k != i)
        .map(|(c, _)| n_alt(c))
        .max()
        .unwrap_or(0)
}

pub(crate) fn compute_candidate_coverages(
    cands: &[IndelCand],
    mut starts: Vec<u64>,
    mut ends: Vec<u64>,
) -> Vec<u32> {
    // Intervals covering `p` = starts `<= p` minus ends `<= p` (earlier contigs cancel out).
    starts.par_sort_unstable();
    ends.par_sort_unstable();
    cands
        .iter()
        .map(|(k, _)| {
            let p = (u64::from(k.chrom_id) << 32) | u64::from(k.pos_0b);
            let n = starts.partition_point(|&s| s <= p) - ends.partition_point(|&e| e <= p);
            u32::try_from(n).unwrap_or(u32::MAX)
        })
        .collect()
}

/// Per-candidate context passed into [`genotype_indel_candidate`].
pub(crate) struct IndelSiteContext<'a> {
    pub(crate) ref_seq: &'a [u8],
    pub(crate) total_cov: u32,
    pub(crate) rev_cov: u32,
    pub(crate) rev_alt: u32,
    pub(crate) evidence: Option<HomEvidence>,
    pub(crate) hap_table: Option<(u32, [u32; 4])>,
}

/// Genotype one candidate from its ALT reads, coverage, haplotype `2x2` table, context error
/// model, allele-purity check, and homozygosity evidence (`#91` Ranks 1-2, `#101`).
pub(crate) fn genotype_indel_candidate(
    key: IndelKey,
    alt_reads: &[(usize, SpliceStrand)],
    ctx: &IndelSiteContext<'_>,
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaIndel> {
    let alt_cnt = u32::try_from(alt_reads.len()).unwrap_or(u32::MAX);
    let dp = ctx.total_cov.max(alt_cnt);
    if alt_cnt < cfg.min_alt_count.max(cfg.min_indel_alt) || dp < cfg.min_depth {
        return None;
    }
    let af = f64::from(alt_cnt) / f64::from(dp.max(1));
    let hap_v = ctx
        .hap_table
        .map(|(ps, c)| evaluate_indel_haplotype(ps, c, cfg.hap_consistency_filter));
    let ase_rescue = hap_v.is_some_and(|h| h.ase_rescue);
    let min_af = if ase_rescue {
        cfg.min_af.min(0.15)
    } else {
        cfg.min_af
    };
    if af < min_af || !passes_indel_sb(effective_platform(cfg), dp, alt_cnt, ctx) {
        return None;
    }
    let model = HomModel::indel(cfg);
    let e_ctx = indel_context_error(ctx.ref_seq, &key, cfg);
    let hom = ctx.evidence.filter(|e| e.is_hom(&model));
    let hom_alt = hom.is_some();
    if !hom_alt && hap_v.is_some_and(|h| h.reject_both_hp) {
        return None;
    }
    let (dp, alt_cnt, gq) = score_indel_genotype(
        (dp, alt_cnt, af, e_ctx),
        (hom, ctx.evidence, &model),
        (ase_rescue, hap_v.map_or(0, |h| h.hap_phred)),
        cfg,
    )?;
    let (ps_opt, alt_on_hap1) = match (hom_alt, hap_v) {
        (true, _) => (None, false),
        (false, Some(h)) => (h.phase_set_1b, h.alt_on_hap1),
        (false, None) => {
            let (h1, h2, ps) = resolve_indel_phase(alt_reads, read_ps_tags);
            (ps, h1 > h2)
        }
    };
    if !hom_alt
        && ps_opt.is_none()
        && cfg.context_indel_error
        && !passes_purity(ctx.evidence, &model, cfg, (dp, alt_cnt))
    {
        return None;
    }
    Some(build_indel_record(
        key,
        alt_reads,
        (ctx.evidence.map_or(0, |e| e.reference), alt_cnt, dp, gq),
        (ps_opt, alt_on_hap1, hom_alt),
    ))
}

fn passes_indel_sb(
    plat: crate::config::LongReadPlatform,
    dp: u32,
    alt_cnt: u32,
    ctx: &IndelSiteContext<'_>,
) -> bool {
    let (fwd_cov, fwd_alt) = (
        dp.saturating_sub(ctx.rev_cov),
        alt_cnt.saturating_sub(ctx.rev_alt),
    );
    !fails_indel_strand_bias(
        plat,
        (
            fwd_cov.saturating_sub(fwd_alt),
            fwd_alt,
            ctx.rev_cov.saturating_sub(ctx.rev_alt),
            ctx.rev_alt,
        ),
    )
}

fn passes_purity(
    evidence: Option<HomEvidence>,
    model: &HomModel,
    cfg: &PhasingConfig,
    (dp, alt_cnt): (u32, u32),
) -> bool {
    evidence.is_none_or(|ev| {
        let has_second = ev.rivals.is_some_and(|r| r.second_haplotype(ev.alt, model));
        !fails_indel_allele_purity(
            effective_platform(cfg),
            (dp, ev.reference, alt_cnt),
            has_second,
        )
    })
}

fn score_indel_genotype(
    (dp, alt_cnt, af, e_ctx): (u32, u32, f64, f64),
    (hom, evidence, model): (Option<HomEvidence>, Option<HomEvidence>, &HomModel),
    (ase_rescue, hap_phred): (bool, u8),
    cfg: &PhasingConfig,
) -> Option<(u32, u32, u8)> {
    if let Some(e) = hom {
        let hom_dp = e.cover;
        let hom_af = f64::from(e.alt) / f64::from(hom_dp.max(1));
        let hom_gq = e.hom_gq(model);
        let hom_qual = compute_indel_hom_qual(hom_dp.saturating_sub(e.alt), e.alt, e_ctx);
        if hom_dp < model.min_hom_depth() || hom_af < 0.85 || hom_gq < 5 || hom_qual < 20 {
            return None;
        }
        return Some((hom_dp, e.alt, hom_gq));
    }
    let raw_gq = compute_indel_het_gq(dp.saturating_sub(alt_cnt), alt_cnt, e_ctx, ase_rescue);
    let base_gq = if ase_rescue {
        raw_gq.max(hap_phred)
    } else {
        raw_gq
    };
    if af <= e_ctx || base_gq < cfg.min_indel_gq || af > cfg.max_af {
        return None;
    }
    let gq = evidence.map_or(base_gq, |e| e.het_gq(base_gq, model));
    Some((dp, alt_cnt, gq))
}

fn build_indel_record(
    key: IndelKey,
    alt_reads: &[(usize, SpliceStrand)],
    (ref_count, alt_count, depth, gq): (u32, u32, u32, u8),
    (phase_set_1b, alt_on_hap1, hom_alt): (Option<u32>, bool, bool),
) -> DiscoveredRnaIndel {
    let (mut fwd, mut rev) = (0u32, 0u32);
    for &(_, st) in alt_reads {
        fwd += u32::from(st == SpliceStrand::Forward);
        rev += u32::from(st == SpliceStrand::Reverse);
    }
    let strand = match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => SpliceStrand::Forward,
        std::cmp::Ordering::Less => SpliceStrand::Reverse,
        std::cmp::Ordering::Equal => SpliceStrand::Unknown,
    };
    let delta_i = key.alt_allele.len().cast_signed() - key.ref_allele.len().cast_signed();
    let delta_len = i8::try_from(delta_i).unwrap_or(0);
    let is_frameshift = delta_len != 0 && !delta_len.unsigned_abs().is_multiple_of(3);
    DiscoveredRnaIndel {
        chrom_id: key.chrom_id,
        pos_0b: key.pos_0b,
        ref_allele: key.ref_allele,
        alt_allele: key.alt_allele,
        delta_len,
        is_frameshift,
        ref_count,
        alt_count,
        depth,
        af: f64::from(alt_count) / f64::from(depth.max(1)),
        gq,
        strand,
        phase_set_1b,
        alt_on_hap1,
        hom_alt,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn key(pos_0b: u32, ref_allele: &[u8], alt_allele: &[u8]) -> IndelKey {
        IndelKey {
            chrom_id: 3,
            pos_0b,
            ref_allele: ref_allele.to_vec(),
            alt_allele: alt_allele.to_vec(),
        }
    }

    /// LR-8 / LR-11: packed events give back their alleles, count each read once, and come out by
    /// position and allele whatever the order of the reads.
    #[test]
    fn packed_events_group_like_their_allele_strings() {
        let ref_seq = b"ACGTACGTNNACGTACGTACGTACGT";
        let keys = [
            key(1, b"C", b"CGATTACAGATTACAG"),
            key(1, b"C", b"CT"),
            key(1, b"CGTA", b"C"),
            key(8, b"N", b"NA"),
        ];
        let fwd = SpliceStrand::Forward;
        let mut events: Vec<IndelEvent> = (keys.iter().rev())
            .flat_map(|k| [7, 5, 7].map(|r| IndelEvent::new(k, r, fwd)))
            .flatten()
            .collect();
        events.extend(IndelEvent::new(&key(4, b"A", b"AT"), 1, fwd));
        let got = group_indel_events(events, (3, ref_seq), 2);
        assert_eq!(got.len(), keys.len(), "the singleton is dropped");
        for k in &keys {
            let reads = got.iter().find(|c| c.0 == *k).map(|c| &c.1);
            assert_eq!(reads, Some(&vec![(5, fwd), (7, fwd)]), "{k:?}");
        }
        assert!(got.is_sorted_by_key(|c| c.0.pos_0b));
        assert!(IndelEvent::new(&key(1, b"C", &[b'A'; 17]), 1, fwd).is_none());
    }
}
