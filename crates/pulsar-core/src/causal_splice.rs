//! Causal cis-variant and structural-variant (`SV`) candidates for aberrant splicing outliers and
//! deep-intronic pseudoexons: co-segregation, splice-motif effect and gene context.
//!
//! Library-only: no `pulsar` command calls this module. Its input is an outlier table, a cohort of
//! per-junction rows and the variants of `pulsar_io::vcf::read_cohort_cis_variants`; it is covered
//! by unit tests on synthetic data only. The labels are hypotheses for review, not evidence of
//! pathogenicity: exon models carry no `CDS`, and splice-motif scores need no reference sequence and
//! so cannot tell whether an indel creates a new site.

mod motif;
mod pseudoexon;

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use self::motif::{AlleleChange, MOTIF_LOST, Site, allele_change};
pub use self::pseudoexon::{
    CrypticPseudoexon, MAX_CRYPTIC_PSEUDOEXON_BP, MIN_CRYPTIC_PSEUDOEXON_BP,
    ReadingFrameConsequence, classify_pseudoexon_reading_frame, detect_dual_flank_pseudoexons,
};
use crate::fmath;
use crate::quant::{GeneEntry, GeneQuantIndex};
use crate::splicing::Fraser2CohortOutlier;
use crate::splicing::SpliceStrand::{self, Forward, NonCanonical, Reverse, Unknown};
use crate::splicing_gene::JunctionAnnotator;
use crate::stats::ln_choose;

pub const CIS_SPLICE_WINDOW_BP: u32 = 500;
/// Variants up to this span are found by position; the few longer ones are checked one by one, so
/// that one megabase SV does not turn every lookup into a scan of the chromosome.
const SHORT_VARIANT_BP: u32 = 1_000;
/// Smallest motif log2-odds change that counts as a gain or loss.
const MIN_PWM_DELTA: f64 = 0.5;

/// Structural variant class parsed from VCF `INFO/SVTYPE` or symbolic `ALT` alleles.
#[derive(
    Debug, Copy, Clone, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize,
)]
pub enum SvType {
    #[default]
    None,
    Del,
    Dup,
    Inv,
    Ins,
}

/// Candidate rare cis-variant or structural variant genotyped across a cohort.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CisVariantCandidate {
    pub chrom_id: u8,
    /// 0-based VCF `POS`; for a symbolic allele this is the padding base before the event.
    pub pos_0b: u32,
    /// End of the affected reference interval (0-based, exclusive).
    pub end_0b: u32,
    pub variant_id: String,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub sv_type: SvType,
    pub sv_len: i32,
    pub af: f64,
    /// Sorted sample indices in `[0..cohort_size)` carrying `>= 1` ALT allele (`1` = het, `2` = `hom_alt`).
    pub carriers: Vec<(usize, u8)>,
}

/// Mechanistic classification of a splicing outlier or cryptic poison exon.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SpliceCausalMechanism {
    /// Weakens or removes an annotated splice site.
    CisCanonicalSplice,
    /// Strengthens an unannotated splice site of the event outside any exon.
    CisDeepIntronicGainOfSplice,
    /// Strengthens an unannotated splice site of the event inside an exon.
    CisExonicGainOfSplice,
    /// Deletes exonic sequence of the event (a deletion SV) or a whole exon.
    CisExonDeletingSv,
    /// Duplicates or inverts exonic sequence of the event.
    CisExonRearrangingSv,
    /// Exonic without a splice-motif explanation.
    CisExonicEse,
    /// Any other cis-variant near the event, deep-intronic SVs included.
    CisIntronicRegulatory,
    /// Recurrent pseudoexon without a co-segregating cis-variant.
    TransAutoregulatoryPoisonExon,
}

impl SpliceCausalMechanism {
    #[inline]
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::CisCanonicalSplice => "CIS_CANONICAL_SPLICE",
            Self::CisDeepIntronicGainOfSplice => "CIS_DEEP_INTRONIC_GAIN_OF_SPLICE",
            Self::CisExonicGainOfSplice => "CIS_EXONIC_GAIN_OF_SPLICE",
            Self::CisExonDeletingSv => "CIS_EXON_DELETING_SV",
            Self::CisExonRearrangingSv => "CIS_EXON_REARRANGING_SV",
            Self::CisExonicEse => "CIS_EXONIC_ESE",
            Self::CisIntronicRegulatory => "CIS_INTRONIC_REGULATORY",
            Self::TransAutoregulatoryPoisonExon => "TRANS_AUTOREGULATORY_POISON_EXON",
        }
    }
}

/// Ranked causal link between a cohort splicing outlier (or poison exon) and a cis/trans mechanism.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CausalSpliceLink {
    pub chrom_id: u8,
    /// The event is a pseudoexon `[start_0b, end_0b)`, else a junction with that intron.
    pub is_pseudoexon: bool,
    pub start_0b: u32,
    pub end_0b: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
    pub mechanism: SpliceCausalMechanism,
    pub variant_id: String,
    pub variant_pos_1b: u32,
    /// Motif effects: signed transcript distance to the affected site; otherwise the unsigned
    /// distance to the nearest site of the event (0 = the variant spans it).
    pub dist_to_splice_bp: i32,
    pub af: f64,
    pub delta_pwm_score: f64,
    pub cosegregation_p: f64,
    /// Share of the outlier samples' supporting reads that comes from variant carriers.
    pub carrier_read_fraction: f64,
    pub watershed_log_odds: f64,
    pub outlier_samples: Vec<usize>,
}

use SpliceCausalMechanism::{
    CisCanonicalSplice, CisDeepIntronicGainOfSplice, CisExonDeletingSv, CisExonRearrangingSv,
    CisExonicEse, CisExonicGainOfSplice, CisIntronicRegulatory, TransAutoregulatoryPoisonExon,
};
type Cand = CisVariantCandidate;

/// Exact upper-tail hypergeometric co-segregation p-value `P(X >= shared | N, |C_v|, |O_j|)`.
#[must_use]
pub fn exact_hypergeometric_cosegregation_p(n_coh: u32, n_car: u32, n_out: u32, sh: u32) -> f64 {
    let k_max = n_car.min(n_out);
    if n_coh == 0 || sh == 0 || n_car > n_coh || n_out > n_coh || sh > k_max {
        return 1.0;
    }
    let (k_min, ln_d) = (
        sh.max(n_out.saturating_sub(n_coh - n_car)),
        ln_choose(n_coh, n_out),
    );
    (k_min..=k_max)
        .map(|k| fmath::exp(ln_choose(n_car, k) + ln_choose(n_coh - n_car, n_out - k) - ln_d))
        .sum::<f64>()
        .clamp(0.0, 1.0)
}

/// One splicing event to explain: an outlier junction or a pseudoexon.
struct Event {
    chrom_id: u8,
    is_pseudoexon: bool,
    /// Intron of the junction, or the pseudoexon.
    span: (u32, u32),
    /// Intron of the junction, or the host intron of the pseudoexon.
    intron: (u32, u32),
    strand: SpliceStrand,
    /// Sorted, unique outlier samples and their supporting reads.
    samples: Vec<(usize, u64)>,
    total_reads: u64,
}

impl Event {
    /// The event's own `[donor, acceptor]` sites on the transcript strand.
    fn sites(&self) -> [Site; 2] {
        let (start, end) = self.span;
        let start_is_donor = self.is_pseudoexon == (self.strand == Reverse);
        let (donor, acceptor) = [(end, start), (start, end)][usize::from(start_is_donor)];
        [(donor, true), (acceptor, false)].map(|(pos, donor)| Site {
            pos,
            strand: self.strand,
            donor,
        })
    }
}

/// Prioritize causal cis-variants, exon-changing SVs, and trans-autoregulatory poison exons across a
/// cohort of `n_coh` samples. `cands` may be in any order.
#[must_use]
pub fn prioritize_causal_splice_variants(
    outliers: &[Fraser2CohortOutlier],
    pes: &[CrypticPseudoexon],
    cands: &[Cand],
    gidx: &GeneQuantIndex,
    n_coh: usize,
) -> Vec<CausalSpliceLink> {
    let annotator = JunctionAnnotator::new(gidx);
    let variants = VariantIndex::new(cands);
    let mut links: Vec<_> = junction_events(outliers)
        .into_iter()
        .chain(pes.iter().map(pseudoexon_event))
        .filter_map(|mut ev| {
            let genes = host_genes(&mut ev, &annotator, gidx);
            explain_event(&ev, &genes, &variants, n_coh)
        })
        .collect();
    let coord = |x: &CausalSpliceLink| (x.chrom_id, x.start_0b, x.end_0b, x.strand);
    links.sort_by(|a, b| {
        a.cosegregation_p
            .total_cmp(&b.cosegregation_p)
            .then_with(|| b.watershed_log_odds.total_cmp(&a.watershed_log_odds))
            .then_with(|| coord(a).cmp(&coord(b)))
    });
    links
}

fn junction_events(outliers: &[Fraser2CohortOutlier]) -> Vec<Event> {
    let mut sorted: Vec<&Fraser2CohortOutlier> = outliers.iter().collect();
    sorted.sort_by_key(|o| (o.row.key, o.sample_idx));
    sorted.dedup_by_key(|o| (o.row.key, o.sample_idx));
    sorted
        .chunk_by(|a, b| a.row.key == b.row.key)
        .map(|grp| {
            let k = grp[0].row.key;
            // A lost junction is supported by the reads at its sites that no longer use it.
            let support = |o: &Fraser2CohortOutlier| {
                u64::from([o.row.split_count, o.total_denom][usize::from(o.delta_jaccard < 0.0)])
            };
            let samples: Vec<(usize, u64)> =
                grp.iter().map(|o| (o.sample_idx, support(o))).collect();
            let intron = (k.donor_pos(), k.acceptor_pos());
            Event {
                chrom_id: k.chrom_id(),
                is_pseudoexon: false,
                span: intron,
                intron,
                strand: k.strand(),
                total_reads: samples.iter().map(|s| s.1).sum(),
                samples,
            }
        })
        .collect()
}

fn pseudoexon_event(pe: &CrypticPseudoexon) -> Event {
    let reads = |&(s, up, dn): &(usize, u32, u32)| (s, u64::from(up) + u64::from(dn));
    Event {
        chrom_id: pe.chrom_id,
        is_pseudoexon: true,
        span: (pe.cryptic_acceptor, pe.cryptic_donor),
        intron: (pe.upstream_donor, pe.downstream_acceptor),
        strand: pe.strand,
        samples: pe.carrier_samples.iter().map(reads).collect(),
        total_reads: u64::from(pe.total_cohort_reads),
    }
}

/// The event's gene, then a read-through partner; an event without a splice-motif strand takes the
/// strand of its gene.
fn host_genes<'g>(
    ev: &mut Event,
    annotator: &JunctionAnnotator<'_>,
    gidx: &'g GeneQuantIndex,
) -> Vec<&'g GeneEntry> {
    let hit = annotator.classify(ev.chrom_id, ev.intron, ev.strand);
    let genes: Vec<&GeneEntry> = hit
        .into_iter()
        .flat_map(|(g, partner, _)| std::iter::once(g).chain(partner))
        .map(|i| &gidx.genes[i as usize])
        .collect();
    if let (Unknown | NonCanonical, Some(g)) = (ev.strand, genes.first()) {
        ev.strand = g.strand;
    }
    genes
}

/// Variants by position, long ones apart.
struct VariantIndex<'a> {
    short: Vec<&'a Cand>,
    long: Vec<&'a Cand>,
}

fn variant_order(c: &Cand) -> (u8, u32, u32, &str) {
    (c.chrom_id, c.pos_0b, c.end_0b, &c.variant_id)
}

impl<'a> VariantIndex<'a> {
    fn new(cands: &'a [Cand]) -> Self {
        let mut sorted: Vec<&Cand> = cands.iter().collect();
        sorted.sort_by(|a, b| variant_order(a).cmp(&variant_order(b)));
        let (short, long) = sorted
            .into_iter()
            .partition(|c| c.end_0b.saturating_sub(c.pos_0b) <= SHORT_VARIANT_BP);
        Self { short, long }
    }

    /// Variants whose `[pos_0b, end_0b]` meets `[lo, hi]`.
    fn overlapping(&self, chrom_id: u8, (lo, hi): (u32, u32)) -> impl Iterator<Item = &'a Cand> {
        let pick = move |list: &[&'a Cand], from: u32| {
            let start = list.partition_point(|c| (c.chrom_id, c.pos_0b) < (chrom_id, from));
            let end = list.partition_point(|c| (c.chrom_id, c.pos_0b) <= (chrom_id, hi));
            list[start..end.max(start)]
                .iter()
                .copied()
                .filter(|c| c.end_0b >= lo)
                .collect::<Vec<_>>()
        };
        pick(&self.short, lo.saturating_sub(SHORT_VARIANT_BP))
            .into_iter()
            .chain(pick(&self.long, 0))
    }
}

/// Splice effect of one variant on an event.
#[derive(Debug, Copy, Clone)]
struct Effect {
    mechanism: SpliceCausalMechanism,
    dist: i32,
    pwm: f64,
}

/// Variant evidence for an event: its effect plus co-segregation, carrier reads and score.
#[derive(Debug, Copy, Clone)]
struct Evidence {
    effect: Effect,
    p: f64,
    read_fraction: f64,
    log_odds: f64,
}

impl Evidence {
    /// A recurrent pseudoexon that no nearby variant explains.
    const NO_VARIANT: Self = Self {
        effect: Effect {
            mechanism: TransAutoregulatoryPoisonExon,
            dist: 0,
            pwm: 0.0,
        },
        p: 1.0,
        read_fraction: 0.0,
        log_odds: 0.0,
    };
}

fn explain_event(
    ev: &Event,
    genes: &[&GeneEntry],
    variants: &VariantIndex<'_>,
    n_coh: usize,
) -> Option<CausalSpliceLink> {
    let window = (
        ev.span.0.saturating_sub(CIS_SPLICE_WINDOW_BP),
        ev.span.1.saturating_add(CIS_SPLICE_WINDOW_BP),
    );
    let best = variants
        .overlapping(ev.chrom_id, window)
        .filter_map(|c| Some((c, variant_evidence(ev, c, genes, n_coh)?)))
        .max_by(|(ca, a), (cb, b)| {
            a.log_odds
                .total_cmp(&b.log_odds)
                .then_with(|| variant_order(cb).cmp(&variant_order(ca)))
        });
    let (variant, e) = match best {
        Some((c, e)) => (Some(c), e),
        None if ev.is_pseudoexon && ev.samples.len() >= 2 => (None, Evidence::NO_VARIANT),
        None => return None,
    };
    let gene = genes.first();
    let or_intergenic = |x: Option<&String>| x.map_or("INTERGENIC", String::as_str).to_owned();
    Some(CausalSpliceLink {
        chrom_id: ev.chrom_id,
        is_pseudoexon: ev.is_pseudoexon,
        start_0b: ev.span.0,
        end_0b: ev.span.1,
        strand: ev.strand,
        gene_id: or_intergenic(gene.map(|g| &g.gene_id)),
        gene_name: or_intergenic(gene.map(|g| &g.gene_name)),
        mechanism: e.effect.mechanism,
        variant_id: variant
            .map_or("NONE_WILDTYPE_POISON_EXON", |c| &c.variant_id)
            .to_owned(),
        variant_pos_1b: variant.map_or(0, |c| c.pos_0b + 1),
        dist_to_splice_bp: e.effect.dist,
        af: variant.map_or(0.0, |c| c.af),
        delta_pwm_score: e.effect.pwm,
        cosegregation_p: e.p,
        carrier_read_fraction: e.read_fraction,
        watershed_log_odds: e.log_odds,
        outlier_samples: ev.samples.iter().map(|s| s.0).collect(),
    })
}

/// Evidence of `cand` for the event, or `None` if no outlier sample carries it.
#[expect(clippy::cast_precision_loss, reason = "read totals fit in f64")]
fn variant_evidence(
    ev: &Event,
    cand: &Cand,
    genes: &[&GeneEntry],
    n_coh: usize,
) -> Option<Evidence> {
    let shared: Vec<u64> = cand
        .carriers
        .iter()
        .filter(|&&(_, zygosity)| zygosity > 0)
        .filter_map(|&(s, _)| {
            let i = ev.samples.binary_search_by_key(&s, |x| x.0).ok()?;
            Some(ev.samples[i].1)
        })
        .collect();
    if shared.is_empty() {
        return None;
    }
    let n_carriers = cand.carriers.iter().filter(|c| c.1 > 0).count();
    let count = |n: usize| u32::try_from(n).unwrap_or(u32::MAX);
    let p = exact_hypergeometric_cosegregation_p(
        count(n_coh.max(ev.samples.len())),
        count(n_carriers),
        count(ev.samples.len()),
        count(shared.len()),
    );
    let carrier_reads: u64 = shared.iter().sum();
    let read_fraction = (carrier_reads as f64 / ev.total_reads.max(1) as f64).clamp(0.0, 1.0);
    let effect = classify_effect(ev, cand, genes);
    let sv_bonus = match effect.mechanism {
        CisExonDeletingSv | CisExonRearrangingSv => 4.0,
        _ => 0.0,
    };
    let evidence = -fmath::ln(p.clamp(1e-300, 1.0)) + effect.pwm.abs() * 0.5 + sv_bonus;
    Some(Evidence {
        effect,
        p,
        read_fraction,
        log_odds: evidence * read_fraction.max(0.1),
    })
}

fn classify_effect(ev: &Event, cand: &Cand, genes: &[&GeneEntry]) -> Effect {
    let change = allele_change(cand);
    let sites = ev.sites();
    let near = sites.map(|s| s.distance(change.span));
    let dist = near[0].min(near[1]);
    let loss = annotated_site_loss(&change, ev.strand, genes);
    if let Some(mechanism) = exon_sv(ev, cand.sv_type, change.span, genes) {
        let pwm = match mechanism {
            CisExonDeletingSv => MOTIF_LOST,
            _ => loss.map_or(0.0, |l| l.1),
        };
        return Effect {
            mechanism,
            dist,
            pwm,
        };
    }
    if let Some((dist, pwm)) = loss {
        return Effect {
            mechanism: CisCanonicalSplice,
            dist,
            pwm,
        };
    }
    for site in sites.into_iter().filter(|&s| !is_annotated(s, genes)) {
        if let Some((dist, pwm)) = change.motif_effect(site).filter(|e| e.1 > MIN_PWM_DELTA) {
            let exonic = in_exon(genes, (site.pos.saturating_sub(1), site.pos + 1));
            return Effect {
                mechanism: [CisDeepIntronicGainOfSplice, CisExonicGainOfSplice]
                    [usize::from(exonic)],
                dist,
                pwm,
            };
        }
    }
    let exonic = in_exon(genes, (change.span.0, change.span.0 + 1));
    Effect {
        mechanism: [CisIntronicRegulatory, CisExonicEse][usize::from(exonic)],
        dist,
        pwm: 0.0,
    }
}

/// Whether an exon of `genes` contains `[lo, hi)`.
fn in_exon(genes: &[&GeneEntry], (lo, hi): (u32, u32)) -> bool {
    genes.iter().any(|g| {
        let i = g.union_exons.partition_point(|&(_, e)| e <= lo);
        g.union_exons
            .get(i)
            .is_some_and(|&(s, e)| s <= lo && hi <= e)
    })
}

/// An SV that deletes or rearranges sequence of an exon inside or next to the event's intron. A
/// smaller sequence deletion counts when it removes such an exon entirely.
fn exon_sv(
    ev: &Event,
    sv_type: SvType,
    (start, end): (u32, u32),
    genes: &[&GeneEntry],
) -> Option<SpliceCausalMechanism> {
    // Both ranges reach one base into the exons that flank the intron.
    let lo = ev.intron.0.saturating_sub(1).max(start);
    let hi = ev.intron.1.saturating_add(1);
    let mut hit = genes.iter().flat_map(|g| {
        let from = g.union_exons.partition_point(|&(_, e)| e <= lo);
        g.union_exons[from..]
            .iter()
            .take_while(move |&&(s, _)| s < hi.min(end))
    });
    match sv_type {
        SvType::Del => hit.next().map(|_| CisExonDeletingSv),
        SvType::Dup | SvType::Inv => hit.next().map(|_| CisExonRearrangingSv),
        SvType::None => hit
            .any(|&(s, e)| start <= s && e <= end)
            .then_some(CisExonDeletingSv),
        SvType::Ins => None,
    }
}

/// Splice sites of `g` as `(positions, is_donor)` on the transcript strand `st`: the left ends of
/// introns are donors on the plus strand and acceptors on the minus strand.
fn gene_sites(g: &GeneEntry, st: SpliceStrand) -> [(&[u32], bool); 2] {
    let plus = st != Reverse;
    [(&g.annotated_donors, plus), (&g.annotated_acceptors, !plus)]
}

fn is_annotated(site: Site, genes: &[&GeneEntry]) -> bool {
    genes
        .iter()
        .flat_map(|g| gene_sites(g, site.strand))
        .any(|(sites, donor)| donor == site.donor && sites.binary_search(&site.pos).is_ok())
}

/// Largest loss of motif score that the allele causes at an annotated splice site of `genes`.
fn annotated_site_loss(
    change: &AlleleChange<'_>,
    strand: SpliceStrand,
    genes: &[&GeneEntry],
) -> Option<(i32, f64)> {
    /// No motif reaches further from its site.
    const REACH: u32 = 20;
    let (start, end) = change.span;
    let (from, to) = (start.saturating_sub(REACH), end.saturating_add(REACH));
    genes
        .iter()
        .flat_map(|g| gene_sites(g, strand))
        .flat_map(|(sites, donor)| {
            sites[sites.partition_point(|&p| p < from)..]
                .iter()
                .take_while(move |&&p| p <= to)
                .map(move |&pos| Site { pos, strand, donor })
        })
        .filter_map(|site| change.motif_effect(site))
        .filter(|&(_, pwm)| pwm < -MIN_PWM_DELTA)
        .min_by(|a, b| a.1.total_cmp(&b.1))
}

/// Format prioritized [`CausalSpliceLink`] records as a deterministic 17-column TSV table.
#[must_use]
pub fn format_causal_splice_tsv(links: &[CausalSpliceLink], chrom_names: &[String]) -> String {
    let mut s = String::with_capacity(256 + links.len() * 128);
    s.push_str("chrom\tevent\tstart_0b\tend_0b\tstrand\tgene_id\tgene_name\tmechanism\tvariant_id\tvariant_pos_1b\tdist_to_splice_bp\taf\tdelta_pwm_score\tcosegregation_p\tcarrier_read_fraction\twatershed_log_odds\toutlier_samples\n");
    for lk in links {
        let cn = chrom_names
            .get(usize::from(lk.chrom_id))
            .map_or("unknown", String::as_str);
        let sc = match lk.strand {
            Forward => '+',
            Reverse => '-',
            Unknown | NonCanonical => '.',
        };
        let ev = ["JUNCTION", "PSEUDOEXON"][usize::from(lk.is_pseudoexon)];
        let sm: Vec<_> = lk.outlier_samples.iter().map(usize::to_string).collect();
        let (st, en, mc) = (lk.start_0b, lk.end_0b, lk.mechanism.as_str());
        let (gi, gn, vi) = (&lk.gene_id, &lk.gene_name, &lk.variant_id);
        let (vp, ds, sm) = (lk.variant_pos_1b, lk.dist_to_splice_bp, sm.join(","));
        let _ = write!(
            s,
            "{cn}\t{ev}\t{st}\t{en}\t{sc}\t{gi}\t{gn}\t{mc}\t{vi}\t{vp}\t{ds}\t"
        );
        let (af, pw, pv) = (lk.af, lk.delta_pwm_score, lk.cosegregation_p);
        let (rf, lo) = (lk.carrier_read_fraction, lk.watershed_log_odds);
        let _ = writeln!(s, "{af:.6}\t{pw:.4}\t{pv:.6e}\t{rf:.4}\t{lo:.4}\t{sm}");
    }
    s
}

#[cfg(test)]
mod tests;
