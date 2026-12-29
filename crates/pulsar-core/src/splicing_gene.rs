//! `FRASER 2.0` Hierarchical Gene-Level `Holm-FWER` / `BH|BY-FDR` (`padjustGene`)
//! & Annotated Splice Consequence Classifier (`Annotated`, `ExonSkip`, `NovelDonor`,
//! `NovelAcceptor`, `DeepIntronic`, `ConjoinedReadThrough`, `Intergenic`).
//!
//! Used by `pulsar splice-screen --gtf` and the library gene-level outlier APIs.

use std::cmp::Reverse as Reversed;
use std::collections::BTreeMap;

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::quant::{GeneQuantIndex, exon_overlap};
use crate::quant_outrider::FdrMethod;
use crate::splicing::SpliceStrand::{self, Forward, Reverse};
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2Config, Fraser2JaccardRow, Fraser2OutlierConfig,
    PackedJunctionKey, ReducedSpliceTensor, evaluate_cohort_rows_tested_junctions,
    evaluate_cohort_tested_junctions,
};
use crate::stats::{benjamini_hochberg_fdr, benjamini_yekutieli_fdr, gene_holm_min_p};

/// Functional transcriptomic consequence of an observed splice junction `[d, a)`.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SpliceConsequence {
    /// Exact match to a known reference intron `(d, a)`.
    Annotated,
    /// Both `d` and `a` are known splice sites of the gene, but `(d, a)` is unannotated (`ExonSkip`).
    ExonSkip,
    /// Novel 5' splice donor paired with an annotated 3' splice acceptor.
    NovelDonor,
    /// Annotated 5' splice donor paired with a novel 3' splice acceptor.
    NovelAcceptor,
    /// Neither `d` nor `a` is an annotated splice boundary within the containing gene.
    DeepIntronic,
    /// The two sites belong to two distinct, non-overlapping genes of one strand.
    ConjoinedReadThrough,
    /// Junction does not map to any annotated gene on its strand (antisense transcripts included).
    Intergenic,
}

impl SpliceConsequence {
    /// Canonical tabular label for this splice consequence.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Annotated => "Annotated",
            Self::ExonSkip => "ExonSkip",
            Self::NovelDonor => "NovelDonor",
            Self::NovelAcceptor => "NovelAcceptor",
            Self::DeepIntronic => "DeepIntronic",
            Self::ConjoinedReadThrough => "ConjoinedReadThrough",
            Self::Intergenic => "Intergenic",
        }
    }
}

/// Map cohort contig names (plus `chr1`/`1` and `chrM`/`MT`/`chrMT`/`M` aliases) to `chrom_id`.
/// Exact contig names take precedence over aliases; ordering is independent of GTF contig order.
#[must_use]
pub fn build_chrom_alias_map(chroms: &[String]) -> FxHashMap<String, u8> {
    let mut map = FxHashMap::default();
    for (i, name) in chroms.iter().enumerate() {
        let Ok(cid) = u8::try_from(i) else { break };
        map.insert(name.clone(), cid);
    }
    for (i, name) in chroms.iter().enumerate() {
        let Ok(cid) = u8::try_from(i) else { break };
        let bare = name.strip_prefix("chr").unwrap_or(name);
        map.entry(bare.to_owned()).or_insert(cid);
        map.entry(format!("chr{bare}")).or_insert(cid);
        if matches!(bare, "M" | "MT") {
            for alias in ["M", "MT", "chrM", "chrMT"] {
                map.entry(alias.to_owned()).or_insert(cid);
            }
        }
    }
    map
}

/// Gene assignment and [`SpliceConsequence`] annotation for a splice junction `[d, a)`; for a
/// read-through `gene_id` is the transcriptionally upstream gene and `partner_gene_id` the other.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionGeneAnnotation {
    pub gene_id: Option<String>,
    pub gene_name: Option<String>,
    pub partner_gene_id: Option<String>,
    pub consequence: SpliceConsequence,
}

/// `FRASER 2.0` gene-level aberrant splicing outlier call (`Holm-FWER` within gene + `BY-FDR` across genes).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2GeneOutlier {
    pub sample_idx: usize,
    pub gene_id: String,
    pub gene_name: String,
    pub partner_gene_id: Option<String>,
    pub lead_junction: Fraser2CohortOutlier,
    pub consequence: SpliceConsequence,
    pub num_tested_junctions: usize,
    pub p_gene_holm: f64,
    pub padjust_gene: f64,
}

/// Exonic bases next to each splice site that count as support for a gene.
const SITE_FLANK_BP: u32 = 50;

/// `(gene, read-through partner gene, consequence)`, genes as indices into `index.genes`.
pub(crate) type GeneHit = (u32, Option<u32>, SpliceConsequence);

/// Strand-aware junction-to-gene assignment over a [`GeneQuantIndex`] (build once per cohort).
///
/// A junction on a known strand is never assigned to a gene of the other strand. Among the
/// remaining genes the one that annotates the junction wins, then the one with more annotated splice
/// sites at `d` and `a`; a read-through is reported only when the two sites match two disjoint
/// same-strand genes better than any single gene spanning both.
#[derive(Debug)]
pub struct JunctionAnnotator<'a> {
    index: &'a GeneQuantIndex,
    /// Largest gene end among the contig's genes up to each gene: bounds the backward overlap scan.
    max_end: Vec<u32>,
}

/// How one gene fits the junction `[d, a)`.
struct SiteHit {
    idx: usize,
    annotated: bool,
    /// Whether the gene annotates `d` as a left and `a` as a right intron end.
    has: (bool, bool),
    /// Whether `d` and `a` lie within the gene.
    holds: (bool, bool),
    flank: u32,
    len: u32,
}

impl SiteHit {
    const fn n_sites(&self) -> u8 {
        self.has.0 as u8 + self.has.1 as u8
    }

    const fn spans(&self) -> bool {
        self.holds.0 && self.holds.1
    }
}

/// Both strands are known and differ.
pub(crate) const fn strands_clash(a: SpliceStrand, b: SpliceStrand) -> bool {
    matches!((a, b), (Forward, Reverse) | (Reverse, Forward))
}

impl<'a> JunctionAnnotator<'a> {
    #[must_use]
    pub fn new(index: &'a GeneQuantIndex) -> Self {
        let mut max_end: Vec<u32> = Vec::with_capacity(index.genes.len());
        for (i, g) in index.genes.iter().enumerate() {
            let same_contig = i > 0 && index.genes[i - 1].chrom_id == g.chrom_id;
            let prev = if same_contig { max_end[i - 1] } else { 0 };
            max_end.push(prev.max(g.end));
        }
        Self { index, max_end }
    }

    /// Annotate the 0-based half-open intron `[d, a)` with its gene and [`SpliceConsequence`].
    #[must_use]
    pub fn annotate(
        &self,
        chrom_id: u8,
        (d, a): (u32, u32),
        strand: SpliceStrand,
    ) -> JunctionGeneAnnotation {
        let hit = self.classify(chrom_id, (d, a), strand);
        let gene = |i: u32| &self.index.genes[i as usize];
        JunctionGeneAnnotation {
            gene_id: hit.map(|h| gene(h.0).gene_id.clone()),
            gene_name: hit.map(|h| gene(h.0).gene_name.clone()),
            partner_gene_id: hit.and_then(|h| h.1).map(|p| gene(p).gene_id.clone()),
            consequence: hit.map_or(SpliceConsequence::Intergenic, |h| h.2),
        }
    }

    /// Append the genes of `chrom_id` that overlap `[lo, hi)`.
    fn push_overlapping(&self, chrom_id: u8, (lo, hi): (u32, u32), out: &mut Vec<usize>) {
        let genes = &self.index.genes;
        let end = genes.partition_point(|g| (g.chrom_id, g.start) < (chrom_id, hi));
        for i in (0..end).rev() {
            if genes[i].chrom_id != chrom_id || self.max_end[i] <= lo {
                break;
            }
            if genes[i].end > lo {
                out.push(i);
            }
        }
    }

    fn site_hit(&self, idx: usize, (d, a): (u32, u32)) -> SiteHit {
        let g = &self.index.genes[idx];
        SiteHit {
            idx,
            annotated: g.annotated_junctions.binary_search(&(d, a)).is_ok(),
            has: (
                g.annotated_donors.binary_search(&d).is_ok(),
                g.annotated_acceptors.binary_search(&a).is_ok(),
            ),
            holds: (g.start < d && d <= g.end, g.start <= a && a < g.end),
            flank: exon_overlap(&g.union_exons, d.saturating_sub(SITE_FLANK_BP), d)
                + exon_overlap(&g.union_exons, a, a.saturating_add(SITE_FLANK_BP)),
            len: g.end - g.start,
        }
    }

    pub(crate) fn classify(
        &self,
        chrom_id: u8,
        (d, a): (u32, u32),
        strand: SpliceStrand,
    ) -> Option<GeneHit> {
        let mut near = Vec::new();
        self.push_overlapping(chrom_id, (d.saturating_sub(SITE_FLANK_BP), d), &mut near);
        self.push_overlapping(chrom_id, (a, a.saturating_add(SITE_FLANK_BP)), &mut near);
        near.sort_unstable();
        near.dedup();
        let hits: Vec<SiteHit> = near
            .into_iter()
            .filter(|&i| !strands_clash(self.index.genes[i].strand, strand))
            .map(|i| self.site_hit(i, (d, a)))
            .collect();
        let best = hits.iter().max_by_key(|h| {
            let small = (Reversed(h.len), Reversed(h.idx));
            (h.annotated, h.n_sites(), h.spans(), h.flank, small)
        })?;
        if best.n_sites() < 2
            && let Some(hit) = self.read_through(&hits, strand)
        {
            return Some(hit);
        }
        let consequence = consequence_in_gene(best, self.is_reverse(best.idx, strand));
        Some((u32::try_from(best.idx).ok()?, None, consequence))
    }

    fn is_reverse(&self, idx: usize, junction_strand: SpliceStrand) -> bool {
        match self.index.genes[idx].strand {
            Forward => false,
            Reverse => true,
            _ => junction_strand == Reverse,
        }
    }

    /// The transcriptionally upstream gene, its partner and [`SpliceConsequence::ConjoinedReadThrough`],
    /// if two disjoint same-strand genes explain the sites better than one gene spanning both.
    fn read_through(&self, hits: &[SiteHit], strand: SpliceStrand) -> Option<GeneHit> {
        let genes = &self.index.genes;
        let sites = |l: &SiteHit, r: &SiteHit| u8::from(l.has.0) + u8::from(r.has.1);
        let (l, r) = hits
            .iter()
            .filter(|l| l.holds.0)
            .flat_map(|l| hits.iter().filter(|r| r.holds.1).map(move |r| (l, r)))
            .filter(|(l, r)| {
                let (gl, gr) = (&genes[l.idx], &genes[r.idx]);
                gl.end <= gr.start && !strands_clash(gl.strand, gr.strand)
            })
            .max_by_key(|(l, r)| {
                let small = Reversed((l.len, r.len, l.idx, r.idx));
                (sites(l, r), l.flank + r.flank, small)
            })?;
        let spanning = hits
            .iter()
            .filter(|h| h.spans())
            .map(SiteHit::n_sites)
            .max();
        if spanning.is_some_and(|n| n >= sites(l, r)) {
            return None;
        }
        let rev = self.is_reverse(l.idx, strand)
            || (genes[l.idx].strand == SpliceStrand::Unknown && self.is_reverse(r.idx, strand));
        let (up, down) = [(l, r), (r, l)][usize::from(rev)];
        Some((
            u32::try_from(up.idx).ok()?,
            u32::try_from(down.idx).ok(),
            SpliceConsequence::ConjoinedReadThrough,
        ))
    }
}

const fn consequence_in_gene(h: &SiteHit, rev: bool) -> SpliceConsequence {
    if h.annotated {
        return SpliceConsequence::Annotated;
    }
    match (h.has.0, h.has.1, rev) {
        (true, true, _) => SpliceConsequence::ExonSkip,
        (true, false, false) | (false, true, true) => SpliceConsequence::NovelAcceptor,
        (false, true, false) | (true, false, true) => SpliceConsequence::NovelDonor,
        (false, false, _) => SpliceConsequence::DeepIntronic,
    }
}

/// Call `FRASER 2.0` hierarchical gene-level splicing outliers (`padjustGene`) across a [`ReducedSpliceTensor`] cohort.
#[must_use]
pub fn call_fraser2_gene_outliers(
    cohort: &[ReducedSpliceTensor],
    index: &GeneQuantIndex,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2GeneOutlier> {
    let tested = evaluate_cohort_tested_junctions(cohort, cfg);
    aggregate_tested_junctions_to_genes(&tested, index, cfg)
}

/// Call `FRASER 2.0` hierarchical gene-level splicing outliers directly from [`Fraser2JaccardRow`] tables.
#[must_use]
pub fn call_fraser2_gene_outliers_from_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    index: &GeneQuantIndex,
    cfg: &Fraser2Config,
) -> Vec<Fraser2GeneOutlier> {
    let tested = evaluate_cohort_rows_tested_junctions(cohort_rows, cfg);
    aggregate_tested_junctions_to_genes(&tested, index, cfg)
}

type GeneLeadGroup = (SpliceConsequence, Fraser2CohortOutlier, usize);

/// Canonical `(gene_id, gene_name, partner_gene_id)`: `UP::DOWN` for cross-gene read-throughs.
fn gene_labels(
    index: &GeneQuantIndex,
    g_idx: u32,
    partner_idx: Option<u32>,
) -> (String, String, Option<String>) {
    let g = &index.genes[g_idx as usize];
    let Some(p_idx) = partner_idx else {
        return (g.gene_id.clone(), g.gene_name.clone(), None);
    };
    let p = &index.genes[p_idx as usize];
    (
        format!("{}::{}", g.gene_id, p.gene_id),
        format!("{}::{}", g.gene_name, p.gene_name),
        Some(p.gene_id.clone()),
    )
}

/// Streaming per-sample gene-level aggregator with a shared `FxHashMap` junction-to-gene cache.
#[derive(Debug)]
pub struct GeneAggregator<'a> {
    annotator: JunctionAnnotator<'a>,
    cache: FxHashMap<PackedJunctionKey, Option<GeneHit>>,
    matched_junctions: usize,
}

impl<'a> GeneAggregator<'a> {
    /// Build a cached annotator/aggregator over `index` (reused across every sample in a cohort).
    #[must_use]
    pub fn new(index: &'a GeneQuantIndex) -> Self {
        Self {
            annotator: JunctionAnnotator::new(index),
            cache: FxHashMap::default(),
            matched_junctions: 0,
        }
    }

    /// Total tested `(sample, junction)` observations that mapped to at least one GTF gene.
    #[must_use]
    pub const fn matched_junctions(&self) -> usize {
        self.matched_junctions
    }

    fn classify_cached(&mut self, key: PackedJunctionKey) -> Option<GeneHit> {
        *self.cache.entry(key).or_insert_with(|| {
            self.annotator.classify(
                key.chrom_id(),
                (key.donor_pos(), key.acceptor_pos()),
                key.strand(),
            )
        })
    }

    /// Aggregate one sample's tested junction cells into gene-level `p_gene_holm` and `padjust_gene`.
    /// Returns every tested gene of `sample_idx`, sorted deterministically by `(padjust_gene, p_gene_holm, lead.p_value, gene_id)`.
    #[must_use]
    pub fn aggregate_sample(
        &mut self,
        sample_idx: usize,
        cells: &[Fraser2CohortOutlier],
        min_delta: f64,
        fdr: FdrMethod,
    ) -> Vec<Fraser2GeneOutlier> {
        let mut by_gene: BTreeMap<(u32, Option<u32>), GeneLeadGroup> = BTreeMap::new();
        for &call in cells {
            let Some((g_idx, partner_idx, consequence)) = self.classify_cached(call.row.key) else {
                continue;
            };
            self.matched_junctions += 1;
            let entry = by_gene
                .entry((g_idx, partner_idx))
                .or_insert((consequence, call, 0));
            entry.2 += 1;
            if is_better_lead(&call, &entry.1, min_delta) {
                (entry.0, entry.1) = (consequence, call);
            }
        }
        let mut genes: Vec<Fraser2GeneOutlier> = by_gene
            .into_iter()
            .map(
                |((g_idx, partner_idx), (consequence, lead_junction, k_junc))| {
                    let (gene_id, gene_name, partner_gene_id) =
                        gene_labels(self.annotator.index, g_idx, partner_idx);
                    Fraser2GeneOutlier {
                        sample_idx,
                        gene_id,
                        gene_name,
                        partner_gene_id,
                        p_gene_holm: gene_holm_min_p(lead_junction.p_value, k_junc),
                        lead_junction,
                        consequence,
                        num_tested_junctions: k_junc,
                        padjust_gene: 1.0,
                    }
                },
            )
            .collect();
        let p_vals: Vec<f64> = genes.iter().map(|g| g.p_gene_holm).collect();
        let adj = match fdr {
            FdrMethod::Bh => benjamini_hochberg_fdr(&p_vals),
            FdrMethod::By => benjamini_yekutieli_fdr(&p_vals),
        };
        for (g, q) in genes.iter_mut().zip(adj) {
            g.padjust_gene = q;
        }
        genes.sort_by(|a, b| {
            a.padjust_gene
                .total_cmp(&b.padjust_gene)
                .then_with(|| a.p_gene_holm.total_cmp(&b.p_gene_holm))
                .then_with(|| a.lead_junction.p_value.total_cmp(&b.lead_junction.p_value))
                .then_with(|| a.gene_id.cmp(&b.gene_id))
        });
        genes
    }
}

fn aggregate_tested_junctions_to_genes(
    tested: &[Fraser2CohortOutlier],
    index: &GeneQuantIndex,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2GeneOutlier> {
    let mut by_sample: BTreeMap<usize, Vec<Fraser2CohortOutlier>> = BTreeMap::new();
    for &call in tested {
        by_sample.entry(call.sample_idx).or_default().push(call);
    }
    let mut agg = GeneAggregator::new(index);
    let mut out = Vec::new();
    for (sample_idx, cells) in by_sample {
        let genes = agg.aggregate_sample(sample_idx, &cells, cfg.min_delta_jaccard, FdrMethod::By);
        out.extend(genes.into_iter().filter(|g| {
            g.padjust_gene <= cfg.max_fdr
                && g.lead_junction.delta_jaccard.abs() >= cfg.min_delta_jaccard
        }));
    }
    out.sort_by(|a, b| {
        a.padjust_gene
            .total_cmp(&b.padjust_gene)
            .then_with(|| a.lead_junction.p_value.total_cmp(&b.lead_junction.p_value))
            .then_with(|| (a.sample_idx, &a.gene_id).cmp(&(b.sample_idx, &b.gene_id)))
    });
    out
}

/// Lead = effect-size-passing junction first (else the gene is dropped by the `min_delta` filter
/// although it has a passing outlier), then smallest `p`; `k_junc` still counts every junction.
#[inline]
fn is_better_lead(cand: &Fraser2CohortOutlier, cur: &Fraser2CohortOutlier, min_delta: f64) -> bool {
    let weak = |c: &Fraser2CohortOutlier| c.delta_jaccard.abs() < min_delta;
    weak(cand)
        .cmp(&weak(cur))
        .then_with(|| cand.p_value.total_cmp(&cur.p_value))
        .then_with(|| cur.delta_jaccard.abs().total_cmp(&cand.delta_jaccard.abs()))
        .then_with(|| cand.row.key.cmp(&cur.row.key))
        .is_lt()
}

#[cfg(test)]
mod tests;
