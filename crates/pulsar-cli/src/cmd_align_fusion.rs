//! Opt-in long-read fusion output for `pulsar align --long --out-fusions <tsv>` (#364): a sorted
//! breakpoint-pair TSV plus, in the SAM, reciprocal `SA:Z` tags and one supplementary (`0x800`) record.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io;
use std::path::Path;

use pulsar_core::config::FusionParams;
use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::SpliceStrand;
use pulsar_eval::fusion_annot::FusionAnnot;
use pulsar_eval::sr_fusion::{DiscordantPair, MatePlace, SrFusionEvidence};
use pulsar_io::partial_file::write_output;

/// `--out-fusions` columns; breakpoints are 0-based (`a` = 5' partner, `b` = 3' partner), the
/// lower median over the row's reads; `read_ids` are in input order; `gene_a`/`gene_b` are the
/// GTF genes at the breakpoints (comma-joined, `.` for none); `split_reads` is the count of
/// distinct split-read fragments and `discordant_pairs` is the count of distinct discordant-only
/// fragments (`split_reads + discordant_pairs == n_reads`).
pub(crate) const FUSION_TSV_HEADER: &str = "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\tsplit_reads\tdiscordant_pairs\n";

const fn strand_char(s: SpliceStrand) -> char {
    match s {
        SpliceStrand::Forward => '+',
        SpliceStrand::Reverse => '-',
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
    }
}

/// Breakpoints within this many bp on both sides (same contigs and strands) are one fusion call.
pub(crate) const FUSION_BP_TOL: u32 = 10;

/// One `--out-fusions` row: lower-median breakpoints of a cluster and its supporting reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FusionRow {
    pub(crate) chrom_a: u8,
    pub(crate) bp_a: u32,
    pub(crate) strand_a: char,
    pub(crate) chrom_b: u8,
    pub(crate) bp_b: u32,
    pub(crate) strand_b: char,
    pub(crate) reads: Vec<usize>,
    /// Distinct read indices with split-read evidence (subset of `reads`, sorted and deduplicated).
    pub(crate) split_reads: Vec<usize>,
    /// Indices of the clustered [`FusionCandidate`]s (empty for rows not built from candidates).
    pub(crate) cands: Vec<usize>,
}

impl FusionRow {
    /// Distinct split-read fragments supporting this fusion.
    pub(crate) const fn split_read_count(&self) -> usize {
        self.split_reads.len()
    }

    /// Distinct discordant-only fragments (not already counted in `split_reads`).
    pub(crate) const fn discordant_pair_count(&self) -> usize {
        self.reads.len().saturating_sub(self.split_reads.len())
    }
}

/// Single-linkage clusters of candidates (same contigs/strands, both breakpoints within `tol`),
/// keeping those with `>= min_reads` reads; sorted by `(chrom_a, bp_a, strand_a, chrom_b, bp_b)`.
pub(crate) fn cluster_fusions(
    fusions: &[FusionCandidate],
    tol: u32,
    min_reads: usize,
) -> Vec<FusionRow> {
    let mut by_pair: BTreeMap<_, Vec<(u32, u32, usize)>> = BTreeMap::new();
    for (k, f) in fusions.iter().enumerate() {
        let (sa, sb) = (strand_char(f.strand_a), strand_char(f.strand_b));
        let bp = (f.breakpoint_a_0b, f.breakpoint_b_0b, k);
        by_pair
            .entry((f.chrom_a, sa, f.chrom_b, sb))
            .or_default()
            .push(bp);
    }
    let mut rows = Vec::new();
    for ((chrom_a, strand_a, chrom_b, strand_b), mut c) in by_pair {
        c.sort_unstable();
        // Identical breakpoint pairs always link: one point each keeps hotspots near-linear.
        let mut points: Vec<(u32, u32, usize)> = Vec::new();
        let mut cands: Vec<Vec<usize>> = Vec::new();
        for &(a, b, k) in &c {
            if points.last().is_none_or(|p| (p.0, p.1) != (a, b)) {
                points.push((a, b, cands.len()));
                cands.push(Vec::new());
            }
            if let Some(v) = cands.last_mut() {
                v.push(k);
            }
        }
        for members in single_linkage(&points, tol) {
            let cands: Vec<usize> = members
                .iter()
                .flat_map(|&p| cands[p].iter().copied())
                .collect();
            if cands.len() < min_reads {
                continue;
            }
            let med = |mut v: Vec<u32>| {
                v.sort_unstable();
                v[(v.len() - 1) >> 1]
            };
            let bp_a = med(cands.iter().map(|&k| fusions[k].breakpoint_a_0b).collect());
            let bp_b = med(cands.iter().map(|&k| fusions[k].breakpoint_b_0b).collect());
            let mut reads: Vec<usize> = cands.iter().map(|&k| fusions[k].read_idx).collect();
            reads.sort_unstable();
            reads.dedup();
            let split_reads = reads.clone();
            rows.push(FusionRow {
                chrom_a,
                bp_a,
                strand_a,
                chrom_b,
                bp_b,
                strand_b,
                reads,
                split_reads,
                cands,
            });
        }
    }
    rows.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    rows
}

/// Index groups of `c` (sorted by `.0`) linked when both coordinates differ by `<= tol`.
fn single_linkage(c: &[(u32, u32, usize)], tol: u32) -> Vec<Vec<usize>> {
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..c.len()).collect();
    for i in 0..c.len() {
        for j in i + 1..c.len() {
            if c[j].0 - c[i].0 > tol {
                break;
            }
            if c[j].1.abs_diff(c[i].1) <= tol {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a.max(b)] = a.min(b);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..c.len() {
        groups.entry(root(&mut parent, i)).or_default().push(i);
    }
    groups.into_values().collect()
}

/// Rows of one junction seen from both strands become one: the reverse complement swaps `a`/`b`
/// (short reads, flipped strands) or, for long reads oriented to their primary, keeps the
/// coordinates and flips both strand columns (unstranded cDNA). Rows match on unordered
/// breakpoints within `tol` and the same relative orientation (`strand_a == strand_b`); the row
/// with the most reads gives the merged row's breakpoints and strands.
pub(crate) fn merge_reciprocal(rows: &[FusionRow], tol: u32) -> Vec<FusionRow> {
    let mut by_key: BTreeMap<_, Vec<(u32, u32, usize)>> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        let (mut lo, mut hi) = ((r.chrom_a, r.bp_a), (r.chrom_b, r.bp_b));
        if hi < lo {
            (lo, hi) = (hi, lo);
        }
        let key = (lo.0, hi.0, r.strand_a == r.strand_b);
        by_key.entry(key).or_default().push((lo.1, hi.1, i));
    }
    let mut out = Vec::with_capacity(rows.len());
    for mut c in by_key.into_values() {
        c.sort_unstable();
        for members in single_linkage(&c, tol) {
            let idx = members.iter().map(|&k| c[k].2);
            let Some(best) = idx
                .clone()
                .max_by_key(|&i| (rows[i].reads.len(), Reverse(i)))
            else {
                continue;
            };
            let idx2 = idx.clone();
            let idx3 = idx.clone();
            let mut reads: Vec<usize> = idx.flat_map(|i| rows[i].reads.iter().copied()).collect();
            reads.sort_unstable();
            reads.dedup();
            let mut split_reads: Vec<usize> = idx2
                .flat_map(|i| rows[i].split_reads.iter().copied())
                .collect();
            split_reads.sort_unstable();
            split_reads.dedup();
            let mut cands: Vec<usize> = idx3.flat_map(|i| rows[i].cands.iter().copied()).collect();
            cands.sort_unstable();
            out.push(FusionRow {
                reads,
                split_reads,
                cands,
                ..rows[best].clone()
            });
        }
    }
    out.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    out
}

/// A breakpoint this close to an annotated splice site counts as at an exon boundary (fusion
/// transcripts join exons; long-read breakpoints shift a few bp in repeats/microhomology).
const SPLICE_SITE_TOL: u32 = 10;
/// Same contig and strand closer than this is a read-through/long-intron candidate (#364).
const READ_THROUGH_BP: u32 = 1_000_000;
/// A gene in this many calls (of `>= 2` reads) is a promiscuous artefact hub (chimeric library
/// molecules, repeats) ...
const HUB_CALLS: usize = 3;
/// ... whose calls need this many reads.
const HUB_MIN_READS: usize = 5;

/// Filters of a call (#364): no mitochondrial partner and, with GTF genes, both breakpoints in
/// genes, no gene shared by the two sides, at least one breakpoint at a splice site, a same-strand
/// pair within [`READ_THROUGH_BP`] only with both at splice sites, and [`HUB_MIN_READS`] reads
/// when a side's gene is one of the `hubs`.
fn keep_fusion(r: &FusionRow, annot: &FusionAnnot, contigs: &[&str], hubs: &[usize]) -> bool {
    let mito = |c: u8| {
        let n = contigs.get(usize::from(c)).copied().unwrap_or("");
        matches!(n.strip_prefix("chr").unwrap_or(n), "M" | "MT")
    };
    if mito(r.chrom_a) || mito(r.chrom_b) {
        return false;
    }
    if annot.is_empty() {
        return true;
    }
    let (ga, gb) = (
        annot.genes_at(r.chrom_a, r.bp_a),
        annot.genes_at(r.chrom_b, r.bp_b),
    );
    if ga.is_empty() || gb.is_empty() || ga.iter().any(|g| gb.contains(g)) {
        return false;
    }
    if r.reads.len() < HUB_MIN_READS && ga.iter().chain(&gb).any(|g| hubs.binary_search(g).is_ok())
    {
        return false;
    }
    let at_site = |c: u8, p: u32| annot.splice_site_dist(c, p) <= SPLICE_SITE_TOL;
    let (sa, sb) = (at_site(r.chrom_a, r.bp_a), at_site(r.chrom_b, r.bp_b));
    let read_through = r.chrom_a == r.chrom_b
        && r.strand_a == r.strand_b
        && r.bp_a.abs_diff(r.bp_b) < READ_THROUGH_BP;
    (sa || sb) && (!read_through || (sa && sb))
}

/// Sorted genes in [`HUB_CALLS`] or more of the `rows` with `>= 2` reads.
fn hub_genes(rows: &[FusionRow], annot: &FusionAnnot) -> Vec<usize> {
    let mut calls: BTreeMap<usize, usize> = BTreeMap::new();
    for r in rows.iter().filter(|r| r.reads.len() >= 2) {
        let mut g = annot.genes_at(r.chrom_a, r.bp_a);
        g.extend(annot.genes_at(r.chrom_b, r.bp_b));
        g.sort_unstable();
        g.dedup();
        for g in g {
            *calls.entry(g).or_default() += 1;
        }
    }
    (calls.into_iter())
        .filter_map(|(g, n)| (n >= HUB_CALLS).then_some(g))
        .collect()
}

/// Reverse-complement a row read from the antisense strand (unstranded cDNA), so that `a` is the 5'
/// partner of the fused genes.
fn orient_to_genes(r: &mut FusionRow, annot: &FusionAnnot) {
    let st = |c: char| [SpliceStrand::Forward, SpliceStrand::Reverse][usize::from(c == '-')];
    let flip = |c: char| if c == '-' { '+' } else { '-' };
    let on = |sa: char, sb: char| {
        annot.has_gene_on(r.chrom_a, r.bp_a, st(sa)) && annot.has_gene_on(r.chrom_b, r.bp_b, st(sb))
    };
    let (sa, sb) = (r.strand_a, r.strand_b);
    if !on(sa, sb) && on(flip(sa), flip(sb)) {
        (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b) =
            (r.chrom_b, r.bp_b, flip(sb), r.chrom_a, r.bp_a, flip(sa));
    }
}

/// `rows` after [`merge_reciprocal`] and [`keep_fusion`], keeping those with `>= min_reads` reads.
#[cfg(test)]
pub(crate) fn finalize_rows(
    rows: &[FusionRow],
    annot: &FusionAnnot,
    contigs: &[&str],
    min_reads: usize,
) -> Vec<FusionRow> {
    finalize_rows_with_tol(rows, annot, contigs, min_reads, FUSION_BP_TOL)
}

/// `rows` after [`merge_reciprocal`] (with `tol`), [`keep_fusion`] and [`orient_to_genes`], keeping
/// `>= min_reads`.
pub(crate) fn finalize_rows_with_tol(
    rows: &[FusionRow],
    annot: &FusionAnnot,
    contigs: &[&str],
    min_reads: usize,
    tol: u32,
) -> Vec<FusionRow> {
    let mut rows = merge_reciprocal(rows, tol);
    let hubs = hub_genes(&rows, annot);
    rows.retain(|r| r.reads.len() >= min_reads && keep_fusion(r, annot, contigs, &hubs));
    for r in &mut rows {
        orient_to_genes(r, annot);
    }
    rows.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    rows
}

/// The TSV for `rows`; `ids` maps read index to read name (comma-joined in index order).
pub(crate) fn format_fusion_tsv(
    rows: &[FusionRow],
    contigs: &[&str],
    ids: &BTreeMap<usize, String>,
    annot: &FusionAnnot,
) -> String {
    let name = |c: u8| contigs.get(usize::from(c)).copied().unwrap_or("*");
    let genes = |c: u8, p: u32| {
        let g: Vec<&str> = (annot.genes_at(c, p).into_iter())
            .map(|g| annot.name(g))
            .collect();
        if g.is_empty() {
            ".".to_owned()
        } else {
            g.join(",")
        }
    };
    let mut out = FUSION_TSV_HEADER.to_owned();
    for r in rows {
        let (na, nb, n) = (name(r.chrom_a), name(r.chrom_b), r.reads.len());
        let (n_split, n_disc) = (r.split_read_count(), r.discordant_pair_count());
        let names: Vec<&str> = r
            .reads
            .iter()
            .map(|i| ids.get(i).map_or("*", String::as_str))
            .collect();
        let (pa, sa, pb, sb, names) = (r.bp_a, r.strand_a, r.bp_b, r.strand_b, names.join(","));
        let (ga, gb) = (genes(r.chrom_a, pa), genes(r.chrom_b, pb));
        let _ = writeln!(
            out,
            "{na}\t{pa}\t{sa}\t{nb}\t{pb}\t{sb}\t{n}\t{names}\t{ga}\t{gb}\t{n_split}\t{n_disc}"
        );
    }
    out
}

/// A discordant mate may lie this far from its breakpoint (introns between it and the junction).
const DISC_WINDOW: u32 = 100_000;

/// Distance `|bp_a - mate_a| + |bp_b - mate_b|` (breakpoint-facing mate ends) when one mate lies
/// on the 5' side of `a` and the other on the 3' side of `b`, each within [`DISC_WINDOW`] and
/// oriented as a fragment of the fused transcript (`a` mate has `is_rc == minus_a`, `b` mate
/// `is_rc == !minus_b`).
fn support_dist(row: &FusionRow, [x, y]: [MatePlace; 2]) -> Option<u32> {
    let side = |(c, s, e, rc): MatePlace, (chrom, bp, minus): (u8, u32, bool), five: bool| {
        let left = five != minus; // the mate lies before `bp` on the genome
        let near = if left {
            e <= bp.saturating_add(FUSION_BP_TOL) && s.saturating_add(DISC_WINDOW) >= bp
        } else {
            s.saturating_add(FUSION_BP_TOL) >= bp && e <= bp.saturating_add(DISC_WINDOW)
        };
        (c == chrom && rc == (minus == five) && near).then(|| bp.abs_diff(if left { e } else { s }))
    };
    let a = (row.chrom_a, row.bp_a, row.strand_a == '-');
    let b = (row.chrom_b, row.bp_b, row.strand_b == '-');
    let pair = |m1, m2| {
        side(m1, a, true)
            .zip(side(m2, b, false))
            .map(|(u, v)| u.saturating_add(v))
    };
    match (pair(x, y), pair(y, x)) {
        (Some(d1), Some(d2)) => Some(d1.min(d2)),
        (d1, d2) => d1.or(d2),
    }
}

/// Ranking key for choosing the single best supporting row for a discordant pair: highest initial
/// split-read count, smallest breakpoint distance, then canonical coordinates.
type DiscRank = (Reverse<usize>, u32, u8, u32, u8, u32, char, char);

fn disc_rank(r: &FusionRow, dist: u32) -> DiscRank {
    (
        Reverse(r.reads.len()),
        dist,
        r.chrom_a,
        r.bp_a,
        r.chrom_b,
        r.bp_b,
        r.strand_a,
        r.strand_b,
    )
}

/// `(contig of this mate, contig of the other) -> (this mate's start, discordant index)`, sorted.
fn index_discordant(discordant: &[DiscordantPair]) -> BTreeMap<(u8, u8), Vec<(u32, usize)>> {
    let mut by_mate: BTreeMap<(u8, u8), Vec<(u32, usize)>> = BTreeMap::new();
    for (k, d) in discordant.iter().enumerate() {
        let [x, y] = d.mates;
        by_mate.entry((x.0, y.0)).or_default().push((x.1, k));
        by_mate.entry((y.0, x.0)).or_default().push((y.1, k));
    }
    for v in by_mate.values_mut() {
        v.sort_unstable();
    }
    by_mate
}

/// Assigns each discordant pair to the single best row that [`support_dist`] matches (highest
/// initial split-read count, tie-broken deterministically by smallest breakpoint distance and
/// canonical coordinates). A supporting `a` mate starts within [`DISC_WINDOW`] of `bp_a`, so only
/// those mates (sorted by start) are tested.
fn add_discordant(rows: &mut [FusionRow], discordant: &[DiscordantPair]) {
    for r in rows.iter_mut() {
        r.reads.sort_unstable();
        r.reads.dedup();
        r.split_reads.sort_unstable();
        r.split_reads.dedup();
    }
    let by_mate = index_discordant(discordant);
    let mut best: Vec<Option<(usize, DiscRank)>> = vec![None; discordant.len()];
    for (row_idx, r) in rows.iter().enumerate() {
        let disc = by_mate
            .get(&(r.chrom_a, r.chrom_b))
            .map_or(&[][..], Vec::as_slice);
        let lo = disc.partition_point(|&(s, _)| s < r.bp_a.saturating_sub(DISC_WINDOW));
        let hi = disc.partition_point(|&(s, _)| s <= r.bp_a.saturating_add(DISC_WINDOW));
        for (k, rank) in disc[lo..hi].iter().filter_map(|&(_, k)| {
            support_dist(r, discordant[k].mates).map(|dist| (k, disc_rank(r, dist)))
        }) {
            if best[k].is_none_or(|(_, prev)| rank < prev) {
                best[k] = Some((row_idx, rank));
            }
        }
    }
    for (d, winner) in discordant.iter().zip(best) {
        if let Some((row_idx, _)) = winner {
            rows[row_idx].reads.push(d.frag_idx);
        }
    }
    for r in rows {
        r.reads.sort_unstable();
        r.reads.dedup(); // both mates split, or split and discordant: one fragment
    }
}

fn best_shadow_target(
    rows: &[FusionRow],
    i: usize,
    annot: &FusionAnnot,
    tol: u32,
) -> Option<usize> {
    let at_site = |c: u8, p: u32| annot.splice_site_dist(c, p) <= SPLICE_SITE_TOL;
    let both_sites = |r: &FusionRow| at_site(r.chrom_a, r.bp_a) && at_site(r.chrom_b, r.bp_b);
    let minor = &rows[i];
    if both_sites(minor) {
        return None;
    }
    let same_gene = |c: u8, p1: u32, p2: u32| {
        let (g1, g2) = (annot.genes_at(c, p1), annot.genes_at(c, p2));
        !g1.is_empty() && g1.iter().any(|g| g2.contains(g))
    };
    rows.iter()
        .enumerate()
        .filter(|&(j, major)| {
            j != i
                && both_sites(major)
                && major.reads.len() >= minor.reads.len()
                && (major.chrom_a, major.strand_a, major.chrom_b, major.strand_b)
                    == (minor.chrom_a, minor.strand_a, minor.chrom_b, minor.strand_b)
        })
        .filter_map(|(j, major)| {
            let (da, db) = (
                major.bp_a.abs_diff(minor.bp_a),
                major.bp_b.abs_diff(minor.bp_b),
            );
            let shadow_b = da <= tol
                && db > tol
                && !at_site(minor.chrom_b, minor.bp_b)
                && same_gene(minor.chrom_b, minor.bp_b, major.bp_b);
            let shadow_a = db <= tol
                && da > tol
                && !at_site(minor.chrom_a, minor.bp_a)
                && same_gene(minor.chrom_a, minor.bp_a, major.bp_a);
            (shadow_a || shadow_b).then_some((
                (
                    Reverse(major.reads.len()),
                    da.max(db),
                    major.bp_a,
                    major.bp_b,
                    j,
                ),
                j,
            ))
        })
        .min_by_key(|&(rank, _)| rank)
        .map(|(_, j)| j)
}

/// Absorb short-read shadow rows whose shifted breakpoint is NOT at an annotated splice site into a
/// canonical splice-site-anchored major row in the same gene pair (`#407`). Distinct canonical
/// exon-exon isoforms (e.g. `BCR-ABL1` `e13a2`/`e14a2` 75 bp apart) both sit at annotated splice
/// sites and are never merged.
#[cfg(test)]
pub(crate) fn merge_sr_shadows(rows: Vec<FusionRow>, annot: &FusionAnnot) -> Vec<FusionRow> {
    merge_sr_shadows_with_tol(rows, annot, FUSION_BP_TOL)
}

fn merge_sr_shadows_with_tol(
    mut rows: Vec<FusionRow>,
    annot: &FusionAnnot,
    tol: u32,
) -> Vec<FusionRow> {
    if annot.is_empty() || rows.len() < 2 {
        return rows;
    }
    let target: Vec<Option<usize>> = (0..rows.len())
        .map(|i| best_shadow_target(&rows, i, annot, tol))
        .collect();
    for (i, dst) in target.iter().enumerate() {
        if let Some(j) = *dst {
            let (reads, split_reads, cands) = (
                rows[i].reads.clone(),
                rows[i].split_reads.clone(),
                rows[i].cands.clone(),
            );
            rows[j].reads.extend(reads);
            rows[j].split_reads.extend(split_reads);
            rows[j].cands.extend(cands);
        }
    }
    let mut out: Vec<FusionRow> = rows
        .into_iter()
        .enumerate()
        .filter_map(|(i, mut r)| {
            if target[i].is_some() {
                return None;
            }
            r.reads.sort_unstable();
            r.reads.dedup();
            r.split_reads.sort_unstable();
            r.split_reads.dedup();
            r.cands.sort_unstable();
            Some(r)
        })
        .collect();
    out.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    out
}

/// Short-read `--out-fusions` TSV: split-read rows (any count) plus the consistent discordant pairs,
/// counted per fragment, keeping rows with `>= params.min_reads` fragments.
pub(crate) fn write_sr_fusions(
    path: &Path,
    ev: &SrFusionEvidence,
    params: &FusionParams,
) -> io::Result<()> {
    // shortcut: fusion.max_stray_anchor configures CLI breakpoint/shadow tolerance;
    // pulsar-eval/src/sr_fusion.rs::MAX_STRAY_ANCHOR stays 10 until plumbed through pulsar-eval.
    let tol = params.max_stray_anchor;
    let mut rows = cluster_fusions(&ev.splits, tol, 1);
    add_discordant(&mut rows, &ev.discordant);
    let names: Vec<&str> = ev.contigs.iter().map(String::as_str).collect();
    let mut rows = merge_reciprocal(&rows, tol);
    if params.merge_shadows {
        rows = merge_sr_shadows_with_tol(rows, &ev.annot, tol);
    }
    let rows = finalize_rows_with_tol(&rows, &ev.annot, &names, params.min_reads, tol);
    write_output(path, format_fusion_tsv(&rows, &names, &ev.ids, &ev.annot))
}

/// The `fusions` of reported `rows` (so a read's `SA:Z` never describes a filtered candidate).
pub(crate) fn reported_candidates(
    fusions: Vec<FusionCandidate>,
    rows: &[FusionRow],
) -> Vec<FusionCandidate> {
    let keep: BTreeSet<usize> = rows.iter().flat_map(|r| r.cands.iter().copied()).collect();
    (fusions.into_iter().enumerate())
        .filter_map(|(k, f)| keep.contains(&k).then_some(f))
        .collect()
}

/// Per-read `SA:Z` tag by read index; empty when there are no fusion calls.
pub(crate) fn sa_tags_by_read(fusions: &[FusionCandidate]) -> BTreeMap<usize, &str> {
    (fusions.iter())
        .map(|f| (f.read_idx, f.sa_tag.as_str()))
        .collect()
}

/// Supplementary record described by the primary's `sa_tag`, with the reciprocal `SA:Z` back to the
/// primary line. ponytail: `SEQ`/`QUAL` are `*`.
pub(crate) fn format_supplementary(primary_line: &str, sa_tag: &str) -> Option<String> {
    let f: Vec<&str> = primary_line.split('\t').collect();
    let (qname, rname, pos, mapq, cigar) = (f.first()?, f.get(2)?, f.get(3)?, f.get(4)?, f.get(5)?);
    let flag = f.get(1)?.parse::<u16>().ok()?;
    let nm = f
        .iter()
        .find_map(|t| t.strip_prefix("NM:i:"))
        .unwrap_or("0");
    let sa = sa_tag.strip_prefix("SA:Z:")?.trim_end_matches(';');
    let s: Vec<&str> = sa.split(',').collect();
    let &[chr_b, pos_b, strand_b, cig_b, mq_b, nm_b] = s.as_slice() else {
        return None;
    };
    let p_strand = ['+', '-'][usize::from(flag & 0x10 != 0)];
    let s_flag = 0x800 | [0, 0x10][usize::from(strand_b == "-")];
    Some(format!(
        "{qname}\t{s_flag}\t{chr_b}\t{pos_b}\t{mq_b}\t{cig_b}\t*\t0\t0\t*\t*\tNM:i:{nm_b}\tSA:Z:{rname},{pos},{p_strand},{cigar},{mapq},{nm};"
    ))
}

#[cfg(test)]
#[path = "cmd_align_fusion_tests.rs"]
mod tests;
