//! Which allele does each read over a candidate homozygous site show?
//!
//! ALT reads and clean REF reads alone cannot tell a homozygote from a heterozygote whose other
//! haplotype is neither (a second ALT base, a longer indel, neighbouring variants, a deletion or
//! insertion that the aligner clips). Here every read over the site is compared, by edit distance
//! over a short window, with each candidate allele. Reads that show none of them are read errors
//! or a second haplotype: errors scatter, a haplotype repeats itself. So only a recurring other
//! sequence, length, intron without a splice motif, or clip counts as a second haplotype
//! ([`crate::phasing_rivals`]).

use std::cmp::Ordering;

use rayon::prelude::*;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::phasing_indel::IndelKey;
use crate::phasing_indel_cigar::MIN_FLANK_M;
use crate::phasing_rivals::{MAX_CLIP_REACH, RivalCounts, Rivals, SlipPhaseReads, bypass};
use crate::seq_flat::ReadSeqs;

/// Alleles compared at one site: ALT, REF, and for SNVs the two other bases.
const MAX_ALLELES: usize = 4;
/// Reference bases compared on each side of an SNV, the flank of its 9-mer probe.
const SNV_FLANK: usize = 4;
/// Further reference bases on each side of a site that decide which allele a read with an indel
/// there shows ([`AlleleSite::allele_beside_indel`]).
const WIDE_FLANK: usize = 12;
/// Length difference from which an indel is no usual read error.
pub(crate) const MIN_LENGTH_DIFF: usize = 3;

/// A site and the sequence of `[lo, hi)` under each allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AlleleSite {
    /// Reference position a read's exon must contain to count as coverage.
    pub(crate) pos: u32,
    pub(crate) lo: u32,
    pub(crate) hi: u32,
    /// ALT first, then REF, then the other bases of an SNV.
    pub(crate) haps: Vec<Vec<u8>>,
    /// [`edit_cost`] up to which a read may still show an allele.
    max_cost: usize,
    /// ALT and REF with [`WIDE_FLANK`] more reference bases on each side.
    wide: [Vec<u8>; 2],
}

impl AlleleSite {
    /// The four bases of an SNV: ALT, REF, then the others in alphabetical order.
    pub(crate) fn snv(ref_seq: &[u8], pos: u32, (ref_b, alt_b): (u8, u8)) -> Option<Self> {
        let g = pos as usize;
        let (lo, hi) = (g.checked_sub(SNV_FLANK)?, g + 1 + SNV_FLANK);
        let window = ref_seq.get(lo..hi)?;
        let bases = [alt_b, ref_b].into_iter().chain(third_bases(ref_b, alt_b));
        let with_base = |b: u8| {
            let mut hap = window.to_vec();
            hap[SNV_FLANK] = b;
            hap
        };
        let haps: Vec<Vec<u8>> = bases.map(with_base).collect();
        Some(Self {
            pos,
            lo: u32::try_from(lo).ok()?,
            hi: u32::try_from(hi).ok()?,
            max_cost: EDIT * (hi - lo),
            wide: widen(ref_seq, (lo, hi), &haps),
            haps,
        })
    }

    /// An indel with all its equivalent placements to the right and [`MIN_FLANK_M`] bases on each
    /// side. ALT reads may differ by `max_mm` edits per [`MIN_FLANK_M`] bases, as in their flanks.
    pub(crate) fn indel(ref_seq: &[u8], key: &IndelKey, max_mm: usize) -> Option<Self> {
        let after = key.pos_0b as usize + 1;
        let (del, ins) = (key.ref_allele.get(1..)?, key.alt_allele.get(1..)?);
        let core = if del.is_empty() { ins } else { del };
        let shift = ref_seq
            .get(after + del.len()..)?
            .iter()
            .zip(core.iter().cycle())
            .take_while(|(r, c)| r.eq_ignore_ascii_case(c))
            .count();
        let lo = after.checked_sub(MIN_FLANK_M)?;
        let hi = (after + del.len() + shift + MIN_FLANK_M).min(ref_seq.len());
        let alt = [&ref_seq[lo..after], ins, &ref_seq[after + del.len()..hi]].concat();
        let max_edits = (max_mm * alt.len()).div_euclid(MIN_FLANK_M);
        let haps = vec![alt, ref_seq[lo..hi].to_vec()];
        Some(Self {
            pos: key.pos_0b,
            lo: u32::try_from(lo).ok()?,
            hi: u32::try_from(hi).ok()?,
            max_cost: EDIT * max_edits,
            wide: widen(ref_seq, (lo, hi), &haps),
            haps,
        })
    }
}

/// The first two alleles with [`WIDE_FLANK`] more bases of the reference around `[lo, hi)`.
fn widen(ref_seq: &[u8], (lo, hi): (usize, usize), haps: &[Vec<u8>]) -> [Vec<u8>; 2] {
    let left = &ref_seq[lo.saturating_sub(WIDE_FLANK)..lo];
    let right = &ref_seq[hi..(hi + WIDE_FLANK).min(ref_seq.len())];
    [0, 1].map(|i| [left, &haps[i], right].concat())
}

fn third_bases(ref_b: u8, alt_b: u8) -> impl Iterator<Item = u8> {
    b"ACGT"
        .iter()
        .copied()
        .filter(move |&b| b != ref_b && b != alt_b)
}

impl AlleleSite {
    pub(crate) const fn window(&self) -> (u32, u32) {
        (self.lo, self.hi)
    }

    /// The ALT base of an SNV.
    pub(crate) fn alt_base(&self) -> Option<u8> {
        let is_snv = self.haps.len() == MAX_ALLELES;
        self.haps[0].get(SNV_FLANK).copied().filter(|_| is_snv)
    }

    /// The allele, ALT or REF, of a read with an indel of its own near the site: the one that
    /// leaves fewer and shorter differences over the wide window. A haplotype with the ALT base
    /// and a deletion next to it differs from ALT by one indel, but from REF by an indel and a
    /// base. `None` when both explain the read equally well, as for a deletion of the site itself.
    fn allele_beside_indel(&self, read: &ReadExon<'_>) -> Option<usize> {
        let flank = u32::try_from(WIDE_FLANK).unwrap_or(0);
        let (from, to) = (self.lo.saturating_sub(flank), self.hi + flank);
        let (lo, hi) = (from.max(read.g.0), to.min(read.g.1));
        let clip = ((lo - from) as usize, (to - hi) as usize);
        let seq = read.bases(lo, hi)?;
        let [alt, reference] = [0, 1].map(|i| {
            let hap = clipped(&self.wide[i], clip);
            edit_cost(seq, hap, SEPARATE_INDEL)
        });
        match alt.cmp(&reference) {
            Ordering::Less => Some(0),
            Ordering::Greater => Some(1),
            Ordering::Equal => None,
        }
    }
}

/// Reads over one site by the allele they show.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct AlleleTally {
    /// Reads whose exon contains the site and that do not end inside its window.
    pub(crate) cover: u32,
    /// Reads nearest to each allele of the site; reads as near to two alleles are in none.
    pub(crate) nearest: [u32; MAX_ALLELES],
    /// What the reads that show no allele of the site show instead.
    rivals: Rivals,
}

impl AlleleTally {
    pub(crate) const fn alt(&self) -> u32 {
        self.nearest[0]
    }

    pub(crate) const fn reference(&self) -> u32 {
        self.nearest[1]
    }

    /// The non-REF bases of an SNV site `(ref_b, alt_b)` with their reads, ALT first.
    pub(crate) fn alt_bases(&self, alt_b: u8, ref_b: u8) -> impl Iterator<Item = (u8, u32)> {
        let [alt, _, third @ ..] = self.nearest;
        std::iter::once((alt_b, alt)).chain(third_bases(ref_b, alt_b).zip(third))
    }

    /// What the reads that show no allele of `site` have in common.
    pub(crate) fn take_rivals(&mut self, site: &AlleleSite) -> RivalCounts {
        std::mem::take(&mut self.rivals).counts(&site.haps[0])
    }

    /// Like [`Self::take_rivals`], also returning `(alt_reads, slip_reads)` for phase confirmation.
    pub(crate) fn take_rivals_with_reads(
        &mut self,
        site: &AlleleSite,
    ) -> (RivalCounts, Option<SlipPhaseReads>) {
        std::mem::take(&mut self.rivals).counts_with_slip_reads(&site.haps[0])
    }

    /// Reads of the best supported other allele.
    pub(crate) fn best_other(&self) -> u32 {
        self.nearest[1..].iter().copied().max().unwrap_or(0)
    }

    fn merge(&mut self, part: Self) {
        self.cover += part.cover;
        let pairs = self.nearest.iter_mut().zip(part.nearest);
        pairs.for_each(|(a, b)| *a += b);
        self.rivals.merge(part.rivals);
    }

    /// Count a read whose exon contains the window of `site`.
    fn add(&mut self, site: &AlleleSite, read: &ReadExon<'_>, read_id: u32) {
        self.cover += 1;
        self.rivals.add_splice_sites(read.introns);
        let (lo, hi) = (site.lo.max(read.g.0), site.hi.min(read.g.1));
        let clip = ((lo - site.lo) as usize, (site.hi - hi) as usize);
        let Some(seq) = read.bases(lo, hi) else {
            return;
        };
        let alt = clipped(&site.haps[0], clip);
        if seq.eq_ignore_ascii_case(alt) {
            self.nearest[0] += 1;
            self.rivals.add_exact_alt();
            if site.alt_base().is_some() {
                self.rivals.add_alt_read(read_id);
            }
            return;
        }
        let cost = |hap: &Vec<u8>| edit_cost(seq, clipped(hap, clip), EDIT);
        let d: Vec<usize> = site.haps.iter().map(cost).collect();
        let best = d.iter().copied().min().unwrap_or(usize::MAX);
        let mut at_best = (0..d.len()).filter(|&i| d[i] == best);
        let nearest = at_best.next().filter(|_| at_best.next().is_none());
        // Many edits at the length of the allele are variants beside it, not a longer indel.
        let is_long = |i: &usize| {
            let len = clipped(&site.haps[*i], clip).len();
            best > site.max_cost && seq.len().abs_diff(len) >= MIN_LENGTH_DIFF
        };
        let mut shown = nearest.filter(|i| !is_long(i));
        // Between two deletions or insertions the nearer one says nothing.
        if site.alt_base().is_some() && shown != Some(0) && seq.len() != alt.len() {
            shown = site.allele_beside_indel(read).or(shown);
        }
        if let Some(i) = shown {
            self.nearest[i] += 1;
        }
        // Near an indel, a length that no allele has is a read error or a third allele, even if ALT
        // is the nearest one.
        let has_length = |hap: &Vec<u8>| clipped(hap, clip).len() == seq.len();
        let is_third = site.alt_base().is_none() && !site.haps.iter().any(has_length);
        if shown != Some(0) || is_third {
            self.rivals
                .add_window_read(seq, alt.len(), shown == Some(0), read_id);
        } else {
            self.rivals.add_alt(seq);
            if site.alt_base().is_some() {
                self.rivals.add_alt_read(read_id);
            }
        }
    }
}

/// `hap` without the bases beyond the read's exon, left and right.
fn clipped(hap: &[u8], (left, right): (usize, usize)) -> &[u8] {
    let end = hap.len().saturating_sub(right);
    hap.get(left..end).unwrap_or(&[])
}

/// An exon of a read.
struct ReadExon<'a> {
    /// Reference range.
    g: (u32, u32),
    /// First read base of the exon.
    q: u32,
    ops: &'a [u32],
    seq: &'a [u8],
    /// Donor of the intron before and acceptor of the one behind; `None` at the read's ends.
    introns: [Option<u32>; 2],
}

impl<'a> ReadExon<'a> {
    /// The read starts or ends inside the window of `site`.
    const fn ends_inside(&self, site: &AlleleSite) -> bool {
        (site.lo < self.g.0 && self.introns[0].is_none())
            || (site.hi > self.g.1 && self.introns[1].is_none())
    }

    /// The read bases aligned to `[lo, hi)`.
    fn bases(&self, lo: u32, hi: u32) -> Option<&'a [u8]> {
        let (mut q, mut g, mut from) = (self.q, self.g.0, None);
        for &w in self.ops {
            let (len, op) = (w >> 4, w & 0xF);
            let (dg, dq) = match op {
                CIGAR_OP_M => (len, len),
                CIGAR_OP_D => (len, 0),
                CIGAR_OP_I => (0, len),
                _ => (0, 0),
            };
            let q_at = |x: u32| if op == CIGAR_OP_M { q + (x - g) } else { q };
            if from.is_none() && lo < g + dg {
                from = Some(q_at(lo));
            }
            if let Some(q0) = from.filter(|_| dg > 0 && hi <= g + dg) {
                return self.seq.get(q0 as usize..q_at(hi) as usize);
            }
            (q, g) = (q + dq, g + dg);
        }
        None
    }
}

/// The exon of the read that contains `pos`.
fn exon_at<'a>(aln: &'a LongReadAlignment, seq: &'a [u8], pos: u32) -> Option<ReadExon<'a>> {
    let (mut q, mut g) = (0u32, aln.start);
    let (mut start, mut donor) = ((0u32, aln.start, 0usize), None);
    for (i, &w) in aln.cigar.iter().enumerate() {
        let len = w >> 4;
        match w & 0xF {
            CIGAR_OP_M => (q, g) = (q + len, g + len),
            CIGAR_OP_D => g += len,
            CIGAR_OP_I | CIGAR_OP_S => q += len,
            CIGAR_OP_N => {
                if (start.1..g).contains(&pos) {
                    return Some(ReadExon {
                        g: (start.1, g),
                        q: start.0,
                        ops: &aln.cigar[start.2..i],
                        seq,
                        introns: [donor, Some(g + len)],
                    });
                }
                donor = Some(g);
                g += len;
                start = (q, g, i + 1);
            }
            _ => {}
        }
        // Soft-clipped bases precede the first exon.
        if i == 0 && w & 0xF == CIGAR_OP_S {
            start = (q, g, 1);
        }
    }
    (start.1..g).contains(&pos).then_some(ReadExon {
        g: (start.1, g),
        q: start.0,
        ops: &aln.cigar[start.2..],
        seq,
        introns: [donor, None],
    })
}

/// Tally the reads `r_list` of one chromosome over `sites` (sorted by position). Alignments
/// without a `CIGAR` are not counted.
pub(crate) fn tally_alleles<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments, r_list): (&R, &[Option<LongReadAlignment>], &[u32]),
    sites: &[AlleleSite],
    pre_oriented: bool,
) -> Vec<AlleleTally> {
    let empty = || vec![AlleleTally::default(); sites.len()];
    if sites.is_empty() {
        return Vec::new();
    }
    debug_assert!(sites.is_sorted_by_key(|s| s.pos));
    let count_chunk = |chunk: &[u32]| {
        let (mut out, mut buf) = (empty(), Vec::new());
        for &r in chunk {
            let aln = alignments.get(r as usize).and_then(Option::as_ref);
            let Some(aln) = aln.filter(|a| !a.cigar.is_empty()) else {
                continue;
            };
            // The read's clipped ends may reach over a site as well.
            let (left, right) = (MAX_CLIP_REACH.min(aln.start), MAX_CLIP_REACH);
            let from = sites.partition_point(|s| s.pos < aln.start - left);
            let to = sites.partition_point(|s| s.pos < aln.end + right);
            if from >= to {
                continue;
            }
            let is_rc = !pre_oriented && aln.is_rc;
            reads.with_oriented_seq(r as usize, is_rc, &mut buf, |seq| {
                for (site, tally) in sites[from..to].iter().zip(&mut out[from..to]) {
                    match exon_at(aln, seq, site.pos).filter(|e| !e.ends_inside(site)) {
                        Some(exon) => {
                            tally.rivals.add_reach((aln.start, aln.end));
                            tally.add(site, &exon, r);
                        }
                        None => tally.rivals.add_bypass(bypass(chr, (aln, seq), site)),
                    }
                }
            });
        }
        out
    };
    r_list
        .par_chunks(r_list.len().div_ceil(32).max(1_024))
        .map(count_chunk)
        .reduce(empty, |mut a, b| {
            a.iter_mut().zip(b).for_each(|(x, y)| x.merge(y));
            a
        })
}

/// Cost of one edited base in [`edit_cost`], and of the first base of an indel read error.
pub(crate) const EDIT: usize = 2;
/// Cost of each further base of an indel. Neighbouring bases are mostly gained or lost together,
/// so one longer indel is likelier than two separate ones.
const EXTEND: usize = 1;
/// Cost of the first base of an indel where read errors no longer matter and one indel beside a
/// base substitution has to beat two separate indels.
const SEPARATE_INDEL: usize = 5;

/// Affine-gap edit cost of two short sequences, case-insensitive, with `open` for the first base
/// of an indel.
pub(crate) fn edit_cost(a: &[u8], b: &[u8], open: usize) -> usize {
    let gap = |n: usize| if n == 0 { 0 } else { open + (n - 1) * EXTEND };
    // Best cost of each prefix of `b`, and the best one that ends in a gap of `b`.
    let mut best: Vec<usize> = (0..=b.len()).map(gap).collect();
    let mut del: Vec<usize> = best.iter().map(|c| c + open).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diag = std::mem::replace(&mut best[0], gap(i + 1));
        let mut ins = best[0] + open;
        for (j, y) in b.iter().enumerate() {
            let sub = diag + if x.eq_ignore_ascii_case(y) { 0 } else { EDIT };
            diag = best[j + 1];
            del[j + 1] = (del[j + 1] + EXTEND).min(diag + open);
            ins = (ins + EXTEND).min(best[j] + open);
            best[j + 1] = sub.min(del[j + 1]).min(ins);
        }
    }
    best[b.len()]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_cigar::encode_cigar_op;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn key(pos_0b: u32, ref_allele: &[u8], alt_allele: &[u8]) -> IndelKey {
        IndelKey {
            chrom_id: 0,
            pos_0b,
            ref_allele: ref_allele.to_vec(),
            alt_allele: alt_allele.to_vec(),
        }
    }

    fn read(start: u32, ops: &[(u32, u32)]) -> LongReadAlignment {
        let cigar = ops.iter().map(|&(n, op)| encode_cigar_op(n, op)).collect();
        let on_ref = |&&(_, op): &&(u32, u32)| op != CIGAR_OP_I && op != CIGAR_OP_S;
        LongReadAlignment {
            start,
            end: start + ops.iter().filter(on_ref).map(|o| o.0).sum::<u32>(),
            cigar,
            ..LongReadAlignment::default()
        }
    }

    /// LR-4: the window covers every placement of the indel, here a unit of a `CA` repeat.
    #[test]
    fn indel_window_covers_all_placements_of_a_repeat_indel() {
        let ref_seq = [
            &b"GATTCGAGCTTAGG"[..],
            &b"CA".repeat(4),
            b"TCGGATTGCAAGCTGTACC",
        ]
        .concat();
        // Deletion of the first unit, bases 14 and 15; the last one ends at 22.
        let site = AlleleSite::indel(&ref_seq, &key(13, b"GCA", b"G"), 1);
        assert_eq!(site.map(|s| s.window()), Some((4, 32)));
        assert_eq!(
            AlleleSite::indel(&ref_seq, &key(5, b"G", b"GT"), 1),
            None,
            "no room for a flank"
        );
    }

    /// LONG-1: next to a splice site the window ends there, and a read of a third allele (a 20 bp
    /// deletion against a 2 bp one) is coverage but shows neither REF nor ALT.
    #[test]
    fn reads_are_counted_up_to_the_exon_edge_and_third_alleles_are_not_alt() {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut ref_seq: Vec<u8> = (0..400).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        ref_seq[90..98].copy_from_slice(b"GTCAGACG");
        // Deletion of `TC` (91, 92); the exon ends at 97 and the next one starts at 200.
        let sites = [AlleleSite::indel(&ref_seq, &key(90, b"GTC", b"G"), 1)];
        let sites: Vec<AlleleSite> = sites.into_iter().flatten().collect();
        assert_eq!(sites.len(), 1);
        let (m, d, n) = (CIGAR_OP_M, CIGAR_OP_D, CIGAR_OP_N);
        let next = &ref_seq[200..240];
        let cases = [
            (vec![(77, m), (103, n), (40, m)], ref_seq[20..97].to_vec()),
            (
                vec![(71, m), (2, d), (4, m), (103, n), (40, m)],
                [&ref_seq[20..91], &ref_seq[93..97]].concat(),
            ),
            (
                vec![(55, m), (20, d), (2, m), (103, n), (40, m)],
                [&ref_seq[20..75], &ref_seq[95..97]].concat(),
            ),
        ];
        let (seqs, alns): (Vec<Vec<u8>>, Vec<_>) = cases
            .into_iter()
            .map(|(ops, exon)| ([&exon[..], next].concat(), Some(read(20, &ops))))
            .unzip();
        let chr = IndexedChrom {
            ref_seq,
            ..IndexedChrom::default()
        };
        let t = tally_alleles(&chr, (&seqs[..], &alns, &[0, 1, 2]), &sites, true);
        assert_eq!((t[0].cover, t[0].nearest), (3, [1, 1, 0, 0]), "{t:?}");
    }

    #[test]
    fn edit_cost_of_short_sequences() {
        for (a, b, d) in [
            (&b"ACGT"[..], &b"ACGT"[..], 0),
            (b"ACGT", b"acTt", 2),
            (b"ACGT", b"AGT", 2),
            (b"", b"ACG", 4),
            (b"KITTEN", b"SITTING", 6),
            (b"TCATGACTG", b"TTACTG", 5),
            (b"TCATTACTG", b"TTACTG", 4),
        ] {
            assert_eq!(edit_cost(a, b, EDIT), d);
            assert_eq!(edit_cost(b, a, EDIT), d);
        }
    }
}
