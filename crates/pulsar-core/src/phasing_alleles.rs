//! Which allele does each read over a candidate homozygous site show?
//!
//! ALT reads and clean REF reads alone cannot tell a homozygote from a heterozygote whose other
//! haplotype is neither (a second ALT base, a longer indel, neighbouring variants) or cannot be
//! seen cleanly (an indel next to an exon edge). Here every read over the site is compared, by
//! edit distance over a short window, with each candidate allele; the caller then requires that
//! the ALT reads explain the whole coverage.

use rayon::prelude::*;

use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::phasing_indel::IndelKey;
use crate::phasing_indel_cigar::MIN_FLANK_M;
use crate::phasing_model::HomModel;
use crate::seq_flat::ReadSeqs;

/// Alleles compared at one site: ALT, REF, and for SNVs the two other bases.
const MAX_ALLELES: usize = 4;
/// Reference bases compared on each side of an SNV, the flank of its 9-mer probe.
const SNV_FLANK: usize = 4;

/// A site and the sequence of `[lo, hi)` under each allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AlleleSite {
    /// Reference position a read's exon must contain to count as coverage.
    pos: u32,
    lo: u32,
    hi: u32,
    /// ALT first, then REF, then the other bases of an SNV.
    haps: Vec<Vec<u8>>,
    /// Edits up to which a read may still show the ALT allele.
    max_edits: usize,
}

impl AlleleSite {
    /// The four bases of an SNV: ALT, REF, then the others in alphabetical order.
    pub(crate) fn snv(ref_seq: &[u8], pos: u32, (ref_b, alt_b): (u8, u8)) -> Option<Self> {
        let g = pos as usize;
        let (lo, hi) = (g.checked_sub(SNV_FLANK)?, g + 1 + SNV_FLANK);
        let window = ref_seq.get(lo..hi)?;
        let bases = [alt_b, ref_b].into_iter().chain(third_bases(ref_b, alt_b));
        let haps = bases.map(|b| {
            let mut hap = window.to_vec();
            hap[SNV_FLANK] = b;
            hap
        });
        Some(Self {
            pos,
            lo: u32::try_from(lo).ok()?,
            hi: u32::try_from(hi).ok()?,
            haps: haps.collect(),
            max_edits: hi - lo,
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
        Some(Self {
            pos: key.pos_0b,
            lo: u32::try_from(lo).ok()?,
            hi: u32::try_from(hi).ok()?,
            max_edits: (max_mm * alt.len()).div_euclid(MIN_FLANK_M),
            haps: vec![alt, ref_seq[lo..hi].to_vec()],
        })
    }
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
}

/// Reads over one site by the allele they show.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct AlleleTally {
    /// Reads whose exon contains the site and that do not end inside its window.
    pub(crate) cover: u32,
    /// Reads nearest to each allele of the site; reads as near to two alleles are in none.
    pub(crate) nearest: [u32; MAX_ALLELES],
    /// Reads equal to the ALT allele over the whole window.
    exact_alt: u32,
    /// Edits and window bases of the reads nearest to ALT.
    alt_edits: (u64, u64),
    /// Windows of a length neither ALT nor REF has (indel sites only).
    odd: Vec<Vec<u8>>,
    /// Windows one edit away from ALT but not nearest to it.
    near_alt: Vec<Vec<u8>>,
}

impl AlleleTally {
    pub(crate) const fn alt(&self) -> u32 {
        self.nearest[0]
    }

    /// The non-REF bases of an SNV site `(ref_b, alt_b)` with their reads, ALT first.
    pub(crate) fn alt_bases(&self, alt_b: u8, ref_b: u8) -> impl Iterator<Item = (u8, u32)> {
        let [alt, _, third @ ..] = self.nearest;
        std::iter::once((alt_b, alt)).chain(third_bases(ref_b, alt_b).zip(third))
    }

    /// Reads over the site that can speak against ALT, and those of the most frequent sequence
    /// one edit away from ALT that is no allele of the site. Left out of the first are the reads
    /// of sequences one edit away that are rare enough to be read errors
    /// ([`HomModel::is_read_error`]); a more frequent one may be another haplotype.
    pub(crate) fn informative_cover(&mut self, model: &HomModel) -> (u32, u32) {
        self.near_alt.sort_unstable();
        let (mut cover, mut top) = (self.cover, 0);
        for run in self.near_alt.chunk_by(|a, b| a == b) {
            let n = u32::try_from(run.len()).unwrap_or(u32::MAX);
            if model.is_read_error(n, self.nearest[0]) {
                cover = cover.saturating_sub(n);
            }
            top = top.max(n);
        }
        (cover, top)
    }

    /// Read errors per base, seen in the reads nearest to ALT: the share of the ALT haplotype's
    /// reads that an error at the site can hide.
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    pub(crate) fn error_rate(&self) -> f64 {
        self.alt_edits.0 as f64 / self.alt_edits.1.max(1) as f64
    }

    /// Reads of the best supported other allele.
    pub(crate) fn best_other(&self) -> u32 {
        self.nearest[1..].iter().copied().max().unwrap_or(0)
    }

    /// The most frequent sequence of another length, and the reads equal to ALT to compare it
    /// with. Read errors are spread over many sequences; an allele repeats one.
    pub(crate) fn odd_allele(&mut self) -> (u32, u32) {
        self.odd.sort_unstable();
        let runs = self.odd.chunk_by(|a, b| a == b).map(<[_]>::len);
        let top = runs.max().and_then(|n| u32::try_from(n).ok());
        (top.unwrap_or(0), self.exact_alt)
    }

    fn merge(&mut self, part: Self) {
        self.cover += part.cover;
        self.exact_alt += part.exact_alt;
        self.alt_edits.0 += part.alt_edits.0;
        self.alt_edits.1 += part.alt_edits.1;
        let pairs = self.nearest.iter_mut().zip(part.nearest);
        pairs.for_each(|(a, b)| *a += b);
        self.odd.extend(part.odd);
        self.near_alt.extend(part.near_alt);
    }

    fn add(&mut self, site: &AlleleSite, w: &ReadWindow<'_>) {
        if w.ends_inside {
            return;
        }
        self.cover += 1;
        let Some(seq) = w.seq else { return };
        let clipped = |hap: &'_ Vec<u8>| -> Vec<u8> {
            let end = hap.len().saturating_sub(w.clip.1);
            hap.get(w.clip.0..end).unwrap_or(&[]).to_vec()
        };
        let haps: Vec<Vec<u8>> = site.haps.iter().map(clipped).collect();
        if seq.eq_ignore_ascii_case(&haps[0]) {
            (self.nearest[0], self.exact_alt) = (self.nearest[0] + 1, self.exact_alt + 1);
            self.alt_edits.1 += seq.len() as u64;
            return;
        }
        let d: Vec<usize> = haps.iter().map(|h| edit_distance(seq, h)).collect();
        let best = d.iter().copied().min().unwrap_or(usize::MAX);
        let mut at_best = (0..d.len()).filter(|&i| d[i] == best);
        let nearest = at_best.next().filter(|_| at_best.next().is_none());
        match nearest {
            Some(0) if best <= site.max_edits => {
                self.nearest[0] += 1;
                self.alt_edits.0 += best as u64;
                self.alt_edits.1 += haps[0].len() as u64;
            }
            Some(i) if i > 0 => self.nearest[i] += 1,
            _ => {}
        }
        if nearest != Some(0) && d[0] == 1 {
            self.near_alt.push(seq.to_ascii_uppercase());
        }
        if haps.len() == 2 && haps.iter().all(|h| h.len() != seq.len()) {
            self.odd.push(seq.to_ascii_uppercase());
        }
    }
}

/// The read bases aligned to a site's window.
struct ReadWindow<'a> {
    /// `None` when they cannot be told.
    seq: Option<&'a [u8]>,
    /// Window bases beyond the splice sites of the read's exon, left and right.
    clip: (usize, usize),
    /// The read starts or ends inside the window.
    ends_inside: bool,
}

/// `None` when no exon of the read contains the site.
fn read_window<'a>(
    aln: &LongReadAlignment,
    seq: &'a [u8],
    site: &AlleleSite,
) -> Option<ReadWindow<'a>> {
    let e = exon_at(aln, site.pos)?;
    let (lo, hi) = (site.lo.max(e.g.0), site.hi.min(e.g.1));
    let ends_inside = (site.lo < e.g.0 && e.is_first) || (site.hi > e.g.1 && e.is_last);
    let window = ReadWindow {
        seq: None,
        clip: ((lo - site.lo) as usize, (site.hi - hi) as usize),
        ends_inside,
    };
    let (mut q, mut g, mut from) = (e.q, e.g.0, None);
    for &w in &aln.cigar[e.ops.0..e.ops.1] {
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
            let seq = seq.get(q0 as usize..q_at(hi) as usize);
            return Some(ReadWindow { seq, ..window });
        }
        (q, g) = (q + dq, g + dg);
    }
    Some(window)
}

/// An exon of a read: reference range, first read base, and its `CIGAR` operations.
struct ReadExon {
    g: (u32, u32),
    q: u32,
    ops: (usize, usize),
    is_first: bool,
    is_last: bool,
}

fn exon_at(aln: &LongReadAlignment, pos: u32) -> Option<ReadExon> {
    let (mut q, mut g) = (0u32, aln.start);
    let (mut start, mut is_first) = ((0u32, aln.start, 0usize), true);
    for (i, &w) in aln.cigar.iter().enumerate() {
        let len = w >> 4;
        match w & 0xF {
            CIGAR_OP_M => (q, g) = (q + len, g + len),
            CIGAR_OP_D => g += len,
            CIGAR_OP_I | CIGAR_OP_S => q += len,
            CIGAR_OP_N => {
                if (start.1..g).contains(&pos) {
                    let (g, ops) = ((start.1, g), (start.2, i));
                    return Some(ReadExon {
                        g,
                        q: start.0,
                        ops,
                        is_first,
                        is_last: false,
                    });
                }
                g += len;
                (start, is_first) = ((q, g, i + 1), false);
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
        ops: (start.2, aln.cigar.len()),
        is_first,
        is_last: true,
    })
}

/// Tally the reads `r_list` of one chromosome over `sites` (sorted by position). Alignments
/// without a `CIGAR` are not counted.
pub(crate) fn tally_alleles<R: ReadSeqs + ?Sized>(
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
            let from = sites.partition_point(|s| s.pos < aln.start);
            let to = sites.partition_point(|s| s.pos < aln.end);
            if from >= to {
                continue;
            }
            let is_rc = !pre_oriented && aln.is_rc;
            reads.with_oriented_seq(r as usize, is_rc, &mut buf, |seq| {
                for (site, tally) in sites[from..to].iter().zip(&mut out[from..to]) {
                    if let Some(window) = read_window(aln, seq, site) {
                        tally.add(site, &window);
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

/// Levenshtein distance of two short sequences, case-insensitive.
fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diag = std::mem::replace(&mut row[0], i + 1);
        for (j, y) in b.iter().enumerate() {
            let sub = diag + usize::from(!x.eq_ignore_ascii_case(y));
            diag = row[j + 1];
            row[j + 1] = sub.min(diag + 1).min(row[j] + 1);
        }
    }
    row[b.len()]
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
        let t = tally_alleles((&seqs[..], &alns, &[0, 1, 2]), &sites, true);
        assert_eq!((t[0].cover, t[0].nearest), (3, [1, 1, 0, 0]), "{t:?}");
    }

    #[test]
    fn edit_distance_of_short_sequences() {
        for (a, b, d) in [
            (&b"ACGT"[..], &b"ACGT"[..], 0),
            (b"ACGT", b"acTt", 1),
            (b"ACGT", b"AGT", 1),
            (b"", b"ACG", 3),
            (b"KITTEN", b"SITTING", 3),
            (b"GATTACA", b"TACCA", 4),
        ] {
            assert_eq!(edit_distance(a, b), d);
            assert_eq!(edit_distance(b, a), d);
        }
    }
}
