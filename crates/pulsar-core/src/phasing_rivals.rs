//! Evidence for a second haplotype in the reads that show no allele of a candidate homozygous
//! site.
//!
//! Such reads are read errors or another haplotype. Errors scatter over many sequences; reads of a
//! haplotype share what they show. Four things can recur: the same sequence over the site, the
//! same clear length difference, an intron over the site without a splice motif (a deletion), and
//! a clip at the same place whose bases do not continue like the ALT haplotype.

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_M, CIGAR_OP_N, is_canonical_splice_motif};
use crate::aligner_long_cigar::{CIGAR_OP_I, CIGAR_OP_S};
use crate::phasing_alleles::{AlleleSite, EDIT, MIN_LENGTH_DIFF, edit_cost};
use crate::phasing_model::HomModel;
use crate::splicing::SpliceStrand;
use std::collections::BTreeSet;

/// Clipped bases compared with the reference, so also how far a clip reaches over sites.
pub(crate) const MAX_CLIP_REACH: u32 = 32;
/// Shortest clip that can be told from the reference sequence behind it.
const MIN_CLIP: usize = 6;
/// Clipped bases next to the alignment that show a poly(A) tail.
const TAIL_BASES: usize = 12;
/// Equal bases in a row whose number reads may get wrong by more than one.
const MIN_HOMOPOLYMER: usize = 3;
/// Reads whose clips or introns start within this many bases of each other share the place:
/// chance matches of the clipped bases move the end of an alignment by a base or two.
const SAME_PLACE: i64 = 3;
/// Reads that have to share a sequence, length, intron or clip before it counts at all.
pub(crate) const MIN_RECURRING: u32 = 3;

/// A read that passes over a site without an aligned base there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Bypass {
    /// Intron over the site without a splice motif: a deletion.
    Gap(u32, u32),
    /// Unannotated intron with a splice motif: splicing if the reads over the site use one of its
    /// ends as well, else a deletion that looks like it.
    Novel(u32, u32),
    /// Unannotated intron between annotated splice sites, or from one of them.
    Splice(u32, u32),
    /// Clip at this position, with bases unlike the ALT haplotype.
    Clip(u32),
}

/// What the reads that show no allele of a site show instead.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct Rivals {
    /// Splice sites on both sides of the site, from the reads over it.
    splice_sites: BTreeSet<u32>,
    /// Start and end of each read over the site.
    reach: Vec<(u32, u32)>,
    /// Windows that differ from ALT although their reads show it: other variants or read errors.
    alt_windows: Vec<Vec<u8>>,
    /// Windows that do not show ALT, or that also fit an allele of another length, with whether
    /// their read counts as ALT and its read index (`u32::MAX` when untracked).
    windows: Vec<(Vec<u8>, bool, u32)>,
    /// Read indices showing ALT at an SNV site (for phase-aware homopolymer-slip resolution, `#412`).
    alt_reads: Vec<u32>,
    /// Reads equal to ALT.
    exact_alt: u32,
    /// Length differences to ALT of at least [`MIN_LENGTH_DIFF`].
    lengths: Vec<i64>,
    gaps: Vec<(u32, u32)>,
    novel: Vec<(u32, u32)>,
    splices: Vec<(u32, u32)>,
    clips: Vec<i64>,
}

/// Reads that belong to one repeated sequence.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Repeated {
    reads: u32,
    /// Those that were counted as ALT reads.
    as_alt: u32,
    /// Length of the run of equal bases that is one base shorter or longer than in ALT.
    run: u32,
}

/// `(alt_read_ids, slip_read_ids)` at a candidate homozygous site with a recurring slip.
pub(crate) type SlipPhaseReads = (Vec<u32>, Vec<u32>);

/// Reads of the best supported kinds of [`Rivals`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RivalCounts {
    /// Reads nearer to one repeated sequence than to ALT: a sequence that one inserted or deleted
    /// base makes from ALT, and any other one.
    slip: Repeated,
    sequence: Repeated,
    length: u32,
    gap: u32,
    splice: u32,
    clip: u32,
}

impl Rivals {
    pub(crate) fn merge(&mut self, part: Self) {
        self.splice_sites.extend(part.splice_sites);
        self.reach.extend(part.reach);
        self.novel.extend(part.novel);
        self.windows.extend(part.windows);
        self.alt_reads.extend(part.alt_reads);
        self.alt_windows.extend(part.alt_windows);
        self.exact_alt += part.exact_alt;
        self.lengths.extend(part.lengths);
        self.gaps.extend(part.gaps);
        self.splices.extend(part.splices);
        self.clips.extend(part.clips);
    }

    pub(crate) fn add_splice_sites(&mut self, sites: [Option<u32>; 2]) {
        self.splice_sites.extend(sites.into_iter().flatten());
    }

    /// A read over the site, aligned to `[start, end)`.
    pub(crate) fn add_reach(&mut self, span: (u32, u32)) {
        self.reach.push(span);
    }

    pub(crate) const fn add_exact_alt(&mut self) {
        self.exact_alt += 1;
    }

    /// A read that shows ALT, with a window `seq` that differs from it.
    pub(crate) fn add_alt(&mut self, seq: &[u8]) {
        self.alt_windows.push(seq.to_ascii_uppercase());
    }

    pub(crate) fn add_alt_read(&mut self, read_id: u32) {
        self.alt_reads.push(read_id);
    }

    /// A read that does not show ALT, or shows an allele of another length that is `as_alt` near
    /// enough to count as ALT.
    pub(crate) fn add_window_read(
        &mut self,
        seq: &[u8],
        alt_len: usize,
        as_alt: bool,
        read_id: u32,
    ) {
        self.windows
            .push((seq.to_ascii_uppercase(), as_alt, read_id));
        if seq.len().abs_diff(alt_len) >= MIN_LENGTH_DIFF {
            let len = |n: usize| i64::try_from(n).unwrap_or(i64::MAX);
            self.lengths.push(len(seq.len()) - len(alt_len));
        }
    }

    #[cfg(test)]
    pub(crate) fn add_window(&mut self, seq: &[u8], alt_len: usize, as_alt: bool) {
        self.add_window_read(seq, alt_len, as_alt, u32::MAX);
    }

    pub(crate) fn add_bypass(&mut self, bypass: Option<Bypass>) {
        match bypass {
            Some(Bypass::Gap(d, a)) => self.gaps.push((d, a)),
            Some(Bypass::Novel(d, a)) => self.novel.push((d, a)),
            Some(Bypass::Splice(d, a)) => self.splices.push((d, a)),
            Some(Bypass::Clip(at)) => self.clips.push(i64::from(at)),
            None => {}
        }
    }

    /// `alt`: the window of the ALT allele.
    pub(crate) fn counts(self, alt: &[u8]) -> RivalCounts {
        self.counts_with_slip_reads(alt).0
    }

    /// Like [`Self::counts`], also returning `(alt_read_ids, slip_read_ids)` when a recurring slip
    /// sequence is present (used to phase-confirm ONT het SNVs opposite homopolymer deletions, `#412`).
    pub(crate) fn counts_with_slip_reads(
        mut self,
        alt: &[u8],
    ) -> (RivalCounts, Option<SlipPhaseReads>) {
        for &(d, a) in &self.novel {
            let is_shared = [d, a].iter().any(|p| self.splice_sites.contains(p));
            let kind = if is_shared {
                &mut self.splices
            } else {
                &mut self.gaps
            };
            kind.push((d, a));
        }
        let ([slip, sequence], slip_reads) = self.repeated_sequences(alt);
        let place = |_: i64| SAME_PLACE;
        // If the typical read over the site reaches neither end of an intron, the site's gene lies
        // inside it. Such a chimeric or read-through read is no other haplotype of that gene.
        let (starts, ends) = self.reach.into_iter().unzip();
        let reach = median(starts).zip(median(ends));
        let introns = |list: Vec<(u32, u32)>| {
            let is_near = |&(d, a): &(u32, u32)| reach.is_none_or(|(lo, hi)| lo < d || hi > a);
            let list = list.into_iter().filter(is_near);
            largest_cluster(list.map(|(d, _)| i64::from(d)).collect(), place)
        };
        let counts = RivalCounts {
            slip,
            sequence,
            // Read errors change the length of a long insertion as well.
            length: largest_cluster(self.lengths, |d| 1 + d.abs().div_euclid(10)),
            gap: introns(self.gaps),
            splice: introns(self.splices),
            clip: largest_cluster(self.clips, place),
        };
        (counts, slip_reads)
    }
}

impl Rivals {
    /// The [`RivalCounts::slip`] and [`RivalCounts::sequence`] of the windows. The ALT haplotype is
    /// what most ALT reads show, with its other variants next to the site.
    fn repeated_sequences(&mut self, alt: &[u8]) -> ([Repeated; 2], Option<SlipPhaseReads>) {
        self.alt_windows.sort_unstable();
        let top = most_frequent(self.alt_windows.chunk_by(|a, b| a == b));
        let top = top.filter(|t| count(t.len()) > self.exact_alt);
        let alt = top.and_then(<[_]>::first).map_or(alt, Vec::as_slice);
        self.windows.sort_unstable();
        let repeated = |is_slip_class: bool| {
            let runs = self.windows.chunk_by(|a, b| a.0 == b.0);
            let runs = runs.filter(|r| r.len() > 1);
            runs.filter(move |r| is_slip(&r[0].0, alt) == is_slip_class)
        };
        let first = |r: &[(Vec<u8>, bool, u32)]| r.first().map(|w| w.0.clone());
        let Some(slip) = most_frequent(repeated(true)).and_then(first) else {
            let seq = most_frequent(repeated(false)).and_then(first);
            let sequence = seq.map(|s| self.reads_of(&s, &[alt]).0);
            return ([Repeated::default(), sequence.unwrap_or_default()], None);
        };
        let run = changed_run(&slip, alt);
        // A read of ALT that slipped and has another error is no read of another sequence.
        let mut known = vec![alt];
        known.extend(repeated(true).filter_map(|r| r.first().map(|w| w.0.as_slice())));
        let seq = most_frequent(repeated(false)).and_then(first);
        let sequence = seq.map(|s| self.reads_of(&s, &known).0);
        let (slip_rep, mut slip_rids) = self.reads_of(&slip, &[alt]);
        let slip = Repeated { run, ..slip_rep };
        let phase_reads = (slip.reads >= MIN_RECURRING && !self.alt_reads.is_empty()).then(|| {
            slip_rids.sort_unstable();
            slip_rids.dedup();
            let mut alt_rids = std::mem::take(&mut self.alt_reads);
            alt_rids.sort_unstable();
            alt_rids.dedup();
            alt_rids.retain(|r| slip_rids.binary_search(r).is_err());
            (alt_rids, slip_rids)
        });
        ([slip, sequence.unwrap_or_default()], phase_reads)
    }

    /// The reads of a haplotype `seq`, also those with errors of their own: all that are nearer to
    /// it than to every sequence in `known`.
    fn reads_of(&self, seq: &[u8], known: &[&[u8]]) -> (Repeated, Vec<u32>) {
        let (mut out, mut rids) = (Repeated::default(), Vec::new());
        // `windows` is sorted: reads that show the same sequence are neighbours and cost the same.
        for same in self.windows.chunk_by(|a, b| a.0 == b.0) {
            let w = &same[0].0;
            let cost = edit_cost(w, seq, EDIT);
            if known.iter().all(|k| cost < edit_cost(w, k, EDIT)) {
                out.reads += count(same.len());
                out.as_alt += count(same.iter().filter(|r| r.1).count());
                rids.extend(same.iter().map(|r| r.2).filter(|&r| r != u32::MAX));
            }
        }
        (out, rids)
    }
}

/// `true` when `w` is `alt` with one base more or less, or with another length of one homopolymer.
fn is_slip(w: &[u8], alt: &[u8]) -> bool {
    if w.len() == alt.len() {
        return false;
    }
    let same_base = |a: &u8, b: &u8| a.eq_ignore_ascii_case(b);
    let runs = |s: &[u8]| -> Vec<(u8, usize)> {
        let runs = s.chunk_by(same_base);
        runs.filter_map(|r| Some((r.first()?.to_ascii_uppercase(), r.len())))
            .collect()
    };
    let (a, b) = (runs(w), runs(alt));
    let changed = || a.iter().zip(&b).filter(|(x, y)| x != y);
    let is_run_length = a.len() == b.len()
        && changed().count() == 1
        && changed().all(|(x, y)| x.0 == y.0 && x.1.max(y.1) >= MIN_HOMOPOLYMER);
    is_run_length || edit_cost(w, alt, EDIT) == EDIT
}

/// Length of the run of equal bases that is longer in one of `a` and `b`, in that one.
fn changed_run(a: &[u8], b: &[u8]) -> u32 {
    let (short, long) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let same = |(x, y): &(&u8, &u8)| x.eq_ignore_ascii_case(y);
    let at = short.iter().zip(long).take_while(same).count();
    let Some((before, after)) = long.split_at_checked(at) else {
        return 0;
    };
    let is_base = |b: &&u8| after.first().is_some_and(|x| x.eq_ignore_ascii_case(b));
    let left = before.iter().rev().take_while(is_base).count();
    count(left + after.iter().take_while(is_base).count())
}

/// The longest run, the first one of several.
fn most_frequent<'a, T>(runs: impl Iterator<Item = &'a [T]>) -> Option<&'a [T]> {
    runs.fold(None, |top: Option<&[T]>, r| {
        top.filter(|t| t.len() >= r.len()).or(Some(r))
    })
}

impl RivalCounts {
    /// Reads of the second haplotype that pass over the site without a base there.
    pub(crate) const fn bypassing(&self) -> u32 {
        self.gap + self.clip
    }

    /// `true` when one kind of other read recurs too often beside `alt` ALT reads to come from
    /// anything but a second haplotype.
    pub(crate) fn second_haplotype(&self, alt: u32, model: &HomModel) -> bool {
        self.differs(alt, model) || self.beyond_slips(alt, model) > 0
    }

    /// `true` when more recurs than a sequence that read errors often make from ALT.
    fn differs(&self, alt: u32, model: &HomModel) -> bool {
        let shape = self.length.max(self.gap).max(self.clip);
        let recurs = |n: u32| n >= MIN_RECURRING;
        let seq = self.sequence;
        (recurs(shape) && model.is_second_allele(shape, alt))
            || (recurs(seq.reads) && model.is_second_allele(seq.reads, seq.other_alt(alt)))
    }

    /// Phred evidence that the slips are a haplotype.
    fn beyond_slips(&self, alt: u32, model: &HomModel) -> u8 {
        let slip = self.slip;
        if slip.reads < MIN_RECURRING {
            return 0;
        }
        model.beyond_indel_error((slip.reads, slip.other_alt(alt)), slip.run)
    }

    /// Phred quality of a heterozygous call against the second haplotype, `gq` if that is certain.
    /// If only an inserted or deleted base tells it from ALT, it may still be read errors.
    pub(crate) fn het_gq(&self, (gq, alt): (u8, u32), model: &HomModel) -> u8 {
        if self.differs(alt, model) {
            gq
        } else {
            gq.min(self.beyond_slips(alt, model).max(1))
        }
    }

    /// Phred quality of a homozygous call given these reads, `gq` without them.
    pub(crate) fn hom_gq(&self, (gq, alt): (u8, u32), model: &HomModel) -> u8 {
        let shape = [self.length, self.gap, self.splice, self.clip];
        let shape = shape.into_iter().max().unwrap_or(0);
        let (seq, slip) = (self.sequence, self.slip);
        // A single read shares nothing with another one.
        let shared = |n: u32, quality: u8| if n > 1 { quality } else { gq };
        let of_shape = shared(shape, model.hom_gq(shape, alt));
        let of_seq = shared(seq.reads, model.hom_gq(seq.reads, seq.other_alt(alt)));
        let of_slip = model.near_error_gq((slip.reads, slip.other_alt(alt)), slip.run);
        let of_slip = shared(slip.reads, of_slip);
        gq.min(of_shape).min(of_seq).min(of_slip)
    }
}

impl Repeated {
    /// The ALT reads without those of this sequence.
    const fn other_alt(self, alt: u32) -> u32 {
        alt.saturating_sub(self.as_alt)
    }
}

fn count(n: usize) -> u32 {
    u32::try_from(n).unwrap_or(u32::MAX)
}

fn median(mut values: Vec<u32>) -> Option<u32> {
    let mid = values.len() >> 1;
    (mid < values.len()).then(|| *values.select_nth_unstable(mid).1)
}

/// Most values within `reach` of one of them.
fn largest_cluster(mut values: Vec<i64>, reach: impl Fn(i64) -> i64) -> u32 {
    values.sort_unstable();
    let near = |&v: &i64| {
        let (lo, hi) = (v - reach(v), v + reach(v));
        count(values.partition_point(|&x| x <= hi) - values.partition_point(|&x| x < lo))
    };
    values.iter().map(near).max().unwrap_or(0)
}

/// How a read without a complete window over `site` passes it, if that speaks for another
/// haplotype.
pub(crate) fn bypass(
    chr: &IndexedChrom,
    (aln, seq): (&LongReadAlignment, &[u8]),
    site: &AlleleSite,
) -> Option<Bypass> {
    let mut g = aln.start;
    for &w in &aln.cigar {
        let (len, op) = (w >> 4, w & 0xF);
        if op == CIGAR_OP_N && (g..g + len).contains(&site.pos) {
            return intron_kind(chr, (g, g + len));
        }
        if matches!(op, CIGAR_OP_M | CIGAR_OP_D | CIGAR_OP_N) {
            g += len;
        }
    }
    let clip = |w: Option<&u32>| w.filter(|&&w| w & 0xF == CIGAR_OP_S).map_or(0, |w| w >> 4);
    let is_right = site.pos >= aln.end || (site.pos >= aln.start && site.hi > aln.end);
    let (at, len) = if is_right {
        (aln.end, clip(aln.cigar.last()))
    } else {
        (aln.start, clip(aln.cigar.first()))
    };
    let shown = shown_base(aln, seq, site.pos);
    let is_other = site.pos.abs_diff(at) < MAX_CLIP_REACH
        && site.alt_base().is_none_or(|alt| shown != Some(alt))
        && clip_differs(&chr.ref_seq, seq, site, (at, len as usize, is_right));
    is_other.then_some(Bypass::Clip(at))
}

fn intron_kind(chr: &IndexedChrom, (d, a): (u32, u32)) -> Option<Bypass> {
    let (donors, acceptors) = (&chr.annotated_donors, &chr.annotated_acceptors);
    let from = donors.partition_point(|j| (j.0, j.1) < (d, a));
    if donors.get(from).is_some_and(|j| (j.0, j.1) == (d, a)) {
        return None;
    }
    let has = |sites: &[(u32, u32, SpliceStrand)], p: u32| {
        sites
            .get(sites.partition_point(|j| j.0 < p))
            .is_some_and(|j| j.0 == p)
    };
    let has_motif = is_canonical_splice_motif(&chr.ref_seq, d, a);
    Some(match (has(donors, d), has(acceptors, a)) {
        (true, true) => Bypass::Splice(d, a),
        (true, false) | (false, true) if has_motif => Bypass::Splice(d, a),
        _ if has_motif => Bypass::Novel(d, a),
        _ => Bypass::Gap(d, a),
    })
}

/// The read base aligned to `pos`, in upper case.
fn shown_base(aln: &LongReadAlignment, seq: &[u8], pos: u32) -> Option<u8> {
    let (mut q, mut g) = (0u32, aln.start);
    for &w in &aln.cigar {
        let (len, op) = (w >> 4, w & 0xF);
        if op == CIGAR_OP_M && (g..g + len).contains(&pos) {
            return seq.get((q + pos - g) as usize).map(u8::to_ascii_uppercase);
        }
        q += if matches!(op, CIGAR_OP_M | CIGAR_OP_I | CIGAR_OP_S) {
            len
        } else {
            0
        };
        g += if matches!(op, CIGAR_OP_M | CIGAR_OP_D | CIGAR_OP_N) {
            len
        } else {
            0
        };
    }
    None
}

/// `true` when the clip of `len` bases at `at` is no poly(A) tail and does not continue like the
/// ALT haplotype: at least one edit in four bases, where unrelated sequence has about one in two.
fn clip_differs(
    ref_seq: &[u8],
    seq: &[u8],
    site: &AlleleSite,
    (at, len, is_right): (u32, usize, bool),
) -> bool {
    let reach = MAX_CLIP_REACH as usize;
    let (lo, hi, alt) = (site.lo as usize, site.hi as usize, &site.haps[0]);
    let left = &ref_seq[lo.saturating_sub(2 * reach)..lo];
    let right = &ref_seq[hi..(hi + 2 * reach).min(ref_seq.len())];
    let hap = [left, alt, right].concat();
    let at_hap = if at <= site.pos {
        (left.len() + at as usize).checked_sub(lo)
    } else {
        (left.len() + alt.len() + at as usize).checked_sub(hi)
    };
    let n = len.min(reach);
    let (clip, next) = if is_right {
        let clip = seq.len().checked_sub(len).and_then(|q| seq.get(q..q + n));
        (
            clip,
            at_hap.and_then(|h| hap.get(h..(h + n).min(hap.len()))),
        )
    } else {
        let next = at_hap.and_then(|h| hap.get(h.saturating_sub(n)..h));
        (len.checked_sub(n).and_then(|q| seq.get(q..len)), next)
    };
    let (Some(clip), Some(next)) = (clip.filter(|c| c.len() >= MIN_CLIP), next) else {
        return false;
    };
    let m = clip.len().min(TAIL_BASES);
    let edge = if is_right {
        &clip[..m]
    } else {
        &clip[clip.len() - m..]
    };
    // In reference orientation the tail is `A` behind the last exon or `T` before the first one.
    let tail = if is_right { b'A' } else { b'T' };
    let same = edge.iter().filter(|b| b.eq_ignore_ascii_case(&tail));
    let is_tail = 4 * same.count() >= 3 * m;
    !is_tail && 4 * edit_cost(clip, next, EDIT) >= EDIT * clip.len()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_cigar::encode_cigar_op;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// How a read with these `CIGAR` operations and `clip` as its last bases passes an SNV at 200.
    fn passes(chr: &IndexedChrom, ops: &[(u32, u32)], clip: &[u8]) -> Option<Bypass> {
        let pos = 200;
        let reference = chr.ref_seq[pos as usize];
        let alt = if reference == b'C' { b'G' } else { b'C' };
        let site = AlleleSite::snv(&chr.ref_seq, pos, (reference, alt))?;
        let aligned: u32 = ops.iter().filter(|o| o.1 == CIGAR_OP_M).map(|o| o.0).sum();
        let on_ref = ops.iter().filter(|o| o.1 != CIGAR_OP_S).map(|o| o.0);
        let aln = LongReadAlignment {
            start: 100,
            end: 100 + on_ref.sum::<u32>(),
            cigar: ops.iter().map(|&(n, op)| encode_cigar_op(n, op)).collect(),
            ..LongReadAlignment::default()
        };
        let seq = [&chr.ref_seq[100..100 + aligned as usize], clip].concat();
        bypass(chr, (&aln, &seq), &site)
    }

    fn chromosome() -> IndexedChrom {
        let mut rng = ChaCha8Rng::seed_from_u64(2);
        let mut ref_seq: Vec<u8> = (0..600).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        ref_seq[150..152].copy_from_slice(b"GT");
        ref_seq[298..300].copy_from_slice(b"AG");
        ref_seq[160..162].copy_from_slice(b"CC");
        IndexedChrom {
            ref_seq,
            ..IndexedChrom::default()
        }
    }

    /// R2L-4: a gap without splice motif over the site is a deletion; an intron is one only if no
    /// annotated site or read over the variant uses its ends.
    #[test]
    fn gaps_over_a_site_are_splicing_or_a_deletion() {
        let (m, n) = (CIGAR_OP_M, CIGAR_OP_N);
        let mut chr = chromosome();
        let intron = [(50, m), (150, n), (60, m)];
        assert_eq!(
            passes(&chr, &[(60, m), (100, n), (60, m)], b""),
            Some(Bypass::Gap(160, 260))
        );
        assert_eq!(passes(&chr, &intron, b""), Some(Bypass::Novel(150, 300)));
        for (shared, gap, splice) in [(None, 1, 0), (Some(150), 0, 1), (Some(420), 1, 0)] {
            let mut rivals = Rivals::default();
            rivals.add_splice_sites([shared, None]);
            rivals.add_bypass(Some(Bypass::Novel(150, 300)));
            let counts = rivals.counts(b"ACGT");
            assert_eq!((counts.gap, counts.splice), (gap, splice), "{shared:?}");
        }
        chr.annotated_donors = vec![(150, 280, SpliceStrand::Forward)];
        assert_eq!(passes(&chr, &intron, b""), Some(Bypass::Splice(150, 300)));
        chr.annotated_donors = vec![(150, 300, SpliceStrand::Forward)];
        assert_eq!(passes(&chr, &intron, b""), None);
    }

    /// Reads of other genes whose intron contains the whole gene of the site are no haplotype of it.
    #[test]
    fn introns_around_the_whole_gene_do_not_count() {
        for (reach, n) in [((1_000, 2_000), 0), ((400, 2_000), 3), ((1_000, 9_100), 3)] {
            let mut rivals = Rivals::default();
            rivals.add_reach((400, 9_100)); // itself chimeric
            rivals.add_reach(reach);
            rivals.add_reach(reach);
            for _ in 0..3 {
                rivals.add_bypass(Some(Bypass::Gap(500, 9_000)));
                rivals.add_bypass(Some(Bypass::Splice(500, 9_000)));
            }
            let counts = rivals.counts(b"ACGT");
            assert_eq!((counts.gap, counts.splice), (n, n), "{reach:?}");
        }
    }

    /// R2L-4: a clip before the site counts if its bases are neither those of the ALT haplotype
    /// nor a poly(A) tail.
    #[test]
    fn clips_before_a_site_count_unless_they_are_alt_or_a_tail() {
        let chr = chromosome();
        let ops = |n: usize| {
            [
                (90, CIGAR_OP_M),
                (u32::try_from(n).unwrap_or(0), CIGAR_OP_S),
            ]
        };
        let other = b"TTGACCATTGCAGGATCCAA";
        assert_eq!(passes(&chr, &ops(20), other), Some(Bypass::Clip(190)));
        assert_eq!(passes(&chr, &ops(20), &chr.ref_seq[190..210]), None);
        assert_eq!(passes(&chr, &ops(20), &[b'A'; 20]), None);
        assert_eq!(
            passes(&chr, &ops(4), &other[..4]),
            None,
            "too short to tell"
        );
        // Too far from the site to have been compared with it.
        let far = [(60, CIGAR_OP_M), (20, CIGAR_OP_S)];
        assert_eq!(passes(&chr, &far, other), None);
    }

    /// R2L-1: errors scatter, a haplotype repeats itself, and its reads with further errors count
    /// as well. The result does not depend on the order of the reads.
    #[test]
    fn repeated_windows_are_counted_with_their_noisy_reads() {
        let tally = |windows: &[&[u8]]| {
            let mut rivals = Rivals::default();
            for w in windows {
                rivals.add_window(w, 9, false);
            }
            rivals.counts(b"ACGTACGTA")
        };
        let scattered = tally(&[b"ACGTTTGTA", b"AGGCACGTA", b"ACGTAGGGA", b"CCGTACCTA"]);
        assert_eq!((scattered.sequence.reads, scattered.slip.reads), (0, 0));
        let mut reads: Vec<&[u8]> = vec![b"ACGTTGGTA", b"ACGTTGGTA", b"ACGTTGGTT", b"AGGTTGGTA"];
        reads.extend([&b"ACGTCGTA"[..], b"ACGTCGTA", b"ACGTCGTT"]);
        let got = tally(&reads);
        assert_eq!((got.sequence.reads, got.slip.reads), (4, 3));
        assert_eq!(got.slip.run, 1);
        reads.reverse();
        assert_eq!(tally(&reads), got);
        // One A of four is missing, and one of three is doubled.
        for (a, b, run) in [
            (&b"CTAAACCC"[..], &b"CTAAAACCC"[..], 4),
            (b"TGGGC", b"TGGGGC", 4),
        ] {
            assert_eq!((changed_run(a, b), changed_run(b, a)), (run, run));
        }
        assert_eq!(changed_run(b"ACGT", b"ACGTT"), 2);
        // Reads that lost two bases of the run, or one and have another error, are slips as well.
        let mut rivals = Rivals::default();
        for w in [
            "CTAAACCCT",
            "CTAAACCCT",
            "CTAACCCT",
            "CTAACCCT",
            "CTAAACGCT",
            "CTAAACGCT",
        ] {
            rivals.add_window(w.as_bytes(), 10, false);
        }
        let got = rivals.counts(b"CTAAAACCCT");
        assert_eq!((got.slip.reads, got.slip.run), (6, 4));
        assert_eq!(got.sequence.reads, 2);
    }
}
