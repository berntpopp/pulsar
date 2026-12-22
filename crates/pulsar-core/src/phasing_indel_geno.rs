//! Long-read indel candidates: compact event collection, REF-allele evidence, and genotypes.

use rayon::prelude::*;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::fmath;
use crate::phasing::PhasingConfig;
use crate::phasing_indel::{DiscoveredRnaIndel, IndelKey, resolve_indel_phase};
use crate::phasing_indel_cigar::{IndelCand, MIN_FLANK_M, flank_mismatches, max_flank_mismatches};
use crate::phasing_model::{MIN_HOM_DEPTH, hom_alt_supported};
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

/// Reference interval a read must match without a gap to show the REF allele: the indel, all its
/// equivalent placements to the right, and the flanks an ALT read must match too.
fn ref_evidence_window(ref_seq: &[u8], key: &IndelKey) -> Option<(u32, u32)> {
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
    let hi = after + del.len() + shift + MIN_FLANK_M;
    Some((u32::try_from(lo).ok()?, u32::try_from(hi).ok()?))
}

/// Reads per candidate that show another allele, judged like the ALT reads: a gap-free match of
/// the REF allele with clean flanks, plus the reads of another allele at the same place if that is
/// itself frequent enough to be called. Reads that fail the flank test are evidence for nothing;
/// counting them as REF (as the coverage does) hides homozygous indels in noisy reads. Only
/// computed where a homozygous call is possible; `coverage - ALT` for alignments without `CIGAR`.
pub(crate) fn count_non_alt_reads<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments, r_list): (&R, &[Option<LongReadAlignment>], &[u32]),
    (cands, covs): (&[IndelCand], &[u32]),
    (cfg, pre_oriented): (&PhasingConfig, bool),
) -> Vec<u32> {
    let n_alt = |c: &IndelCand| u32::try_from(c.1.len()).unwrap_or(u32::MAX);
    let aln_of = |r: u32| alignments.get(r as usize).and_then(Option::as_ref);
    if !r_list
        .iter()
        .any(|&r| aln_of(r).is_some_and(|a| !a.cigar.is_empty()))
    {
        return cands
            .iter()
            .zip(covs)
            .map(|(c, &v)| v.saturating_sub(n_alt(c)))
            .collect();
    }
    let mut out = vec![u32::MAX; cands.len()];
    let sites: Vec<(u32, u32, usize)> = cands
        .iter()
        .enumerate()
        .filter(|(_, c)| n_alt(c) >= MIN_HOM_DEPTH)
        .filter_map(|(i, c)| ref_evidence_window(&chr.ref_seq, &c.0).map(|(lo, hi)| (lo, hi, i)))
        .collect();
    if sites.is_empty() {
        return out;
    }
    let max_mm = max_flank_mismatches(cfg);
    let ref_reads = r_list
        .par_chunks(r_list.len().div_ceil(32).max(4_096))
        .map(|chunk| {
            let (mut n, mut buf) = (vec![0u32; sites.len()], Vec::new());
            for &r in chunk {
                let Some(aln) = aln_of(r) else { continue };
                let first = sites.partition_point(|s| s.0 < aln.start);
                if sites.get(first).is_some_and(|s| s.1 <= aln.end) {
                    let is_rc = !pre_oriented && aln.is_rc;
                    reads.with_oriented_seq(r as usize, is_rc, &mut buf, |seq| {
                        add_ref_evidence((&chr.ref_seq, seq), aln, (&sites, max_mm), &mut n);
                    });
                }
            }
            n
        })
        .reduce(
            || vec![0u32; sites.len()],
            |mut a, b| {
                a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                a
            },
        );
    for (&(lo, hi, i), n_ref) in sites.iter().zip(ref_reads) {
        let other = other_allele_reads(cands, (lo, hi), i);
        let all = f64::from(n_ref) + f64::from(other) + f64::from(n_alt(&cands[i]));
        let is_allele = f64::from(other) >= cfg.min_af * all;
        out[i] = n_ref + if is_allele { other } else { 0 };
    }
    out
}

/// Reads of the most frequent other candidate allele inside the window of candidate `i`.
fn other_allele_reads(cands: &[IndelCand], (lo, hi): (u32, u32), i: usize) -> u32 {
    let from = cands.partition_point(|c| c.0.pos_0b < lo);
    let nearby = cands[from..].iter().zip(from..);
    nearby
        .take_while(|(c, _)| c.0.pos_0b < hi)
        .filter(|&(_, k)| k != i)
        .map(|(c, _)| u32::try_from(c.1.len()).unwrap_or(u32::MAX))
        .max()
        .unwrap_or(0)
}

/// Count `aln` at every site `(lo, hi, _)` that one `M` run spans with clean flanks.
fn add_ref_evidence(
    (ref_seq, seq): (&[u8], &[u8]),
    aln: &LongReadAlignment,
    (sites, max_mm): (&[(u32, u32, usize)], usize),
    n: &mut [u32],
) {
    let (mut q, mut g) = (0usize, aln.start);
    for &w in &aln.cigar {
        let len = w >> 4;
        match w & 0xF {
            CIGAR_OP_M => {
                let from = sites.partition_point(|s| s.0 < g);
                for (k, &(lo, hi, _)) in sites.iter().enumerate().skip(from) {
                    if lo >= g + len {
                        break;
                    }
                    let clean = |at: usize| {
                        let q_at = at - g as usize + q;
                        flank_mismatches((ref_seq, seq), (at, q_at)).is_some_and(|m| m <= max_mm)
                    };
                    if hi <= g + len && clean(lo as usize) && clean(hi as usize - MIN_FLANK_M) {
                        n[k] += 1;
                    }
                }
                (q, g) = (q + len as usize, g + len);
            }
            CIGAR_OP_S | CIGAR_OP_I => q += len as usize,
            CIGAR_OP_D | CIGAR_OP_N => g += len,
            _ => {}
        }
    }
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

/// Indel-only ALT floor: with honest `DP` (`#331`), `ALT = 2` long-read indels are almost all read
/// errors (H9A: 0 TP / 80 FP at `ALT >= 3` vs 2 TP / ~2.7k candidates at `ALT >= 2`).
pub(crate) const MIN_INDEL_ALT: u32 = 3;

/// Genotype one candidate from its ALT reads and `(coverage, non_alt)` counts: homozygous when the
/// informative reads leave no other allele, else heterozygous when the ALT fraction of the coverage
/// is in range.
pub(crate) fn genotype_indel_candidate(
    key: IndelKey,
    alt_reads: &[(usize, SpliceStrand)],
    (total_cov, non_alt): (u32, u32),
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaIndel> {
    let alt_cnt = u32::try_from(alt_reads.len()).unwrap_or(u32::MAX);
    if alt_cnt < cfg.min_alt_count.max(MIN_INDEL_ALT) {
        return None;
    }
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
    let dp = total_cov.max(alt_cnt);
    let af = f64::from(alt_cnt) / f64::from(dp.max(1));
    if dp < cfg.min_depth || af < cfg.min_af {
        return None;
    }
    let hom_alt = hom_alt_supported(non_alt, alt_cnt, INDEL_ERROR, cfg.max_af);
    let (dp, gq) = if hom_alt {
        (alt_cnt + non_alt, hom_gq(non_alt, alt_cnt))
    } else {
        (dp, compute_indel_gq(dp - alt_cnt, alt_cnt))
    };
    if gq < 12 || (!hom_alt && af > cfg.max_af) {
        return None;
    }
    let (h1_alt, h2_alt, ps_opt) = if hom_alt {
        (0, 0, None)
    } else {
        resolve_indel_phase(alt_reads, read_ps_tags)
    };
    let delta_i = key.alt_allele.len().cast_signed() - key.ref_allele.len().cast_signed();
    let delta_len = i8::try_from(delta_i).unwrap_or(0);
    let is_frameshift = delta_len != 0 && !delta_len.unsigned_abs().is_multiple_of(3);
    Some(DiscoveredRnaIndel {
        chrom_id: key.chrom_id,
        pos_0b: key.pos_0b,
        ref_allele: key.ref_allele,
        alt_allele: key.alt_allele,
        delta_len,
        is_frameshift,
        ref_count: dp - alt_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af: f64::from(alt_cnt) / f64::from(dp),
        gq,
        strand,
        phase_set_1b: ps_opt,
        alt_on_hap1: h1_alt > h2_alt,
        hom_alt,
    })
}

/// Per-read probability of showing the wrong allele at an indel.
const INDEL_ERROR: f64 = 0.025;

/// Log-likelihoods of `(hom-ref, het, hom-alt)`.
fn indel_genotype_ll(ref_cnt: u32, alt_cnt: u32) -> (f64, f64, f64) {
    let (r, k, e) = (f64::from(ref_cnt), f64::from(alt_cnt), INDEL_ERROR);
    (
        r * fmath::ln(1.0 - e) + k * fmath::ln(e),
        -(r + k) * std::f64::consts::LN_2,
        k * fmath::ln(1.0 - e) + r * fmath::ln(e),
    )
}

fn compute_indel_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (ll_hom_ref, ll_het, ll_hom_alt) = indel_genotype_ll(ref_cnt, alt_cnt);
    phred_gap(ll_het - ll_hom_ref.max(ll_hom_alt))
}

fn hom_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (ll_hom_ref, ll_het, ll_hom_alt) = indel_genotype_ll(ref_cnt, alt_cnt);
    phred_gap(ll_hom_alt - ll_het.max(ll_hom_ref))
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clamped 0..99"
)]
fn phred_gap(ln_gap: f64) -> u8 {
    let phred = (ln_gap.max(0.0) * 10.0 / std::f64::consts::LN_10).round();
    (phred as u32).min(99) as u8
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

    /// LR-4: a REF read must cover every placement of the indel, here a unit of a `CA` repeat.
    #[test]
    fn ref_evidence_covers_all_placements_of_a_repeat_indel() {
        let ref_seq = [
            &b"GATTCGAGCTTAGG"[..],
            &b"CA".repeat(4),
            b"TCGGATTGCAAGCTGTACC",
        ]
        .concat();
        // Deletion of the first unit, bases 14 and 15; the last one ends at 22.
        let window = ref_evidence_window(&ref_seq, &key(13, b"GCA", b"G"));
        assert_eq!(window, Some((4, 32)));
        assert_eq!(ref_evidence_window(&ref_seq, &key(5, b"G", b"GT")), None);
    }
}
