//! Per-fragment allele observations at `--vcf` het SNPs (short reads), taken from the read bases:
//! site counts, one vote per fragment, gene and phase set for gene ASE, and the fragment haplotype
//! tag for junction ASE. Unphased (`0/1`) sites are counted but never orient a fragment, because
//! their ALT is stored on H1 only for alignment. Sites from different VCF phase sets
//! (`FORMAT/PS`) have unrelated H1/H2 labels and are never pooled.

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_mate::MateAlignment;
use crate::qc::{FragmentReads, QcRead};
use crate::quant::GeneQuantIndex;
use crate::seq::PackedRead2Bit;
use crate::short_vcf::{extract_hq_base, mate_consensus};
use crate::splicing::HaplotypeTag;

/// Minimum Phred of a base counted as an allele: the inline genotyper's default.
const MIN_ASE_BASE_QUAL: u8 = 20;

/// VCF phase set (`FORMAT/PS`) of a phased het SNP; `1` when the VCF gave none (one shared set).
pub(crate) fn phase_set(chr: &IndexedChrom, pos_0b: u32) -> u32 {
    let i = chr
        .het_phase_sets
        .binary_search_by_key(&pos_0b, |&(p, _)| p);
    i.map_or(1, |i| chr.het_phase_sets[i].1)
}

/// Alleles the sample carries at a het SNP: the indexed ALT, its haplotype, and the allele of the
/// other haplotype (REF, or the second ALT of a `1/2` genotype).
#[derive(Debug, Copy, Clone)]
struct HetAlleles {
    reference: u8,
    alt: u8,
    alt2: Option<u8>,
    alt_on_h2: bool,
}

/// Allele slots of a [`SiteCounts`] entry.
const REF: usize = 0;
const ALT: usize = 1;
const ALT2: usize = 2;

impl HetAlleles {
    /// `None` when `pos` is off the contig. Reads only the FASTA base and the sparse ALT lists, never
    /// the 2-bit reference plane (which may hold a second ALT).
    fn at(chr: &IndexedChrom, pos: u32) -> Option<Self> {
        let raw = chr.alt_base_at(pos as usize)?;
        let second = &chr.het_second_alts;
        Some(Self {
            reference: chr.ref_seq.get(pos as usize)?.to_ascii_uppercase(),
            alt: raw.to_ascii_uppercase(),
            alt2: (second.binary_search_by_key(&pos, |&(p, _)| p).ok())
                .map(|i| second[i].1.to_ascii_uppercase()),
            alt_on_h2: raw.is_ascii_lowercase(),
        })
    }

    /// Slot of `base`; `None` for a base that is none of the known alleles (a sequencing error).
    fn slot(self, base: u8) -> Option<usize> {
        match base {
            b if b == self.alt => Some(ALT),
            b if Some(b) == self.alt2 => Some(ALT2),
            b if b == self.reference => Some(REF),
            _ => None,
        }
    }

    /// Haplotype (`true` = H1) carrying the allele in `slot`; REF is on neither at a `1|2` site.
    fn slot_on_h1(self, slot: usize) -> Option<bool> {
        match (slot, self.alt2) {
            (ALT, _) => Some(!self.alt_on_h2),
            (REF, Some(_)) => None,
            _ => Some(self.alt_on_h2),
        }
    }
}

/// Number of `1/1` sites where the mate carries the ALT (subtracted from its het ALT count).
pub(crate) fn count_overlapped_hom_alt_sites(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    mate: &MateAlignment,
) -> u8 {
    let (chr_len, mut hom_hits) = (chr.ref_seq.len(), 0u8);
    let rd = if mate.is_rc { read.revcomp() } else { *read };
    let mut r_off = usize::from(mate.r_start);
    for sp in mate.spans_slice() {
        let (mut cur, end) = (
            (sp.start as usize).min(chr_len),
            (sp.end as usize).min(chr_len),
        );
        while cur < end {
            let chunk_len = (end - cur).min(64);
            let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(cur);
            let mut diff = ((rl ^ al) | (rh ^ ah)) & (u64::MAX >> (64 - chunk_len));
            while diff != 0 {
                let bit = diff.trailing_zeros() as usize;
                let pos = cur + bit;
                let gap_free = r_off + (pos - (sp.start as usize));
                if let Ok(p_u32) = u32::try_from(pos)
                    && chr.het_snps.binary_search(&p_u32).is_err()
                    && let Some(q_idx) = mate.read_offset_past_indels(gap_free)
                    && q_idx < usize::from(rd.len)
                {
                    let (qw, qb) = (q_idx >> 6, q_idx & 63);
                    let q_eq_alt = (((rd.seq_lo[qw] >> qb) ^ (al >> bit)) & 1) == 0
                        && (((rd.seq_hi[qw] >> qb) ^ (ah >> bit)) & 1) == 0;
                    hom_hits = hom_hits.saturating_add(u8::from(q_eq_alt));
                }
                diff &= diff - 1;
            }
            cur += chunk_len;
        }
        r_off += (sp.end.saturating_sub(sp.start)) as usize;
    }
    hom_hits
}

/// High-quality base of an oriented read at `q` as uppercase ASCII.
fn read_base(rd: &PackedRead2Bit, q: usize) -> Option<u8> {
    let (w, b) = (q >> 6, q & 63);
    let hq = q < usize::from(rd.len) && (rd.hq_mask[w] >> b) & 1 == 1;
    let code = usize::from((rd.seq_lo[w] >> b) & 1 == 1)
        | (usize::from((rd.seq_hi[w] >> b) & 1 == 1) << 1);
    hq.then(|| b"ACGT"[code])
}

/// SAM `HP`/`PS` of one mate: the haplotype whose phased het alleles the mate's bases carry
/// (WhatsHap/IGV convention). `(0, 0)` = untagged: no informative phased het, H1 and H2 votes
/// both present, or sites from several phase sets. Unphased (`0/1`) hets never vote.
pub(crate) fn mate_haplotype(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    mate: &MateAlignment,
) -> (u8, u32) {
    if chr.het_snps.is_empty() {
        return (0, 0);
    }
    let mut rd = None;
    let (mut votes, mut ps, mut r_off) = ([0u32; 2], None, usize::from(mate.r_start));
    for sp in mate.spans_slice() {
        let lo = chr.het_snps.partition_point(|&p| p < sp.start);
        for &p in chr.het_snps[lo..].iter().take_while(|&&p| p < sp.end) {
            let rd = rd.get_or_insert_with(|| if mate.is_rc { read.revcomp() } else { *read });
            let q = mate.read_offset_past_indels(r_off + (p - sp.start) as usize);
            let (Some(base), Some(al)) = (q.and_then(|q| read_base(rd, q)), HetAlleles::at(chr, p))
            else {
                continue;
            };
            if chr.unphased_het_snps.binary_search(&p).is_ok() {
                continue;
            }
            let Some(on_h1) = al.slot(base).and_then(|slot| al.slot_on_h1(slot)) else {
                continue;
            };
            let hap = usize::from(!on_h1); // votes[0] = H1, votes[1] = H2
            let set = phase_set(chr, p);
            if *ps.get_or_insert(set) != set {
                return (0, 0);
            }
            votes[hap] += 1;
        }
        r_off += sp.end.saturating_sub(sp.start) as usize;
    }
    match (votes, ps) {
        ([h1, 0], Some(set)) if h1 > 0 => (1, set),
        ([0, h2], Some(set)) if h2 > 0 => (2, set),
        _ => (0, 0),
    }
}

/// Per het SNP `(chrom, pos)`: fragments carrying `[REF, ALT, second ALT]`.
pub(crate) type SiteCounts = FxHashMap<(u8, u32), [u32; 3]>;
/// Per `(gene, phase set)`: fragments of haplotype `(H1, H2)`.
pub(crate) type GenePhaseCounts = FxHashMap<(u32, u32), (u32, u32)>;
/// One informative phased het SNP of a fragment: `(pos, phase set, allele is H1's)`.
type PhasedVote = (u32, u32, bool);

/// The merged mates of one fragment and its reads.
pub(crate) type MergedFragment<'m, 'r> = (
    (Option<&'m MateAlignment>, Option<&'m MateAlignment>),
    FragmentReads<'r>,
);

/// Allele evidence of a set of fragments.
#[derive(Debug, Default)]
pub(crate) struct AseCounts {
    pub sites: SiteCounts,
    pub genes: GenePhaseCounts,
}

impl AseCounts {
    pub(crate) fn merge(&mut self, other: Self) {
        for (k, c) in other.sites {
            let e = self.sites.entry(k).or_insert([0; 3]);
            e.iter_mut().zip(c).for_each(|(d, s)| *d += s);
        }
        for (k, (h1, h2)) in other.genes {
            let e = self.genes.entry(k).or_insert((0, 0));
            *e = (e.0 + h1, e.1 + h2);
        }
    }

    /// Record one fragment and return its haplotype for junction ASE.
    pub(crate) fn observe(
        &mut self,
        (index, quant): (&VariantSplicedIndex, Option<&GeneQuantIndex>),
        mates: (Option<&MateAlignment>, Option<&MateAlignment>),
        reads: &FragmentReads<'_>,
    ) -> HaplotypeTag {
        let votes = observe_fragment_alleles(index, mates, reads, &mut self.sites);
        let chrom_id = mates.0.or(mates.1).map(|m| m.chrom_id);
        if let (Some(quant), Some(chrom_id), false) = (quant, chrom_id, votes.is_empty()) {
            tally_gene_phase(quant, chrom_id, &votes, &mut self.genes);
        }
        fragment_haplotype(&votes)
    }
}

/// Packed reads without qualities (`hq_mask` stands in).
pub(crate) const fn packed_reads(
    pair: &(PackedRead2Bit, PackedRead2Bit),
) -> FragmentReads<'static> {
    ((pair.0, &[], None), (pair.1, &[], None))
}

/// `(pos, ASCII base, Phred)` of the mate's HQ bases at the het SNPs its spans cover, ascending.
fn het_site_bases(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (read, qual, long): &QcRead<'_>,
) -> Vec<(u32, u8, u8)> {
    let (mut out, mut oriented) = (Vec::new(), None);
    let len = long.map_or(usize::from(read.len), <[u8]>::len);
    let mut r_off = usize::from(mate.r_start);
    for sp in mate.spans_slice() {
        let lo = chr.het_snps.partition_point(|&p| p < sp.start);
        for &p in chr.het_snps[lo..].iter().take_while(|&&p| p < sp.end) {
            let gap_free = r_off + (p - sp.start) as usize;
            let Some(q) = (mate.read_offset_past_indels(gap_free)).filter(|&q| q < len) else {
                continue;
            };
            let hq = if let Some(seq) = long {
                long_read_base(seq, qual, (q, mate.is_rc))
            } else {
                let rd =
                    oriented.get_or_insert_with(|| if mate.is_rc { read.revcomp() } else { *read });
                extract_hq_base(rd, qual, (q, len, mate.is_rc), MIN_ASE_BASE_QUAL)
                    .map(|(b, phred)| (b"ACGT"[usize::from(b)], phred))
            };
            out.extend(hq.map(|(b, phred)| (p, b, phred)));
        }
        r_off += sp.end.saturating_sub(sp.start) as usize;
    }
    out
}

/// [`extract_hq_base`] for the ASCII sequence of a `> 192` bp mate.
fn long_read_base(seq: &[u8], qual: &[u8], (q, is_rc): (usize, bool)) -> Option<(u8, u8)> {
    let at = if is_rc { seq.len() - 1 - q } else { q };
    let i = b"ACGT"
        .iter()
        .position(|&c| c == seq[at].to_ascii_uppercase())?;
    let phred = qual.get(at).map_or(37, |&c| c.saturating_sub(33));
    let base = if is_rc { b"TGCA"[i] } else { b"ACGT"[i] };
    (phred >= MIN_ASE_BASE_QUAL).then_some((base, phred))
}

/// Count the allele a fragment carries at every het SNP it covers, one observation per site (mates
/// that overlap give one consensus base), and return its phased votes. A low-quality base, an `N`
/// or a third allele is no observation.
fn observe_fragment_alleles(
    index: &VariantSplicedIndex,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    (r1, r2): &FragmentReads<'_>,
    counts: &mut SiteCounts,
) -> Vec<PhasedVote> {
    let Some(chrom_id) = mates.0.or(mates.1).map(|m| m.chrom_id) else {
        return Vec::new();
    };
    let Some(chr) = (index.chroms.get(usize::from(chrom_id))).filter(|c| !c.het_snps.is_empty())
    else {
        return Vec::new();
    };
    let s1 = mates
        .0
        .map_or_else(Vec::new, |m| het_site_bases(chr, m, r1));
    let s2 = mates
        .1
        .map_or_else(Vec::new, |m| het_site_bases(chr, m, r2));
    let mut votes = Vec::new();
    let mut observe = |pos: u32, base: u8| {
        let Some((al, slot)) = HetAlleles::at(chr, pos).and_then(|al| Some((al, al.slot(base)?)))
        else {
            return;
        };
        counts.entry((chrom_id, pos)).or_insert([0; 3])[slot] += 1;
        if chr.unphased_het_snps.binary_search(&pos).is_err() {
            votes.extend(al.slot_on_h1(slot).map(|h1| (pos, phase_set(chr, pos), h1)));
        }
    };
    let at = |s: &[(u32, u8, u8)], pos| {
        s.binary_search_by_key(&pos, |e| e.0)
            .map(|i| (s[i].1, s[i].2))
    };
    for &(pos, base, phred) in &s1 {
        let one = (base, phred);
        if let Some(b) = at(&s2, pos).map_or(Some(base), |two| mate_consensus(one, two)) {
            observe(pos, b);
        }
    }
    for &(pos, base, _) in s2.iter().filter(|e| at(&s1, e.0).is_err()) {
        observe(pos, base);
    }
    votes
}

/// Majority haplotype of phased votes: `Some(true)` = H1, `None` without votes or on a tie (a
/// base error or phase switch: the fragment supports neither haplotype).
fn majority(votes: impl Iterator<Item = bool>) -> Option<bool> {
    let net: i32 = votes.map(|h1| if h1 { 1 } else { -1 }).sum();
    (net != 0).then_some(net > 0)
}

/// The fragment's haplotype for junction ASE; `Unknown` over several phase sets, whose H1/H2
/// labels are unrelated.
fn fragment_haplotype(votes: &[PhasedVote]) -> HaplotypeTag {
    if votes.iter().any(|v| v.1 != votes[0].1) {
        return HaplotypeTag::Unknown;
    }
    match majority(votes.iter().map(|v| v.2)) {
        Some(true) => HaplotypeTag::AltH1,
        Some(false) => HaplotypeTag::RefH2,
        None => HaplotypeTag::Unknown,
    }
}

/// Count the fragment once per `(gene, phase set)` it has phased votes in, however many het SNPs
/// (and exons) it covers there.
fn tally_gene_phase(
    quant: &GeneQuantIndex,
    chrom_id: u8,
    votes: &[PhasedVote],
    counts: &mut GenePhaseCounts,
) {
    let mut by_gene: Vec<((u32, u32), bool)> = (votes.iter())
        .flat_map(|&(pos, ps, h1)| {
            (quant.ase_site_genes(chrom_id, pos).into_iter()).map(move |g| ((g, ps), h1))
        })
        .collect();
    by_gene.sort_unstable();
    for block in by_gene.chunk_by(|a, b| a.0 == b.0) {
        if let Some(h1) = majority(block.iter().map(|v| v.1)) {
            let e = counts.entry(block[0].0).or_insert((0, 0));
            (e.0, e.1) = (e.0 + u32::from(h1), e.1 + u32::from(!h1));
        }
    }
}

/// Build 11-bp `(H1, H2)` contexts around phased het SNP `pos` in phase set `cur_ps`.
/// Patches `hom_alt_snps` into both contexts and same-PS phased hets into their haplotype,
/// skipping unphased and cross-PS neighbors so dense SNPs (`<= 5 bp`) do not bias classification.
fn haplotype_contexts(chr: &IndexedChrom, pos: u32, cur_ps: u32) -> Option<([u8; 11], [u8; 11])> {
    let p = pos as usize;
    if p < 5 || p + 6 > chr.ref_seq.len() {
        return None;
    }
    HetAlleles::at(chr, pos)?;
    let mut h1_ctx = [0u8; 11];
    h1_ctx.copy_from_slice(&chr.ref_seq[p - 5..p + 6]);
    let mut h2_ctx = h1_ctx;
    let (lo, hi) = (pos - 5, pos + 6);
    let idx = chr.alt_bases.partition_point(|&(q, _)| q < lo);
    for &(q, raw) in &chr.alt_bases[idx..] {
        if q >= hi {
            break;
        }
        let off = (q - lo) as usize;
        if chr.hom_alt_snps.binary_search(&q).is_ok() {
            let b = raw.to_ascii_uppercase();
            (h1_ctx[off], h2_ctx[off]) = (b, b);
        } else if q == pos
            || (chr.het_snps.binary_search(&q).is_ok()
                && chr.unphased_het_snps.binary_search(&q).is_err()
                && phase_set(chr, q) == cur_ps)
        {
            let Some(al) = HetAlleles::at(chr, q) else {
                continue;
            };
            let other = al.alt2.unwrap_or(al.reference);
            (h1_ctx[off], h2_ctx[off]) = if al.alt_on_h2 {
                (other, al.alt)
            } else {
                (al.alt, other)
            };
        }
    }
    Some((h1_ctx, h2_ctx))
}

/// Classify a VCF-guided long read into `(HaplotypeTag, phase_set)` without mixing phase blocks.
pub(crate) fn classify_long_haplotype(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
) -> (HaplotypeTag, u32) {
    if chr.het_snps.is_empty() || seq.len() < 11 {
        return (HaplotypeTag::Unknown, 0);
    }
    let (mut h1, mut h2, mut prior_bp) = (0u32, 0u32, aln.q_start as usize);
    let mut ps_id: Option<u32> = None;
    for sp in &aln.spans {
        let (s, e) = (sp.start as usize, (sp.end as usize).min(chr.ref_seq.len()));
        let s_idx = chr.het_snps.partition_point(|&x| (x as usize) < s);
        for &pos in chr.het_snps[s_idx..]
            .iter()
            .take_while(|&&x| (x as usize) < e)
        {
            if chr.unphased_het_snps.binary_search(&pos).is_ok() {
                continue;
            }
            let cur_ps = phase_set(chr, pos);
            let Some((h1_ctx, h2_ctx)) = haplotype_contexts(chr, pos, cur_ps) else {
                continue;
            };
            let q_off = prior_bp + (pos as usize - s);
            let slack = 64 + (q_off >> 4);
            let (lo, hi) = (
                q_off.saturating_sub(slack).min(seq.len()),
                (q_off + slack + 11).min(seq.len()),
            );
            let has = |ctx: &[u8]| seq[lo..hi].windows(11).any(|w| w.eq_ignore_ascii_case(ctx));
            let (h1_m, h2_m) = (has(&h1_ctx), has(&h2_ctx));
            if h1_m != h2_m {
                if let Some(prev) = ps_id
                    && prev != cur_ps
                {
                    return (HaplotypeTag::Unknown, 0);
                }
                ps_id = Some(cur_ps);
                (h1, h2) = (h1 + u32::from(h1_m), h2 + u32::from(h2_m));
            }
        }
        prior_bp += e.saturating_sub(s);
    }
    match (h1.cmp(&h2), ps_id) {
        (core::cmp::Ordering::Greater, Some(ps)) => (HaplotypeTag::AltH1, ps),
        (core::cmp::Ordering::Less, Some(ps)) => (HaplotypeTag::RefH2, ps),
        _ => (HaplotypeTag::Unknown, 0),
    }
}

#[cfg(test)]
#[path = "quant_vcf_ase_tests.rs"]
mod tests;
