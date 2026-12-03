//! Per-fragment allele observations at `--vcf` het SNPs (short reads): site counts for gene ASE and
//! the fragment haplotype tag for junction ASE. Unphased (`0/1`) sites are counted but never orient
//! a fragment, because their ALT is stored on H1 only for alignment. Neither do sites from two
//! different VCF phase sets (`FORMAT/PS`), whose H1/H2 labels are unrelated.

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_mate::MateAlignment;
use crate::seq::PackedRead2Bit;
use crate::splicing::{AlignedSpan, HaplotypeTag};

/// VCF phase set (`FORMAT/PS`) of a phased het SNP; `1` when the VCF gave none (one shared set).
pub(crate) fn phase_set(chr: &IndexedChrom, pos_0b: u32) -> u32 {
    let i = chr
        .het_phase_sets
        .binary_search_by_key(&pos_0b, |&(p, _)| p);
    i.map_or(1, |i| chr.het_phase_sets[i].1)
}

/// Every `(pos, alt_on_h2)` het SNP the spans overlap; no cap, so the whole-fragment ALT count
/// is always compared against all of the fragment's sites.
fn overlapped_het_snps<'a>(
    chr: &'a IndexedChrom,
    spans: &'a [AlignedSpan],
) -> impl Iterator<Item = (u32, bool)> + Clone + 'a {
    spans
        .iter()
        .filter(|s| s.end > s.start)
        .flat_map(move |sp| {
            let lo = chr.het_snps.partition_point(|&p| p < sp.start);
            chr.het_snps[lo..]
                .iter()
                .take_while(move |&&p| p < sp.end)
                .map(|&p| {
                    let h2 = chr
                        .alt_seq
                        .get(p as usize)
                        .is_some_and(u8::is_ascii_lowercase);
                    (p, h2)
                })
        })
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
            let (Some(base), Some(&r), Some(&a)) = (
                q.and_then(|q| read_base(rd, q)),
                chr.ref_seq.get(p as usize),
                chr.alt_seq.get(p as usize),
            ) else {
                continue;
            };
            // votes[0] = H1, votes[1] = H2; ALT is on H2 when stored lower case.
            let h2 = a.is_ascii_lowercase();
            let hap = match base {
                _ if chr.unphased_het_snps.binary_search(&p).is_ok() => continue,
                _ if base == a.to_ascii_uppercase() => usize::from(h2),
                _ if base == r.to_ascii_uppercase() => usize::from(!h2),
                _ => continue,
            };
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

/// Combine base-derived mate `(hp, ps)` tags into a fragment haplotype (`1`/`2`, `0` if absent or
/// conflicting across mates/phase sets).
pub(crate) fn fragment_mate_hp(mates: (Option<&MateAlignment>, Option<&MateAlignment>)) -> u8 {
    let (h1, p1) = mates.0.map_or((0, 0), |m| (m.hp, m.ps));
    let (h2, p2) = mates.1.map_or((0, 0), |m| (m.hp, m.ps));
    match (h1, h2) {
        (0, h) | (h, 0) => h,
        (a, b) if a == b && p1 == p2 => a,
        _ => 0,
    }
}

/// Record a fragment's `H1`/`H2` allele observation across overlapped VCF SNP sites.
/// `alt_hits_hp` carries `(alt_hits, frag_hp)` where `frag_hp` (`0`/`1`/`2`) comes from
/// [`fragment_mate_hp`] (derived directly from read bases by [`mate_haplotype`]).
pub(crate) fn record_vcf_snp_obs(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    spans: &[AlignedSpan],
    (alt_hits, frag_hp): (u16, u8),
    snp_counts: &mut FxHashMap<(u8, u32), (u32, u32)>,
) -> HaplotypeTag {
    let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
        return HaplotypeTag::Unknown;
    };
    let sites = overlapped_het_snps(chr, spans);
    let k = sites.clone().count();
    if k == 0 {
        let has_het = !chr.het_snps.is_empty();
        return [HaplotypeTag::Unknown, HaplotypeTag::AltH1][usize::from(!has_het && alt_hits > 0)];
    }
    let hits = usize::from(alt_hits);
    if hits > k {
        return HaplotypeTag::Unknown;
    }
    let ps0 = sites.clone().next().map(|(p, _)| phase_set(chr, p));
    let unphased = sites.clone().any(|(p, _)| {
        chr.unphased_het_snps.binary_search(&p).is_ok() || Some(phase_set(chr, p)) != ps0
    });
    if unphased {
        if hits == 0 || hits == k {
            let is_alt = hits == k;
            for (pos_0b, _) in sites {
                let e = snp_counts.entry((chrom_id, pos_0b)).or_insert((0, 0));
                (e.0, e.1) = (e.0 + u32::from(!is_alt), e.1 + u32::from(is_alt));
            }
        }
        return HaplotypeTag::Unknown;
    }
    let n_h1 = sites.clone().filter(|&(_, h2)| !h2).count();
    let n_h2 = k - n_h1;
    let is_h1 = match frag_hp {
        1 if hits == n_h1 => Some(true),
        2 if hits == n_h2 => Some(false),
        0 if n_h1 != n_h2 && hits == n_h1 => Some(true),
        0 if n_h1 != n_h2 && hits == n_h2 => Some(false),
        _ => None,
    };
    let Some(is_h1) = is_h1 else {
        return HaplotypeTag::Unknown;
    };
    for (pos_0b, alt_on_h2) in sites {
        let is_alt = is_h1 ^ alt_on_h2;
        let e = snp_counts.entry((chrom_id, pos_0b)).or_insert((0, 0));
        (e.0, e.1) = (e.0 + u32::from(!is_alt), e.1 + u32::from(is_alt));
    }
    [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from(is_h1)]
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
            let p = pos as usize;
            if p >= 5 && p + 6 <= chr.alt_seq.len() {
                let alt_ctx = &chr.alt_seq[p - 5..p + 6];
                let mut ref_ctx = [0u8; 11];
                ref_ctx.copy_from_slice(alt_ctx);
                ref_ctx[5] = chr.ref_seq[p];
                let q_off = prior_bp + (p - s);
                let slack = 64 + (q_off >> 4);
                let (lo, hi) = (
                    q_off.saturating_sub(slack).min(seq.len()),
                    (q_off + slack + 11).min(seq.len()),
                );
                let has = |ctx: &[u8]| seq[lo..hi].windows(11).any(|w| w.eq_ignore_ascii_case(ctx));
                let (alt_m, ref_m) = (has(alt_ctx), has(&ref_ctx));
                if alt_m != ref_m {
                    let cur_ps = phase_set(chr, pos);
                    if let Some(prev) = ps_id
                        && prev != cur_ps
                    {
                        return (HaplotypeTag::Unknown, 0);
                    }
                    ps_id = Some(cur_ps);
                    let is_h1 = alt_m ^ chr.alt_seq[p].is_ascii_lowercase();
                    (h1, h2) = (h1 + u32::from(is_h1), h2 + u32::from(!is_h1));
                }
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
mod tests {
    use rustc_hash::FxHashMap;

    use super::record_vcf_snp_obs;
    use super::{count_overlapped_hom_alt_sites, fragment_mate_hp, mate_haplotype};
    use crate::aligner::{HOM_ALT_FLAG, IndexContig, IndexSnp, VariantSplicedIndex};
    use crate::aligner_denovo::dedup_mate_ase_spans;
    use crate::aligner_mate::{MAX_MATE_SPANS, MateAlignment};
    use crate::realign::RealignTier;
    use crate::seq::{PackedRead2Bit, mix64};
    use crate::splicing::{AlignedSpan, HaplotypeTag};

    fn mate(span: (u32, u32), indel: (u8, i8)) -> MateAlignment {
        let meta = (0, false, RealignTier::Tier1AMicroWfa);
        let mut m = MateAlignment::single_span(
            meta,
            (0, 2, 1, 0),
            (0, 100),
            AlignedSpan::new(span.0, span.1, 100),
        );
        (m.indel_r_pos, m.indel_delta) = indel;
        m
    }

    #[test]
    fn hom_alt_count_respects_inline_indels() {
        let seq: Vec<u8> = (0..1_000u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x0BAD_5EED) & 3) as usize])
            .collect();
        let alt = match seq[170] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let snp = IndexSnp {
            chrom_id: 0,
            pos_0b: 170,
            alt_base: alt | HOM_ALT_FLAG,
        };
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: seq.clone(),
            }],
            &[snp],
            &[],
        );
        let count = |raw: &[u8], m: &MateAlignment| {
            count_overlapped_hom_alt_sites(
                &idx.chroms[0],
                &PackedRead2Bit::from_ascii(raw, &[b'I'; 100]),
                m,
            )
        };
        // 2-bp deletion before read offset 40: g170 sits at read offset 68, not 70.
        let mut del = [&seq[100..140], &seq[142..202]].concat();
        del[68] = alt;
        assert_eq!(count(&del, &mate((100, 202), (40, 2))), 1);
        // 2-bp insertion at read offset 40: g170 sits at read offset 72.
        let mut ins = [&seq[100..140], b"AC", &seq[140..198]].concat();
        ins[72] = alt;
        assert_eq!(count(&ins, &mate((100, 198), (40, -2))), 1);
        // The hom-ALT base itself deleted from the read is never counted.
        let gone = [&seq[100..170], &seq[172..202]].concat();
        assert_eq!(count(&gone, &mate((100, 202), (70, 2))), 0);
    }

    type SnpCounts = FxHashMap<(u8, u32), (u32, u32)>;

    /// `n` phased het SNPs, the last `n - n_h1` with ALT on H2, all inside one 128-bp span.
    fn obs(n: u32, n_h1: u32, alt_hits: u16, frag_hp: u8) -> (HaplotypeTag, SnpCounts) {
        let snps: Vec<_> = (0..n)
            .map(|i| IndexSnp {
                chrom_id: 0,
                pos_0b: 2 + 2 * i,
                alt_base: b"Gg"[usize::from(i >= n_h1)],
            })
            .collect();
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c".into(),
                seq: vec![b'A'; 128],
            }],
            &snps,
            &[],
        );
        let mut c = FxHashMap::default();
        let tag = record_vcf_snp_obs(
            &idx,
            0,
            &[AlignedSpan::new(0, 128, 128)],
            (alt_hits, frag_hp),
            &mut c,
        );
        (tag, c)
    }

    #[test]
    fn more_than_eight_het_snps_never_flip_the_haplotype() {
        // 7 H1 + 3 H2 sites, ALT at the 3 H2 sites: RefH2, ALT counted at the H2 sites only.
        let (tag, c) = obs(10, 7, 3, 0);
        assert_eq!(tag, HaplotypeTag::RefH2);
        assert_eq!((c[&(0, 2)], c[&(0, 20)]), ((1, 0), (0, 1)));
        // 6 H1 + 6 H2 sites, 6 ALT hits: ambiguous without hp, resolved via base-derived hp = 2.
        let (tag, c) = obs(12, 6, 6, 0);
        assert_eq!((tag, c.is_empty()), (HaplotypeTag::Unknown, true));
        let (tag, c) = obs(12, 6, 6, 2);
        assert_eq!((tag, c.len()), (HaplotypeTag::RefH2, 12));
        assert_eq!((c[&(0, 2)], c[&(0, 24)]), ((1, 0), (0, 1)));
        // 40 sites (beyond any fixed buffer), fragment from H2.
        assert_eq!(obs(40, 30, 10, 2).0, HaplotypeTag::RefH2);
    }

    /// R1 `[0,100)` and R2 `[50,150)`, one ALT hit each, phased hets at `snps`.
    fn dedup(snps: &[u32]) -> (usize, u16, AlignedSpan) {
        let snp = |&pos_0b: &u32| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base: b'G',
        };
        let snps: Vec<_> = snps.iter().map(snp).collect();
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c".into(),
                seq: vec![b'A'; 200],
            }],
            &snps,
            &[],
        );
        let (m1, m2) = (mate((0, 100), (0, 0)), mate((50, 150), (0, 0)));
        let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
        (spans[0], spans[1]) = (m1.spans[0], m2.spans[0]);
        let (n, dup) = dedup_mate_ase_spans(&idx, 0, (Some(&m1), Some(&m2)), &mut spans, 2);
        (n, dup, spans[n - 1])
    }

    #[test]
    fn ambiguous_mate_overlap_keeps_r1_spans_and_drops_all_r2_alt_hits() {
        // Overlap ALT is pinned (R1's one hit must be in the overlap): R2's tail kept, 1 dup hit.
        assert_eq!(
            dedup(&[60, 70, 120]),
            (2, 1, AlignedSpan::new(100, 150, 50))
        );
        // R1-only het makes the overlap ALT 0 or 1: keep R1's spans only and drop R2's ALT hit,
        // so the numerator never counts an overlap ALT twice nor a tail site without its hit.
        assert_eq!(
            dedup(&[20, 60, 70, 120]),
            (1, 1, AlignedSpan::new(0, 100, 100))
        );
    }

    #[test]
    fn partial_alt_count_across_phase_sets_is_not_oriented() {
        let snp = |pos_0b, alt_base| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base,
        };
        let ctg = IndexContig {
            name: "c".into(),
            seq: vec![b'A'; 64],
        };
        let mut idx =
            VariantSplicedIndex::build(&[ctg], &[snp(4, b'G'), snp(8, b'G'), snp(40, b'g')], &[]);
        idx.chroms[0].het_phase_sets = vec![(4, 100), (8, 100), (40, 200)];
        let (spans, mut c) = ([AlignedSpan::new(0, 64, 64)], FxHashMap::default());
        // One shared set would read 1 ALT as "the H2 site": RefH2. H2 of set 200 is not H2 of set 100.
        assert_eq!(
            record_vcf_snp_obs(&idx, 0, &spans, (1, 0), &mut c),
            HaplotypeTag::Unknown
        );
        assert!(c.is_empty());
        assert_eq!(
            record_vcf_snp_obs(&idx, 0, &spans, (0, 0), &mut c),
            HaplotypeTag::Unknown
        );
        assert_eq!(c.len(), 3); // all-REF is unambiguous: counted at every site
    }

    #[test]
    fn mate_hp_is_the_haplotype_of_the_carried_phased_alleles() {
        // Sites: 10 ALT on H1 (`1|0`), 30 ALT on H2 (`0|1`), 50 unphased; reference all `A`.
        let snp = |pos_0b, alt_base| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base,
        };
        let ctg = IndexContig {
            name: "c".into(),
            seq: vec![b'A'; 100],
        };
        let mut idx =
            VariantSplicedIndex::build(&[ctg], &[snp(10, b'G'), snp(30, b'g'), snp(50, b'G')], &[]);
        idx.chroms[0].unphased_het_snps = vec![50];
        let m = mate((0, 100), (0, 0));
        let hp = |idx: &VariantSplicedIndex, alts: &[usize]| {
            let mut raw = vec![b'A'; 100];
            for &p in alts {
                raw[p] = b'G';
            }
            mate_haplotype(
                &idx.chroms[0],
                &PackedRead2Bit::from_ascii(&raw, &[b'I'; 100]),
                &m,
            )
        };
        assert_eq!(hp(&idx, &[10]), (1, 1)); // H1 ALT + H1 REF at the H2 site
        assert_eq!(hp(&idx, &[30]), (2, 1)); // H2 ALT (old HP meant "carries an ALT": 1)
        assert_eq!(hp(&idx, &[10, 30]), (0, 0)); // alleles of both haplotypes
        assert_eq!(hp(&idx, &[10, 30, 50]), (0, 0));
        idx.chroms[0].het_phase_sets = vec![(10, 500), (30, 500)];
        assert_eq!(hp(&idx, &[30, 50]), (2, 500)); // unphased ALT never votes
        idx.chroms[0].het_phase_sets = vec![(10, 500), (30, 900)];
        assert_eq!(hp(&idx, &[10]), (0, 0)); // two phase sets
    }

    #[test]
    fn two_snp_trans_pe_fragments_count_both_haplotypes_and_drop_errors() {
        let snp = |pos_0b, alt_base| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base,
        };
        let ctg = IndexContig {
            name: "c".into(),
            seq: vec![b'A'; 200],
        };
        // Trans pair in one phase set: pos 20 is `1|0` (ALT on H1), pos 140 is `0|1` (ALT on H2).
        let idx = VariantSplicedIndex::build(&[ctg], &[snp(20, b'G'), snp(140, b'g')], &[]);
        let run_pe = |r1_alt: bool, r2_alt: bool, counts: &mut SnpCounts| -> HaplotypeTag {
            let (mut s1, mut s2) = (vec![b'A'; 100], vec![b'A'; 100]);
            if r1_alt {
                s1[20] = b'G';
            }
            if r2_alt {
                s2[40] = b'G';
            }
            let (p1, p2) = (
                PackedRead2Bit::from_ascii(&s1, &[b'I'; 100]),
                PackedRead2Bit::from_ascii(&s2, &[b'I'; 100]),
            );
            let (mut m1, mut m2) = (mate((0, 100), (0, 0)), mate((100, 200), (0, 0)));
            (m1.hp, m1.ps) = mate_haplotype(&idx.chroms[0], &p1, &m1);
            (m2.hp, m2.ps) = mate_haplotype(&idx.chroms[0], &p2, &m2);
            let hp = fragment_mate_hp((Some(&m1), Some(&m2)));
            let hits = u16::from(r1_alt) + u16::from(r2_alt);
            let spans = [m1.spans[0], m2.spans[0]];
            record_vcf_snp_obs(&idx, 0, &spans, (hits, hp), counts)
        };
        let mut c = FxHashMap::default();
        // H1 PE fragment (ALT at 20, REF at 140) and H2 PE fragment (REF at 20, ALT at 140).
        assert_eq!(run_pe(true, false, &mut c), HaplotypeTag::AltH1);
        assert_eq!((c[&(0, 20)], c[&(0, 140)]), ((0, 1), (1, 0)));
        assert_eq!(run_pe(false, true, &mut c), HaplotypeTag::RefH2);
        assert_eq!((c[&(0, 20)], c[&(0, 140)]), ((1, 1), (1, 1)));
        // Discordant 0-ALT and 2-ALT error fragments must be dropped without altering counts.
        assert_eq!(run_pe(false, false, &mut c), HaplotypeTag::Unknown);
        assert_eq!(run_pe(true, true, &mut c), HaplotypeTag::Unknown);
        assert_eq!((c[&(0, 20)], c[&(0, 140)]), ((1, 1), (1, 1)));
    }

    #[test]
    fn classify_long_haplotype_tracks_phase_set_and_rejects_cross_block_reads() {
        let mut ref_seq = Vec::with_capacity(200);
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        for _ in 0usize..200 {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            ref_seq.push(b"ACGT"[usize::try_from((s >> 32) & 3).unwrap_or(0)]);
        }
        let alt_at = |b: u8| if b == b'A' { b'G' } else { b'A' };
        let snp = |pos: u32| IndexSnp {
            chrom_id: 0,
            pos_0b: pos,
            alt_base: alt_at(ref_seq[pos as usize]),
        };
        let mk_aln = |end: u32| crate::aligner_long::LongReadAlignment {
            chrom_id: 0,
            start: 0,
            end,
            q_start: 0,
            q_end: end,
            is_rc: false,
            chain_score: 100,
            dp_score: 100,
            mapq: 60,
            nm: 1,
            is_secondary: false,
            haplotype: HaplotypeTag::Unknown,
            phase_set: 0,
            spans: vec![AlignedSpan {
                start: 0,
                end,
                matched_bases: u16::try_from(end).unwrap_or(u16::MAX),
            }],
            junctions: Vec::new(),
            cigar: Vec::new(),
        };
        let mut idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq.clone(),
            }],
            &[snp(30), snp(120)],
            &[],
        );
        idx.chroms[0].het_phase_sets = vec![(30, 500), (120, 900)];
        let mut h1_read = ref_seq;
        h1_read[30] = alt_at(h1_read[30]);
        h1_read[120] = alt_at(h1_read[120]);
        // Covering only SNP at 30 -> single phase block 500.
        assert_eq!(
            super::classify_long_haplotype(&idx.chroms[0], &h1_read[..80], &mk_aln(80)),
            (HaplotypeTag::AltH1, 500)
        );
        // Spanning both SNP 30 (PS=500) and SNP 120 (PS=900) -> Unknown, PS=0.
        assert_eq!(
            super::classify_long_haplotype(&idx.chroms[0], &h1_read, &mk_aln(200)),
            (HaplotypeTag::Unknown, 0)
        );
    }
}
