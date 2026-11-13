//! Per-fragment allele observations at `--vcf` het SNPs (short reads): site counts for gene ASE and
//! the fragment haplotype tag for junction ASE. Unphased (`0/1`) sites are counted but never orient
//! a fragment, because their ALT is stored on H1 only for alignment. Neither do sites from two
//! different VCF phase sets (`FORMAT/PS`), whose H1/H2 labels are unrelated.

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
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
            let hi = chr.het_snps.partition_point(|&p| p < sp.end);
            chr.het_snps[lo..hi].iter().map(|&p| {
                let h2 = chr
                    .alt_seq
                    .get(p as usize)
                    .is_some_and(u8::is_ascii_lowercase);
                (p, h2)
            })
        })
}

/// Record a fragment's `H1`/`H2` allele observation across overlapped VCF SNP sites.
pub(crate) fn record_vcf_snp_obs(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    spans: &[AlignedSpan],
    alt_hits: u16,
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
    let n_h1 = sites.clone().filter(|&(_, h2)| !h2).count();
    let n_h2 = k - n_h1;
    // A partial ALT count is resolved by haplotype orientation, which unphased sites lack, and
    // which sites from different phase sets do not share.
    let ps0 = sites.clone().next().map(|(p, _)| phase_set(chr, p));
    let unphased = sites.clone().any(|(p, _)| {
        chr.unphased_het_snps.binary_search(&p).is_ok() || Some(phase_set(chr, p)) != ps0
    });
    if unphased && hits != 0 && hits != k {
        return HaplotypeTag::Unknown;
    }
    for (pos_0b, alt_on_h2) in sites {
        let is_alt = match () {
            () if hits == 0 => Some(false),
            () if hits == k => Some(true),
            () if n_h1 != n_h2 && hits == n_h1 => Some(!alt_on_h2),
            () if n_h1 != n_h2 && hits == n_h2 => Some(alt_on_h2),
            () => None,
        };
        if let Some(a) = is_alt {
            let e = snp_counts.entry((chrom_id, pos_0b)).or_insert((0, 0));
            (e.0, e.1) = (e.0 + u32::from(!a), e.1 + u32::from(a));
        }
    }
    if unphased {
        HaplotypeTag::Unknown // site counts above, but no haplotype for the fragment
    } else if k > 1 && n_h1 != n_h2 && (hits == n_h1 || hits == n_h2) {
        [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from(hits == n_h1)]
    } else if ((n_h2 == 0) ^ (n_h1 == 0)) && (hits == 0 || hits == k) {
        [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from((hits > 0) ^ (n_h1 == 0))]
    } else {
        HaplotypeTag::Unknown
    }
}

#[cfg(test)]
mod tests {
    use rustc_hash::FxHashMap;

    use super::record_vcf_snp_obs;
    use crate::aligner::{HOM_ALT_FLAG, IndexContig, IndexSnp, VariantSplicedIndex};
    use crate::aligner_denovo::dedup_mate_ase_spans;
    use crate::aligner_mate::{MAX_MATE_SPANS, MateAlignment, count_overlapped_hom_alt_sites};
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
    fn obs(n: u32, n_h1: u32, alt_hits: u16) -> (HaplotypeTag, SnpCounts) {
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
        let tag = record_vcf_snp_obs(&idx, 0, &[AlignedSpan::new(0, 128, 128)], alt_hits, &mut c);
        (tag, c)
    }

    #[test]
    fn more_than_eight_het_snps_never_flip_the_haplotype() {
        // 7 H1 + 3 H2 sites, ALT at the 3 H2 sites: RefH2, ALT counted at the H2 sites only.
        let (tag, c) = obs(10, 7, 3);
        assert_eq!(tag, HaplotypeTag::RefH2);
        assert_eq!((c[&(0, 2)], c[&(0, 20)]), ((1, 0), (0, 1)));
        // 6 H1 + 6 H2 sites, 6 ALT hits: ambiguous, not AltH1 from a truncated 6+2 window.
        let (tag, c) = obs(12, 6, 6);
        assert_eq!((tag, c.is_empty()), (HaplotypeTag::Unknown, true));
        // 40 sites (beyond any fixed buffer), fragment from H2.
        assert_eq!(obs(40, 30, 10).0, HaplotypeTag::RefH2);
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
            record_vcf_snp_obs(&idx, 0, &spans, 1, &mut c),
            HaplotypeTag::Unknown
        );
        assert!(c.is_empty());
        assert_eq!(
            record_vcf_snp_obs(&idx, 0, &spans, 0, &mut c),
            HaplotypeTag::Unknown
        );
        assert_eq!(c.len(), 3); // all-REF is unambiguous: counted at every site
    }
}
