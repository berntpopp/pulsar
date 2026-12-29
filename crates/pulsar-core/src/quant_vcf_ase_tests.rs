use super::{
    GenePhaseCounts, SiteCounts, count_overlapped_hom_alt_sites, fragment_haplotype,
    mate_haplotype, observe_fragment_alleles, tally_gene_phase,
};
use crate::aligner::{HOM_ALT_FLAG, IndexContig, IndexSnp, VariantSplicedIndex};
use crate::aligner_mate::MateAlignment;
use crate::quant::{GeneQuantIndex, QuantTranscript};
use crate::realign::RealignTier;
use crate::seq::{PackedRead2Bit, mix64};
use crate::splicing::{AlignedSpan, HaplotypeTag, SpliceStrand};

fn mate(span: (u32, u32), indel: (u16, i8)) -> MateAlignment {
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

fn index(len: usize, snps: &[(u32, u8)]) -> VariantSplicedIndex {
    let snps: Vec<_> = (snps.iter())
        .map(|&(pos_0b, alt_base)| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base,
        })
        .collect();
    let ctg = IndexContig {
        name: "c".into(),
        seq: vec![b'A'; len],
    };
    VariantSplicedIndex::build(&[ctg], &snps, &[])
}

/// A 100-bp read of the all-`A` reference from `start` with `(pos, base, qual)` changes.
fn read_at(start: u32, edits: &[(u32, u8, u8)]) -> (MateAlignment, PackedRead2Bit, Vec<u8>) {
    let (mut seq, mut qual) = (vec![b'A'; 100], vec![b'I'; 100]);
    for &(pos, base, q) in edits.iter().filter(|e| (start..start + 100).contains(&e.0)) {
        let i = (pos - start) as usize;
        (seq[i], qual[i]) = (base, q);
    }
    let read = PackedRead2Bit::from_ascii(&seq, &qual);
    (mate((start, start + 100), (0, 0)), read, qual)
}

type TestMate = (MateAlignment, PackedRead2Bit, Vec<u8>);

/// Observe one fragment; returns its haplotype and phased-vote count.
fn observe(
    idx: &VariantSplicedIndex,
    (m1, m2): (&TestMate, &TestMate),
    counts: &mut SiteCounts,
) -> (HaplotypeTag, usize) {
    let reads = ((m1.1, &m1.2[..], None), (m2.1, &m2.2[..], None));
    let votes = observe_fragment_alleles(idx, (Some(&m1.0), Some(&m2.0)), &reads, counts);
    (fragment_haplotype(&votes), votes.len())
}

#[test]
fn many_het_snps_are_counted_from_the_carried_alleles() {
    // 40 phased sites, the last 10 with ALT on H2: an H2 fragment carries ALT at those 10 only.
    let snps: Vec<(u32, u8)> = (0..40)
        .map(|i| (2 + 2 * i, b"Gg"[usize::from(i >= 30)]))
        .collect();
    let idx = index(300, &snps);
    let edits: Vec<_> = (30..40).map(|i| (2 + 2 * i, b'G', b'I')).collect();
    let mut c = SiteCounts::default();
    let (r1, r2) = (read_at(0, &edits), read_at(150, &[]));
    let got = observe(&idx, (&r1, &r2), &mut c);
    assert_eq!((got, c.len()), ((HaplotypeTag::RefH2, 40), 40));
    assert_eq!((c[&(0, 2)], c[&(0, 80)]), ([1, 0, 0], [0, 1, 0]));
}

/// Q5: only the REF and ALT bases are alleles; `N`, a third base and a low-quality base are not REF.
#[test]
fn third_allele_n_and_low_quality_bases_are_no_observation() {
    let idx = index(300, &[(20, b'G'), (40, b'G'), (60, b'G'), (80, b'G')]);
    let bad = [
        (20, b'T', b'I'),
        (40, b'N', b'!'),
        (60, b'G', b'+'),
        (80, b'G', b'I'),
    ];
    let mut c = SiteCounts::default();
    let (r1, r2) = (read_at(0, &bad), read_at(150, &[]));
    assert_eq!(observe(&idx, (&r1, &r2), &mut c), (HaplotypeTag::AltH1, 1));
    assert_eq!(c.into_iter().collect::<Vec<_>>(), [((0, 80), [0, 1, 0])]);
}

/// Mates over the same site are one observation: agreeing bases count once, a conflict goes to a
/// base at least 10 Phred better and is dropped otherwise.
#[test]
fn overlapping_mates_count_a_site_once() {
    let idx = index(300, &[(60, b'G'), (120, b'G')]);
    let run = |e1: (u8, u8), e2: (u8, u8)| {
        let mut c = SiteCounts::default();
        let (r1, r2) = (
            read_at(0, &[(60, e1.0, e1.1)]),
            read_at(50, &[(60, e2.0, e2.1)]),
        );
        observe(&idx, (&r1, &r2), &mut c);
        assert_eq!(c[&(0, 120)], [1, 0, 0]); // R2 only
        c.get(&(0, 60)).copied()
    };
    assert_eq!(run((b'G', b'I'), (b'G', b'I')), Some([0, 1, 0]));
    assert_eq!(run((b'G', b'I'), (b'A', b'7')), Some([0, 1, 0]));
    assert_eq!(run((b'G', b'I'), (b'A', b'I')), None);
}

/// `1|2`: the other haplotype carries the second ALT, and REF is on neither.
#[test]
fn second_alt_is_the_other_haplotype() {
    let mut idx = index(300, &[(60, b'G')]);
    idx.chroms[0].het_second_alts = vec![(60, b'T')];
    let mut c = SiteCounts::default();
    let mut run = |b| {
        let (r1, r2) = (read_at(0, &[(60, b, b'I')]), read_at(150, &[]));
        observe(&idx, (&r1, &r2), &mut c)
    };
    assert_eq!(run(b'G'), (HaplotypeTag::AltH1, 1));
    assert_eq!(run(b'T'), (HaplotypeTag::RefH2, 1));
    assert_eq!(run(b'A'), (HaplotypeTag::Unknown, 0));
    assert_eq!(c[&(0, 60)], [1, 1, 1]);
}

#[test]
fn votes_in_two_phase_sets_are_not_oriented() {
    let mut idx = index(300, &[(4, b'G'), (8, b'G'), (40, b'g')]);
    idx.chroms[0].het_phase_sets = vec![(4, 100), (8, 100), (40, 200)];
    let mut c = SiteCounts::default();
    let (r1, r2) = (read_at(0, &[(4, b'G', b'I')]), read_at(150, &[]));
    assert_eq!(
        observe(&idx, (&r1, &r2), &mut c),
        (HaplotypeTag::Unknown, 3)
    );
    assert_eq!(c.len(), 3);
}

/// Q1: a fragment counts once per gene and phase set, by majority, and not at all on a tie.
#[test]
fn gene_tally_counts_a_fragment_once_per_phase_set() {
    let tx = QuantTranscript {
        transcript_id: "T".into(),
        gene_id: "G".into(),
        gene_name: "G".into(),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(0, 100), (200, 300)],
    };
    let quant = GeneQuantIndex::build(1, &[tx]);
    let mut c = GenePhaseCounts::default();
    // three sites of set 7 (2 H1, 1 H2), one of set 9 (H2)
    let votes = [
        (10, 7, true),
        (20, 7, true),
        (210, 7, false),
        (250, 9, false),
    ];
    tally_gene_phase(&quant, 0, &votes, &mut c);
    assert_eq!((c[&(0, 7)], c[&(0, 9)], c.len()), ((1, 0), (0, 1), 2));
    tally_gene_phase(&quant, 0, &[(10, 7, true), (210, 7, false)], &mut c); // tie
    tally_gene_phase(&quant, 0, &[(900, 7, true)], &mut c); // outside
    assert_eq!((c[&(0, 7)], c.len()), ((1, 0), 2));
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
fn trans_phased_pair_counts_both_haplotypes_and_leaves_recombinants_untagged() {
    // Trans pair in one phase set: pos 20 is `1|0` (ALT on H1), pos 140 is `0|1` (ALT on H2).
    let idx = index(300, &[(20, b'G'), (140, b'g')]);
    let mut c = SiteCounts::default();
    let mut run = |r1_alt: bool, r2_alt: bool| {
        let base = |alt| if alt { b'G' } else { b'A' };
        let r1 = read_at(0, &[(20, base(r1_alt), b'I')]);
        let r2 = read_at(100, &[(140, base(r2_alt), b'I')]);
        observe(&idx, (&r1, &r2), &mut c).0
    };
    assert_eq!(run(true, false), HaplotypeTag::AltH1);
    assert_eq!(run(false, true), HaplotypeTag::RefH2);
    // A base error leaves one allele of each haplotype: no tag, but each site still counts its base.
    assert_eq!(run(false, false), HaplotypeTag::Unknown);
    assert_eq!(run(true, true), HaplotypeTag::Unknown);
    assert_eq!((c[&(0, 20)], c[&(0, 140)]), ([2, 2, 0], [2, 2, 0]));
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
        num_hits: 1,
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

#[test]
fn classify_long_haplotype_handles_dense_cis_and_trans_hets_within_5bp() {
    let (mut ref_seq, mut s) = (Vec::with_capacity(120), 0x517c_c1b7_2722_0a95u64);
    for _ in 0..120 {
        s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        ref_seq.push(b"ACGT"[usize::try_from((s >> 32) & 3).unwrap_or(0)]);
    }
    let alt = |b: u8| if b == b'A' { b'G' } else { b'A' };
    let snp = |pos_0b, alt_base| IndexSnp {
        chrom_id: 0,
        pos_0b,
        alt_base,
    };
    let aln = crate::aligner_long::LongReadAlignment {
        end: 120,
        q_end: 120,
        spans: vec![AlignedSpan::new(0, 120, 120)],
        ..Default::default()
    };
    for trans in [false, true] {
        let a53 = alt(ref_seq[53]);
        let snps = [
            snp(48, alt(ref_seq[48]) | 0x80),
            snp(50, alt(ref_seq[50])),
            snp(53, if trans { a53.to_ascii_lowercase() } else { a53 }),
        ];
        let ctg = IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        };
        let mut idx = VariantSplicedIndex::build(&[ctg], &snps, &[]);
        idx.chroms[0].het_phase_sets = vec![(50, 100), (53, 100)];
        let (mut h1, mut h2) = (ref_seq.clone(), ref_seq.clone());
        (h1[48], h2[48], h1[50]) = (alt(ref_seq[48]), alt(ref_seq[48]), alt(ref_seq[50]));
        if trans {
            h2[53] = a53;
        } else {
            h1[53] = a53;
        }
        assert_eq!(
            super::classify_long_haplotype(&idx.chroms[0], &h1, &aln),
            (HaplotypeTag::AltH1, 100)
        );
        assert_eq!(
            super::classify_long_haplotype(&idx.chroms[0], &h2, &aln),
            (HaplotypeTag::RefH2, 100)
        );
    }
}

/// `> 192` bp mates come as FASTQ bytes in read orientation: same observations as packed reads.
#[test]
fn ascii_reads_count_like_packed_reads() {
    let idx = index(300, &[(20, b'G'), (60, b'G'), (70, b'G'), (200, b'G')]);
    let edits = [
        (20, b'G', b'I'),
        (60, b'G', b'#'),
        (70, b'C', b'I'),
        (200, b'G', b'I'),
    ];
    let (r1, r2) = (read_at(0, &edits), read_at(150, &edits));
    let mut packed = SiteCounts::default();
    assert_eq!(
        observe(&idx, (&r1, &r2), &mut packed),
        (HaplotypeTag::AltH1, 2)
    );

    let ascii = |start: u32| {
        let mut s = vec![b'a'; 100]; // soft-masked FASTQ bases are accepted
        for &(pos, b, _) in edits.iter().filter(|e| (start..start + 100).contains(&e.0)) {
            s[(pos - start) as usize] = b;
        }
        s
    };
    let (s1, mut s2, mut q2, mut m2) = (ascii(0), ascii(150), r2.2.clone(), r2.0);
    s2.reverse();
    for b in &mut s2 {
        *b = b"TGCA"[b"ACGT"
            .iter()
            .position(|c| *c == b.to_ascii_uppercase())
            .unwrap()];
    }
    q2.reverse();
    m2.is_rc = true;
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let reads = (
        (empty, &r1.2[..], Some(&s1[..])),
        (empty, &q2[..], Some(&s2[..])),
    );
    let mut long = SiteCounts::default();
    observe_fragment_alleles(&idx, (Some(&r1.0), Some(&m2)), &reads, &mut long);
    assert_eq!(long, packed);
}
