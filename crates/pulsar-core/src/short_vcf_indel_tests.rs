use super::*;

#[test]
fn left_normalize_handles_homopolymers_and_tandem_repeats() {
    // 4-bp T deletion right-aligned inside ACTTTTTTTTTTTG -> pos 1 (C), REF=CTTTT, ALT=C
    let r = b"ACTTTTTTTTTTTG";
    let got = left_normalize_indel(r, 7, b"TTTTT".to_vec(), b"T".to_vec());
    assert_eq!(got, Some((1, b"CTTTT".to_vec(), b"C".to_vec())));

    // 1-bp C insertion right-aligned inside ACCCCCT -> pos 0 (A), REF=A, ALT=AC
    let r2 = b"ACCCCCT";
    let got2 = left_normalize_indel(r2, 5, b"C".to_vec(), b"CC".to_vec());
    assert_eq!(got2, Some((0, b"A".to_vec(), b"AC".to_vec())));

    // 2-bp CA tandem-repeat deletion inside GCACACACT (pos 4..7 = ACA) -> pos 0 (G), REF=GCA, ALT=G
    let r3 = b"GCACACACT";
    let got3 = left_normalize_indel(r3, 4, b"ACA".to_vec(), b"A".to_vec());
    assert_eq!(got3, Some((0, b"GCA".to_vec(), b"G".to_vec())));
}

fn mk_snv(pos: u32, (r, a): (u8, u8), (rc, ac): (u32, u32), target: bool) -> ShortVcfRecord {
    ShortVcfRecord::new(
        (0, pos, r, a),
        (rc, ac, rc + ac),
        (GenotypeCall::Het, 40, [100, 0, 100]),
        target,
    )
}

#[test]
fn flag_chrom_rna_editing_tags_clustered_adar_and_skewed_wca_only() {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    let mut ref_seq = vec![b'G'; 300];
    // Canonical WCA at pos 150: ACA -> C>T
    ref_seq[149..152].copy_from_slice(b"ACA");
    // Canonical WCA at pos 200: TCA -> C>T (balanced 20/20 germline het -> must NOT flag)
    ref_seq[199..202].copy_from_slice(b"TCA");
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq,
        }],
        &[],
        &[],
    );
    let chr = &idx.chroms[0];
    let mut recs = vec![
        // Clustered ADAR A>G (3 within 60 bp) -> all 3 flagged
        mk_snv(10, (b'A', b'G'), (15, 15), false),
        mk_snv(35, (b'A', b'G'), (15, 15), false),
        mk_snv(60, (b'A', b'G'), (15, 15), false),
        // Skewed WCA C>T (5/50, AF=0.10, p << 1e-4) -> flagged
        mk_snv(150, (b'C', b'T'), (45, 5), false),
        // Balanced WCA C>T (25/50, AF=0.50) -> NOT flagged
        mk_snv(200, (b'C', b'T'), (25, 25), false),
        // Indexed --vcf target site at same skewed WCA -> NEVER flagged
        mk_snv(150, (b'C', b'T'), (45, 5), true),
    ];
    // Indel at pos 10 -> NEVER flagged
    let mut indel = mk_snv(10, (b'A', b'G'), (15, 15), false);
    indel.ref_allele = b"AT".to_vec();
    indel.alt_allele = b"A".to_vec();
    recs.push(indel);

    flag_chrom_rna_editing(chr, &mut recs);
    assert!(recs[0].is_rna_edit && recs[1].is_rna_edit && recs[2].is_rna_edit);
    assert!(recs[3].is_rna_edit, "skewed WCA should be tagged RNA_EDIT");
    assert!(!recs[4].is_rna_edit, "balanced het must remain PASS");
    assert!(!recs[5].is_rna_edit, "target site must never be tagged");
    assert!(!recs[6].is_rna_edit, "indels must never be tagged");
}

/// Read ends inside a `1/1` deletion give no SNV, unless the gap can also be placed beside the base.
#[test]
fn read_ends_show_no_snv_on_bases_that_a_hom_deletion_removes() {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    for (seq, (anchor, del), snv, kept) in [
        (
            "TTGCAGCTTAGACCATCCGTA",
            (4, "AGCTTAGAC"),
            (8, b'T', b'G'),
            0,
        ),
        ("TTGCACACACACAGTCCGTAA", (3, "CAC"), (4, b'A', b'T'), 1), // a CA repeat
    ] {
        let ctg = IndexContig {
            name: "chr1".into(),
            seq: seq.into(),
        };
        let idx = VariantSplicedIndex::build(&[ctg], &[], &[]);
        let mut indel = mk_snv(anchor, (b'A', b'A'), (0, 90), false);
        (indel.gt, indel.ref_allele) = (GenotypeCall::HomAlt, del.into());
        indel.alt_allele = del.as_bytes()[..1].to_vec();
        let (pos, rb, ab) = snv;
        let mut recs = vec![indel, mk_snv(pos, (rb, ab), (0, 9), false)];
        let ends = b"ACGT".map(|b| if b == ab { 9 } else { 0 });
        filter_indel_shadow_snvs(
            &idx.chroms,
            0,
            (
                [(pos, ends)].into_iter().peekable(),
                [(pos, ends)].into_iter().peekable(),
            ),
            &mut recs,
            |_, counts, _| (counts != [0; 4]).then(|| mk_snv(pos, (rb, ab), (0, 9), false)),
        );
        assert_eq!(recs.len(), 1 + kept, "{seq}: {recs:?}");
    }
}

/// Q7: three sites must lie within 100 bp together, not each within 100 bp of the middle one, and
/// homozygous calls neither count nor get the flag.
#[test]
fn adar_cluster_is_three_het_calls_within_100_bp() {
    let flagged = |sites: &[(u32, GenotypeCall)]| -> Vec<u32> {
        let mut recs: Vec<_> = (sites.iter())
            .map(|&(p, gt)| ShortVcfRecord {
                gt,
                ..mk_snv(p, (b'A', b'G'), (15, 15), false)
            })
            .collect();
        flag_chrom_rna_editing(&IndexedChrom::default(), &mut recs);
        let edits = recs.iter().filter(|r| r.is_rna_edit);
        edits.map(|r| r.pos_0b).collect()
    };
    let (het, hom) = (GenotypeCall::Het, GenotypeCall::HomAlt);
    assert_eq!(flagged(&[(5, het), (92, het), (178, het)]), [0u32; 0]);
    let four = [(5, het), (50, het), (105, het), (170, het)];
    assert_eq!(flagged(&four), [5, 50, 105]);
    assert_eq!(flagged(&[(5, hom), (50, hom), (70, hom)]), [0u32; 0]);
    assert_eq!(flagged(&[(5, het), (50, hom), (70, het)]), [0u32; 0]);
}

#[test]
fn extract_mate_indels_handles_del_and_stale_offset_without_looping() {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    use crate::realign::RealignTier;
    use crate::splicing::AlignedSpan;
    let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[],
    );
    let chr = &idx.chroms[0];
    let read = PackedRead2Bit::from_ascii(&ref_seq[..42], &[b'I'; 42]);
    let mut mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (0, 0, 0, 0),
        (2, 40),
        AlignedSpan::new(5, 45, 38),
    );
    (mate.indel_r_pos, mate.indel_delta) = (0, 2);
    let mut out = MateIndels::default();
    extract_mate_indels(
        chr,
        &mate,
        (&read, &[b'I'; 42]),
        &ShortVcfConfig::default(),
        &mut out,
    );
    assert_eq!(out, MateIndels::default());
    (mate.indel_r_pos, mate.indel_delta) = (12, 2);
    extract_mate_indels(
        chr,
        &mate,
        (&read, &[b'I'; 42]),
        &ShortVcfConfig::default(),
        &mut out,
    );
    assert_eq!((out.keys.len(), out.unresolved.len()), (1, 0));
    let k = &out.keys[0];
    assert_eq!((k.0.0, k.0.2.len(), k.0.3.len()), (0, 3, 1));
}

#[test]
fn left_shifted_homopolymer_del_is_hom_alt_and_snp_at_pos1_counts_as_non_del() {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    use crate::realign::RealignTier;
    use crate::short_vcf::ShortReadVcfAccumulator;
    use crate::splicing::AlignedSpan;
    // Homopolymer TTTTTT at 15..21 (anchor C at 14): 1-bp T del placed at g_pos=20 left-shifts to pos 14 (CT->C).
    let mut ref_seq = b"ACGTACGTACGTAGCTTTTTTACGTACGTACGTACGTACGTACGTACG".to_vec();
    ref_seq[14] = b'C';
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[],
    );
    let del_seq = [&ref_seq[..20], &ref_seq[21..41]].concat();
    let qual = vec![b'I'; del_seq.len()];
    let del_read = PackedRead2Bit::from_ascii(&del_seq, &qual);
    let mut del_mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, 0, 0, 0),
        (0, u16::try_from(del_seq.len()).unwrap_or(0)),
        AlignedSpan::new(0, 41, 40),
    );
    (del_mate.indel_r_pos, del_mate.indel_delta) = (20, 1);

    let mut acc = ShortReadVcfAccumulator::new();
    for _ in 0..12 {
        acc.observe_mate(&idx.chroms, &del_mate, &del_read, &qual);
    }
    let recs = acc.finish(&idx.chroms, &ShortVcfConfig::default());
    let d = recs.iter().find(|r| !r.ref_allele.is_empty()).expect("del");
    assert_eq!(
        (d.pos_0b, d.ref_allele.as_slice(), d.alt_allele.as_slice()),
        (14, b"CT".as_slice(), b"C".as_slice())
    );
    assert_eq!(
        (d.ref_count, d.alt_count, d.depth, d.gt),
        (0, 12, 12, GenotypeCall::HomAlt)
    );

    // Add 12 non-deletion reads carrying a SNP (T->A) at pos 15 (norm_pos + 1): must yield Het 12/12.
    let mut snp_seq = ref_seq[..40].to_vec();
    snp_seq[15] = b'A';
    let snp_read = PackedRead2Bit::from_ascii(&snp_seq, &qual);
    let snp_mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (1, 0, 0, 0),
        (0, u16::try_from(snp_seq.len()).unwrap_or(0)),
        AlignedSpan::new(0, 40, 40),
    );
    for _ in 0..12 {
        acc.observe_mate(&idx.chroms, &snp_mate, &snp_read, &qual);
    }
    let recs2 = acc.finish(&idx.chroms, &ShortVcfConfig::default());
    let d2 = recs2
        .iter()
        .find(|r| !r.ref_allele.is_empty())
        .expect("het del");
    assert_eq!(
        (d2.ref_count, d2.alt_count, d2.depth, d2.gt),
        (12, 12, 24, GenotypeCall::Het)
    );
}

fn run_sj_indel_case(
    chr: &IndexedChrom,
    ref_seq: &[u8],
    (delta, r_off, anchor_l, junc_acc): (i8, u16, u16, u32),
    mutate_pos: Option<usize>,
) -> usize {
    use crate::realign::RealignTier;
    use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};
    let sp0_start = 100 - u32::from(anchor_l);
    let mut seq = [
        &ref_seq[sp0_start as usize..100],
        &ref_seq[junc_acc as usize..junc_acc as usize + 40],
    ]
    .concat();
    let ro = usize::from(r_off);
    if delta > 0 {
        seq.drain(ro..ro + usize::try_from(delta).unwrap_or(0));
    } else {
        seq.splice(
            ro..ro,
            std::iter::repeat_n(b'A', usize::try_from(-delta).unwrap_or(0)),
        );
    }
    if let Some(mp) = mutate_pos {
        seq[mp] = if seq[mp] == b'A' { b'C' } else { b'A' };
    }
    let qual = vec![b'I'; seq.len()];
    let read = PackedRead2Bit::from_ascii(&seq, &qual);
    let mut mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, 0, 0, 0),
        (0, u16::try_from(seq.len()).unwrap_or(0)),
        AlignedSpan::new(sp0_start, 100, anchor_l),
    );
    mate.spans[1] = AlignedSpan::new(junc_acc, junc_acc + 40, 40);
    mate.span_cnt = 2;
    mate.junctions[0] = CandidateJunction::new(100, junc_acc, anchor_l, 40, SpliceStrand::Forward);
    mate.junc_cnt = 1;
    (mate.indel_r_pos, mate.indel_delta) = (r_off, delta);
    let mut out = MateIndels::default();
    extract_mate_indels(
        chr,
        &mate,
        (&read, &qual),
        &ShortVcfConfig::default(),
        &mut out,
    );
    out.keys.len()
}

/// #407/#421: Non-3n deletions 1..4 bp from an annotated GTF junction with >= 15 bp anchors and
/// clean flanks are recovered; insertions, 3n (NAGNAG), unannotated junctions, short/noisy flanks,
/// and deletions whose right edge reaches the splice boundary stay blocked.
#[test]
fn non_3n_gtf_splice_adjacent_indel_recovers_with_zero_nagnag_3d_fp() {
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::splicing::SpliceStrand;
    let ref_seq: Vec<u8> = (0..400usize).map(|i| b"ACGT"[(i * 5 + 1) & 3]).collect();
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(50, 100), (200, 260)],
    };
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[tx],
    );
    let chr = &idx.chroms[0];
    // 2 bp after GTF acceptor (202): 2D (non-3n) with clean >= 15 bp flanks -> RECOVERED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (2, 32, 30, 200), None), 1);
    // 2 bp before GTF donor (98, [98,99) leaves 1 bp at 99): 1D (non-3n) -> RECOVERED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (1, 28, 30, 200), None), 1);
    // 4 bp before GTF donor (96, [96,100) touches donor 100): interval reaches sp.end -> BLOCKED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (4, 26, 30, 200), None), 0);
    // 2 bp after GTF acceptor (202): 2I (insertion, delta < 0) -> BLOCKED (H-B1 fix)!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (-2, 32, 30, 200), None), 0);
    // 2 bp after GTF acceptor (202): 3D / 3I (NAGNAG 3n) -> BLOCKED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (3, 32, 30, 200), None), 0);
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (-3, 32, 30, 200), None), 0);
    // Short anchor (< 15 bp, anchor=14): 2D blocked!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (2, 16, 14, 200), None), 0);
    // Noisy flank (1 mismatch 5 bp left of deletion): 2D blocked!
    assert_eq!(
        run_sj_indel_case(chr, &ref_seq, (2, 32, 30, 200), Some(27)),
        0
    );
    // Unannotated junction (acceptor=203 instead of GTF 200): 2D blocked!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (2, 32, 30, 203), None), 0);
    // Clean-flank non-alt-splice 1-bp insertion 2 bp after GTF acceptor (202): RECOVERED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (-1, 32, 30, 200), None), 1);
}

#[test]
fn alt_splice_matching_1bp_insertions_stay_blocked_at_donor_and_acceptor() {
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::splicing::SpliceStrand;
    let base: Vec<u8> = (0..400usize).map(|i| b"ACGT"[(i * 5 + 1) & 3]).collect();
    let check = |patch: std::ops::Range<usize>, r_off: u16| {
        let mut seq = base.clone();
        seq[patch].fill(b'A');
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: seq.clone(),
            }],
            &[],
            &[IndexTranscript {
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons: vec![(50, 100), (200, 260)],
            }],
        );
        run_sj_indel_case(&idx.chroms[0], &seq, (-1, r_off, 30, 200), None)
    };
    // Acceptor-side (ref[199..202] == "AAA") and donor-side (ref[98..101] == "AAA") blocked!
    assert_eq!(check(199..202, 32), 0);
    assert_eq!(check(98..101, 28), 0);
}

/// #421 review fix: an acceptor-boundary homopolymer deletion right-slides `g_pos` by `slide`
/// bases and must advance `r_pos` by `slide` so `has_clean_flanks` stays in register.
#[test]
fn acceptor_homopolymer_del_right_slides_in_register_for_clean_flanks() {
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::splicing::SpliceStrand;
    let mut ref_seq: Vec<u8> = (0..400usize).map(|i| b"ACGT"[(i * 5 + 1) & 3]).collect();
    // 4-bp T homopolymer at acceptor 200..204 (1D at g_pos=200 slides +3 bp to g_pos=203, < 5 bp from SJ).
    ref_seq[199] = b'C';
    ref_seq[200..204].copy_from_slice(b"TTTT");
    ref_seq[204] = b'G';
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(50, 100), (200, 260)],
    };
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[tx],
    );
    let chr = &idx.chroms[0];
    // Clean flanks around slid deletion (r_off=30 -> slid_r=33, g_pos=203): RECOVERED!
    assert_eq!(run_sj_indel_case(chr, &ref_seq, (1, 30, 30, 200), None), 1);
    // Mismatch inside 15-bp right flank of slid deletion (pos 38 = slid_r + 5): BLOCKED!
    assert_eq!(
        run_sj_indel_case(chr, &ref_seq, (1, 30, 30, 200), Some(38)),
        0
    );
}

fn adar_and_clipped_end_fixture() -> (
    crate::aligner::VariantSplicedIndex,
    crate::short_vcf::ShortReadVcfAccumulator,
) {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    use crate::realign::RealignTier;
    use crate::short_vcf::ShortReadVcfAccumulator;
    use crate::splicing::AlignedSpan;

    let mut ref_seq = vec![b'C'; 220];
    (ref_seq[42], ref_seq[142]) = (b'G', b'G');
    for p in [60, 80, 100] {
        ref_seq[p] = b'A';
    }
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[],
    );
    let mut acc = ShortReadVcfAccumulator::new();
    let qual = vec![b'I'; 80];
    let mut add = |clip: u16, g_start: u32, seq: &[u8]| {
        let aln = 80 - clip;
        let m = MateAlignment::single_span(
            (0, false, RealignTier::Tier0HammingVcf),
            (1, 1, 0, u8::try_from(clip).unwrap_or(0)),
            (clip, 80),
            AlignedSpan::new(g_start, g_start + u32::from(aln), aln),
        );
        let r = PackedRead2Bit::from_ascii(seq, &qual);
        for _ in 0..10 {
            acc.observe_mate(&idx.chroms, &m, &r, &qual);
        }
    };
    let mut tss_alt = ref_seq[40..120].to_vec();
    tss_alt[2] = b'T';
    add(0, 40, &tss_alt);
    add(0, 40, &ref_seq[40..120]);
    let mut adar_seq = [&b"TTTTTT"[..], &ref_seq[58..132]].concat();
    for o in [8, 28, 48] {
        adar_seq[o] = b'G';
    }
    add(6, 58, &adar_seq);
    add(0, 55, &ref_seq[55..135]);
    let mut fp_seq = [&b"TTTTTTTT"[..], &ref_seq[140..212]].concat();
    fp_seq[10] = b'T';
    add(8, 140, &fp_seq);
    add(0, 130, &ref_seq[130..210]);
    (idx, acc)
}

/// #407: Post-ADAR clipped-end `LowGQ` flags SNVs supported primarily by bases within 8 bp of a
/// `>= 3` bp soft clip, while preserving unclipped TSS/TES SNPs and ADAR `RNA_EDIT` clusters.
#[test]
fn post_adar_clipped_end_low_gq_preserves_tss_tes_and_adar_clusters() {
    let (idx, acc) = adar_and_clipped_end_fixture();
    let recs = acc.finish(&idx.chroms, &ShortVcfConfig::default());
    let at = |p: u32| recs.iter().find(|r| r.pos_0b == p).expect("record");
    assert!(!at(42).is_low_gq && !at(42).is_rna_edit);
    for p in [60, 80, 100] {
        assert!(at(p).is_rna_edit && !at(p).is_low_gq);
    }
    assert!(at(142).is_low_gq && !at(142).is_rna_edit);
}

#[test]
fn toggling_adar_and_clipped_end_filters_disables_flags_deterministically() {
    fn find_at(recs: &[ShortVcfRecord], p: u32) -> &ShortVcfRecord {
        recs.iter().find(|r| r.pos_0b == p).expect("record")
    }
    let (idx, acc) = adar_and_clipped_end_fixture();
    let no_adar = acc.finish(
        &idx.chroms,
        &ShortVcfConfig {
            adar_filter: false,
            ..ShortVcfConfig::default()
        },
    );
    for p in [60, 80, 100] {
        assert!(!find_at(&no_adar, p).is_rna_edit);
    }
    assert!(find_at(&no_adar, 142).is_low_gq);

    let no_clip = acc.finish(
        &idx.chroms,
        &ShortVcfConfig {
            clipped_end_filter: false,
            ..ShortVcfConfig::default()
        },
    );
    for p in [60, 80, 100] {
        assert!(find_at(&no_clip, p).is_rna_edit);
    }
    assert!(!find_at(&no_clip, 142).is_low_gq);
}
