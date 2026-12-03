use pulsar_core::aligner::{
    AlignConfig, HOM_ALT_FLAG, IndexContig, IndexSnp, IndexTranscript, MateAlignment,
    PairedStreamState, RefAltCacheBlock, VariantSplicedIndex, align_long_batch,
    align_long_batch_with_phasing, align_long_read, align_pair_mates, align_paired_batch,
};
use pulsar_core::index::{ProbeQuery, build_hash_index_from_seeds, probe_batch_sync};
use pulsar_core::phasing::{AsjClass, PhasingConfig, VariantClass};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splice_refine::score_splice_motif_pwm;
use pulsar_core::splicing::{AlignedSpan, HaplotypeTag, SpliceStrand};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn build_ctg(seq: Vec<u8>, snps: &[IndexSnp], txs: &[IndexTranscript]) -> VariantSplicedIndex {
    VariantSplicedIndex::build(
        &[IndexContig {
            name: "c1".into(),
            seq,
        }],
        snps,
        txs,
    )
}

const fn tx_fwd(exons: Vec<(u32, u32)>) -> IndexTranscript {
    IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons,
    }
}

const fn snp0(pos_0b: u32, alt_base: u8) -> IndexSnp {
    IndexSnp {
        chrom_id: 0,
        pos_0b,
        alt_base,
    }
}

#[test]
fn end_to_end_variant_spliced_aligner_maps_exonic_annotated_vcf_and_denovo_junctions() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5055_4C53_4152);
    let mut ref_seq: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for &(d, a) in &[(2_000usize, 3_500usize), (3_700, 5_200), (8_000, 9_200)] {
        ref_seq[d..d + 2].copy_from_slice(b"GT");
        ref_seq[a - 2..a].copy_from_slice(b"AG");
    }
    let alt_1960 = if ref_seq[1_960] == b'A' { b'G' } else { b'A' };
    let alt_3530 = if ref_seq[3_530] == b'C' { b'T' } else { b'C' };
    let mut alt_seq = ref_seq.clone();
    (alt_seq[1_960], alt_seq[3_530]) = (alt_1960, alt_3530);
    let snps = [snp0(1_960, alt_1960), snp0(3_530, alt_3530)];
    let txs = [tx_fwd(vec![(1_500, 2_000), (3_500, 3_700), (5_200, 6_000)])];
    let index = build_ctg(ref_seq.clone(), &snps, &txs);

    let pairs = synthesize_test_pairs(&ref_seq, &alt_seq);
    let summary = align_paired_batch(&index, &pairs, &AlignConfig::default());
    assert_eq!(
        (summary.total_fragments, summary.mapped_fragments),
        (pairs.len(), pairs.len())
    );
    assert!(summary.vcf_alt_phased_fragments >= 16);

    let ann_junc = summary
        .jaccard_rows
        .iter()
        .find(|r| r.key.donor_pos() == 2_000 && r.key.acceptor_pos() == 3_500);
    assert!(ann_junc.is_some_and(|r| r.split_count == 16 && r.h1_alt_count == 16));

    let denovo_junc = summary
        .jaccard_rows
        .iter()
        .find(|r| r.key.donor_pos() == 8_000 && r.key.acceptor_pos() == 9_200);
    assert!(denovo_junc.is_some_and(|r| r.split_count == 16));
}

fn synthesize_test_pairs(ref_seq: &[u8], alt_seq: &[u8]) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let q = [b'I'; 150];
    let mut pairs = Vec::with_capacity(64);
    for i in 0..16usize {
        let (s1, s2, l1, l2) = (1_550 + i * 4, 1_920 + i * 2, 65 + i * 2, 60 + i * 2);
        pairs.push((
            PackedRead2Bit::from_ascii(&ref_seq[s1..s1 + 150], &q),
            PackedRead2Bit::from_ascii(&ref_seq[s1 + 120..s1 + 270], &q).revcomp(),
        ));
        let j1 = [
            &alt_seq[2_000 - l1..2_000],
            &alt_seq[3_500..3_500 + (150 - l1)],
        ]
        .concat();
        pairs.push((
            PackedRead2Bit::from_ascii(&j1, &q),
            PackedRead2Bit::from_ascii(&alt_seq[3_520..3_670], &q).revcomp(),
        ));
        pairs.push((
            PackedRead2Bit::from_ascii(&ref_seq[s2..s2 + 150], &q),
            PackedRead2Bit::from_ascii(&ref_seq[s2 + 40..s2 + 190], &q).revcomp(),
        ));
        let j2 = [
            &ref_seq[8_000 - l2..8_000],
            &ref_seq[9_200..9_200 + (150 - l2)],
        ]
        .concat();
        pairs.push((
            PackedRead2Bit::from_ascii(&j2, &q),
            PackedRead2Bit::from_ascii(&ref_seq[9_210..9_360], &q).revcomp(),
        ));
    }
    pairs
}

#[test]
fn rescues_short_gtf_overhang_interior_deletion_with_adapters_and_b_tail() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2026_1102);
    let mut ref_seq: Vec<u8> = (0..10_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    ref_seq[2_500..2_502].copy_from_slice(b"GT");
    ref_seq[4_098..4_100].copy_from_slice(b"AG");

    let txs = [tx_fwd(vec![(2_000, 2_500), (4_100, 4_600)])];
    let index = build_ctg(ref_seq.clone(), &[], &txs);

    let r1_splice = [
        &ref_seq[2_411..2_500],
        &ref_seq[4_100..4_111],
        b"GGGGGGGGGG",
    ]
    .concat();
    let q_splice = [&[b'I'; 100][..], &[b'#'; 10][..]].concat();
    let r2_splice = PackedRead2Bit::from_ascii(&ref_seq[4_140..4_240], &[b'I'; 100]).revcomp();

    let r1_del = [
        &ref_seq[6_000..6_075],
        &ref_seq[6_081..6_139],
        b"AGATCGGAAGAGCAC",
    ]
    .concat();
    let mate_rc = PackedRead2Bit::from_ascii(&ref_seq[6_160..6_290], &[b'I'; 130]).revcomp();
    let r2_raw = [b"ATAGATCTCG".as_slice(), &mate_rc.to_ascii()].concat();

    let pairs = vec![
        (PackedRead2Bit::from_ascii(&r1_splice, &q_splice), r2_splice),
        (
            PackedRead2Bit::from_ascii(&r1_del, &[b'I'; 148]),
            PackedRead2Bit::from_ascii(&r2_raw, &[b'I'; 140]),
        ),
    ];
    let summary = align_paired_batch(&index, &pairs, &AlignConfig::default());
    assert_eq!(summary.mapped_fragments, 2);

    let loc_a = summary.loci[0].expect("short-overhang GTF splice with Q2 tail must map");
    assert!(loc_a.is_spliced);
    assert_eq!(loc_a.start, 2_411);

    let loc_b = summary.loci[1].expect("6-bp deletion with TruSeq/Nextera adapters must map");
    assert!(!loc_b.is_spliced);
    assert!((6_000..=6_002).contains(&loc_b.start));
    assert!((6_288..=6_290).contains(&loc_b.end));
}

#[test]
fn de_novo_intron_penalty_prevents_inter_repeat_chimeric_splicing_and_caps_high_copy_tags() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x9950_5A45);
    let bases = *b"ACGT";
    let mut ref_seq: Vec<u8> = (0..16_000).map(|_| bases[rng.gen_range(0..4)]).collect();

    // Build an Alu-like 96-bp template with an internal GT..AG motif around base 54
    let mut alu = ref_seq[1_000..1_096].to_vec();
    alu[54..56].copy_from_slice(b"GT");
    alu[52..54].copy_from_slice(b"AG");

    // True contiguous locus at 3_000 has 4 substitutions relative to read `alu` (score = 4)
    let mut true_copy = alu.clone();
    for &p in &[4usize, 35, 66, 92] {
        true_copy[p] = if true_copy[p] == b'A' { b'C' } else { b'A' };
    }
    ref_seq[3_000..3_096].copy_from_slice(&true_copy);

    // Paralogous Repeat A at 5_000 matches 5' [0..54) with 1 sub, diverges on 3' [54..96) (6 subs)
    let mut rep_a = alu.clone();
    for &p in &[20usize, 58, 64, 70, 76, 82, 88] {
        rep_a[p] = if rep_a[p] == b'G' { b'T' } else { b'G' };
    }
    ref_seq[5_000..5_096].copy_from_slice(&rep_a);

    // Paralogous Repeat B at 12_000 diverges on 5' [0..54) (6 subs), matches 3' [54..96) with 1 sub
    let mut rep_b = alu.clone();
    for &p in &[6usize, 12, 18, 24, 30, 36, 78] {
        rep_b[p] = if rep_b[p] == b'C' { b'A' } else { b'C' };
    }
    ref_seq[12_000..12_096].copy_from_slice(&rep_b);
    for b in &mut ref_seq[1_000..1_096] {
        *b = b'N';
    }
    let index = build_ctg(ref_seq, &[], &[]);
    let r1 = PackedRead2Bit::from_ascii(&alu, &[b'I'; 96]);
    let summary = align_paired_batch(&index, &[(r1, r1.revcomp())], &AlignConfig::default());
    let loc = summary.loci[0].expect("contiguous repeat locus must map");
    assert_eq!((!loc.is_spliced, loc.start, loc.end), (true, 3_000, 3_096));

    let poly_seeds: Vec<(u64, u8, u32, bool)> = (0..512u32)
        .map(|i| (0xDEAD_BEEF_CAFE_1234, 0, i * 4, false))
        .collect();
    let hi = build_hash_index_from_seeds(&poly_seeds, 10);
    assert_eq!(hi.overflow.len(), 4);
    let hits = probe_batch_sync(&hi, &[ProbeQuery::new(0xDEAD_BEEF_CAFE_1234, 0, true)]);
    assert_eq!(hits[0].len(), 34);
}

#[test]
fn canonical_junction_windows_deduplicate_staggered_tss_isoforms() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xCA10_2026);
    let ref_seq: Vec<u8> = (0..8_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let txs = [
        vec![(1_200, 2_000), (3_500, 3_700), (5_200, 5_800)],
        vec![(1_337, 2_000), (3_500, 3_700), (5_200, 5_511)],
        vec![(1_975, 2_000), (3_500, 3_700), (5_200, 5_230)],
    ]
    .map(tx_fwd);
    let index = build_ctg(ref_seq, &[], &txs);
    assert_eq!(index.virtual_windows.len(), 2);
    for win in &index.virtual_windows {
        assert!(win.segments.iter().any(|s| s.tpl_offset == 160));
    }
}

fn build_long_read_test_index() -> (Vec<u8>, u32, u8, VariantSplicedIndex) {
    let mut rng = ChaCha8Rng::seed_from_u64(0x1046_2026);
    let mut ref_seq: Vec<u8> = (0..20_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for &(d, a) in &[(2_200usize, 5_000usize), (5_080, 9_000), (9_300, 14_000)] {
        ref_seq[d..d + 2].copy_from_slice(b"GT");
        ref_seq[a - 2..a].copy_from_slice(b"AG");
    }
    let snp_pos = 2_050u32;
    let alt_base = if ref_seq[snp_pos as usize] == b'A' {
        b'G'
    } else {
        b'A'
    };
    let tx = tx_fwd(vec![(1_800, 2_200), (5_000, 5_080), (9_000, 9_300)]);
    let index = build_ctg(ref_seq.clone(), &[snp0(snp_pos, alt_base)], &[tx]);
    (ref_seq, snp_pos, alt_base, index)
}

#[test]
fn long_read_multi_exon_chaining_ase_and_terminal_rescue() {
    let (ref_seq, snp_pos, alt_base, index) = build_long_read_test_index();
    let mut mrna = Vec::new();
    mrna.extend_from_slice(b"TTTTTTTTTTTTTTTTTTTT");
    let ex1_off = mrna.len();
    mrna.extend_from_slice(&ref_seq[1_982..2_200]);
    mrna[ex1_off + (snp_pos as usize - 1_982)] = alt_base;
    mrna.extend_from_slice(&ref_seq[5_000..5_080]);
    mrna.extend_from_slice(&ref_seq[9_000..9_300]);
    mrna.extend_from_slice(&ref_seq[14_000..14_250]);
    mrna.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAA");

    let cfg = AlignConfig::default();
    let fwd_aln = align_long_read(&index, &mrna, &cfg).expect("forward long read must align");
    assert_eq!(
        (!fwd_aln.is_rc, fwd_aln.haplotype),
        (true, HaplotypeTag::AltH1)
    );
    assert!(
        fwd_aln
            .junctions
            .iter()
            .any(|j| j.donor_pos == 2_200 && j.acceptor_pos == 5_000)
    );

    let mut mrna_ref = ref_seq[1_990..2_200].to_vec();
    let mut mid_ex = ref_seq[5_000..5_080].to_vec();
    for p in (5..75).step_by(10) {
        mid_ex[p] = b'N';
    }
    mrna_ref.extend_from_slice(&mid_ex);
    mrna_ref.extend_from_slice(&ref_seq[9_000..9_280]);
    let rc_seq: Vec<u8> = mrna_ref
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect();
    let rc_aln = align_long_read(&index, &rc_seq, &cfg).expect("revcomp long read must align");
    assert_eq!(
        (rc_aln.is_rc, rc_aln.haplotype),
        (true, HaplotypeTag::RefH2)
    );

    let batch = align_long_batch(&index, &[mrna, rc_seq], &cfg);
    assert_eq!(
        (
            batch.mapped_fragments,
            batch.spliced_fragments,
            batch.vcf_alt_phased_fragments
        ),
        (2, 2, 1)
    );
}

#[test]
fn native_vcf_free_rna_phasing_discriminates_adar_atoi_and_calls_cis_asj() {
    let (mut ref_seq, snp1_pos, alt1_base, _) = build_long_read_test_index();
    ref_seq[9_150] = b'C';
    ref_seq[5_037..=5_043].copy_from_slice(b"GCTAGCT");
    let txs = [
        vec![(1_800, 2_200), (5_000, 5_080), (9_000, 9_300)],
        vec![(1_800, 2_200), (9_000, 9_300)],
    ]
    .map(tx_fwd);
    let vcf_free_index = build_ctg(ref_seq.clone(), &[], &txs);
    let mut reads = Vec::new();
    for i in 0..8usize {
        let mut h_alt = ref_seq[1_980..2_200].to_vec();
        h_alt[snp1_pos as usize - 1_980] = alt1_base;
        h_alt.extend_from_slice(&ref_seq[9_000..9_280]);
        h_alt[220 + 150] = b'T';
        reads.push(h_alt);

        let mut h_ref = ref_seq[1_980..2_200].to_vec();
        let mut ex2 = ref_seq[5_000..5_080].to_vec();
        if i % 2 == 0 {
            ex2[40] = b'G';
        }
        h_ref.extend_from_slice(&ex2);
        h_ref.extend_from_slice(&ref_seq[9_000..9_280]);
        reads.push(h_ref);
    }
    let pcfg = PhasingConfig {
        min_depth: 4,
        ..PhasingConfig::default()
    };
    let (summary, ph) =
        align_long_batch_with_phasing(&vcf_free_index, &reads, &AlignConfig::default(), &pcfg);
    assert_eq!(summary.mapped_fragments, 16);
    assert!(ph.germline_het_count >= 2);
    assert!(
        ph.variants
            .iter()
            .any(|v| v.pos_0b == 5_040 && v.class == VariantClass::RnaEditAtoI)
    );
    assert!(ph.phase_sets[0].genomic_span_bp >= 7_000);
    assert!(ph.phased_reads >= 12);
    assert!(
        ph.asj_rows
            .iter()
            .any(|r| r.classification == AsjClass::CisAlleleSpecific)
    );
}

#[test]
fn splice_refinement_and_native_indel_calling_end_to_end() {
    let (mut ref_seq, snp1_pos, alt1_base, _) = build_long_read_test_index();
    ref_seq[9_150] = b'C';
    ref_seq[3_498..3_500].copy_from_slice(b"AG");
    ref_seq[3_500..3_512].copy_from_slice(b"TACGTACGTACG");
    ref_seq[3_512..3_514].copy_from_slice(b"GT");
    ref_seq[2_106..2_116].copy_from_slice(b"ACGTCGATCG");

    let pwm_gt_ag = score_splice_motif_pwm(&ref_seq, 2_200, 5_000, SpliceStrand::Forward);
    assert!(pwm_gt_ag >= 8.0);

    let txs = [tx_fwd(vec![(1_800, 2_200), (5_000, 5_080), (9_000, 9_300)])];
    let index = build_ctg(ref_seq.clone(), &[], &txs);

    let mut reads = Vec::new();
    for _ in 0..6usize {
        let mut h1 = ref_seq[1_980..=2_110].to_vec();
        h1[snp1_pos as usize - 1_980] = alt1_base;
        h1.extend_from_slice(b"ACTG");
        h1.extend_from_slice(&ref_seq[2_111..2_200]);
        h1.extend_from_slice(&ref_seq[9_000..9_280]);
        h1[220 + 4 + 150] = b'T';
        reads.push(h1);
        reads.push(
            [
                &ref_seq[1_980..2_200],
                &ref_seq[3_500..3_512],
                &ref_seq[5_000..5_080],
                &ref_seq[9_000..9_280],
            ]
            .concat(),
        );
    }
    reads.push([&ref_seq[1_980..2_200], &ref_seq[9_000..9_014]].concat());
    reads.push([&ref_seq[9_000..9_200], &ref_seq[1_980..2_120]].concat());

    let pcfg = PhasingConfig {
        min_depth: 4,
        ..PhasingConfig::default()
    };
    let (summary, ph) =
        align_long_batch_with_phasing(&index, &reads, &AlignConfig::default(), &pcfg);
    assert_eq!(summary.mapped_fragments, 14);
    assert!(ph.refine_report.recovered_microexons >= 1);
    assert!(ph.refine_report.rescued_softclip_overhangs >= 1);
    assert_eq!(ph.refine_report.circ_rnas.len(), 1);
    assert!(
        ph.indels
            .iter()
            .any(|ind| ind.delta_len == 4 && ind.is_frameshift)
    );
}

#[test]
fn tied_segmental_duplications_report_star_nh_and_mapq() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC14_2026);
    let mut ref_seq: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let seg = ref_seq[2_000..2_600].to_vec();
    ref_seq[7_000..7_600].copy_from_slice(&seg);
    let mk = |seq: Vec<u8>| build_ctg(seq, &[], &[]);
    let (r1, r2) = (
        PackedRead2Bit::from_ascii(&ref_seq[7_100..7_250], &[b'I'; 150]),
        PackedRead2Bit::from_ascii(&ref_seq[7_300..7_450], &[b'I'; 150]).revcomp(),
    );
    let (m1, m2) = align_pair_mates(&mk(ref_seq.clone()), &r1, &r2, &AlignConfig::default());
    let (a, b) = (m1.expect("R1 maps"), m2.expect("R2 maps"));
    assert_eq!(((a.nh, a.mapq()), (b.nh, b.mapq())), ((2, 3), (2, 3)));

    ref_seq[9_000..9_600].copy_from_slice(&seg);
    let a3 = align_pair_mates(&mk(ref_seq.clone()), &r1, &r2, &AlignConfig::default())
        .0
        .unwrap();
    assert_eq!((a3.nh, a3.mapq()), (3, 1));

    ref_seq[4_000..4_600].copy_from_slice(&seg);
    ref_seq[10_500..11_100].copy_from_slice(&seg);
    let a5 = align_pair_mates(&mk(ref_seq), &r1, &r2, &AlignConfig::default())
        .0
        .unwrap();
    assert_eq!((a5.nh, a5.mapq()), (5, 0));
}

#[test]
fn two_intron_gtf_chaining_with_g_boundary() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4446_2026);
    let mut seq: Vec<u8> = (0..11_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    (seq[1_499], seq[3_500]) = (b'G', b'G');
    for (d, a) in [(1_500usize, 2_500usize), (2_514, 3_500)] {
        seq[d..d + 2].copy_from_slice(b"GT");
        seq[a - 2..a].copy_from_slice(b"AG");
    }
    let txs = [
        vec![(1_000, 1_500), (2_500, 2_514)],
        vec![(2_500, 2_514), (3_500, 4_000)],
    ]
    .map(tx_fwd);
    let idx = build_ctg(seq.clone(), &[], &txs);
    let cfg = AlignConfig::default();
    let m_mate_r = PackedRead2Bit::from_ascii(&seq[3_600..3_710], &[b'I'; 110]).revcomp();

    for r_seq in [
        [&seq[1_416..1_500], &seq[2_500..2_514], &seq[3_500..3_512]].concat(),
        [&seq[1_488..1_500], &seq[2_500..2_514], &seq[3_500..3_584]].concat(),
    ] {
        let m = align_pair_mates(
            &idx,
            &PackedRead2Bit::from_ascii(&r_seq, &[b'I'; 110]),
            &m_mate_r,
            &cfg,
        )
        .0
        .unwrap();
        assert_eq!(
            (
                m.junc_cnt,
                m.junctions[0].donor_pos,
                m.junctions[1].donor_pos
            ),
            (2, 1_500, 2_514)
        );
    }
}

#[test]
fn denovo_gc_ag_overhangs_both_strands() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4446_2026);
    let mut seq: Vec<u8> = (0..11_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    seq[6_000..6_002].copy_from_slice(b"GC");
    seq[6_798..6_800].copy_from_slice(b"AG");
    seq[8_000..8_002].copy_from_slice(b"CT");
    seq[8_798..8_800].copy_from_slice(b"GC");
    let idx = build_ctg(seq.clone(), &[], &[]);
    let cfg = AlignConfig::default();

    for (d, a, st) in [
        (6_000usize, 6_800usize, SpliceStrand::Forward),
        (8_000, 8_800, SpliceStrand::Reverse),
    ] {
        let mate = PackedRead2Bit::from_ascii(&seq[a + 40..a + 140], &[b'I'; 100]).revcomp();
        for r_dn in [
            [&seq[d - 85..d], &seq[a..a + 15]].concat(),
            [&seq[d - 15..d], &seq[a..a + 85]].concat(),
        ] {
            let m = align_pair_mates(
                &idx,
                &PackedRead2Bit::from_ascii(&r_dn, &[b'I'; 100]),
                &mate,
                &cfg,
            )
            .0
            .unwrap();
            assert_eq!(
                (
                    m.junc_cnt,
                    m.junctions[0].donor_pos as usize,
                    m.junctions[0].acceptor_pos as usize,
                    m.junctions[0].strand
                ),
                (1, d, a, st)
            );
        }
    }
}

#[test]
fn concordant_mate_rescue_and_overlapping_mate_ase_dedup() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x9598_2026);
    let mut seq: Vec<u8> = (0..10_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let probe10 = seq[4_212..4_222].to_vec();
    for pos in [1_500usize, 2_000, 2_500, 3_000] {
        seq[pos..pos + 10].copy_from_slice(&probe10);
    }
    let alt_b = if seq[6_050] == b'A' { b'G' } else { b'A' };
    let idx = build_ctg(seq.clone(), &[snp0(6_050, alt_b)], &[]);
    let r1 = PackedRead2Bit::from_ascii(&seq[4_000..4_100], &[b'I'; 100]);
    let mut r2_rc = seq[4_200..4_300].to_vec();
    for p in [5usize, 24, 43, 62, 81] {
        r2_rc[p] = if r2_rc[p] == b'A' { b'C' } else { b'A' };
    }
    let r2 = PackedRead2Bit::from_ascii(&r2_rc, &[b'I'; 100]).revcomp();
    let (m1, m2) = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default());
    assert_eq!(
        (
            m1.unwrap().start_pos(),
            m2.expect("rescued downstream").start_pos()
        ),
        (4_000, 4_200)
    );

    let mut alt_s = seq;
    alt_s[6_050] = alt_b;
    let (ov1, ov2) = (
        PackedRead2Bit::from_ascii(&alt_s[6_000..6_100], &[b'I'; 100]),
        PackedRead2Bit::from_ascii(&alt_s[6_020..6_120], &[b'I'; 100]).revcomp(),
    );
    let sum = align_paired_batch(&idx, &[(ov1, ov2)], &AlignConfig::default());
    assert_eq!(sum.variant_calls.len(), 1);
    assert_eq!(
        (
            sum.variant_calls[0].ref_count,
            sum.variant_calls[0].alt_count
        ),
        (0, 1)
    );
}

#[test]
fn v13_hom_alt_ase_dedup_and_prebuilt_blocks() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2812_8820);
    let seq: Vec<u8> = (0..10_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let flip = |b: u8| if b == b'A' { b'G' } else { b'A' };
    let (a_hom, a_ov) = (flip(seq[1_050]), flip(seq[6_050]));
    let snps = [
        snp0(1_050, a_hom | HOM_ALT_FLAG),
        snp0(6_005, flip(seq[6_005]).to_ascii_lowercase()),
        snp0(6_010, flip(seq[6_010]).to_ascii_lowercase()),
        snp0(6_050, a_ov & 0x3F),
        snp0(6_110, flip(seq[6_110])),
    ];
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &[]);
    assert_eq!(idx.chroms[0].het_snps, vec![6_005, 6_010, 6_050, 6_110]);
    let blocks = idx.chroms[0].blocks.to_blocks();
    let pre = VariantSplicedIndex::try_from_prebuilt_hash_and_blocks(
        &ctg,
        &snps,
        &[],
        idx.hash_index.clone(),
        idx.total_seeds,
        Some(&blocks),
    )
    .unwrap();
    assert_eq!(
        pre.chroms[0].blocks.len(),
        RefAltCacheBlock::encode_ref_alt_slices(&seq, &seq).len()
    );

    let cfg = AlignConfig::default();
    let mut hom_r = seq[1_000..1_100].to_vec();
    hom_r[50] = a_hom;
    let mh = align_pair_mates(
        &pre,
        &PackedRead2Bit::from_ascii(&hom_r, &[b'I'; 100]),
        &PackedRead2Bit::from_ascii(&seq[1_200..1_300], &[b'I'; 100]).revcomp(),
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!((mh.alt_matches, mh.core_edits, mh.nm()), (0, 1, 1));

    let mut ov_seq = seq;
    ov_seq[6_050] = a_ov;
    let pair_ov = (
        PackedRead2Bit::from_ascii(&ov_seq[6_000..6_100], &[b'I'; 100]),
        PackedRead2Bit::from_ascii(&ov_seq[6_020..6_120], &[b'I'; 100]).revcomp(),
    );
    let (mut st, mut out_mates) = (PairedStreamState::new(&cfg), Vec::new());
    st.align_and_record_chunk(&idx, &[pair_ov], &cfg, &mut out_mates);
    let sum = st.finish(&idx, &cfg);
    let vc = sum
        .variant_calls
        .iter()
        .find(|v| v.pos_0b == 6_050)
        .unwrap();
    assert_eq!((vc.ref_count, vc.alt_count), (0, 1));
}

#[test]
fn v13_near_best_mapq_vwin_indel_and_span6_slot() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2812_8820);
    let mut seq: Vec<u8> = (0..14_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    seq[2_500..2_502].copy_from_slice(b"GT");
    seq[4_098..4_100].copy_from_slice(b"AG");
    let mut dup = seq[8_000..8_500].to_vec();
    dup[50] = if dup[50] == b'A' { b'C' } else { b'A' };
    seq[11_000..11_500].copy_from_slice(&dup);
    let idx = build_ctg(
        seq.clone(),
        &[],
        &[tx_fwd(vec![(2_000, 2_500), (4_100, 4_600)])],
    );
    let cfg = AlignConfig::default();

    let m_nb = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&seq[8_000..8_100], &[b'I'; 100]),
        &PackedRead2Bit::from_ascii(&seq[8_200..8_300], &[b'I'; 100]).revcomp(),
        &cfg,
    )
    .0
    .unwrap();
    // #393: exact-edit-distance tie gate no longer penalizes a unique 0-edit hit for a 1-edit copy.
    assert_eq!((m_nb.nh, m_nb.mapq()), (1, 60));

    let v_indel = [&seq[2_430..2_465], &seq[2_468..2_500], &seq[4_100..4_153]].concat();
    let mv = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&v_indel, &[b'I'; 120]),
        &PackedRead2Bit::from_ascii(&seq[4_200..4_300], &[b'I'; 100]).revcomp(),
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!((mv.junc_cnt, mv.indel_delta), (1, 3));

    let mut m6 = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (0, 0, 0, 0),
        (0, 120),
        AlignedSpan::new(100, 120, 20),
    );
    (m6.indel_r_pos, m6.indel_delta) = (15, 2);
    for (i, sp) in m6.spans.iter_mut().enumerate().skip(1) {
        let off = u32::try_from(i).unwrap() * 50;
        *sp = AlignedSpan::new(100 + off, 120 + off, 20);
    }
    (m6.span_cnt, m6.junc_cnt) = (6, 5);
    m6.set_extra_indel(70, -4);
    assert_eq!(
        (m6.span_cnt, m6.junc_cnt, m6.r_end, m6.indels_u16()),
        (5, 4, 100, ([(15, 2), (70, -4)], 2))
    );
}
