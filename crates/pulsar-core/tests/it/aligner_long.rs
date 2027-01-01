use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, LongReadAlignment, VariantSplicedIndex,
    align_long_read,
};
use pulsar_core::aligner_long::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, align_long_batch_with_cigar,
    cigar_to_string, format_long_sam_record, populate_long_alignment_cigar,
};
use pulsar_core::splice_refine::{
    detect_fusions_and_circrna, refine_long_cohort_splicing, resolve_gap_microexons,
    score_splice_motif_pwm, snap_noisy_long_junctions,
};
use pulsar_core::splicing::{AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn rand_ref(seed: u64, n: usize) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
}

fn plant_intron(r: &mut [u8], d: usize, a: usize) {
    r[d..d + 2].copy_from_slice(b"GT");
    r[a - 2..a].copy_from_slice(b"AG");
}

pub(crate) fn idx(r: &[u8], txs: &[Vec<(u32, u32)>], st: SpliceStrand) -> VariantSplicedIndex {
    let t: Vec<IndexTranscript> = txs
        .iter()
        .map(|e| IndexTranscript {
            chrom_id: 0,
            strand: st,
            exons: e.clone(),
        })
        .collect();
    VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: r.to_vec(),
        }],
        &[],
        &t,
    )
}

pub(crate) fn sp(s: u32, e: u32) -> AlignedSpan {
    AlignedSpan {
        start: s,
        end: e,
        matched_bases: u16::try_from(e - s).unwrap_or(u16::MAX),
    }
}

pub(crate) fn jn(d: u32, a: u32) -> CandidateJunction {
    CandidateJunction {
        donor_pos: d,
        acceptor_pos: a,
        left_anchor: 50,
        right_anchor: 50,
        strand: SpliceStrand::Forward,
        ambiguous: false,
    }
}

pub(crate) fn make_aln(
    spans: Vec<AlignedSpan>,
    juncs: Vec<CandidateJunction>,
) -> LongReadAlignment {
    LongReadAlignment {
        chrom_id: 0,
        is_rc: false,
        start: spans.first().map_or(0, |s| s.start),
        end: spans.last().map_or(0, |s| s.end),
        mapq: 60,
        chain_score: 100,
        haplotype: HaplotypeTag::Unknown,
        spans,
        junctions: juncs,
        ..LongReadAlignment::default()
    }
}

fn mutate(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// F1 (#26): exon-skipping read + annotated 20-bp cassette exon must NOT bridge (insert) the cassette,
/// while a read genuinely containing the cassette exon MUST bridge it.
#[test]
fn f1_bridge_does_not_insert_skipped_cassette_exon() {
    let mut r = rand_ref(1, 12_000);
    plant_intron(&mut r, 1_600, 5_000);
    plant_intron(&mut r, 5_020, 9_000);
    for with_cassette in [false, true] {
        let tx = if with_cassette {
            vec![
                vec![(1_000, 1_600), (5_000, 5_020), (9_000, 9_600)],
                vec![(1_000, 1_600), (9_000, 9_600)],
            ]
        } else {
            vec![vec![(1_000, 1_600), (9_000, 9_600)]]
        };
        let index = idx(&r, &tx, SpliceStrand::Forward);
        let mut skip_read: Vec<u8> = r[1_000..1_600]
            .iter()
            .chain(&r[9_000..9_600])
            .copied()
            .collect();
        for p in (558..642).step_by(7) {
            skip_read[p] = mutate(skip_read[p]);
        }
        let a = align_long_read(&index, &skip_read, &AlignConfig::default()).unwrap();
        let j: Vec<(u32, u32)> = a
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(
            j,
            vec![(1_600, 9_000)],
            "skipping read must keep single skipped-exon intron (with_cassette={with_cassette})"
        );
    }

    // Conversely, an inclusion read carrying the 20-bp cassette exon (with 2 errors inside) bridges it:
    let index_inc = idx(
        &r,
        &[vec![(1_000, 1_600), (5_000, 5_020), (9_000, 9_600)]],
        SpliceStrand::Forward,
    );
    let mut inc_read: Vec<u8> = r[1_000..1_600]
        .iter()
        .chain(&r[5_000..5_020])
        .chain(&r[9_000..9_600])
        .copied()
        .collect();
    inc_read[605] = mutate(inc_read[605]);
    inc_read[614] = mutate(inc_read[614]);
    let a_inc = align_long_read(&index_inc, &inc_read, &AlignConfig::default()).unwrap();
    let j_inc: Vec<(u32, u32)> = a_inc
        .junctions
        .iter()
        .map(|j| (j.donor_pos, j.acceptor_pos))
        .collect();
    assert_eq!(j_inc, vec![(1_600, 5_000), (5_020, 9_000)]);
}

/// F2 (#27): ESPRESSO snapping must NOT move a supported novel / NAGNAG GT-AG junction onto an annotated one,
/// while still snapping 1-read non-canonical jitter.
#[test]
fn f2_snap_preserves_supported_novel_and_nagnag_junctions() {
    let mut r = rand_ref(2, 12_000);
    plant_intron(&mut r, 1_600, 9_000);
    r[9_001..9_003].copy_from_slice(b"AG"); // NAGNAG: alt acceptor at 9003
    r[1_608..1_610].copy_from_slice(b"GT"); // novel donor at 1608
    r[1_602..1_604].copy_from_slice(b"AA"); // non-canonical jitter at 1602
    let index = idx(
        &r,
        &[vec![(1_000, 1_600), (9_000, 9_600)]],
        SpliceStrand::Forward,
    );
    let mut alns: Vec<Option<LongReadAlignment>> = Vec::new();
    for _ in 0..2 {
        alns.push(Some(make_aln(
            vec![sp(1_000, 1_600), sp(9_003, 9_600)],
            vec![jn(1_600, 9_003)],
        )));
        alns.push(Some(make_aln(
            vec![sp(1_000, 1_608), sp(9_000, 9_600)],
            vec![jn(1_608, 9_000)],
        )));
    }
    // Add 1 read with non-canonical 2-bp jitter at (1602, 9000) -> SHOULD snap to (1600, 9000)
    alns.push(Some(make_aln(
        vec![sp(1_000, 1_602), sp(9_000, 9_600)],
        vec![jn(1_602, 9_000)],
    )));

    let n = snap_noisy_long_junctions(&index, &vec![Vec::<u8>::new(); alns.len()][..], &mut alns);
    assert_eq!(
        n, 1,
        "only the 1-read non-canonical jitter junction should be snapped"
    );
    let after: Vec<(u32, u32)> = alns
        .iter()
        .flatten()
        .map(|a| (a.junctions[0].donor_pos, a.junctions[0].acceptor_pos))
        .collect();
    assert_eq!(
        after,
        vec![
            (1_600, 9_003),
            (1_608, 9_000),
            (1_600, 9_003),
            (1_608, 9_000),
            (1_600, 9_000),
        ]
    );
}

/// F3 (#25): a 4-bp ONT insertion inside exon A (no micro-exon) must NOT insert a spurious micro-exon.
#[test]
fn f3_indel_drift_does_not_create_false_microexon() {
    let mut hits = 0;
    let trials = 100;
    for seed in 0..trials {
        let mut r = rand_ref(100 + seed, 50_000);
        plant_intron(&mut r, 1_600, 45_000);
        let index = idx(
            &r,
            &[vec![(1_000, 1_600), (45_000, 45_600)]],
            SpliceStrand::Forward,
        );
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let ins: Vec<u8> = (0..4).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        let read: Vec<u8> = r[1_000..1_300]
            .iter()
            .chain(&ins)
            .chain(&r[1_300..1_600])
            .chain(&r[45_000..45_600])
            .copied()
            .collect();
        let mut alns = vec![Some(make_aln(
            vec![sp(1_000, 1_600), sp(45_000, 45_600)],
            vec![jn(1_600, 45_000)],
        ))];
        let n = resolve_gap_microexons(&index, &[read], &mut alns);
        if n > 0 {
            hits += 1;
        }
    }
    assert_eq!(
        hits, 0,
        "false micro-exons inserted on indel drift: {hits}/{trials}"
    );
}

fn build_cigar_test_fixture() -> (VariantSplicedIndex, Vec<u8>) {
    let mut r = rand_ref(0x3616, 16_000);
    plant_intron(&mut r, 2_000, 6_000);
    plant_intron(&mut r, 6_400, 10_000);
    let index = idx(
        &r,
        &[vec![(1_400, 2_000), (6_000, 6_400), (10_000, 10_600)]],
        SpliceStrand::Forward,
    );
    let mut leader = b"CCGTAACCTTGGAAX".to_vec();
    leader[14] = mutate(r[1_499]);
    let mut tail = b"AAATTTTCCCCGGGGAAA".to_vec();
    tail[0] = mutate(r[10_500]);
    let mut ex1_a = r[1_500..1_750].to_vec();
    ex1_a[100] = mutate(ex1_a[100]); // 1 mismatch at 1600

    let mut read = Vec::new();
    read.extend_from_slice(&leader);
    read.extend_from_slice(&ex1_a);
    read.extend_from_slice(b"ACGT"); // 4-bp insertion
    read.extend_from_slice(&r[1_750..2_000]);
    read.extend_from_slice(&r[6_000..6_200]);
    read.extend_from_slice(&r[6_205..6_400]); // 5-bp deletion
    read.extend_from_slice(&r[10_000..10_500]);
    read.extend_from_slice(&tail);
    (index, read)
}

fn summarize_cigar(cigar: &[u32]) -> (u32, u32, [bool; 4]) {
    let (mut q_len, mut r_len) = (0u32, 0u32);
    let mut seen = [false; 4];
    for &w in cigar {
        let (len, op) = (w >> 4, w & 0xF);
        match op {
            CIGAR_OP_M => {
                q_len += len;
                r_len += len;
            }
            CIGAR_OP_I => {
                q_len += len;
                seen[0] |= len == 4;
            }
            CIGAR_OP_D => {
                r_len += len;
                seen[1] |= len == 5;
            }
            CIGAR_OP_N => {
                r_len += len;
                seen[2] = true;
            }
            CIGAR_OP_S => {
                q_len += len;
                seen[3] = true;
            }
            _ => {}
        }
    }
    (q_len, r_len, seen)
}

/// Base-level CIGAR (#16 / #36): exact-tile skip, soft-clips, intra-exonic I/D indels, and NM.
#[test]
fn long_read_base_level_cigar_softclips_indels_and_nm() {
    let (index, read) = build_cigar_test_fixture();
    let Some(aln) = align_long_read(&index, &read, &AlignConfig::default()) else {
        panic!("long read must map");
    };
    assert_eq!(aln.start, 1_500);
    assert_eq!(aln.end, 10_500);
    assert_eq!(aln.q_start, 15);
    assert_eq!(
        aln.q_end,
        u32::try_from(read.len() - 18).unwrap_or(u32::MAX)
    );
    assert_eq!(
        aln.nm,
        1 + 4 + 5,
        "NM must equal 1 mismatch + 4I + 5D = 10 (excluding N introns and S soft-clips)"
    );
    let (q_consumed, r_consumed, seen) = summarize_cigar(&aln.cigar);
    assert_eq!(
        q_consumed as usize,
        read.len(),
        "CIGAR M+I+S must equal SEQ.len()"
    );
    assert_eq!(
        r_consumed,
        aln.end - aln.start,
        "CIGAR M+D+N must equal aln.end - aln.start"
    );
    assert!(
        seen.into_iter().all(|b| b),
        "CIGAR={} missing I/D/N/S",
        cigar_to_string(&aln.cigar)
    );
}

/// SAM record formatting (#16 / #36) for forward, reverse-complement, and secondary alignments.
#[test]
fn long_read_sam_formatting_forward_and_rc() {
    let (index, read) = build_cigar_test_fixture();
    let Some(aln) = align_long_read(&index, &read, &AlignConfig::default()) else {
        panic!("long read must map");
    };
    let mut qual = vec![b'I'; read.len()];
    qual[0] = b'#';
    let sam = format_long_sam_record("read_fwd", &read, &qual, &aln, "chr1", 1, 1);
    let fields: Vec<&str> = sam.split('\t').collect();
    assert_eq!(fields[0], "read_fwd");
    assert_eq!(fields[1], "0");
    assert_eq!(fields[2], "chr1");
    assert_eq!(fields[3], "1501");
    assert_eq!(fields[5], cigar_to_string(&aln.cigar));
    assert_eq!(fields[9].len(), read.len());
    assert_eq!(fields[10].as_bytes()[0], b'#');
    assert!(sam.contains("\tNM:i:10\t"));
    assert!(sam.contains("\tXS:A:+\tNH:i:1\tHI:i:1\ttp:A:P"));

    let rc_read: Vec<u8> = read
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
    let Some(mut rc_aln) = align_long_read(&index, &rc_read, &AlignConfig::default()) else {
        panic!("rc long read must map");
    };
    assert!(rc_aln.is_rc);
    rc_aln.is_secondary = true;
    let rc_sam = format_long_sam_record("read_rc", &rc_read, &qual, &rc_aln, "chr1", 2, 2);
    let rc_fields: Vec<&str> = rc_sam.split('\t').collect();
    assert_eq!(rc_fields[1], "272", "is_rc (16) + is_secondary (256) = 272");
    assert_eq!(
        rc_fields[10].as_bytes().last().copied(),
        Some(b'#'),
        "QUAL reversed on is_rc"
    );
    assert!(rc_sam.contains("\tNH:i:2\tHI:i:2\ttp:A:S"));
}

/// Anchor thinning (#36): when a read produces > 512 seed anchors across long exons,
/// short internal exons (<= 50 bp) keep their diagonal boundary anchors.
#[test]
fn collinear_anchor_thinning_preserves_short_exon_anchors_under_heavy_seeding() {
    let mut r = rand_ref(0x5120, 24_000);
    plant_intron(&mut r, 4_500, 10_000);
    plant_intron(&mut r, 10_036, 16_000);
    let index = idx(
        &r,
        &[vec![(1_000, 4_500), (10_000, 10_036), (16_000, 19_500)]],
        SpliceStrand::Forward,
    );
    // 3,500 bp Exon 1 + 36 bp short Exon 2 + 3,500 bp Exon 3 (> 1,400 syncmer anchors > 512)
    let read: Vec<u8> = r[1_000..4_500]
        .iter()
        .chain(&r[10_000..10_036])
        .chain(&r[16_000..19_500])
        .copied()
        .collect();
    let aln = align_long_read(&index, &read, &AlignConfig::default()).expect("long read maps");
    let juncs: Vec<(u32, u32)> = aln
        .junctions
        .iter()
        .map(|j| (j.donor_pos, j.acceptor_pos))
        .collect();
    assert_eq!(juncs, vec![(4_500, 10_000), (10_036, 16_000)]);
    assert_eq!(aln.nm, 0);
    assert_eq!(cigar_to_string(&aln.cigar), "3500M5500N36M5964N3500M");
}

#[test]
fn spliced_long_cigar_and_nm_are_exact_across_long_exons_and_polya() {
    let mut ref_seq: Vec<u8> = (0..960usize)
        .map(|i| b"ACGT"[(i.wrapping_mul(7) ^ (i >> 3).wrapping_mul(13)) & 3])
        .collect();
    ref_seq[300..302].copy_from_slice(b"GT");
    ref_seq[500..502].copy_from_slice(b"AG");
    let mut read = Vec::from(&ref_seq[40..300]);
    read.remove(20);
    read[100] = if read[100] == b'A' { b'G' } else { b'A' };
    read.extend_from_slice(&ref_seq[500..740]);
    read.insert(260, b'C');
    read.extend_from_slice(&[b'A'; 18]);
    let s0 = AlignedSpan::new(52, 300, 248);
    let s1 = AlignedSpan::new(500, 730, 230);
    let j0 = CandidateJunction::new(300, 500, 248, 230, SpliceStrand::Forward);
    let mut aln = LongReadAlignment {
        q_start: 12,
        q_end: 490,
        spans: vec![s0, s1],
        junctions: vec![j0],
        ..LongReadAlignment::default()
    };
    populate_long_alignment_cigar(&ref_seq, &read, &mut aln);
    assert_eq!((aln.start, aln.end, aln.nm), (40, 741, 3));
    assert_eq!(cigar_to_string(&aln.cigar), "20M1D239M200N1M1I240M17S");
    assert_eq!(
        (aln.spans[0].matched_bases, aln.spans[1].matched_bases),
        (258, 241),
        "mismatches and deletions subtract from matched_bases while insertions do not (#52)"
    );
    assert_eq!(
        (aln.junctions[0].left_anchor, aln.junctions[0].right_anchor),
        (258, 241),
        "junction anchors must sync with span matched_bases (#52)"
    );
}

#[test]
fn terminal_splice_rescue_matches_between_single_and_multi_contig_indexes() {
    let mut r1 = rand_ref(0x5101, 10_000);
    let r2 = rand_ref(0x5102, 4_000);
    plant_intron(&mut r1, 1_500, 4_000);
    plant_intron(&mut r1, 4_500, 7_000);
    let txs = vec![IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_500), (4_000, 4_500), (7_000, 7_500)],
    }];
    let c1 = IndexContig {
        name: "chr1".into(),
        seq: r1.clone(),
    };
    let c2 = IndexContig {
        name: "chr2".into(),
        seq: r2,
    };
    let idx_1 = VariantSplicedIndex::build(std::slice::from_ref(&c1), &[], &txs);
    let idx_2 = VariantSplicedIndex::build(&[c1, c2], &[], &txs);
    let read: Vec<u8> = r1[1_484..1_500]
        .iter()
        .chain(&r1[4_000..4_500])
        .chain(&r1[7_000..7_016])
        .copied()
        .collect();
    let cfg = AlignConfig::default();
    let a1 = align_long_read(&idx_1, &read, &cfg).expect("maps on 1-contig index");
    let a2 = align_long_read(&idx_2, &read, &cfg).expect("maps on 2-contig index");
    assert_eq!(
        (a1.start, a1.end, &a1.spans, &a1.junctions),
        (a2.start, a2.end, &a2.spans, &a2.junctions)
    );
    assert_eq!(a1.cigar, a2.cigar);
}

#[test]
fn stage3_refine_long_cohort_splicing_preserves_cigar_on_unmodified_reads() {
    let (index, read) = build_cigar_test_fixture();
    let aln = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    let orig_cigar = aln.cigar.clone();
    assert!(!orig_cigar.is_empty(), "Stage 2 CIGAR must be populated");
    let mut alns = vec![Some(aln.clone()), Some(aln)];
    let _ = refine_long_cohort_splicing(
        &index,
        &[read.clone(), read],
        &mut alns,
        &AlignConfig::default(),
    );
    assert_eq!(alns[0].as_ref().map(|a| &a.cigar), Some(&orig_cigar));
}

#[test]
fn fusion_detector_inverts_supplementary_strand_when_primary_is_rc() {
    let r1 = rand_ref(0x5401, 6_000);
    let r2 = rand_ref(0x5402, 6_000);
    let index = VariantSplicedIndex::build(
        &[
            IndexContig {
                name: "chr1".into(),
                seq: r1.clone(),
            },
            IndexContig {
                name: "chr2".into(),
                seq: r2.clone(),
            },
        ],
        &[],
        &[],
    );
    // Oriented sequence (after RC of primary): 400 bp of chr1[1000..1400] (+) followed by 150 bp of chr2[2000..2150] (+)
    // Since primary.is_rc == true, the original FASTQ read is the reverse complement of this oriented sequence,
    // which means the supplementary segment on chr2 is ALSO reverse-complemented relative to the original FASTQ read!
    let mut oriented = r1[1_000..1_400].to_vec();
    oriented.extend_from_slice(&r2[2_000..2_150]);
    let raw_fastq: Vec<u8> = oriented
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let mut primary = make_aln(vec![sp(1_000, 1_400)], vec![]);
    primary.is_rc = true;
    let (fusions, _) = detect_fusions_and_circrna(
        &index,
        &[raw_fastq],
        &[Some(primary)],
        &AlignConfig::default(),
    );
    assert_eq!(fusions.len(), 1);
    assert_eq!(fusions[0].strand_a, SpliceStrand::Reverse);
    assert_eq!(fusions[0].strand_b, SpliceStrand::Reverse);
    assert!(fusions[0].sa_tag.contains("chr2,2001,-,400S150M,"));
}

#[test]
fn gc_ag_and_ct_gc_intron_motifs_preserve_strand_and_positive_pwm() {
    let mut ref_seq = vec![b'A'; 400];
    // Plant forward GC-AG at [100..200) with consensus donor/acceptor context
    ref_seq[97..106].copy_from_slice(b"CAGGCAAGT");
    ref_seq[180..203].copy_from_slice(b"TTTTTTTTTTTTTTTTNCAGGAA");
    let fwd_pwm = score_splice_motif_pwm(&ref_seq, 100, 200, SpliceStrand::Unknown);
    assert!(
        fwd_pwm > 5.0,
        "GC-AG with Unknown strand must score positively: {fwd_pwm}"
    );

    // Plant reverse CT-GC (revcomp of GC-AG) at [250..350)
    // Reverse 3'ss at d_pos=250: ref_seq[247..270] = revcomp("TTTTTTTTTTTTTTTTNCAGGAA") = "TTCCTGNAAAAAAAAAAAAAAAA"
    ref_seq[247..270].copy_from_slice(b"TTCCTGNAAAAAAAAAAAAAAAA");
    // Reverse 5'ss at a_pos=350: ref_seq[344..353] = revcomp("CAGGCAAGT") = "ACTTGCCTG"
    ref_seq[344..353].copy_from_slice(b"ACTTGCCTG");
    let rev_pwm = score_splice_motif_pwm(&ref_seq, 250, 350, SpliceStrand::Unknown);
    assert!(
        rev_pwm > 5.0,
        "CT-GC with Unknown strand must score positively on reverse PWM: {rev_pwm}"
    );
}

#[test]
fn long_haplotype_classification_and_fast_nm_without_cigar() {
    use pulsar_core::aligner::{IndexSnp, align_long_batch};
    let r = rand_ref(0x9496_2026, 6_000);
    let b_10 = if r[1_500] == b'A' { b'G' } else { b'A' };
    let b_01 = (if r[3_500] == b'C' { b'T' } else { b'C' }).to_ascii_lowercase();
    let snps = [
        IndexSnp {
            chrom_id: 0,
            pos_0b: 1_500,
            alt_base: b_10,
        },
        IndexSnp {
            chrom_id: 0,
            pos_0b: 3_500,
            alt_base: b_01,
        },
    ];
    let index = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: r.clone(),
        }],
        &snps,
        &[],
    );
    let cfg = AlignConfig::default();

    // Noisy 11-bp window around SNP at 1_500 -> must stay Unknown, not false RefH2 (#94)
    let mut noisy = r[1_000..2_000].to_vec();
    noisy[500] = b_10;
    noisy[502] = if noisy[502] == b'A' { b'C' } else { b'A' };
    let aln_noisy = align_long_read(&index, &noisy, &cfg).expect("noisy read maps");
    assert_eq!(aln_noisy.haplotype, HaplotypeTag::Unknown);

    // Lowercase 0|1 SNP at 3_500 -> alt allele votes RefH2, ref allele votes AltH1 (#94/#117)
    let mut read_01_alt = r[3_000..4_000].to_vec();
    read_01_alt[500] = b_01.to_ascii_uppercase();
    let mapped_alt = align_long_read(&index, &read_01_alt, &cfg).expect("0|1 alt maps");
    assert_eq!(mapped_alt.haplotype, HaplotypeTag::RefH2);
    let mapped_ref = align_long_read(&index, &r[3_000..4_000], &cfg).expect("0|1 ref maps");
    assert_eq!(mapped_ref.haplotype, HaplotypeTag::AltH1);

    // align_long_batch (emit_cigar = false) computes non-zero edit_distance and matches phasing batch (#96)
    let batch = align_long_batch(&index, &[noisy], &cfg);
    assert_eq!(batch.mapped_fragments, 1);
    assert!(batch.loci[0].expect("mapped locus").edit_distance >= 2);
    let (spliced_idx, spliced_read) = build_cigar_test_fixture();
    let b_spl = align_long_batch(&spliced_idx, std::slice::from_ref(&spliced_read), &cfg);
    assert!(
        b_spl.loci[0]
            .expect("spliced locus")
            .edit_distance
            .abs_diff(10)
            <= 2,
        "populate_long_nm_fast must not double-count mid-block indels (#245)"
    );
    let (b_ph, _) = pulsar_core::aligner::align_long_batch_with_phasing(
        &spliced_idx,
        &[spliced_read],
        &cfg,
        &pulsar_core::phasing::PhasingConfig::default(),
    );
    assert_eq!(b_spl.jaccard_rows, b_ph.jaccard_rows);
}

#[test]
fn five_prime_chimera_with_3p_polya_and_templated_polyt_restore() {
    let (r1, mut r2) = (rand_ref(0x6401, 6_000), rand_ref(0x6402, 6_000));
    (r2[1_000], r2[1_400]) = (b'G', b'C');
    let c1 = IndexContig {
        name: "chr1".into(),
        seq: r1.clone(),
    };
    let c2 = IndexContig {
        name: "chr2".into(),
        seq: r2.clone(),
    };
    let index = VariantSplicedIndex::build(&[c1, c2], &[], &[]);
    let chim_read = [&r1[2_000..2_150], &r2[1_000..1_400], &[b'A'; 40]].concat();
    let mut pri = make_aln(vec![sp(1_000, 1_400)], vec![]);
    (pri.chrom_id, pri.q_start, pri.q_end) = (1, 150, 550);
    let (fusions, _) =
        detect_fusions_and_circrna(&index, &[chim_read], &[Some(pri)], &AlignConfig::default());
    assert_eq!(fusions.len(), 1);
    assert_eq!((fusions[0].chrom_a, fusions[0].chrom_b), (0, 1));

    let mut ref_t = r1;
    ref_t[996..1_001].copy_from_slice(b"GTTTC");
    let polyt_read = [&[b'T'; 15][..], &ref_t[1_000..1_300]].concat();
    let mut aln = make_aln(vec![sp(1_000, 1_300)], vec![]);
    (aln.q_start, aln.q_end) = (15, 315);
    populate_long_alignment_cigar(&ref_t, &polyt_read, &mut aln);
    assert_eq!((aln.start, aln.spans[0].start, aln.q_start), (997, 997, 12));

    // #289: mid-exon cumulative indel drift > 40 bp (50 bp ins + 50 bp del, rows == cols) stays in NW band
    let mut drift_read = Vec::with_capacity(600);
    drift_read.extend_from_slice(&r2[1_000..1_150]);
    drift_read.extend_from_slice(&[b'C'; 50]);
    drift_read.extend_from_slice(&r2[1_150..1_400]);
    drift_read.extend_from_slice(&r2[1_450..1_600]);
    let mut drift_aln = make_aln(vec![sp(1_000, 1_600)], vec![]);
    (drift_aln.q_start, drift_aln.q_end) = (0, 600);
    populate_long_alignment_cigar(&r2, &drift_read, &mut drift_aln);
    assert!(drift_aln.dp_score > 600 && drift_aln.nm == 100);
    assert!(cigar_to_string(&drift_aln.cigar).contains("50I"));
    assert!(cigar_to_string(&drift_aln.cigar).contains("50D"));

    // #298: align_long_batch_with_cigar toggles CIGAR DP emission cleanly
    let (_, no_cig) =
        align_long_batch_with_cigar(&index, &[&r2[1_000..1_500]], &AlignConfig::default(), false);
    let (_, with_cig) =
        align_long_batch_with_cigar(&index, &[&r2[1_000..1_500]], &AlignConfig::default(), true);
    assert_eq!(cigar_to_string(&no_cig[0].as_ref().unwrap().cigar), "*");
    assert_eq!(
        cigar_to_string(&with_cig[0].as_ref().unwrap().cigar),
        "500M"
    );
}
