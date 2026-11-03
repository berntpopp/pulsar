use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, LongReadAlignment, VariantSplicedIndex,
    align_long_read,
};
use pulsar_core::aligner_long::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, cigar_to_string,
    format_long_sam_record, populate_long_alignment_cigar,
};
use pulsar_core::splice_refine::{resolve_gap_microexons, snap_noisy_long_junctions};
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

fn idx(r: &[u8], txs: &[Vec<(u32, u32)>], st: SpliceStrand) -> VariantSplicedIndex {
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

fn sp(s: u32, e: u32) -> AlignedSpan {
    AlignedSpan {
        start: s,
        end: e,
        matched_bases: u16::try_from(e - s).unwrap_or(u16::MAX),
    }
}

fn jn(d: u32, a: u32) -> CandidateJunction {
    CandidateJunction {
        donor_pos: d,
        acceptor_pos: a,
        left_anchor: 50,
        right_anchor: 50,
        strand: SpliceStrand::Forward,
    }
}

fn make_aln(spans: Vec<AlignedSpan>, juncs: Vec<CandidateJunction>) -> LongReadAlignment {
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

    let n = snap_noisy_long_junctions(&index, &mut alns);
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
    assert_eq!((aln.start, aln.end, aln.nm), (40, 740, 3));
    assert_eq!(cigar_to_string(&aln.cigar), "20M1D239M200N1M1I239M18S");
}
