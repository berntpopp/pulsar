mod support;

use std::path::Path;

use pulsar_core::aligner::{HOM_ALT_FLAG, IndexSnp, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{AlignedSpan, CandidateJunction, Fraser2CohortOutlier, SpliceStrand};
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::ga4gh::{
    RecordStyle, VrsSequenceLocation, append_paired_sam_records,
    append_paired_sam_records_with_style, build_fraser2_records, format_fraser2_tsv,
    format_sam_header, ga4gh_sha512t24u, ga4gh_sq_curie, normalize_vcf_allele,
};

#[test]
fn test_ga4gh_sha512t24u_official_vectors() {
    // Official GA4GH refget v2.0 / VRS v1.3 test vectors
    assert_eq!(ga4gh_sha512t24u(b""), "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc");
    assert_eq!(
        ga4gh_sha512t24u(b"ACGT"),
        "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );
    // Case-normalization: lower-case must match upper-case
    assert_eq!(
        ga4gh_sha512t24u(b"acgt"),
        "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );
    // Sequence with whitespace
    assert_eq!(
        ga4gh_sha512t24u(b"A C\nG\tT"),
        "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );

    assert_eq!(
        ga4gh_sq_curie(b"ACGT"),
        "ga4gh:SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );
    assert_eq!(
        ga4gh_sq_curie(b""),
        "ga4gh:SQ.z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc"
    );
}

#[test]
fn test_ga4gh_sha512t24u_real_rnavar_genome() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/rnavar");
    if !support::data_or_skip(
        "test_ga4gh_sha512t24u_real_rnavar_genome",
        &root,
        &["genome.fasta"],
    ) {
        return;
    }
    let fasta_path = root.join("genome.fasta");
    let contigs = read_fasta(&fasta_path).unwrap_or_default();
    assert_eq!(contigs.len(), 1);
    assert_eq!(contigs[0].name, "chr22");
    assert_eq!(contigs[0].seq.len(), 40_001);

    let digest = ga4gh_sha512t24u(&contigs[0].seq);
    assert_eq!(digest, "FK9w6vw-j7KMZcDEcbXEv_pavfZNE0Ke");
    assert_eq!(
        ga4gh_sq_curie(&contigs[0].seq),
        "ga4gh:SQ.FK9w6vw-j7KMZcDEcbXEv_pavfZNE0Ke"
    );
}

#[test]
fn test_normalize_vcf_allele_homopolymer_indel_left_alignment() {
    let ref_seq = b"AGGGGT";

    // 1-bp deletion in G-homopolymer originally reported at pos 3: GG -> G
    // Should be parsimoniously left-shifted to pos 0: AG -> A
    let (pos, r, a) = normalize_vcf_allele(ref_seq, 3, b"GG", b"G");
    assert_eq!(pos, 0);
    assert_eq!(r, b"AG");
    assert_eq!(a, b"A");

    // 1-bp insertion in G-homopolymer originally reported at pos 3: G -> GG
    // Should be parsimoniously left-shifted to pos 0: A -> AG
    let (pos_ins, r_ins, a_ins) = normalize_vcf_allele(ref_seq, 3, b"G", b"GG");
    assert_eq!(pos_ins, 0);
    assert_eq!(r_ins, b"A");
    assert_eq!(a_ins, b"AG");

    // SNP without any alignment shift
    let (pos_snp, r_snp, a_snp) = normalize_vcf_allele(ref_seq, 2, b"G", b"C");
    assert_eq!(pos_snp, 2);
    assert_eq!(r_snp, b"G");
    assert_eq!(a_snp, b"C");

    // Indel shifting all the way to contig position 0 must not produce an empty allele (#165)
    assert_eq!(
        normalize_vcf_allele(b"AAAA", 2, b"AA", b"A"),
        (0, b"AA".to_vec(), b"A".to_vec())
    );
}

#[test]
fn test_normalize_vcf_allele_redundant_trim_and_identical() {
    let ref_seq = b"AGGGGT";

    // Redundant shared leading base trimming: ACG -> ACT at pos 0 -> G -> T at pos 2
    let (pos_trim, r_trim, a_trim) = normalize_vcf_allele(b"ACGTTT", 0, b"ACG", b"ACT");
    assert_eq!(pos_trim, 2);
    assert_eq!(r_trim, b"G");
    assert_eq!(a_trim, b"T");

    // Identical alleles remain unchanged
    let (pos_id, r_id, a_id) = normalize_vcf_allele(ref_seq, 1, b"G", b"G");
    assert_eq!(pos_id, 1);
    assert_eq!(r_id, b"G");
    assert_eq!(a_id, b"G");
}

#[test]
fn test_vrs_sequence_location() {
    let loc = VrsSequenceLocation {
        sequence_id: "ga4gh:SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2".to_string(),
        start: 100,
        end: 200,
    };
    let loc_cloned = loc.clone();
    assert_eq!(loc, loc_cloned);
    assert_eq!(loc.start, 100);
    assert_eq!(loc.end, 200);
    assert!(format!("{loc:?}").contains("SequenceLocation"));
}

#[test]
fn test_format_sam_header() {
    let contigs = vec![
        FastaContig {
            name: "chr1".to_string(),
            seq: b"ACGT".to_vec(),
        },
        FastaContig {
            name: "chr2".to_string(),
            seq: b"".to_vec(),
        },
    ];
    let header = format_sam_header(&contigs, "0.1.0");
    let lines: Vec<&str> = header.lines().collect();
    assert_eq!(lines.len(), 4);
    assert_eq!(lines[0], "@HD\tVN:1.6\tSO:unsorted");
    assert_eq!(
        lines[1],
        "@SQ\tSN:chr1\tLN:4\tAN:ga4gh:SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );
    assert_eq!(
        lines[2],
        "@SQ\tSN:chr2\tLN:0\tAN:ga4gh:SQ.z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc"
    );
    assert_eq!(lines[3], "@PG\tID:pulsar\tPN:pulsar\tVN:0.1.0");
}

#[test]
fn test_append_paired_sam_records_spliced_haplotype_and_unmapped_cases() {
    use pulsar_io::fastq::FastqPair;

    let q = vec![b'I'; 40];
    let r1 = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
    let r2 = PackedRead2Bit::from_ascii(&b"TGCA".repeat(10), &q);
    let pair = FastqPair {
        id: "read_001".to_owned(),
        r1,
        r2,
        q1: q.clone(),
        q2: q,
        long_seqs: None,
    };
    let mut m1 = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (0, 1, 1, 0),
        (0, 40),
        AlignedSpan::new(100, 120, 20),
    );
    (m1.span_cnt, m1.spans[1], m1.junc_cnt) = (2, AlignedSpan::new(220, 240, 20), 1);
    (m1.hp, m1.ps) = (1, 7);
    m1.junctions[0] = CandidateJunction::new(120, 220, 20, 20, SpliceStrand::Forward);
    let mut m2 = MateAlignment::single_span(
        (0, true, RealignTier::Tier0HammingVcf),
        (0, 0, 0, 0),
        (0, 40),
        AlignedSpan::new(300, 320, 20),
    );
    (m2.span_cnt, m2.spans[1], m2.junc_cnt) = (2, AlignedSpan::new(400, 420, 20), 1);
    (m2.hp, m2.ps) = (2, 7);
    m2.junctions[0] = CandidateJunction::new(320, 400, 20, 20, SpliceStrand::Reverse);

    let mut out = String::new();
    append_paired_sam_records_with_style(
        &mut out,
        &pair,
        (Some(&m1), Some(&m2)),
        &["chr22"],
        &RecordStyle::new(Some("ID:rg1"), None),
    );
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2);
    assert!(
        lines[0].contains("\t20M100N20M\t")
            && lines[0].contains("\tXS:A:+\tHP:i:1\tPS:i:7\tRG:Z:rg1")
    );
    assert!(
        lines[1].contains("\t20M80N20M\t")
            && lines[1].contains("\tXS:A:-\tHP:i:2\tPS:i:7\tRG:Z:rg1")
    );

    let mut unm = String::new();
    append_paired_sam_records(&mut unm, &pair, (None, None), &["chr22"]);
    let unm_lines: Vec<&str> = unm.lines().collect();
    assert_eq!(unm_lines.len(), 2);
    assert!(unm_lines[0].starts_with("read_001\t77\t*\t0\t0\t*\t*\t0\t0\t"));
    assert!(unm_lines[1].starts_with("read_001\t141\t*\t0\t0\t*\t*\t0\t0\t"));
}

fn make_indel_mate(is_rc: bool, g_s: u32, g_e: u32, r_pos: u16, delta: i8) -> MateAlignment {
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans[0] = AlignedSpan::new(g_s, g_e, 10);
    MateAlignment {
        chrom_id: 0,
        is_rc,
        nh: 1,
        edit_distance: delta.unsigned_abs(),
        core_edits: delta.unsigned_abs(),
        alt_matches: 0,
        hp: 0,
        ps: 0,
        soft_clipped: 0,
        concordant: None,
        r_start: 0,
        r_end: 10,
        indel_r_pos: r_pos,
        indel_delta: delta,
        tier: RealignTier::Tier1AMicroWfa,
        span_cnt: 1,
        spans,
        junc_cnt: 0,
        junctions: [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS],
    }
}

#[test]
fn test_append_paired_sam_records_emits_indel_i_and_d_cigars() {
    use pulsar_io::fastq::FastqPair;

    let q1 = b"ABCDEFGHIJ".to_vec();
    let q2 = b"0123456789".to_vec();
    let r1 = PackedRead2Bit::from_ascii(b"ACGTACGTAC", &q1);
    let r2 = PackedRead2Bit::from_ascii(b"TGCATGCATG", &q2);
    let pair = FastqPair {
        id: "frag_indel".to_owned(),
        r1,
        r2,
        q1,
        q2,
        long_seqs: None,
    };
    let m1 = make_indel_mate(false, 100, 108, 4, -2);
    let mut m2 = make_indel_mate(true, 200, 216, 5, 6);
    m2.nh = 2;
    let mut out = String::new();
    append_paired_sam_records(&mut out, &pair, (Some(&m1), Some(&m2)), &["chr1"]);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2);
    let f1: Vec<&str> = lines[0].split('\t').collect();
    let f2: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(
        f1[5], "4M2I4M",
        "2-bp insertion must emit 4M2I4M (4+2+4 == 10)"
    );
    assert_eq!(f1[4], "60");
    assert_eq!(f1[10], "ABCDEFGHIJ");
    assert_eq!(f1[11], "NH:i:1");
    assert_eq!(
        f2[5], "5M6D5M",
        "6-bp deletion must emit 5M6D5M (5+5 == 10)"
    );
    assert_eq!(f2[4], "3", "NH == 2 must emit MAPQ 3");
    assert_eq!(
        f2[10], "9876543210",
        "reverse-strand mate must reverse QUAL"
    );
    assert_eq!(f2[11], "NH:i:2");
}

fn sample_fraser_outlier() -> Fraser2CohortOutlier {
    use pulsar_core::splicing::{Fraser2JaccardRow, PackedJunctionKey};
    Fraser2CohortOutlier {
        sample_idx: 0,
        row: Fraser2JaccardRow {
            key: PackedJunctionKey::new(0, 4, 12, SpliceStrand::Forward)
                .unwrap_or(PackedJunctionKey(0)),
            split_count: 40,
            ambiguous_split: 0,
            h1_alt_count: 20,
            h2_ref_count: 20,
            donor_split_sum: 40,
            acceptor_split_sum: 40,
            unsplit_donor: 2,
            unsplit_acceptor: 3,
            jaccard: 40.0 / 45.0,
        },
        total_denom: 45,
        cohort_mean_jaccard: 0.05,
        delta_jaccard: (40.0 / 45.0) - 0.05,
        z_score: 12.5,
        p_value: 1.0e-18,
        padj_fdr: 2.0e-18,
    }
}

/// The flag that marks a homozygous site in the index must not reach the ALT base of the table.
#[test]
fn fraser2_table_names_the_alt_base_of_a_homozygous_variant() {
    let contigs = [FastaContig {
        name: String::from("chr3"),
        seq: b"ACGTACGTACGTACGT".to_vec(),
    }];
    let snp = |alt_base| IndexSnp {
        chrom_id: 0,
        pos_0b: 6,
        alt_base,
    };
    let table = |alt| {
        let recs = build_fraser2_records("S", &contigs, &[sample_fraser_outlier()], &[snp(alt)]);
        format_fraser2_tsv(&recs)
    };
    assert!(table(b'A').contains("\tchr3-7-G-A\t"));
    assert_eq!(table(b'A' | HOM_ALT_FLAG), table(b'A'));
}

#[test]
fn test_build_fraser2_records_and_format_fraser2_tsv() {
    let contigs = vec![FastaContig {
        name: String::from("chr3"),
        seq: b"ACGTACGTACGTACGT".to_vec(),
    }];
    let outliers = vec![sample_fraser_outlier()];
    let snps = vec![IndexSnp {
        chrom_id: 0,
        pos_0b: 6,
        alt_base: b'A',
    }];
    let records = build_fraser2_records("UDN_P1", &contigs, &outliers, &snps);
    assert_eq!(records.len(), 1);
    let rec = &records[0];
    let var = rec
        .nearest_variant
        .as_ref()
        .expect("nearest variant present");
    assert_eq!(
        (
            var.vcf_id_chr.as_str(),
            var.vcf_id_bare.as_str(),
            var.distance_bp
        ),
        ("chr3-7-G-A", "3-7-G-A", 2)
    );
    assert_eq!(
        var.vrs_location.sequence_id,
        ga4gh_sq_curie(&contigs[0].seq)
    );
    assert_eq!((var.vrs_location.start, var.vrs_location.end), (6, 7));
    let tsv = format_fraser2_tsv(&records);
    assert!(tsv.starts_with("sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\t"));
    assert!(
        tsv.contains("UDN_P1\tchr3\t4\t12\t+\t40\t5\t45\t")
            && tsv.contains("\tchr3-7-G-A\tga4gh:SQ.")
    );
}

fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
    let mut s = seed;
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[usize::try_from((s >> 33) & 3).unwrap_or(0)]
        })
        .collect()
}

fn rc_seq(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

fn pack_hq(s: &[u8]) -> (PackedRead2Bit, Vec<u8>) {
    let q = vec![b'I'; s.len()];
    (PackedRead2Bit::from_ascii(s, &q), q)
}

fn align_and_format_sam(
    idx: &pulsar_core::aligner::VariantSplicedIndex,
    names: &[&str],
    r1: (PackedRead2Bit, Vec<u8>),
    r2: (PackedRead2Bit, Vec<u8>),
) -> Vec<Vec<String>> {
    use pulsar_core::aligner::{AlignConfig, align_pair_mates};
    use pulsar_io::fastq::FastqPair;

    let cfg = AlignConfig::default();
    let (m1, m2) = align_pair_mates(idx, &r1.0, &r2.0, &cfg);
    let pair = FastqPair {
        id: "q".to_owned(),
        r1: r1.0,
        r2: r2.0,
        q1: r1.1,
        q2: r2.1,
        long_seqs: None,
    };
    let mut out = String::new();
    append_paired_sam_records(&mut out, &pair, (m1.as_ref(), m2.as_ref()), names);
    out.lines()
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

fn align_seqs(
    idx: &pulsar_core::aligner::VariantSplicedIndex,
    names: &[&str],
    r1: &[u8],
    r2: &[u8],
) -> Vec<Vec<String>> {
    align_and_format_sam(idx, names, pack_hq(r1), pack_hq(r2))
}

fn check_cigar_edits(rf: &[u8], pos1: usize, cigar: &str, seq: &[u8]) -> (usize, usize, bool) {
    let (mut q, mut r, mut mm, mut indel) = (0usize, pos1 - 1, 0usize, false);
    let mut num = 0usize;
    for c in cigar.chars() {
        if c.is_ascii_digit() {
            num = num * 10 + (c as usize - '0' as usize);
            continue;
        }
        match c {
            'M' => {
                for i in 0..num {
                    if r + i >= rf.len() || rf[r + i] != seq[q + i] {
                        mm += 1;
                    }
                }
                q += num;
                r += num;
            }
            'I' => {
                q += num;
                mm += num;
                indel = true;
            }
            'D' => {
                r += num;
                mm += num;
                indel = true;
            }
            'N' => r += num,
            'S' => q += num,
            _ => {}
        }
        num = 0;
    }
    (q, mm, indel)
}

fn parse_tag_usize(fields: &[String], prefix: &str) -> Option<usize> {
    fields
        .iter()
        .find_map(|x| x.strip_prefix(prefix)?.parse().ok())
}

fn idx_contig(name: &str, seq: &[u8]) -> pulsar_core::aligner::IndexContig {
    pulsar_core::aligner::IndexContig {
        name: name.into(),
        seq: seq.to_vec(),
    }
}

#[test]
fn test_e1_144_indel_placement_grid_cigar_matches_nm() {
    use pulsar_core::aligner::VariantSplicedIndex;

    let g = rand_seq(20_000, 7);
    let idx = VariantSplicedIndex::build(&[idx_contig("c1", &g)], &[], &[]);
    let mut bad = 0usize;
    for &(kind, len) in &[
        ("D", 1usize),
        ("D", 2),
        ("D", 3),
        ("I", 1),
        ("I", 2),
        ("I", 3),
    ] {
        for k in (3..97).step_by(4) {
            let p = 5000usize;
            let read: Vec<u8> = if kind == "D" {
                [&g[p..p + k], &g[p + k + len..p + 100 + len]].concat()
            } else {
                let ins: Vec<u8> = (0..len)
                    .map(|i| if g[p + k + i] == b'A' { b'C' } else { b'A' })
                    .collect();
                [&g[p..p + k], &ins, &g[p + k..p + 100 - len]].concat()
            };
            let recs = align_seqs(&idx, &["c1"], &read, &rc_seq(&g[p + 250..p + 350]));
            let f = &recs[0];
            if f[2] == "*" {
                bad += 1;
                continue;
            }
            let pos: usize = f[3].parse().unwrap_or(0);
            let nm = parse_tag_usize(f, "NM:i:").unwrap_or(usize::MAX);
            let (ql, mm, has_indel) = check_cigar_edits(&g, pos, &f[5], f[9].as_bytes());
            if ql != 100 || mm != nm || (!has_indel && mm > 2) {
                bad += 1;
            }
        }
    }
    assert_eq!(
        bad, 0,
        "all 144 E1 indel placement cases must have consistent POS/CIGAR/NM"
    );
}

#[test]
fn test_e2_pair_retention_and_unmapped_mate() {
    use pulsar_core::aligner::VariantSplicedIndex;

    let (ga, gb) = (rand_seq(5_000, 11), rand_seq(5_000, 12));
    let idx2 = VariantSplicedIndex::build(&[idx_contig("A", &ga), idx_contig("B", &gb)], &[], &[]);
    let inter = align_seqs(
        &idx2,
        &["A", "B"],
        &ga[1000..1100],
        &rc_seq(&gb[2000..2100]),
    );
    assert_eq!((inter[0][2].as_str(), inter[0][3].as_str()), ("A", "1001"));
    assert_eq!((inter[1][2].as_str(), inter[1][3].as_str()), ("B", "2001"));
    assert_eq!(inter[0][1].parse::<u16>().unwrap_or(2) & 0x2, 0);
    assert_eq!(inter[1][1].parse::<u16>().unwrap_or(2) & 0x2, 0);

    let same_st = align_seqs(&idx2, &["A", "B"], &ga[1000..1100], &ga[1300..1400]);
    assert_eq!(
        (same_st[0][2].as_str(), same_st[0][3].as_str()),
        ("A", "1001")
    );
    assert_eq!(
        (same_st[1][2].as_str(), same_st[1][3].as_str()),
        ("A", "1301")
    );
    assert_eq!(same_st[0][1].parse::<u16>().unwrap_or(2) & 0x2, 0);
    assert_eq!(same_st[1][1].parse::<u16>().unwrap_or(2) & 0x2, 0);

    let one_unm = align_seqs(&idx2, &["A", "B"], &ga[1000..1100], &[b'N'; 100]);
    assert_eq!(
        (one_unm[0][6].as_str(), one_unm[0][7].as_str()),
        ("=", "1001")
    );
    assert_eq!(
        (one_unm[1][2].as_str(), one_unm[1][3].as_str()),
        ("A", "1001")
    );
    assert_eq!(
        (one_unm[1][6].as_str(), one_unm[1][7].as_str()),
        ("=", "1001")
    );
}

#[test]
fn test_e3_e7_multimapper_and_proper_pair_orientation() {
    use pulsar_core::aligner::VariantSplicedIndex;

    let mut gm = rand_seq(10_000, 21);
    let rep = gm[2000..2600].to_vec();
    gm[7000..7600].copy_from_slice(&rep);
    let idx3 = VariantSplicedIndex::build(&[idx_contig("m", &gm)], &[], &[]);
    let mm = align_seqs(&idx3, &["m"], &gm[7100..7200], &rc_seq(&gm[7300..7400]));
    assert_eq!(mm[0][4], "3");
    assert_eq!(parse_tag_usize(&mm[0], "NH:i:"), Some(2));
    assert_eq!(parse_tag_usize(&mm[0], "HI:i:"), Some(1));
    assert!(mm[0].iter().any(|t| t.starts_with("AS:i:")));

    let g = rand_seq(20_000, 7);
    let idx = VariantSplicedIndex::build(&[idx_contig("c1", &g)], &[], &[]);
    let rf = align_seqs(&idx, &["c1"], &rc_seq(&g[8000..8100]), &g[8300..8400]);
    assert_eq!(rf[0][1].parse::<u16>().unwrap_or(2) & 0x2, 0);
    assert_eq!(rf[1][1].parse::<u16>().unwrap_or(2) & 0x2, 0);
    let fr = align_seqs(&idx, &["c1"], &g[1000..1100], &rc_seq(&g[18000..18100]));
    assert_ne!(fr[0][1].parse::<u16>().unwrap_or(0) & 0x2, 0);
    assert_ne!(fr[1][1].parse::<u16>().unwrap_or(0) & 0x2, 0);
}

#[test]
fn test_e4_e5_e6_e10_nm_vs_score_and_read_too_long() {
    use pulsar_core::aligner::VariantSplicedIndex;

    let g = rand_seq(20_000, 7);
    let alt = if g[6050] == b'A' { b'G' } else { b'A' };
    let snp = IndexSnp {
        chrom_id: 0,
        pos_0b: 6050,
        alt_base: alt,
    };
    let idx = VariantSplicedIndex::build(&[idx_contig("c1", &g)], &[snp], &[]);

    let mut q4 = vec![b'I'; 100];
    (q4[50], q4[60]) = (b'#', b'#');
    let r4 = (PackedRead2Bit::from_ascii(&g[3000..3100], &q4), q4);
    let e4 = align_and_format_sam(&idx, &["c1"], r4, pack_hq(&rc_seq(&g[3200..3300])));
    assert_eq!(parse_tag_usize(&e4[0], "NM:i:"), Some(0));

    let mut read5 = g[6000..6100].to_vec();
    read5[50] = alt;
    let e5 = align_seqs(&idx, &["c1"], &read5, &rc_seq(&g[6200..6300]));
    assert_eq!(parse_tag_usize(&e5[0], "NM:i:"), Some(1));
    assert_eq!(parse_tag_usize(&e5[0], "HP:i:"), Some(1)); // carries the `1|0` ALT: H1
    assert_eq!(parse_tag_usize(&e5[0], "PS:i:"), Some(1));

    let read6 = [&g[4000..4080], b"AGATCGGAAGAGCACACGTC"].concat();
    let e6 = align_seqs(&idx, &["c1"], &read6, &rc_seq(&g[4150..4250]));
    assert_eq!(
        (e6[0][5].as_str(), parse_tag_usize(&e6[0], "NM:i:")),
        ("80M20S", Some(0))
    );

    let mut read10 = g[9000..9100].to_vec();
    (read10[30], read10[70]) = (b'N', b'N');
    let e10 = align_seqs(&idx, &["c1"], &read10, &rc_seq(&g[9200..9300]));
    assert_eq!((e10[0][3].as_str(), e10[0][5].as_str()), ("9001", "100M"));
    assert_eq!(parse_tag_usize(&e10[0], "NM:i:"), Some(2));
    assert_eq!(parse_tag_usize(&e10[0], "HI:i:"), Some(1));
    assert_eq!(parse_tag_usize(&e10[0], "AS:i:"), Some(96));

    assert!(PackedRead2Bit::try_from_ascii(&[b'A'; 193]).is_err());
    let fq1 = std::env::temp_dir().join(format!("pulsar_r1_193_{}.fq", std::process::id()));
    let fq2 = std::env::temp_dir().join(format!("pulsar_r2_193_{}.fq", std::process::id()));
    let body = format!("@r1\n{}\n+\n{}\n", "A".repeat(193), "I".repeat(193));
    std::fs::write(&fq1, &body).unwrap();
    std::fs::write(&fq2, &body).unwrap();
    assert!(pulsar_io::ga4gh::read_fastq_pairs(&fq1, &fq2, None).is_err());
    let _ = (std::fs::remove_file(&fq1), std::fs::remove_file(&fq2));
}

#[test]
fn test_e8_e9_annotated_and_denovo_splice_junctions() {
    use pulsar_core::aligner::{IndexTranscript, VariantSplicedIndex};

    let mut gs = rand_seq(3000, 31);
    gs[350..352].copy_from_slice(b"GT");
    gs[598..600].copy_from_slice(b"AG");
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 900)],
    };
    let idx8 = VariantSplicedIndex::build(&[idx_contig("s", &gs)], &[], &[tx]);
    for (a, b) in [
        (260, 40),
        (300, 50),
        (345, 95),
        (255, 5),
        (340, 90),
        (260, 10),
    ] {
        let read = [&gs[a..350], &gs[600..600 + b]].concat();
        let recs = align_seqs(&idx8, &["s"], &read, &rc_seq(&gs[700..800]));
        assert_eq!(
            (recs[0][3].as_str(), parse_tag_usize(&recs[0], "NM:i:")),
            (&*(a + 1).to_string(), Some(0))
        );
        assert_eq!(recs[0][5], format!("{}M250N{}M", 350 - a, b));
    }
    let idx9 = VariantSplicedIndex::build(&[idx_contig("s", &gs)], &[], &[]);
    for (a, b) in [(290, 40), (310, 60), (330, 80)] {
        let read = [&gs[a..350], &gs[600..600 + b]].concat();
        let recs = align_seqs(&idx9, &["s"], &read, &rc_seq(&gs[700..800]));
        assert_eq!(
            (recs[0][3].as_str(), parse_tag_usize(&recs[0], "NM:i:")),
            (&*(a + 1).to_string(), Some(0))
        );
        assert_eq!(recs[0][5], format!("{}M250N{}M", 350 - a, b));
    }
}
