use std::path::Path;

use pulsar_core::aligner::{IndexSnp, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, Fraser2CohortOutlier, HaplotypeTag, SpliceStrand,
};
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::ga4gh::{
    SamRecordSpec, VrsSequenceLocation, append_paired_sam_records, build_genefoundry_records,
    format_fraser2_tsv, format_sam_header, format_sam_record, ga4gh_sha512t24u, ga4gh_sq_curie,
    normalize_vcf_allele,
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
    let fasta_path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/rnavar/genome.fasta");
    if !fasta_path.exists() {
        return;
    }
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
    assert_eq!(lines[3], "@PG\tID:PULSAR\tPN:pulsar\tVN:0.1.0");
}

#[test]
fn test_format_sam_record_mapped_spliced_forward_alt_h1() {
    let spans = [
        AlignedSpan::new(100, 150, 50),
        AlignedSpan::new(250, 300, 50),
    ];
    let spec = SamRecordSpec {
        qname: "read_001",
        flag: 0,
        rname: "chr22",
        mapq: 60,
        seq: b"ACGT",
        qual: b"IIII",
        edit_distance: 1,
        spans: &spans,
        strand: SpliceStrand::Forward,
        haplotype: HaplotypeTag::AltH1,
    };
    let record = format_sam_record(&spec);
    assert_eq!(
        record,
        "read_001\t0\tchr22\t101\t60\t50M100N50M\t*\t0\t0\tACGT\tIIII\tNM:i:1\tXS:A:+\tHP:i:1"
    );
}

#[test]
fn test_format_sam_record_mapped_deletion_bridged_reverse_ref_h2() {
    let spans = [
        AlignedSpan::new(100, 150, 50),
        AlignedSpan::new(152, 200, 48),
    ];
    let spec = SamRecordSpec {
        qname: "read_002",
        flag: 16,
        rname: "chr1",
        mapq: 40,
        seq: b"AACC",
        qual: b"FFFF",
        edit_distance: 2,
        spans: &spans,
        strand: SpliceStrand::Reverse,
        haplotype: HaplotypeTag::RefH2,
    };
    let record = format_sam_record(&spec);
    assert_eq!(
        record,
        "read_002\t16\tchr1\t101\t40\t50M2D48M\t*\t0\t0\tAACC\tFFFF\tNM:i:2\tXS:A:-\tHP:i:2"
    );
}

#[test]
fn test_format_sam_record_unmapped_empty_spans() {
    let spec = SamRecordSpec {
        qname: "read_unmapped",
        flag: 0,
        rname: "*",
        mapq: 255,
        seq: b"ACGT",
        qual: b"IIII",
        edit_distance: 0,
        spans: &[],
        strand: SpliceStrand::Unknown,
        haplotype: HaplotypeTag::Unknown,
    };
    let record = format_sam_record(&spec);
    // Unmapped flag (0x4) set, POS = 0, MAPQ = 0, CIGAR = *, no tags
    assert_eq!(record, "read_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII");
}

#[test]
fn test_format_sam_record_unmapped_flag_set() {
    let spans = [AlignedSpan::new(100, 150, 50)];
    let spec = SamRecordSpec {
        qname: "read_unmapped_flag",
        flag: 4,
        rname: "*",
        mapq: 60,
        seq: b"ACGT",
        qual: b"",
        edit_distance: 0,
        spans: &spans,
        strand: SpliceStrand::Unknown,
        haplotype: HaplotypeTag::Unknown,
    };
    let record = format_sam_record(&spec);
    // With 0x4 flag set, treated as unmapped
    assert_eq!(
        record,
        "read_unmapped_flag\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*"
    );
}

#[test]
fn test_format_sam_record_single_span_unphased() {
    let spans = [AlignedSpan::new(50, 150, 100)];
    let spec = SamRecordSpec {
        qname: "read_single",
        flag: 0,
        rname: "chrX",
        mapq: 50,
        seq: b"A",
        qual: b"I",
        edit_distance: 0,
        spans: &spans,
        strand: SpliceStrand::Forward,
        haplotype: HaplotypeTag::Unknown,
    };
    let record = format_sam_record(&spec);
    // Single span -> no XS tag even though strand is Forward; Unknown haplotype -> no HP tag
    assert_eq!(
        record,
        "read_single\t0\tchrX\t51\t50\t100M\t*\t0\t0\tA\tI\tNM:i:0"
    );
}

fn make_indel_mate(is_rc: bool, g_s: u32, g_e: u32, r_pos: u8, delta: i8) -> MateAlignment {
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans[0] = AlignedSpan::new(g_s, g_e, 10);
    MateAlignment {
        chrom_id: 0,
        is_rc,
        edit_distance: delta.unsigned_abs(),
        core_edits: delta.unsigned_abs(),
        alt_matches: 0,
        soft_clipped: 0,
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
    let r1 = PackedRead2Bit::from_ascii(b"ACGTACGTAC", b"IIIIIIIIII");
    let r2 = PackedRead2Bit::from_ascii(b"TGCATGCATG", b"IIIIIIIIII");
    let m1 = make_indel_mate(false, 100, 108, 4, -2);
    let m2 = make_indel_mate(true, 200, 216, 5, 6);
    let mut out = String::new();
    append_paired_sam_records(
        &mut out,
        "frag_indel",
        (&r1, &r2),
        (Some(&m1), Some(&m2)),
        &["chr1"],
    );
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2);
    let f1: Vec<&str> = lines[0].split('\t').collect();
    let f2: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(
        f1[5], "4M2I4M",
        "2-bp insertion must emit 4M2I4M (4+2+4 == 10)"
    );
    assert_eq!(
        f2[5], "5M6D5M",
        "6-bp deletion must emit 5M6D5M (5+5 == 10)"
    );
}

fn sample_fraser_outlier() -> Fraser2CohortOutlier {
    use pulsar_core::splicing::{Fraser2JaccardRow, PackedJunctionKey};
    Fraser2CohortOutlier {
        sample_idx: 0,
        row: Fraser2JaccardRow {
            key: PackedJunctionKey::new(0, 4, 12, SpliceStrand::Forward)
                .unwrap_or(PackedJunctionKey(0)),
            split_count: 40,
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

#[test]
fn test_build_genefoundry_records_and_format_fraser2_tsv() {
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
    let records = build_genefoundry_records("UDN_P1", &contigs, &outliers, &snps, Some("TIMMDC1"));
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
    let mcp = &rec.genefoundry_mcp_calls;
    assert_eq!(
        mcp.spliceai_predict_splicing.as_ref().map(|c| c.distance),
        Some(50)
    );
    assert_eq!(
        mcp.autopvs1_get_variant_pvs1_data
            .as_ref()
            .map(|c| c.genome_version.as_str()),
        Some("hg38")
    );
    assert_eq!(
        mcp.gnomad_get_variant_frequencies
            .as_ref()
            .map(|c| c.variant_id.as_str()),
        Some("3-7-G-A")
    );
    assert_eq!(
        mcp.gtex_get_median_expression_levels
            .as_ref()
            .map(|c| c.gencode_id.as_str()),
        Some("TIMMDC1")
    );
    let tsv = format_fraser2_tsv(&records);
    assert!(tsv.starts_with("sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\t"));
    assert!(
        tsv.contains("UDN_P1\tchr3\t4\t12\t+\t40\t5\t45\t")
            && tsv.contains("\tchr3-7-G-A\tga4gh:SQ.")
    );
}
