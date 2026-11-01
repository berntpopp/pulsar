use std::path::Path;

use pulsar_core::splicing::{AlignedSpan, HaplotypeTag, SpliceStrand};
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::ga4gh::{
    SamRecordSpec, VrsSequenceLocation, format_sam_header, format_sam_record, ga4gh_sha512t24u,
    ga4gh_sq_curie, normalize_vcf_allele,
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
