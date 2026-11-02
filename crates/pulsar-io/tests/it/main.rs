use std::fs;
use std::path::Path;

use pulsar_core::aligner::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use pulsar_core::index::{PulsarHashBucket, PulsarHashRecord, RefAltCacheBlock};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, SpliceStrand, SpliceTensorConfig,
    SpliceTensorShard, compute_fraser2_jaccard, reduce_splice_shards,
};
use pulsar_io::bam_min::{read_bam_fragments, write_paired_bam_file};
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::fastq::{FastqPair, read_fastq_pairs};
use pulsar_io::gtf::read_gtf_transcripts;
use pulsar_io::hugepage::{
    HugePageBuffer, MmapFile, PageMode, view_pidx_tables, write_pidx_raw_tables,
};
use pulsar_io::vcf::read_vcf_variants;

#[test]
fn parses_real_rnavar_fasta_gtf_vcf_fastq_and_star_bam() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/rnavar");
    if !root.exists() {
        return;
    }

    let contigs = read_fasta(&root.join("genome.fasta")).unwrap_or_default();
    assert_eq!(contigs.len(), 1);
    assert_eq!(contigs[0].name, "chr22");
    assert_eq!(contigs[0].seq.len(), 40_001);

    let (txs, juncs) = read_gtf_transcripts(&root.join("genome.gtf")).unwrap_or_default();
    assert!(txs.len() >= 2);
    assert!(juncs.len() >= 4);

    let vcf = read_vcf_variants(&root.join("dbsnp_146.hg38.vcf.gz"));
    assert!(vcf.is_ok());
    let vcf_set = vcf.unwrap_or_default();
    let snps = vcf_set.snps_by_chrom.get("chr22");
    assert!(snps.is_some_and(|v| v.len() > 100));

    let pairs = read_fastq_pairs(
        &root.join("test_rnaseq_1.fastq.gz"),
        &root.join("test_rnaseq_2.fastq.gz"),
        None,
    )
    .unwrap_or_default();
    assert!(pairs.len() > 4_000);
    assert_eq!(pairs[0].r1.len, 97);
    assert!(pairs.iter().any(|p| p.r1.len == 151));

    let bam = read_bam_fragments(&root.join("test.rna.paired_end.sorted.bam"), 2);
    assert!(bam.is_ok());
    let summary = bam.unwrap_or_default();
    assert_eq!(summary.primary_records, 7_042);
    assert!(summary.fragments.len() > 3_000);
}

#[test]
fn parses_real_fraser_clinical_bams_despite_trailing_tab_header() {
    let bam_path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/fraser/sample1.bam");
    if !bam_path.exists() {
        return;
    }
    let summary = read_bam_fragments(&bam_path, 2).unwrap_or_default();
    assert!(summary.primary_records > 700);
    assert!(summary.ref_names.iter().any(|n| n == "chr3" || n == "3"));

    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    for f in &summary.fragments {
        shard.observe_fragment(f);
    }
    let tensor = reduce_splice_shards(&[shard]);
    let rows = compute_fraser2_jaccard(&tensor, DEFAULT_JACCARD_PSEUDOCOUNT);
    assert!(rows.len() >= 5);
}

fn build_test_mate_alignments() -> Vec<(Option<MateAlignment>, Option<MateAlignment>)> {
    let mut spans1 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans1[0] = AlignedSpan::new(100, 120, 20);
    spans1[1] = AlignedSpan::new(300, 320, 20);
    let mut juncs1 = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS];
    juncs1[0] = CandidateJunction::new(120, 300, 20, 20, SpliceStrand::Forward);
    let m1 = MateAlignment {
        chrom_id: 0,
        is_rc: false,
        edit_distance: 1,
        core_edits: 0,
        alt_matches: 1,
        soft_clipped: 0,
        r_start: 0,
        r_end: 40,
        indel_r_pos: 0,
        indel_delta: 0,
        tier: RealignTier::Tier0HammingVcf,
        span_cnt: 2,
        spans: spans1,
        junc_cnt: 1,
        junctions: juncs1,
    };
    let mut spans2 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans2[0] = AlignedSpan::new(340, 376, 36);
    let m2 = MateAlignment {
        chrom_id: 0,
        is_rc: true,
        edit_distance: 2,
        core_edits: 2,
        alt_matches: 0,
        soft_clipped: 2,
        r_start: 2,
        r_end: 40,
        indel_r_pos: 18,
        indel_delta: 2,
        tier: RealignTier::Tier1AMicroWfa,
        span_cnt: 1,
        spans: spans2,
        junc_cnt: 0,
        junctions: [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS],
    };
    let mut spans3 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans3[0] = AlignedSpan::new(500, 543, 40);
    let m3 = MateAlignment {
        indel_r_pos: 20,
        indel_delta: -3,
        is_rc: false,
        r_start: 0,
        r_end: 40,
        soft_clipped: 0,
        spans: spans3,
        ..m2
    };
    vec![(Some(m1), Some(m2)), (Some(m3), None)]
}

#[test]
fn parallel_bgzf_bam_writer_and_reader_roundtrip_spliced_indel_and_phased_mates() {
    let tmp = std::env::temp_dir().join(format!("pulsar_bam_rt_{}.bam", std::process::id()));
    let contigs = vec![FastaContig {
        name: "chr1".to_owned(),
        seq: b"ACGT".repeat(1_000),
    }];
    let r1 = PackedRead2Bit::from_ascii(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", &[35; 40]);
    let r2 = PackedRead2Bit::from_ascii(b"TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA", &[35; 40]);
    let pairs = vec![
        FastqPair {
            id: "frag_spliced_indel".to_owned(),
            r1,
            r2,
        },
        FastqPair {
            id: "frag_del_unmapped".to_owned(),
            r1,
            r2,
        },
    ];
    let mates = build_test_mate_alignments();

    assert!(write_paired_bam_file(&tmp, &contigs, &pairs, &mates).is_ok());
    let raw = fs::read(&tmp).unwrap_or_default();
    assert!(raw.len() > 28);
    assert_eq!(&raw[raw.len() - 28..raw.len() - 24], b"\x1f\x8b\x08\x04");

    let parsed = read_bam_fragments(&tmp, 0).unwrap_or_default();
    let _ = fs::remove_file(&tmp);
    assert_eq!(parsed.primary_records, 3);
    assert_eq!(parsed.fragments.len(), 2);
    assert!(parsed.fragments.iter().any(|f| !f.junctions.is_empty()));
}

#[test]
fn zero_copy_pidx_mmap_roundtrip_and_corruption_guards() -> std::io::Result<()> {
    let tmp = std::env::temp_dir().join(format!("pulsar_idx_rt_{}.pidx", std::process::id()));
    let mut b0 = PulsarHashBucket::EMPTY;
    b0.records[0] = PulsarHashRecord::new_hit(7, 3, false, 123_456);
    let primary = vec![b0; 4];
    let overflow = vec![PulsarHashBucket::EMPTY; 2];
    let blocks = RefAltCacheBlock::encode_reference_with_snps(&b"ACGT".repeat(32), &[None; 128]);

    write_pidx_raw_tables(&tmp, &primary, &overflow, &blocks, 42)?;
    let m = MmapFile::open_huge(&tmp)?;
    assert!(!m.is_empty());
    assert!(m.len() >= 64);
    let (hdr, pri, ov, blk) = view_pidx_tables(&m)?;
    assert_eq!(hdr.total_seeds, 42);
    assert_eq!(pri.len(), 4);
    assert_eq!(ov.len(), 2);
    assert_eq!(blk.len(), 1);
    assert_eq!(pri[0].records[0].flat_coord(), 123_456);

    fs::write(&tmp, b"short")?;
    assert!(MmapFile::open_huge(&tmp).is_err());
    fs::write(&tmp, [0u8; 128])?;
    let bad_map = MmapFile::open_huge(&tmp)?;
    assert!(view_pidx_tables(&bad_map).is_err());
    let _ = fs::remove_file(&tmp);

    let mut hbuf = HugePageBuffer::<PulsarHashBucket>::new_zeroed(8, PageMode::Standard4K)?;
    assert_eq!(hbuf.len(), 8);
    assert!(!hbuf.is_empty());
    hbuf.as_mut_slice()[0] = b0;
    assert_eq!(hbuf.as_slice()[0].records[0].flat_coord(), 123_456);
    Ok(())
}

#[test]
fn long_fastq_reader_parses_single_end_records() -> std::io::Result<()> {
    let fq_tmp = std::env::temp_dir().join(format!("pulsar_long_{}.fastq", std::process::id()));
    let long_seq = b"ACGT".repeat(250);
    let long_qual = vec![b'I'; 1_000];
    let fq_body = format!(
        "@long_read_1/1 extra\n{}\n+\n{}\n",
        String::from_utf8_lossy(&long_seq),
        String::from_utf8_lossy(&long_qual)
    );
    fs::write(&fq_tmp, fq_body)?;
    let long_recs =
        pulsar_io::fastq::read_long_fastq(&fq_tmp, Some(10)).map_err(std::io::Error::other)?;
    let _ = fs::remove_file(&fq_tmp);
    assert_eq!(long_recs.len(), 1);
    assert_eq!(long_recs[0].id, "long_read_1");
    assert_eq!(long_recs[0].seq.len(), 1_000);
    Ok(())
}

#[test]
fn clinical_prioritizer_ranks_pvs1_frameshift_and_generates_genefoundry_batch() {
    use pulsar_core::phasing::{
        AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, NativePhasingReport, VariantClass,
    };
    use pulsar_core::splicing::SpliceStrand;
    use pulsar_io::clinical_prioritizer::prioritize_clinical_rna_outliers;
    use pulsar_io::fasta::FastaContig;

    let mut seq = vec![b'C'; 2_000];
    seq[498..506].copy_from_slice(b"AGGTAAGT");
    seq[984..1_002].copy_from_slice(b"TTTTTTTTTTTTTCAGGG");
    let contigs = vec![FastaContig {
        name: "chr22".to_owned(),
        seq,
    }];
    let ph = NativePhasingReport {
        variants: vec![DiscoveredRnaVariant {
            chrom_id: 0,
            pos_0b: 495,
            ref_base: b'C',
            alt_base: b'T',
            ref_count: 8,
            alt_count: 8,
            depth: 16,
            af: 0.5,
            gq: 45,
            strand: SpliceStrand::Forward,
            class: VariantClass::GermlineHet,
            phase_set_1b: Some(496),
            alt_on_hap1: true,
            linkage_r2: 1.0,
        }],
        asj_rows: vec![AlleleSpecificJunction {
            chrom_id: 0,
            donor_pos: 500,
            acceptor_pos: 1_000,
            strand: SpliceStrand::Forward,
            phase_set_1b: 496,
            anchor_snp_1b: 496,
            h1_inc: 10,
            h1_exc: 1,
            h2_inc: 1,
            h2_exc: 10,
            psi_h1: 0.909,
            psi_h2: 0.091,
            delta_psi: 0.818,
            p_value: 1e-5,
            padj_fdr: 1e-4,
            classification: AsjClass::CisAlleleSpecific,
        }],
        cis_asj_count: 1,
        ..NativePhasingReport::default()
    };
    let report = prioritize_clinical_rna_outliers("K562", &contigs, &ph, &ph.refine_report);
    assert_eq!(report.candidates.len(), 1);
    assert_eq!(report.candidates[0].acmg_tier.as_str(), "PVS1_Strong");
    assert_eq!(
        report.mcp_batch_plan.spliceai_batch_variants[0],
        "chr22-496-C-T"
    );
    assert_eq!(report.mcp_batch_plan.gnomad_variant_ids[0], "22-496-C-T");
}
