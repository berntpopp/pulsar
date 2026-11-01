use std::path::Path;

use pulsar_core::splicing::{
    DEFAULT_JACCARD_PSEUDOCOUNT, SpliceTensorConfig, SpliceTensorShard, compute_fraser2_jaccard,
    reduce_splice_shards,
};
use pulsar_io::bam_min::read_bam_fragments;
use pulsar_io::fasta::read_fasta;
use pulsar_io::fastq::read_fastq_pairs;
use pulsar_io::gtf::read_gtf_transcripts;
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
