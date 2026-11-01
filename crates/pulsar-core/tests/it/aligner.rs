use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex, align_paired_batch,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

#[test]
fn end_to_end_variant_spliced_aligner_maps_exonic_annotated_vcf_and_denovo_junctions() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5055_4C53_4152);
    let bases = *b"ACGT";
    let mut ref_seq: Vec<u8> = (0..12_000).map(|_| bases[rng.gen_range(0..4)]).collect();
    for &(d, a) in &[(2_000usize, 3_500usize), (3_700, 5_200), (8_000, 9_200)] {
        ref_seq[d..d + 2].copy_from_slice(b"GT");
        ref_seq[a - 2..a].copy_from_slice(b"AG");
    }

    // Inject heterozygous VCF SNP inside Exon 1 at 1_960 and Exon 2 at 3_530
    let alt_1960 = if ref_seq[1_960] == b'A' { b'G' } else { b'A' };
    let alt_3530 = if ref_seq[3_530] == b'C' { b'T' } else { b'C' };
    let mut alt_seq = ref_seq.clone();
    alt_seq[1_960] = alt_1960;
    alt_seq[3_530] = alt_3530;

    let index = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr22".to_owned(),
            seq: ref_seq.clone(),
        }],
        &[
            IndexSnp {
                chrom_id: 0,
                pos_0b: 1_960,
                alt_base: alt_1960,
            },
            IndexSnp {
                chrom_id: 0,
                pos_0b: 3_530,
                alt_base: alt_3530,
            },
        ],
        &[IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(1_500, 2_000), (3_500, 3_700), (5_200, 6_000)],
        }],
    );

    let pairs = synthesize_test_pairs(&ref_seq, &alt_seq);
    let summary = align_paired_batch(&index, &pairs, &AlignConfig::default());

    assert_eq!(summary.total_fragments, pairs.len());
    assert_eq!(summary.mapped_fragments, pairs.len());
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
    assert!(
        denovo_junc.is_some_and(|r| r.split_count == 16),
        "De novo unannotated GT-AG intron must be rescued cleanly"
    );
}

fn synthesize_test_pairs(ref_seq: &[u8], alt_seq: &[u8]) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let qual = vec![b'I'; 150];
    let mut pairs = Vec::with_capacity(64);

    // 1. 16 unspliced exonic fragments across [1_550 .. 1_900)
    for i in 0..16usize {
        let s = 1_550 + i * 4;
        let r1 = PackedRead2Bit::from_ascii(&ref_seq[s..s + 150], &qual);
        let r2 = PackedRead2Bit::from_ascii(&ref_seq[s + 120..s + 270], &qual).revcomp();
        pairs.push((r1, r2));
    }
    // 2. 16 annotated spliced fragments crossing [2_000, 3_500) carrying BOTH VCF ALT SNPs!
    for i in 0..16usize {
        let left_len = 65 + i * 2;
        let right_len = 150 - left_len;
        let mut r1_seq = Vec::with_capacity(150);
        r1_seq.extend_from_slice(&alt_seq[2_000 - left_len..2_000]);
        r1_seq.extend_from_slice(&alt_seq[3_500..3_500 + right_len]);
        let r1 = PackedRead2Bit::from_ascii(&r1_seq, &qual);
        let r2 = PackedRead2Bit::from_ascii(&alt_seq[3_520..3_670], &qual).revcomp();
        pairs.push((r1, r2));
    }
    // 3. 16 unspliced donor-spanning fragments across 2_000 (feeding retroactive unsplit_donor!)
    for i in 0..16usize {
        let s = 1_920 + i * 2;
        let r1 = PackedRead2Bit::from_ascii(&ref_seq[s..s + 150], &qual);
        let r2 = PackedRead2Bit::from_ascii(&ref_seq[s + 40..s + 190], &qual).revcomp();
        pairs.push((r1, r2));
    }
    // 4. 16 unannotated de novo spliced fragments crossing [8_000, 9_200) (75M 1200N 75M)
    for i in 0..16usize {
        let left_len = 60 + i * 2;
        let right_len = 150 - left_len;
        let mut r1_seq = Vec::with_capacity(150);
        r1_seq.extend_from_slice(&ref_seq[8_000 - left_len..8_000]);
        r1_seq.extend_from_slice(&ref_seq[9_200..9_200 + right_len]);
        let r1 = PackedRead2Bit::from_ascii(&r1_seq, &qual);
        let r2 = PackedRead2Bit::from_ascii(&ref_seq[9_210..9_360], &qual).revcomp();
        pairs.push((r1, r2));
    }
    pairs
}
