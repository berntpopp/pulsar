//! Splice-table evidence from reads that fit two loci equally well.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_long_batch,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, Fraser2JaccardRow, HaplotypeTag, SpliceStrand,
    SpliceTensorConfig, SpliceTensorShard, compute_fraser2_jaccard, reduce_splice_shards,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// `c0` holds one gene, `c1` another one and, if `twin`, an identical copy of the first.
fn index(twin: bool) -> (Vec<u8>, VariantSplicedIndex) {
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let mut seqs = [0; 2].map(|_| {
        let mut s: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        s[5_300..5_302].copy_from_slice(b"GT");
        s[5_998..6_000].copy_from_slice(b"AG");
        s
    });
    if twin {
        let gene = seqs[0][4_000..8_000].to_vec();
        seqs[1][4_000..8_000].copy_from_slice(&gene);
    }
    let a = seqs[0].clone();
    let contigs = seqs.map(|seq| IndexContig {
        name: format!("c{}", u8::from(seq != a)),
        seq,
    });
    let txs = [0, 1].map(|chrom_id| IndexTranscript {
        chrom_id,
        strand: SpliceStrand::Forward,
        exons: vec![(4_500, 5_300), (6_000, 6_800)],
    });
    (a, VariantSplicedIndex::build(&contigs, &[], &txs))
}

/// `(split, ambiguous)` of the gene's intron, summed over both copies.
fn intron_counts(rows: &[Fraser2JaccardRow]) -> (u32, u32) {
    rows.iter()
        .filter(|r| (r.key.donor_pos(), r.key.acceptor_pos()) == (5_300, 6_000))
        .fold((0, 0), |(s, m), r| {
            (s + r.split_count, m + r.ambiguous_split)
        })
}

#[test]
fn short_reads_of_identical_genes_are_counted_and_marked() {
    for (twin, want) in [(false, (8, 0)), (true, (8, 8))] {
        let (a, idx) = index(twin);
        let mrna = [&a[4_500..5_300], &a[6_000..6_800]].concat();
        let read = |at: usize| PackedRead2Bit::from_ascii(&mrna[at..at + 100], &[b'I'; 100]);
        let pairs: Vec<_> = (0..8)
            .map(|i| (read(720 + i * 5), read(900 + i * 5).revcomp()))
            .collect();
        let rows = crate::align_pairs(&idx, &pairs, &AlignConfig::default()).jaccard_rows;
        assert_eq!(intron_counts(&rows), want, "twin {twin}");
    }
}

#[test]
fn long_reads_of_identical_genes_are_counted_and_marked() {
    for (twin, want) in [(false, (6, 0)), (true, (6, 6))] {
        let (a, idx) = index(twin);
        let mrna = [&a[4_500..5_300], &a[6_000..6_800]].concat();
        let reads: Vec<_> = (0..6)
            .map(|i| mrna[i * 20..1_500 + i * 10].to_vec())
            .collect();
        let rows = align_long_batch(&idx, &reads, &AlignConfig::default()).jaccard_rows;
        assert_eq!(intron_counts(&rows), want, "twin {twin}");
    }
}

/// One mate that places the junction uniquely settles it for the fragment, whatever the order.
#[test]
fn a_uniquely_placed_mate_settles_the_junction() {
    let jn = |ambiguous| CandidateJunction {
        ambiguous,
        ..CandidateJunction::new(5_300, 6_000, 40, 40, SpliceStrand::Forward)
    };
    for (mates, want) in [
        ([true, false], (1, 0)),
        ([false, true], (1, 0)),
        ([true, true], (1, 1)),
    ] {
        let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
        let spans = [AlignedSpan::new(5_260, 5_300, 40)];
        shard.observe_raw(0, HaplotypeTag::Unknown, &spans, &mates.map(jn));
        let rows = compute_fraser2_jaccard(&reduce_splice_shards([shard]), 0.0);
        assert_eq!(intron_counts(&rows), want, "{mates:?}");
    }
}
