//! Splice-table evidence from reads that fit two loci equally well.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_long_batch,
    align_pair_mates,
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

/// A copy of a gene with one isoform is found although the other copy has more, on either strand.
/// With exons of 35 bp, one read has a window per isoform and junction: they must not crowd it out.
#[test]
fn a_gene_copy_with_fewer_isoforms_is_not_missed() {
    for (n_exons, exon_len, isoforms) in [(8, 100, 6), (14, 35, 3)] {
        for inverted in [false, true] {
            let (mrna, idx) = gene_copy((n_exons, exon_len, isoforms), inverted, None);
            for at in 0..=mrna.len() - 250 {
                let case = (n_exons, inverted, at);
                assert_eq!(pair_nh(&idx, &mrna, at), [Some((2, 3)); 2], "{case:?}");
            }
        }
    }
}

/// A sequencing error in the second mate makes a seed that fits elsewhere on the strand searched
/// first. That strand then has more seeds, but not more hits: the copy on the other one is a tie.
#[test]
fn a_chance_seed_does_not_hide_an_inverted_copy() {
    let (mrna, idx) = gene_copy((8, 100, 6), true, Some(105));
    let mrna = revcomp(&mrna);
    for at in 460..=480 {
        assert_eq!(pair_nh(&idx, &mrna, at), [Some((2, 3)); 2], "read at {at}");
    }
}

fn pair_nh(idx: &VariantSplicedIndex, mrna: &[u8], at: usize) -> [Option<(u8, u8)>; 2] {
    let read = |at: usize| PackedRead2Bit::from_ascii(&mrna[at..at + 100], &[b'I'; 100]);
    let (r1, r2) = (read(at), read(at + 150).revcomp());
    let (a, b) = align_pair_mates(idx, &r1, &r2, &AlignConfig::default());
    [a, b].map(|m| m.map(|m| (m.nh, m.mapq())))
}

/// The mRNA and the index of a gene of `n_exons` exons of `exon_len` bp with `isoforms` isoforms,
/// and of a copy with one. The mRNA has an error at `error`; the bases around it are also elsewhere.
fn gene_copy(
    (n_exons, exon_len, isoforms): (u32, u32, u32),
    inverted: bool,
    error: Option<usize>,
) -> (Vec<u8>, VariantSplicedIndex) {
    let mut rng = ChaCha8Rng::seed_from_u64(5);
    let mut rs = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect() };
    let exon = |i: u32| (500 + i * 700, 500 + i * 700 + exon_len);
    let exons: Vec<(u32, u32)> = (0..n_exons).map(exon).collect();
    let size = 500 + n_exons * 700;
    let mut gene = rs(size as usize);
    for w in exons.windows(2) {
        gene[w[0].1 as usize..w[0].1 as usize + 2].copy_from_slice(b"GT");
        gene[w[1].0 as usize - 2..w[1].0 as usize].copy_from_slice(b"AG");
    }
    let mut mrna: Vec<u8> = exons
        .iter()
        .flat_map(|&(s, e)| gene[s as usize..e as usize].to_vec())
        .collect();
    let (pad, mut far) = (rs(3_000), rs(3_000));
    if let Some(at) = error {
        mrna[at] = if mrna[at] == b'A' { b'C' } else { b'A' };
        far[1_000..1_030].copy_from_slice(&revcomp(&mrna[at - 15..at + 15]));
    }
    let mut copy = gene.clone();
    let gene_at = size + 6_000;
    let tx = |strand, exons| IndexTranscript {
        chrom_id: 0,
        strand,
        exons,
    };
    let isoform = |skip: u32| {
        let kept = (0..n_exons).filter(|&i| skip == 0 || i != skip).map(exon);
        tx(
            SpliceStrand::Forward,
            kept.map(|(s, e)| (s + gene_at, e + gene_at)).collect(),
        )
    };
    let mut txs: Vec<_> = (0..isoforms).map(isoform).collect();
    txs.push(if inverted {
        copy = revcomp(&copy);
        let end = 3_000 + size;
        let at = exons.iter().rev().map(|&(s, e)| (end - e, end - s));
        tx(SpliceStrand::Reverse, at.collect())
    } else {
        let at = exons.iter().map(|&(s, e)| (s + 3_000, e + 3_000));
        tx(SpliceStrand::Forward, at.collect())
    });
    let contig = IndexContig {
        name: "c0".into(),
        seq: [&pad[..], &copy, &far, &gene, &pad].concat(),
    };
    (mrna, VariantSplicedIndex::build(&[contig], &[], &txs))
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    let comp = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    seq.iter().rev().map(comp).collect()
}
