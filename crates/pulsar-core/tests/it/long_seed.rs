//! Dense exon seed table rescues high-error long reads that carry no error-free primary 21-mer.

use pulsar_core::aligner::{AlignConfig, IndexTranscript, align_long_read};
use pulsar_core::aligner_long_seed::LongSeedIndex;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::aligner_long::idx;

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

#[test]
fn dense_exon_seeds_map_a_read_without_error_free_21mers_on_both_strands() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5EED);
    let mut r: Vec<u8> = (0..30_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    r[6_000..6_002].copy_from_slice(b"GT");
    r[12_000 - 2..12_000].copy_from_slice(b"AG");
    let exons = vec![(5_000, 6_000), (12_000, 13_000)];
    let mut index = idx(&r, std::slice::from_ref(&exons), SpliceStrand::Forward);
    // A substitution every 18 bp: no error-free 21-mer, three error-free 15-mers per gap.
    let mut read: Vec<u8> = [&r[5_200..6_000], &r[12_000..12_800]].concat();
    for i in (9..read.len()).step_by(18) {
        read[i] = if read[i] == b'A' { b'C' } else { b'A' };
    }
    let cfg = AlignConfig::default();
    assert!(align_long_read(&index, &read, &cfg).is_none());
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons,
    };
    let dense = LongSeedIndex::build(&index, &[tx]);
    assert!(dense.len() > 500 && dense.heap_bytes() > dense.len() * 8);
    index.long_seeds = Some(dense);
    for (seq, is_rc) in [(read.clone(), false), (revcomp(&read), true)] {
        let aln = align_long_read(&index, &seq, &cfg).expect("dense seeds map read");
        assert_eq!((aln.chrom_id, aln.is_rc), (0, is_rc));
        assert!(aln.start.abs_diff(5_200) <= 30, "start {}", aln.start);
        assert!(aln.end.abs_diff(12_800) <= 30, "end {}", aln.end);
        let jx: Vec<(u32, u32)> = aln
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(jx, vec![(6_000, 12_000)]);
    }
}
