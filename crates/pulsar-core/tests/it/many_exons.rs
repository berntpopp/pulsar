//! Reads over more exons than a mate holds blocks (six): the longest stretch of six is aligned, the
//! rest is clipped, and the read is mapped although so much of it is clipped.

#![expect(
    clippy::unwrap_used,
    reason = "simulation helpers outside #[test] functions"
)]

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const LEN: usize = 150;
const BLOCKS: usize = 6;

/// One gene of 12 exons of 14-22 bp between two of 200 bp, 300 bp introns.
fn gene(seed: u64) -> (Vec<u8>, Vec<(usize, usize)>, VariantSplicedIndex) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let (mut exons, mut pos) = (Vec::new(), 1_000);
    for i in 0..14 {
        let len = [rng.gen_range(14..=22), 200][usize::from(i == 0 || i == 13)];
        exons.push((pos, pos + len));
        pos += len + 300;
    }
    let mut seq: Vec<u8> = (0..pos + 1_000)
        .map(|_| b"ACGT"[rng.gen_range(0..4)])
        .collect();
    for w in exons.windows(2) {
        seq[w[0].1..w[0].1 + 2].copy_from_slice(b"GT");
        seq[w[1].0 - 2..w[1].0].copy_from_slice(b"AG");
    }
    let v = |x: usize| u32::try_from(x).unwrap();
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: exons.iter().map(|&(s, e)| (v(s), v(e))).collect(),
    };
    let ctg = IndexContig {
        name: "c".into(),
        seq: seq.clone(),
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    (seq, exons, idx)
}

/// Genomic blocks of transcript bases `[at, at + LEN)`.
fn blocks(exons: &[(usize, usize)], at: usize) -> Vec<(usize, usize)> {
    let mut t = 0;
    let mut out = Vec::new();
    for &(s, e) in exons {
        let (lo, hi) = (at.max(t), (at + LEN).min(t + e - s));
        if lo < hi {
            out.push((s + lo - t, s + hi - t));
        }
        t += e - s;
    }
    out
}

#[test]
fn reads_over_more_than_six_exons_keep_the_longest_six() {
    let bp = |b: &[(usize, usize)]| b.iter().map(|x| x.1 - x.0).sum::<usize>();
    let (mut most, mut longest_clip) = (0, 0);
    for seed in 0..12 {
        let (seq, exons, idx) = gene(0x4741_5445 + seed);
        let total = bp(&exons);
        for at in (110..total - LEN - 110).step_by(3) {
            let truth = blocks(&exons, at);
            if truth.len() <= BLOCKS {
                continue;
            }
            let mut want = &truth[..BLOCKS];
            for w in truth.windows(BLOCKS) {
                if bp(w) > bp(want) {
                    want = w;
                }
            }
            (most, longest_clip) = (most.max(truth.len()), longest_clip.max(LEN - bp(want)));
            let exact: Vec<u8> = truth.iter().flat_map(|b| &seq[b.0..b.1]).copied().collect();
            for errors in 0..=1 {
                let mut r = exact.clone();
                // Read offset 75 lies in every longest stretch.
                if errors > 0 {
                    r[75] = b"CGTA"[b"ACGT".iter().position(|&b| b == r[75]).unwrap()];
                }
                let read = PackedRead2Bit::from_ascii(&r, &[b'I'; LEN]);
                for rc in [false, true] {
                    let q = if rc { read.revcomp() } else { read };
                    let none = PackedRead2Bit::from_ascii(&[], &[]);
                    let m = align_pair_mates(&idx, &q, &none, &AlignConfig::default()).0;
                    let m = m.unwrap_or_else(|| panic!("seed {seed} at {at}: unmapped"));
                    let got: Vec<_> = (m.spans_slice().iter())
                        .map(|s| (s.start as usize, s.end as usize))
                        .collect();
                    assert_eq!(got, want, "seed {seed} at {at}, {errors} errors");
                    let got = (usize::from(m.soft_clipped), usize::from(m.nm()));
                    assert_eq!(got, (LEN - bp(want), errors), "seed {seed} at {at}");
                }
            }
        }
    }
    assert!(
        most >= 9 && longest_clip >= 48,
        "{most} exons, {longest_clip} bp clipped"
    );
}
