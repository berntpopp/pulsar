//! Overlapping-mate consensus in `ShortReadVcfAccumulator::observe_pair` (`#333`).

use pulsar_core::aligner::{IndexContig, IndexSnp, MateAlignment, VariantSplicedIndex};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{ShortReadVcfAccumulator, ShortVcfConfig};
use pulsar_core::splicing::AlignedSpan;

/// `(ref_count, alt_count, depth)` at target SNP `C>T` @100 after 10 fully overlapping pairs.
fn counts_at_snp(r1_alt: bool, r2_alt: bool, (q1, q2): (u8, u8)) -> (u32, u32, u32) {
    let mut seq: Vec<u8> = (0..400).map(|i| b"ACGT"[i & 3]).collect();
    seq[100] = b'C';
    let snps = [IndexSnp {
        chrom_id: 0,
        pos_0b: 100,
        alt_base: b'T',
    }];
    let contig = IndexContig {
        name: "chr1".into(),
        seq: seq.clone(),
    };
    let chroms = VariantSplicedIndex::build(&[contig], &snps, &[]).chroms;
    let mut acc =
        ShortReadVcfAccumulator::from_target_snps(&chroms, &snps).with_uncovered_targets();
    let (sp, tier) = (AlignedSpan::new(40, 120, 80), RealignTier::Tier0HammingVcf);
    let m1 = MateAlignment::single_span((0, false, tier), (1, 1, 1, 0), (0, 80), sp);
    let m2 = MateAlignment::single_span((0, true, tier), (1, 1, 1, 0), (0, 80), sp);
    let read = |alt: bool, q: u8| {
        let mut s = seq[40..120].to_vec();
        s[60] = if alt { b'T' } else { b'C' };
        (
            PackedRead2Bit::from_ascii(&s, &[q + 33; 80]),
            vec![q + 33; 80],
        )
    };
    let ((r1, qa), (fwd2, qb)) = (read(r1_alt, q1), read(r2_alt, q2));
    for _ in 0..10 {
        let pair = (Some(&m1), Some(&m2));
        acc.observe_pair(&chroms, pair, (&r1, &fwd2.revcomp()), (&qa, &qb));
    }
    let r = &acc.finish(&chroms, &ShortVcfConfig::default())[0];
    (r.ref_count, r.alt_count, r.depth)
}

#[test]
fn overlapping_mates_count_once_and_higher_quality_wins_disagreements() {
    // Agreement: one observation per molecule, not two.
    assert_eq!(counts_at_snp(true, true, (30, 30)), (0, 10, 10));
    // #333 repro: Q20 ALT in R1 must not beat Q40 REF in R2 (was ref=0, alt=10, 1/1).
    assert_eq!(counts_at_snp(true, false, (20, 40)), (10, 0, 10));
    assert_eq!(counts_at_snp(false, true, (20, 40)), (0, 10, 10));
    // Similar quality (< 10 Phred apart): no call from that molecule.
    assert_eq!(counts_at_snp(true, false, (37, 37)), (0, 0, 0));
    assert_eq!(counts_at_snp(false, true, (30, 37)), (0, 0, 0));
}

/// Parallel-shard `observe_pairs` must count exactly what serial `observe_pair` counts.
#[test]
fn observe_pairs_matches_serial_observe_pair() {
    let seq: Vec<u8> = (0..2_000usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let contig = IndexContig {
        name: "chr1".into(),
        seq: seq.clone(),
    };
    let chroms = VariantSplicedIndex::build(&[contig], &[], &[]).chroms;
    let tier = RealignTier::Tier0HammingVcf;
    let read = |s: usize, i: usize| {
        let mut r = seq[s..s + 80].to_vec();
        for g in (s..s + 80).filter(|g| g.is_multiple_of(97) && !i.is_multiple_of(3)) {
            r[g - s] = if r[g - s] == b'A' { b'G' } else { b'A' }; // het-like alt sites
        }
        let q = vec![b'5' + u8::try_from(i % 21).unwrap_or(0); 80];
        (PackedRead2Bit::from_ascii(&r, &q), q)
    };
    let mate = |s: usize, rc| {
        let s = u32::try_from(s).unwrap_or(0);
        let sp = AlignedSpan::new(s, s + 80, 80);
        MateAlignment::single_span((0, rc, tier), (1, 1, 1, 0), (0, 80), sp)
    };
    let pairs: Vec<_> = (0..5_000usize)
        .map(|i| {
            let (s1, s2) = ((i * 37) % 1_800, (i * 37 + 40) % 1_800);
            let ((r1, q1), (r2, q2)) = (read(s1, i), read(s2, i + 1));
            (mate(s1, false), mate(s2, true), r1, r2.revcomp(), q1, q2)
        })
        .collect();
    let mut serial = ShortReadVcfAccumulator::new();
    for (m1, m2, r1, r2, q1, q2) in &pairs {
        serial.observe_pair(&chroms, (Some(m1), Some(m2)), (r1, r2), (q1, q2));
    }
    let mut par = ShortReadVcfAccumulator::new();
    par.observe_pairs(&chroms, pairs.len(), |i| {
        let (m1, m2, r1, r2, q1, q2) = &pairs[i];
        ((Some(m1), Some(m2)), (r1, r2), (&q1[..], &q2[..]))
    });
    let cfg = ShortVcfConfig::default();
    let want = serial.finish(&chroms, &cfg);
    assert!(want.len() > 10, "fixture must produce calls");
    assert_eq!(par.finish(&chroms, &cfg), want);
}
