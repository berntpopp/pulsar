//! `#365` junction-recall switches: each changes the targeted case and is a no-op when off.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, LongReadAlignment, VariantSplicedIndex,
    align_long_read, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splice_refine::refine_long_alignments;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::aligner_long::{jn, make_aln, sp};

fn rand_seq(seed: u64, n: usize) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
}

fn on(f: impl FnOnce(&mut AlignConfig)) -> AlignConfig {
    let mut c = AlignConfig::default();
    f(&mut c);
    c
}

const EXONS: [(u32, u32); 5] = [
    (1_000, 1_200),
    (2_200, 2_400),
    (3_400, 3_600),
    (4_600, 4_800),
    (5_800, 6_000),
];

/// A 5-exon gene on `chr1` (true source, unannotated) and its annotated paralog on `chr2`, identical
/// except `paralog_snvs` exon substitutions; returns the index and the true transcript.
fn paralog_fixture(paralog_snvs: &[usize]) -> (VariantSplicedIndex, Vec<u8>) {
    let mut gene = rand_seq(0x3651, 7_000);
    for w in EXONS.windows(2) {
        gene[w[0].1 as usize..w[0].1 as usize + 2].copy_from_slice(b"GT");
        gene[w[1].0 as usize - 2..w[1].0 as usize].copy_from_slice(b"AG");
    }
    let mut paralog = gene.clone();
    for &p in paralog_snvs {
        paralog[p] = if paralog[p] == b'A' { b'C' } else { b'A' };
    }
    let read: Vec<u8> = EXONS
        .iter()
        .flat_map(|&(s, e)| gene[s as usize..e as usize].to_vec())
        .collect();
    let contig = |name: &str, seq: Vec<u8>| IndexContig {
        name: name.into(),
        seq,
    };
    let tx = IndexTranscript {
        chrom_id: 1,
        strand: SpliceStrand::Forward,
        exons: EXONS.to_vec(),
    };
    let ctgs = [contig("chr1", gene), contig("chr2", paralog)];
    (VariantSplicedIndex::build(&ctgs, &[], &[tx]), read)
}

/// Long reads: the annotation bonus (transcript-window anchors, GTF intron discount) puts a read
/// from an unannotated gene on its annotated paralog despite 3 mismatches; `neutral_rank` ranks loci
/// and sets `MAPQ` without it.
#[test]
fn neutral_rank_prefers_better_aligning_unannotated_locus() {
    let (index, read) = paralog_fixture(&[1_100, 3_500, 5_900]);
    let off = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!(
        (off.chrom_id, off.mapq),
        (1, 60),
        "off: annotated paralog wins (#365)"
    );
    let cfg = on(|c| c.junction.neutral_rank = true);
    let fixed = align_long_read(&index, &read, &cfg).expect("maps");
    assert_eq!(
        (fixed.chrom_id, fixed.nm),
        (0, 0),
        "on: the exact unannotated copy wins"
    );
    assert_eq!(fixed.junctions.len(), 4);
    // Identical copies: the annotated one still wins (junction-spanning window anchors), at lower MAPQ.
    let (index, read) = paralog_fixture(&[]);
    let same = align_long_read(&index, &read, &cfg).expect("maps");
    assert!(same.chrom_id == 1 && same.mapq < 60, "{same:?}");
}

/// 12 kb reference: `(1_600, 9_000)` is non-canonical (`AA..CC`), `(1_500, 9_500)` canonical.
fn lone_fixture() -> (VariantSplicedIndex, Vec<u8>) {
    let mut r = rand_seq(0x3653, 12_000);
    r[1_600..1_602].copy_from_slice(b"AA");
    r[8_998..9_000].copy_from_slice(b"CC");
    r[1_500..1_502].copy_from_slice(b"GT");
    r[9_498..9_500].copy_from_slice(b"AG");
    let ctg = IndexContig {
        name: "chr1".into(),
        seq: r.clone(),
    };
    (VariantSplicedIndex::build(&[ctg], &[], &[]), r)
}

fn refine(cfg: &AlignConfig, reads: &[Vec<u8>], alns: &[LongReadAlignment]) -> Vec<usize> {
    let (index, _) = lone_fixture();
    let mut alns: Vec<Option<LongReadAlignment>> = alns.iter().cloned().map(Some).collect();
    let _ = refine_long_alignments(&index, reads, &mut alns, cfg);
    alns.iter().flatten().map(|a| a.junctions.len()).collect()
}

/// Long reads: a 1-read non-canonical junction with nothing within 10 bp is soft-clipped away; a
/// canonical one, a 2-read one, and everything when off are kept.
#[test]
fn drop_lone_noncanon_clips_only_unsupported_noncanonical_junctions() {
    let (_, r) = lone_fixture();
    let read = |d: usize, a: usize| [&r[1_000..d], &r[a..a + 120]].concat();
    let lone = make_aln(
        vec![sp(1_000, 1_600), sp(9_000, 9_120)],
        vec![jn(1_600, 9_000)],
    );
    let canon = make_aln(
        vec![sp(1_000, 1_500), sp(9_500, 9_620)],
        vec![jn(1_500, 9_500)],
    );
    let cfg = on(|c| c.junction.drop_lone_noncanon = true);
    let reads = [read(1_600, 9_000), read(1_500, 9_500)];
    let alns = [lone.clone(), canon];
    assert_eq!(refine(&AlignConfig::default(), &reads, &alns), [1, 1]);
    assert_eq!(refine(&cfg, &reads, &alns), [0, 1]);
    let pair = [read(1_600, 9_000), read(1_600, 9_000)];
    assert_eq!(refine(&cfg, &pair, &[lone.clone(), lone]), [1, 1]);
}

/// Short reads: annotated intron `[20_000, 30_000)`; the read splices to an exact canonical acceptor
/// 6 bp downstream inside a 6-mer tandem repeat, so the annotated acceptor explains its overhang with
/// 1 mismatch.
fn sr_near_annot_junction(cfg: &AlignConfig) -> Option<(u32, u32)> {
    let mut s = rand_seq(0x365, 40_000);
    s[20_000..20_006].copy_from_slice(b"GTAAGT");
    s[29_994..30_000].copy_from_slice(b"TTTCAG");
    for k in 0..4 {
        s[30_000 + 6 * k..30_006 + 6 * k].copy_from_slice(b"TCCTAG");
    }
    s[30_001] = b'G';
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(19_000, 20_000), (30_000, 31_000)],
    };
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let index = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let seq = [&s[19_938..20_000], &s[30_006..30_020]].concat();
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
    let r2 = PackedRead2Bit::from_ascii(&[], &[]);
    let m = align_pair_mates(&index, &r1, &r2, cfg).0?;
    let j = m.junctions_slice().first()?;
    Some((j.donor_pos, j.acceptor_pos))
}

/// `exact_annot`: the exact novel junction ties the 1-mismatch annotated one on edit distance and
/// wins on substitutions; off keeps the annotated one.
#[test]
fn exact_annot_prefers_exact_novel_junction_over_one_mismatch_annotated() {
    assert_eq!(
        sr_near_annot_junction(&AlignConfig::default()),
        Some((20_000, 30_000))
    );
    let cfg = on(|c| c.junction.exact_annot = true);
    assert_eq!(sr_near_annot_junction(&cfg), Some((20_000, 30_006)));
}
