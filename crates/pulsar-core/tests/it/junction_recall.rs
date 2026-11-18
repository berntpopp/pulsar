//! `#365` junction-recall switches: each changes the targeted case and is a no-op when off
//! (`exact_annot` is on by default since v0.22).

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_long_read,
    align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splice_refine::detect_fusions_and_circrna;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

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

/// Long reads: the annotation bonus (transcript-window anchors, GTF intron discount) ranks a read
/// from an unannotated gene onto its annotated paralog despite 3 mismatches. The annotation-blind
/// second opinion (#365) keeps the exact unannotated copy whether `neutral_rank` is on or off.
#[test]
fn neutral_rank_prefers_better_aligning_unannotated_locus() {
    let (index, read) = paralog_fixture(&[1_100, 3_500, 5_900]);
    let cfg = on(|c| c.junction.neutral_rank = true);
    for c in [AlignConfig::default(), cfg] {
        let got = align_long_read(&index, &read, &c).expect("maps");
        assert_eq!(
            (got.chrom_id, got.nm, got.junctions.len()),
            (0, 0, 4),
            "{:?}: the exact unannotated copy wins",
            c.junction
        );
        // Off: switched, MAPQ from the 3-edit advantage (2 x 3), not 1 from the chain scores.
        assert!(got.mapq >= 6, "{:?}: MAPQ {}", c.junction, got.mapq);
    }
    // Identical copies: the annotated one still wins (junction-spanning window anchors), at lower MAPQ.
    let (index, read) = paralog_fixture(&[]);
    let same = align_long_read(&index, &read, &cfg).expect("maps");
    assert!(same.chrom_id == 1 && same.mapq < 60, "{same:?}");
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
/// wins on substitutions (on by default since v0.22); off keeps the annotated one.
#[test]
fn exact_annot_prefers_exact_novel_junction_over_one_mismatch_annotated() {
    assert_eq!(
        sr_near_annot_junction(&AlignConfig::default()),
        Some((20_000, 30_006))
    );
    let cfg = on(|c| c.junction.exact_annot = false);
    assert_eq!(sr_near_annot_junction(&cfg), Some((20_000, 30_000)));
}

/// Fusion partner (`chr3`) joined to a 2-exon annotated gene (`chr1`, 400 bp intron) that has an
/// unspliced processed copy with `pseudo_snvs` substitutions on `chr2` (RPS27-like, #364/#365).
fn fusion_pseudogene_fixture(pseudo_snvs: &[usize]) -> (VariantSplicedIndex, Vec<u8>) {
    const EX: [(usize, usize); 2] = [(1_000, 1_110), (1_510, 1_600)];
    let mut gene = rand_seq(0x3641, 3_000);
    gene[EX[0].1..EX[0].1 + 2].copy_from_slice(b"GT");
    gene[EX[1].0 - 2..EX[1].0].copy_from_slice(b"AG");
    let mrna: Vec<u8> = EX.iter().flat_map(|&(s, e)| gene[s..e].to_vec()).collect();
    let mut pseudo = [
        &rand_seq(0x3642, 1_000)[..],
        &mrna,
        &rand_seq(0x3643, 1_000),
    ]
    .concat();
    for &p in pseudo_snvs {
        pseudo[1_000 + p] = if pseudo[1_000 + p] == b'A' {
            b'C'
        } else {
            b'A'
        };
    }
    let partner = rand_seq(0x3644, 3_000);
    let read = [&partner[1_000..2_000], &mrna[..]].concat();
    let contig = |name: &str, seq: Vec<u8>| IndexContig {
        name: name.into(),
        seq,
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_110), (1_510, 1_600)],
    };
    let ctgs = [
        contig("chr1", gene),
        contig("chr2", pseudo),
        contig("chr3", partner),
    ];
    (VariantSplicedIndex::build(&ctgs, &[], &[tx]), read)
}

/// `neutral_rank` must not move a fusion's spliced 3' partner onto its processed pseudogene (or
/// below the supplementary `MAPQ` gate): the partner re-alignment keeps the annotation-aware rank.
#[test]
fn neutral_rank_keeps_spliced_fusion_partner_off_its_pseudogene() {
    for snvs in [&[][..], &[50], &[30, 150]] {
        let (index, read) = fusion_pseudogene_fixture(snvs);
        for cfg in [
            AlignConfig::default(),
            on(|c| c.junction.neutral_rank = true),
        ] {
            let pri = align_long_read(&index, &read, &cfg).expect("maps");
            assert_eq!(pri.chrom_id, 2, "{snvs:?} {:?}", cfg.junction);
            let (fus, _) = detect_fusions_and_circrna(&index, &[&read], &[Some(pri)], &cfg);
            let got: Vec<_> = fus.iter().map(|f| (f.chrom_a, f.chrom_b)).collect();
            assert_eq!(got, [(2, 0)], "{snvs:?} {:?}", cfg.junction);
        }
    }
}

/// The `paralog_fixture` gene on `chr1`, annotated, and its processed (intronless) copy on `chr2`,
/// also annotated as a single-exon transcript, with `snvs` substitutions; index and mRNA.
fn processed_copy_fixture(snvs: &[usize]) -> (VariantSplicedIndex, Vec<u8>) {
    let (index, mrna) = paralog_fixture(&[]);
    let mut copy = [
        &rand_seq(0x3652, 1_000)[..],
        &mrna,
        &rand_seq(0x3653, 1_000),
    ]
    .concat();
    for &p in snvs {
        copy[1_000 + p] = if copy[1_000 + p] == b'A' { b'C' } else { b'A' };
    }
    let contig = |name: &str, seq: Vec<u8>| IndexContig {
        name: name.into(),
        seq,
    };
    let tx = |chrom_id: u8, exons: Vec<(u32, u32)>| IndexTranscript {
        chrom_id,
        strand: SpliceStrand::Forward,
        exons,
    };
    let end = 2_000; // 1_000 bp flank + the 5 x 200 bp mRNA
    let txs = [tx(0, EXONS.to_vec()), tx(1, vec![(1_000, end)])];
    let gene = index.chroms[0].ref_seq.clone();
    let ctgs = [contig("chr1", gene), contig("chr2", copy)];
    (VariantSplicedIndex::build(&ctgs, &[], &txs), mrna)
}

/// Item 6 (#365): with `neutral_rank` every intron of the true gene pays the novel-intron cost, so
/// its processed copy (no introns) won despite 3 mismatches; the re-ranking with the annotation is
/// arbitrated on edits and keeps the exact spliced locus, with `neutral_rank` on or off.
#[test]
fn exact_spliced_locus_beats_processed_copy_with_mismatches() {
    let (index, read) = processed_copy_fixture(&[150, 450, 750]);
    for c in [
        AlignConfig::default(),
        on(|c| c.junction.neutral_rank = true),
    ] {
        let got = align_long_read(&index, &read, &c).expect("maps");
        assert_eq!(
            (got.chrom_id, got.nm, got.junctions.len()),
            (0, 0, 4),
            "{:?}: {got:?}",
            c.junction
        );
    }
}
