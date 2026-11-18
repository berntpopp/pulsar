//! `#365` junction-recall switches: each changes the targeted case and is a no-op when off
//! (`exact_annot` is on by default since v0.22).

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex, align_long_read,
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
        // MAPQ 2 x the 3-edit advantage over the annotated paralog: off it is the switch margin, on
        // the cap from the full-annotation re-ranking (not 1, nor the chain-score gap).
        assert_eq!(got.mapq, 6, "{:?}", c.junction);
    }
    // Identical copies: the annotated one still wins (junction-spanning window anchors), at lower MAPQ.
    let (index, read) = paralog_fixture(&[]);
    let same = align_long_read(&index, &read, &cfg).expect("maps");
    assert_eq!((same.chrom_id, same.mapq), (1, 1), "{same:?}");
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

/// Copies of the `paralog_fixture` gene, one contig each (`chr1`..): `(substitutions, annotated)`,
/// plus VCF `snps`; returns the index and the gene's mRNA.
fn copies_fixture(
    copies: &[(&[usize], bool)],
    snps: &[IndexSnp],
) -> (VariantSplicedIndex, Vec<u8>) {
    let (index, mrna) = paralog_fixture(&[]);
    let gene = index.chroms[0].ref_seq.clone();
    let mut ctgs = Vec::new();
    let mut txs = Vec::new();
    for (i, &(snvs, annotated)) in copies.iter().enumerate() {
        let mut seq = gene.clone();
        for &p in snvs {
            seq[p] = if seq[p] == b'A' { b'C' } else { b'A' };
        }
        let chrom_id = u8::try_from(i).unwrap_or(u8::MAX);
        if annotated {
            txs.push(IndexTranscript {
                chrom_id,
                strand: SpliceStrand::Forward,
                exons: EXONS.to_vec(),
            });
        }
        ctgs.push(IndexContig {
            name: format!("chr{}", i + 1),
            seq,
        });
    }
    (VariantSplicedIndex::build(&ctgs, snps, &txs), mrna)
}

/// 30 exon substitutions of the annotated copy (6 per exon).
fn thirty_snvs() -> Vec<usize> {
    EXONS
        .iter()
        .flat_map(|&(s, _)| (0..6).map(move |k| s as usize + 15 + 30 * k))
        .collect()
}

/// Review #1: two identical unannotated copies and an annotated one with 30 mismatches. The read
/// switches to an unannotated copy, but its MAPQ must reflect the tie with the other one.
#[test]
fn switched_winner_with_an_identical_copy_gets_mapq_1() {
    let snvs = thirty_snvs();
    let (index, read) = copies_fixture(&[(&[], false), (&[], false), (&snvs, true)], &[]);
    let got = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!(
        (got.chrom_id < 2, got.nm, got.mapq),
        (true, 0, 1),
        "{got:?}"
    );
}

/// Review #8: identical annotated and unannotated copies, default mode: the annotation keeps the
/// read, but the equal-cost alternative caps its MAPQ (was 60).
#[test]
fn equal_cost_alternative_caps_the_winners_mapq() {
    let (index, read) = paralog_fixture(&[]);
    let got = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!((got.chrom_id, got.nm, got.mapq), (1, 0, 1), "{got:?}");
}

/// Review #7: a read carrying the ALT of a VCF SNP of the annotated true gene must not move to an
/// unannotated paralog that happens to match the ALT (reference-only edit counts would favour it).
#[test]
fn alt_carrying_read_stays_on_its_variant_locus() {
    const P: usize = 3_500;
    let (index0, mut read) = paralog_fixture(&[]);
    let gene = &index0.chroms[0].ref_seq;
    let alt = if gene[P] == b'A' { b'C' } else { b'A' };
    read[2 * 200 + (P - 3_400)] = alt;
    let snp = IndexSnp {
        chrom_id: 0,
        pos_0b: u32::try_from(P).unwrap_or(0),
        alt_base: alt,
    };
    let (index, _) = copies_fixture(&[(&[], true), (&[P], false)], &[snp]);
    assert_eq!(
        index.chroms[1].ref_seq[P], alt,
        "paralog carries the ALT base"
    );
    let got = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!(got.chrom_id, 0, "{got:?}");
}

/// Review #9 (B7 cDNA `FUSION_DELETION_073` / `_178` shape): the 3' partner is an annotated spliced
/// gene (`chr1`) with an identical unannotated genomic copy (`chr2`). The fusion-partner
/// re-alignment ranks with the annotation and no second opinion; with it, the tie with the copy
/// caps the partner's MAPQ below the supplementary gate and the fusion is lost.
#[test]
fn fusion_partner_with_an_unannotated_copy_is_still_called() {
    let (index, mrna) = copies_fixture(&[(&[], true), (&[], false)], &[]);
    let partner = rand_seq(0x3654, 3_000);
    let read = [&partner[1_000..2_000], &mrna[..]].concat();
    let ctgs: Vec<IndexContig> = index
        .chroms
        .iter()
        .map(|c| IndexContig {
            name: c.name.clone(),
            seq: c.ref_seq.clone(),
        })
        .chain([IndexContig {
            name: "chr3".into(),
            seq: partner,
        }])
        .collect();
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: EXONS.to_vec(),
    };
    let index = VariantSplicedIndex::build(&ctgs, &[], &[tx]);
    for cfg in [
        AlignConfig::default(),
        on(|c| c.junction.neutral_rank = true),
    ] {
        let pri = align_long_read(&index, &read, &cfg).expect("maps");
        assert_eq!(pri.chrom_id, 2, "{:?}", cfg.junction);
        let (fus, _) = detect_fusions_and_circrna(&index, &[&read], &[Some(pri)], &cfg);
        let got: Vec<_> = fus.iter().map(|f| (f.chrom_a, f.chrom_b)).collect();
        assert_eq!(got, [(2, 0)], "{:?}", cfg.junction);
    }
}

/// Switch path 2: the annotated copy (1 mismatch near an exon end) wins both the chain-score and the
/// annotation-blind ranking, whose near-tie runner-up is the exact unannotated copy: strictly fewer
/// edits, so it replaces the winner, at MAPQ 1 (the ranking itself preferred the annotated copy).
/// An equal-cost runner-up only caps MAPQ: `equal_cost_alternative_caps_the_winners_mapq`.
#[test]
fn near_tie_runner_up_with_fewer_edits_switches_at_mapq_1() {
    let (index, read) = copies_fixture(&[(&[3_595], true), (&[], false)], &[]);
    let got = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!((got.chrom_id, got.nm, got.mapq), (1, 0, 1), "{got:?}");
}

/// Re-review #4: a VCF SNP inside an intron of the annotated paralog (never aligned) must not block
/// the switch to the exact unannotated copy; only variants in aligned spans do.
#[test]
fn intronic_variant_does_not_block_the_switch() {
    let (index0, _) = paralog_fixture(&[]);
    let r = index0.chroms[0].ref_seq[1_700];
    let snp = IndexSnp {
        chrom_id: 1,
        pos_0b: 1_700,
        alt_base: if r == b'A' { b'C' } else { b'A' },
    };
    let (index, read) = copies_fixture(&[(&[], false), (&[1_100, 3_500, 5_900], true)], &[snp]);
    let got = align_long_read(&index, &read, &AlignConfig::default()).expect("maps");
    assert_eq!((got.chrom_id, got.nm), (0, 0), "{got:?}");
}
