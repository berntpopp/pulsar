//! `#368` streamed `--out-counts` pinned to hand-computed per-gene counts: the merged mates'
//! aligned blocks decide gene overlap, strand and ambiguity.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;
use crate::aligner::{IndexContig, IndexTranscript};
use crate::config::LibraryStrand;
use crate::quant::{GeneQuantIndex, QuantTranscript};

type Pair = (PackedRead2Bit, PackedRead2Bit);

fn genome(seed: u64, n: usize) -> Vec<IndexContig> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n)
        .map(|c| IndexContig {
            name: format!("chr{c}"),
            seq: (0..8_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect(),
        })
        .collect()
}

fn gene(id: &str, chrom_id: u8, strand: SpliceStrand, exons: Vec<(u32, u32)>) -> QuantTranscript {
    QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id,
        strand,
        exons,
    }
}

/// Read 1 forward on `seg1`, read 2 reverse-complemented on `seg2`; a segment list concatenates
/// genomic pieces (a spliced read).
fn pair(seq: &[u8], seg1: &[(usize, usize)], seg2: &[(usize, usize)]) -> Pair {
    let cat = |segs: &[(usize, usize)]| -> Vec<u8> {
        segs.iter()
            .flat_map(|&(s, e)| seq[s..e].iter().copied())
            .collect()
    };
    let (a, b) = (cat(seg1), cat(seg2));
    let qa = vec![b'I'; a.len()];
    let qb = vec![b'I'; b.len()];
    (
        PackedRead2Bit::from_ascii(&a, &qa),
        PackedRead2Bit::from_ascii(&b, &qb).revcomp(),
    )
}

/// `(gene_id, raw_fragments)` of one streamed run.
fn counts(
    ctgs: &[IndexContig],
    txs: &[IndexTranscript],
    genes: &[QuantTranscript],
    pairs: &[Pair],
    cfg: &AlignConfig,
) -> Vec<(String, u32)> {
    let idx = VariantSplicedIndex::build(ctgs, &[], txs);
    let quant = GeneQuantIndex::build(ctgs.len(), genes);
    let mut st = PairedStreamState::with_gene_quant(cfg, quant);
    st.align_and_record_chunk(&idx, pairs, cfg, &mut Vec::new());
    let recs = st.finish_with_gene_quant(&idx, cfg, &[]).1;
    recs.into_iter()
        .map(|r| (r.gene_id, r.raw_fragments))
        .collect()
}

fn want(v: &[(&str, u32)]) -> Vec<(String, u32)> {
    v.iter().map(|&(g, n)| (g.to_string(), n)).collect()
}

fn drop_cfg(count_drop_ambiguous: bool) -> AlignConfig {
    AlignConfig {
        count_drop_ambiguous,
        ..AlignConfig::default()
    }
}

/// Four groups of 10 pairs: (1) mates on either side of `GB`, nested in `GA`'s exon: `GA` under
/// both modes; (2) both mates inside `GB` (and `GA`): a 200/200 tie, `GA` (lower index) by
/// default, dropped as ambiguous; (3) inside `GC` only; (4) `GC` 180 vs `GD` 100 bases: `GC`,
/// dropped as ambiguous.
#[test]
fn streamed_counts_match_hand_computed_assign_and_drop() {
    let ctgs = genome(0x0368_0010, 1);
    let genes = [
        gene("GA", 0, SpliceStrand::Forward, vec![(1_000, 1_600)]),
        gene("GB", 0, SpliceStrand::Reverse, vec![(1_250, 1_350)]),
        gene("GC", 0, SpliceStrand::Forward, vec![(3_000, 3_400)]),
        gene("GD", 0, SpliceStrand::Forward, vec![(3_300, 3_700)]),
    ];
    let s = &ctgs[0].seq;
    let pairs: Vec<Pair> = (0..10usize)
        .flat_map(|i| {
            [
                pair(s, &[(1_100 + i, 1_200 + i)], &[(1_400 + i, 1_500 + i)]),
                pair(s, &[(1_250, 1_350)], &[(1_250, 1_350)]),
                pair(s, &[(3_000 + i, 3_100 + i)], &[(3_150 + i, 3_250 + i)]),
                pair(s, &[(3_200, 3_300)], &[(3_320, 3_420)]),
            ]
        })
        .collect();
    let run = |drop| counts(&ctgs, &[], &genes, &pairs, &drop_cfg(drop));
    let assign = want(&[("GA", 20), ("GB", 0), ("GC", 20), ("GD", 0)]);
    assert_eq!(run(false), assign);
    assert_eq!(
        run(true),
        want(&[("GA", 10), ("GB", 0), ("GC", 10), ("GD", 0)])
    );
}

/// `--library-strand reverse`: read 1 forward means a `-` transcript, so pairs on the 200/200
/// overlap of `GA` (`+`) and `GB` (`-`) count for `GB` only (without the strand filter the tie
/// would go to `GA`).
#[test]
fn stranded_blocks_skip_the_antisense_gene() {
    let ctgs = genome(0x0368_0011, 1);
    let genes = [
        gene("GA", 0, SpliceStrand::Forward, vec![(1_000, 1_600)]),
        gene("GB", 0, SpliceStrand::Reverse, vec![(1_100, 1_500)]),
    ];
    let s = &ctgs[0].seq;
    let pairs: Vec<Pair> = (0..12usize)
        .map(|i| pair(s, &[(1_150 + i, 1_250 + i)], &[(1_350 + i, 1_450 + i)]))
        .collect();
    let cfg = AlignConfig {
        library_strand: LibraryStrand::Reverse,
        ..AlignConfig::default()
    };
    assert_eq!(
        counts(&ctgs, &[], &genes, &pairs, &cfg),
        want(&[("GA", 0), ("GB", 12)])
    );
}

/// A spliced read 2 whose middle block (`GA` exon 2) holds the whole of `GN`'s exon: ambiguous
/// under `--count-ambiguous drop` although neither fragment end touches `GN`; `GA` by default.
#[test]
fn spliced_middle_block_on_nested_gene_is_ambiguous() {
    let ctgs = genome(0x0368_0012, 1);
    let exons = vec![(1_000, 1_200), (1_400, 1_480), (1_700, 1_900)];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: exons.clone(),
    }];
    let genes = [
        gene("GA", 0, SpliceStrand::Forward, exons),
        gene("GN", 0, SpliceStrand::Reverse, vec![(1_420, 1_460)]),
    ];
    let s = &ctgs[0].seq;
    let pairs: Vec<Pair> = (0..10usize)
        .map(|i| {
            pair(
                s,
                &[(1_050 + i, 1_150 + i)],
                &[(1_400, 1_480), (1_700, 1_720 + 2 * i)],
            )
        })
        .collect();
    let run = |drop| counts(&ctgs, &txs, &genes, &pairs, &drop_cfg(drop));
    assert_eq!(run(false), want(&[("GA", 10), ("GN", 0)]));
    assert_eq!(run(true), want(&[("GA", 0), ("GN", 0)]));
}

/// Single-mate paths: a lone read 2 (read 1 is junk) and a discordant pair (mates on two
/// chromosomes; read 1 has 3 mismatches, so only read 2 is merged) count for read 2's gene.
#[test]
fn lone_and_discordant_read2_count_for_its_gene() {
    let ctgs = genome(0x0368_0013, 2);
    let genes = [
        gene("GA", 0, SpliceStrand::Forward, vec![(1_000, 1_600)]),
        gene("GE", 1, SpliceStrand::Forward, vec![(2_000, 2_600)]),
    ];
    let mut rng = ChaCha8Rng::seed_from_u64(0x0368_0014);
    let junk: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let (s0, s1) = (&ctgs[0].seq, &ctgs[1].seq);
    let mut pairs = Vec::new();
    for i in 0..8usize {
        let (_, r2) = pair(s1, &[], &[(2_300 + i, 2_400 + i)]);
        pairs.push((PackedRead2Bit::from_ascii(&junk, &[b'I'; 100]), r2));
        let mut r1: Vec<u8> = s0[1_100 + i..1_200 + i].to_vec();
        for p in [20, 50, 80] {
            r1[p] = if r1[p] == b'A' { b'C' } else { b'A' };
        }
        pairs.push((PackedRead2Bit::from_ascii(&r1, &[b'I'; 100]), r2));
    }
    let got = counts(&ctgs, &[], &genes, &pairs, &AlignConfig::default());
    assert_eq!(got, want(&[("GA", 0), ("GE", 16)]));
}
