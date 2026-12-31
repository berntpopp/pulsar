//! Long reads of genes wider than one chaining window, and of tandem paralogs next to each other.
use crate::aligner_long::idx;
use pulsar_core::aligner::{AlignConfig, LongReadAlignment, align_long_read};
use pulsar_core::fmath;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn dna(rng: &mut ChaCha8Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
}

/// Substitutions, deletions, and insertions at `per_mille` in total.
pub(crate) fn noisy(rng: &mut ChaCha8Rng, seq: &[u8], per_mille: u32) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq {
        match rng.gen_range(0..1_000) {
            x if x >= per_mille => out.push(b),
            x if x % 3 == 0 => out.push(b"CGTA"[usize::from((b >> 1) & 3)]),
            x if x % 3 == 1 => {}
            _ => out.extend([b, b"ACGT"[rng.gen_range(0..4)]]),
        }
    }
    out
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    let comp = |&b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    seq.iter().rev().map(comp).collect()
}

fn transcript(genome: &[u8], exons: &[(u32, u32)]) -> Vec<u8> {
    exons
        .iter()
        .flat_map(|&(s, e)| &genome[s as usize..e as usize])
        .copied()
        .collect()
}

fn plant_introns(genome: &mut [u8], exons: &[(u32, u32)]) {
    for w in exons.windows(2) {
        let (d, a) = (w[0].1 as usize, w[1].0 as usize);
        genome[d..d + 2].copy_from_slice(b"GT");
        genome[a - 2..a].copy_from_slice(b"AG");
    }
}

fn introns_found(aln: &LongReadAlignment, exons: &[(u32, u32)]) -> usize {
    let hit = |d: u32, a: u32| {
        let near = |x: u32, y: u32| x.abs_diff(y) <= 6;
        let mut js = aln.junctions.iter();
        js.any(|j| near(j.donor_pos, d) && near(j.acceptor_pos, a))
    };
    exons.windows(2).filter(|w| hit(w[0].1, w[1].0)).count()
}

/// LR-1: the exons of a gene over 0.5, 1, and 2 Mb end up in one alignment, with and without
/// annotation, on both strands. Before, only those inside one ~500 kb window did.
#[test]
fn genes_wider_than_the_locus_window_align_end_to_end() {
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    for step in [26_000u32, 52_000, 105_000] {
        let span = step * 19;
        let exons: Vec<(u32, u32)> = (0..20)
            .map(|i| (20_000 + i * step, 20_200 + i * step))
            .collect();
        let mut genome = dna(&mut rng, span as usize + 50_000);
        plant_introns(&mut genome, &exons);
        let tx = transcript(&genome, &exons);
        for gtf in [true, false] {
            let txs = if gtf { vec![exons.clone()] } else { Vec::new() };
            let index = idx(&genome, &txs, SpliceStrand::Forward);
            for (per_mille, rc) in [(0, false), (0, true), (40, false), (40, true)] {
                let mut read = noisy(&mut rng, &tx, per_mille);
                if rc {
                    read = revcomp(&read);
                }
                let aln = align_long_read(&index, &read, &AlignConfig::default());
                let case = (span, gtf, per_mille, rc);
                assert!(aln.is_some(), "{case:?}");
                let Some(aln) = aln else { return };
                let aligned = (aln.q_end - aln.q_start) as usize;
                assert!(aligned * 100 >= read.len() * 97, "{case:?}: {aligned}");
                let found = introns_found(&aln, &exons);
                // A noisy exon without any seed is lost, with its two introns, in a gene of any width.
                let want = if per_mille == 0 { 19 } else { 15 };
                assert!(found >= want, "{case:?}: {found}");
                assert_eq!(aln.mapq, 60, "{case:?}");
            }
        }
    }
}

/// The wider reach must not join tandem paralogs: reads of any copy, also with a tail that aligns
/// nowhere or that lacks an exon its neighbour has, stay inside that copy.
#[test]
fn window_growth_does_not_bridge_tandem_paralogs() {
    let mut rng = ChaCha8Rng::seed_from_u64(9);
    let unit: Vec<Vec<u8>> = (0..8).map(|_| dna(&mut rng, 180)).collect();
    let starts = [20_000u32, 160_000, 420_000, 760_000];
    let mut genome = dna(&mut rng, 900_000);
    let copies: Vec<Vec<(u32, u32)>> = starts
        .iter()
        .map(|&s| {
            (0..8)
                .map(|i| (s + i * 3_000, s + i * 3_000 + 180))
                .collect()
        })
        .collect();
    for copy in &copies {
        for (exon, seq) in copy.iter().zip(&unit) {
            let diverged = seq.iter().map(|&b| {
                let hit = rng.gen_range(0..100) < 4;
                if hit {
                    b"CGTA"[usize::from((b >> 1) & 3)]
                } else {
                    b
                }
            });
            let diverged: Vec<u8> = diverged.collect();
            genome[exon.0 as usize..exon.1 as usize].copy_from_slice(&diverged);
        }
        plant_introns(&mut genome, copy);
    }
    for gtf in [true, false] {
        let txs = if gtf { copies.clone() } else { Vec::new() };
        let index = idx(&genome, &txs, SpliceStrand::Forward);
        for copy in &copies {
            let (lo, hi) = (copy[0].0, copy[7].1);
            for (per_mille, tail, skip) in [(0, 0, 8), (40, 0, 8), (10, 300, 8), (10, 0, 5)] {
                let kept: Vec<_> = (0..8).filter(|&i| i != skip).map(|i| copy[i]).collect();
                let mut read = noisy(&mut rng, &transcript(&genome, &kept), per_mille);
                read.extend(dna(&mut rng, tail));
                let aln = align_long_read(&index, &read, &AlignConfig::default());
                let inside = aln.is_some_and(|a| a.start + 50 >= lo && a.end <= hi + 50);
                assert!(inside, "gtf {gtf} copy {lo} {per_mille} {tail} {skip}");
            }
        }
    }
}

/// LONG-2: growing the window of a wide annotated gene must not lose exons the first chain had
/// already placed beyond the window edge without anchors. Before, their read bases were forced
/// into the neighbouring introns, which looks like exon skipping.
#[test]
fn window_growth_keeps_exons_placed_beyond_the_edge() {
    let mut rng = ChaCha8Rng::seed_from_u64(2);
    let (mut lost, mut total) = (0, 0);
    for _ in 0..4 {
        let mut exons = Vec::new();
        let mut at = 20_000u32;
        for _ in 0..20 {
            let len = rng.gen_range(50..220);
            exons.push((at, at + len));
            // Exponentially distributed introns of 45 kb on average.
            let u: f64 = rng.gen_range(0.02..1.0);
            let half_lives = -fmath::ln(u) / std::f64::consts::LN_2;
            let kb = (1..=175).find(|&k| f64::from(k) / 45.0 > half_lives);
            at += len + 100 + 1_000 * kb.unwrap_or(175) + rng.gen_range(0..1_000);
        }
        let mut genome = dna(&mut rng, at as usize + 5_000);
        plant_introns(&mut genome, &exons);
        let index = idx(&genome, &[exons.clone()], SpliceStrand::Forward);
        let tx = transcript(&genome, &exons);
        for _ in 0..40 {
            let read = noisy(&mut rng, &tx, 10);
            let aln = align_long_read(&index, &read, &AlignConfig::default());
            total += 19;
            lost += 19 - aln.map_or(0, |a| introns_found(&a, &exons));
        }
    }
    assert!(lost * 200 <= total, "{lost} of {total} introns lost");
}

/// GATE-3: a read that skips the exon behind an annotated 300 kb intron. The next anchors lie past
/// that intron, farther than the unannotated reach of 250 kb.
#[test]
fn window_reaches_over_an_annotated_intron_to_the_exon_after_next() {
    let mut rng = ChaCha8Rng::seed_from_u64(5);
    let group =
        |start: u32, n: u32| (0..n).map(move |i| (start + i * 2_000, start + i * 2_000 + 180));
    for (left, right, skip) in [(6, 4, 6), (4, 6, 3)] {
        let far = 20_000 + left * 2_000 + 300_000;
        let exons: Vec<_> = group(20_000, left).chain(group(far, right)).collect();
        let mut genome = dna(&mut rng, 400_000);
        plant_introns(&mut genome, &exons);
        let index = idx(&genome, std::slice::from_ref(&exons), SpliceStrand::Forward);
        let mut kept = exons;
        kept.remove(skip);
        for per_mille in [0, 10, 40] {
            let read = noisy(&mut rng, &transcript(&genome, &kept), per_mille);
            let aln = align_long_read(&index, &read, &AlignConfig::default());
            let found = aln.map(|a| introns_found(&a, &kept));
            assert_eq!(found, Some(8), "{left}+{right} exons, {per_mille}");
        }
    }
}

/// GATE-3: a compact copy with all six exons, 200 kb behind a wide copy that lacks the last one but
/// matches the read better. The wide copy must not take the last exon of its neighbour, which would
/// join two genes by a false 200 kb junction.
#[test]
fn a_growing_window_does_not_take_an_exon_of_a_better_locus() {
    let copy = |start: u32, n: u32, step: u32| -> Vec<(u32, u32)> {
        let exon = |i| (start + i * step, start + i * step + 200);
        (0..n).map(exon).collect()
    };
    let (wide, compact) = (copy(20_000, 5, 40_000), copy(380_200, 6, 600));
    for gtf in [true, false] {
        let mut genome = dna(&mut ChaCha8Rng::seed_from_u64(7), 600_000);
        for (x, y) in compact.iter().zip(&wide) {
            genome.copy_within(x.0 as usize..x.1 as usize, y.0 as usize);
        }
        plant_introns(&mut genome, &compact);
        plant_introns(&mut genome, &wide);
        for x in &compact[..5] {
            let base = &mut genome[x.0 as usize + 40];
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        let txs = if gtf {
            vec![compact.clone(), wide.clone()]
        } else {
            Vec::new()
        };
        let index = idx(&genome, &txs, SpliceStrand::Forward);
        let read = [
            transcript(&genome, &wide),
            transcript(&genome, &compact[5..]),
        ]
        .concat();
        let aln = align_long_read(&index, &read, &AlignConfig::default());
        let range = aln.map(|a| (a.start, a.end));
        assert_eq!(range, Some((380_200, 383_400)), "gtf {gtf}");
    }
}

/// R2L-7: a read that skips an exon between two long introns reaches the exon behind it. Before,
/// the window grew by one annotated intron only, found no anchors in the skipped exon, and clipped
/// the rest of the read.
#[test]
fn window_growth_passes_a_skipped_exon() {
    let mut rng = ChaCha8Rng::seed_from_u64(12);
    let starts = [20_000u32, 170_000, 340_000, 540_000, 740_000, 745_000];
    let exons: Vec<(u32, u32)> = starts.iter().map(|&s| (s, s + 200)).collect();
    let mut genome = dna(&mut rng, 780_000);
    plant_introns(&mut genome, &exons);
    let index = idx(&genome, std::slice::from_ref(&exons), SpliceStrand::Forward);
    let mut kept = exons;
    kept.remove(3);
    for per_mille in [0, 40] {
        let read = noisy(&mut rng, &transcript(&genome, &kept), per_mille);
        for read in [revcomp(&read), read] {
            let aln = align_long_read(&index, &read, &AlignConfig::default());
            assert_eq!(
                aln.map(|a| introns_found(&a, &kept)),
                Some(4),
                "{per_mille}"
            );
        }
    }
}

/// Issue #417: identical paralog copies must emit `NH:i:<tied_count>` (not `NH:i:1`) with `MAPQ 0`.
#[test]
fn tied_identical_paralogs_emit_nh_from_tied_chain_count() {
    use pulsar_core::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::aligner_long::format_long_sam_record;
    let mut rng = ChaCha8Rng::seed_from_u64(417);
    let unit: Vec<Vec<u8>> = (0..3).map(|_| dna(&mut rng, 200)).collect();
    let exons: Vec<(u32, u32)> = (0..3)
        .map(|i| (10_000 + i * 2_000, 10_000 + i * 2_000 + 200))
        .collect();
    for n_copies in [2usize, 3] {
        let mut contigs = Vec::with_capacity(n_copies);
        let mut txs = Vec::with_capacity(n_copies);
        for c in 0..n_copies {
            let mut genome = dna(&mut rng, 25_000);
            for (ex, seq) in exons.iter().zip(&unit) {
                genome[ex.0 as usize..ex.1 as usize].copy_from_slice(seq);
            }
            plant_introns(&mut genome, &exons);
            let cid = u8::try_from(c).unwrap_or(0);
            txs.push(IndexTranscript {
                chrom_id: cid,
                strand: SpliceStrand::Forward,
                exons: exons.clone(),
            });
            contigs.push(IndexContig {
                name: format!("chr{c}"),
                seq: genome,
            });
        }
        let read = transcript(&contigs[0].seq, &exons);
        let index = VariantSplicedIndex::build(&contigs, &[], &txs);
        for per_mille in [0, 30] {
            let r = noisy(&mut rng, &read, per_mille);
            let aln = align_long_read(&index, &r, &AlignConfig::default()).expect("maps");
            assert_eq!(aln.mapq, 0, "copies={n_copies} err={per_mille}");
            assert_eq!(
                usize::from(aln.num_hits),
                n_copies,
                "copies={n_copies} err={per_mille}"
            );
            let sam = format_long_sam_record("q", &r, &[], &aln, "chr0", 1, 1);
            let want_nh = format!("\tNH:i:{n_copies}\t");
            assert!(sam.contains(&want_nh), "expected {want_nh} in {sam}");
        }
    }
}

/// Issue #410: in a 1+ Mb gene with short (30–50 bp) exons and diverged intronic exon copies,
/// long reads must prefer the true annotated exon over a diverged intronic copy.
#[test]
fn large_gene_with_diverged_short_exon_copies_prefers_annotated_exon() {
    let mut rng = ChaCha8Rng::seed_from_u64(410);
    let mut exons = Vec::new();
    let mut at = 20_000u32;
    for i in 0..12u32 {
        let len = if i % 2 == 1 { 40 } else { 180 };
        exons.push((at, at + len));
        at += len + 95_000;
    }
    let mut genome = dna(&mut rng, at as usize + 10_000);
    plant_introns(&mut genome, &exons);
    // Plant a 10%-diverged unannotated copy of every short (40-bp) exon inside the preceding intron.
    for i in (1..12).step_by(2) {
        let (s, e) = (exons[i].0 as usize, exons[i].1 as usize);
        let copy_s = s - 35_000;
        let mut copy = genome[s..e].to_vec();
        for k in (4..copy.len()).step_by(10) {
            copy[k] = if copy[k] == b'A' { b'C' } else { b'A' };
        }
        genome[copy_s..copy_s + copy.len()].copy_from_slice(&copy);
        genome[copy_s - 2..copy_s].copy_from_slice(b"AG");
        genome[copy_s + copy.len()..copy_s + copy.len() + 2].copy_from_slice(b"GT");
    }
    let index = idx(&genome, std::slice::from_ref(&exons), SpliceStrand::Forward);
    let tx = transcript(&genome, &exons);
    let (mut true_j, mut false_j) = (0usize, 0usize);
    for _ in 0..20 {
        let r = noisy(&mut rng, &tx, 40);
        let aln = align_long_read(&index, &r, &AlignConfig::default()).expect("maps");
        let found = introns_found(&aln, &exons);
        true_j += found;
        false_j += aln.junctions.len().saturating_sub(found);
    }
    assert!(true_j >= 180, "kept recall on 1.1 Mb gene: {true_j}/220");
    assert!(
        false_j <= 6,
        "too many false junctions on diverged exon copies: {false_j}"
    );
}

/// Two identical gene copies are a tie at any distance: a copy inside the winner's own locus window
/// (half the maximum intron, 250 kb) was not compared, and the read got `MAPQ` 60.
#[test]
fn identical_copy_inside_the_locus_window_gives_mapq_zero() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let base = dna(&mut rng, 450_000);
    let gene = dna(&mut rng, 1_200);
    let index_with = |copies: &[usize]| {
        let mut genome = base.clone();
        for &p in copies {
            genome[p..p + gene.len()].copy_from_slice(&gene);
        }
        idx(&genome, &[], SpliceStrand::Forward)
    };
    let read = noisy(&mut rng, &gene, 10);
    let call = |copies: &[usize]| {
        align_long_read(&index_with(copies), &read, &AlignConfig::default())
            .map(|a| (a.mapq, a.num_hits))
    };
    assert_eq!(call(&[30_000]), Some((60, 1)));
    for second in [35_000, 130_000, 400_000] {
        assert_eq!(call(&[30_000, second]), Some((0, 2)), "{second}");
    }
}

/// A junction seed counts with all its bases, also those before the junction: a last exon of 11 bp in
/// front of the poly(A) tail was lost, because only its 11 bases were seen outside the tail.
#[test]
fn short_last_exon_before_the_poly_a_tail_is_kept() {
    let mut rng = ChaCha8Rng::seed_from_u64(3);
    let mut found = 0;
    for _ in 0..20 {
        let exons = [(1_000, 1_200), (3_000, 3_007), (5_000, 5_011)];
        let mut genome = dna(&mut rng, 6_000);
        plant_introns(&mut genome, &exons);
        genome[5_010] = b'C'; // the tail starts after the exon
        let index = idx(&genome, &[exons.to_vec()], SpliceStrand::Forward);
        let read = [transcript(&genome, &exons), vec![b'A'; 40]].concat();
        let aln = align_long_read(&index, &read, &AlignConfig::default());
        found += aln.map_or(0, |a| introns_found(&a, &exons));
    }
    assert!(found >= 36, "{found}");
}

/// A read of (almost) nothing but tail has no locus, however long the genomic poly(A) run is.
#[test]
fn reads_that_are_all_tail_are_unmapped() {
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    let mut genome = dna(&mut rng, 30_000);
    genome[10_000..10_060].fill(b'A');
    let index = idx(&genome, &[], SpliceStrand::Forward);
    for body in [0, 5, 15, 16, 30] {
        let read = [dna(&mut rng, body), vec![b'A'; 200]].concat();
        for r in [revcomp(&read), read] {
            let aln = align_long_read(&index, &r, &AlignConfig::default());
            assert!(aln.is_none(), "{body}: {aln:?}");
        }
    }
}
