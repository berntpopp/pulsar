//! Oracle test: folding gene counts per streamed chunk must give byte-identical `--out-counts`
//! under any chunking (and the same summary as the buffered whole-run `loci` Vec), while
//! buffering no loci.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;
use crate::aligner::{IndexContig, IndexTranscript};
use crate::config::LibraryStrand;
use crate::quant::{GeneQuantIndex, QuantTranscript, format_gene_quant_tsv};

const CHROM_LEN: usize = 40_000;

fn fixture(rng: &mut ChaCha8Rng) -> (Vec<IndexContig>, Vec<IndexTranscript>, Vec<QuantTranscript>) {
    let (mut ctgs, mut txs, mut qtxs) = (Vec::new(), Vec::new(), Vec::new());
    for c in 0..3u8 {
        let mut seq: Vec<u8> = (0..CHROM_LEN)
            .map(|_| b"ACGT"[rng.gen_range(0..4)])
            .collect();
        for t in 0..3u32 {
            let base = 2_000 + 12_000 * t + rng.gen_range(0..500);
            let exons = vec![
                (base, base + 400),
                (base + 1_500, base + 1_900),
                (base + 3_200, base + 3_700),
            ];
            for w in exons.windows(2) {
                seq[w[0].1 as usize..w[0].1 as usize + 2].copy_from_slice(b"GT");
                seq[w[1].0 as usize - 2..w[1].0 as usize].copy_from_slice(b"AG");
            }
            txs.push(IndexTranscript {
                chrom_id: c,
                strand: SpliceStrand::Forward,
                exons: exons.clone(),
            });
            qtxs.push(QuantTranscript {
                transcript_id: format!("T{c}_{t}"),
                gene_id: format!("G{c}_{t}"),
                gene_name: format!("N{c}_{t}"),
                chrom_id: c,
                strand: SpliceStrand::Forward,
                exons,
            });
        }
        ctgs.push(IndexContig {
            name: format!("chr{c}"),
            seq,
        });
    }
    (ctgs, txs, qtxs)
}

/// Spliced mRNA pairs and unspliced genomic pairs (for the mean fragment length) across chromosomes.
fn random_pairs(
    rng: &mut ChaCha8Rng,
    ctgs: &[IndexContig],
    txs: &[IndexTranscript],
    n: usize,
) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let q = [b'I'; 100];
    (0..n)
        .map(|_| {
            let tx = &txs[rng.gen_range(0..txs.len())];
            let chrom = &ctgs[usize::from(tx.chrom_id)].seq;
            let src: Vec<u8> = if rng.gen_bool(0.6) {
                tx.exons
                    .iter()
                    .flat_map(|&(s, e)| chrom[s as usize..e as usize].iter().copied())
                    .collect()
            } else {
                let s = rng.gen_range(0..CHROM_LEN - 1_000);
                chrom[s..s + 1_000].to_vec()
            };
            let fl = rng.gen_range(220..360);
            let s = rng.gen_range(0..src.len() - fl);
            let r1 = PackedRead2Bit::from_ascii(&src[s..s + 100], &q);
            (
                r1,
                PackedRead2Bit::from_ascii(&src[s + fl - 100..s + fl], &q).revcomp(),
            )
        })
        .collect()
}

#[test]
fn per_chunk_gene_fold_is_chunking_invariant_and_buffers_no_loci() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5155_414E_5432);
    let (ctgs, txs, qtxs) = fixture(&mut rng);
    let idx = VariantSplicedIndex::build(&ctgs, &[], &txs);
    let pairs = random_pairs(&mut rng, &ctgs, &txs, 3_000);
    let cfg = AlignConfig::default();
    let qidx = || GeneQuantIndex::build(ctgs.len(), &qtxs);
    let run_cuts = |mut st: PairedStreamState, cuts: &[usize]| {
        let (mut mates, mut peak_loci) = (Vec::new(), 0);
        for w in cuts.windows(2) {
            st.align_and_record_chunk(&idx, &pairs[w[0]..w[1]], &cfg, &mut mates);
            peak_loci = peak_loci.max(st.2.len());
        }
        (st, peak_loci)
    };
    let run = |st| run_cuts(st, &[0, 700, 2_200, pairs.len()]);
    let (old_st, old_peak) = run(PairedStreamState::new(&cfg));
    let old = old_st.finish(&idx, &cfg);
    let quant = || PairedStreamState::with_gene_quant(&cfg, qidx());
    let old_recs = run_cuts(quant(), &[0, pairs.len()]).0;
    let old_recs = old_recs.finish_with_gene_quant(&idx, &cfg, &[]).1;
    let (new_st, new_peak) = run(quant());
    let (new, new_recs) = new_st.finish_with_gene_quant(&idx, &cfg, &[]);
    let names: Vec<String> = ctgs.iter().map(|c| c.name.clone()).collect();
    assert_eq!(
        format_gene_quant_tsv(&old_recs, &names),
        format_gene_quant_tsv(&new_recs, &names)
    );
    assert_eq!(format!("{old_recs:?}"), format!("{new_recs:?}"));
    let stats = |s: &AlignBatchSummary| {
        (
            s.total_fragments,
            s.mapped_fragments,
            s.spliced_fragments,
            s.tier0_verifications,
        )
    };
    assert_eq!(stats(&old), stats(&new));
    let plain = run(quant()).0.finish(&idx, &cfg);
    assert_eq!(stats(&old), stats(&plain)); // plain `finish` keeps `total_fragments`
    assert_eq!(
        format!("{:?}", old.jaccard_rows),
        format!("{:?}", new.jaccard_rows)
    );
    assert_eq!(
        format!("{:?}", old.variant_calls),
        format!("{:?}", new.variant_calls)
    );
    eprintln!("peak buffered loci: old {old_peak}, new {new_peak}");
    assert_eq!((old_peak, new_peak, new.loci.len()), (pairs.len(), 0, 0));
    let expressed = new_recs
        .iter()
        .filter(|r| r.raw_fragments > 0 && r.spliced_fragments > 0)
        .count();
    assert!(
        expressed >= 6 && old.mapped_fragments > 2_000,
        "{expressed} {}",
        old.mapped_fragments
    );
}

/// `#368`: by default loci carry no strand, so gene lookup is unchanged. Every read 1 here is sense
/// to a `+` gene (20 pairs keep only read 2: read 1 is unalignable junk), so `forward` loci are
/// all `+` and count exactly as by default, and `reverse` loci are all `-` and count for no gene.
#[test]
fn library_strand_sets_locus_strand_and_skips_antisense_genes() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x0368);
    let (ctgs, txs, qtxs) = fixture(&mut rng);
    let idx = VariantSplicedIndex::build(&ctgs, &[], &txs);
    let mut pairs = random_pairs(&mut rng, &ctgs, &txs, 600);
    for p in &mut pairs[..20] {
        let junk: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        p.0 = PackedRead2Bit::from_ascii(&junk, &[b'I'; 100]);
    }
    let names: Vec<String> = ctgs.iter().map(|c| c.name.clone()).collect();
    let run = |library_strand| {
        let cfg = AlignConfig {
            library_strand,
            ..AlignConfig::default()
        };
        let mut st = PairedStreamState::new(&cfg);
        st.align_and_record_chunk(&idx, &pairs, &cfg, &mut Vec::new());
        let sum = st.finish(&idx, &cfg);
        // counts as `--out-counts` folds them: from the merged mates' blocks while recording
        let quant = GeneQuantIndex::build(ctgs.len(), &qtxs);
        let mut qst = PairedStreamState::with_gene_quant(&cfg, quant);
        qst.align_and_record_chunk(&idx, &pairs, &cfg, &mut Vec::new());
        let recs = qst.finish_with_gene_quant(&idx, &cfg, &[]).1;
        let strands: Vec<SpliceStrand> = sum.loci.iter().flatten().map(|l| l.strand).collect();
        let total: u32 = recs.iter().map(|r| r.raw_fragments).sum();
        (strands, format_gene_quant_tsv(&recs, &names), total)
    };
    let (none, none_tsv, none_total) = run(LibraryStrand::Unstranded);
    assert!(
        none.len() > 500 && none_total > 300,
        "{} {none_total}",
        none.len()
    );
    assert!(none.iter().all(|&s| s == SpliceStrand::Unknown));
    let (fwd, fwd_tsv, _) = run(LibraryStrand::Forward);
    assert!(fwd.len() == none.len() && fwd.iter().all(|&s| s == SpliceStrand::Forward));
    assert_eq!(fwd_tsv, none_tsv);
    let (rev, _, rev_total) = run(LibraryStrand::Reverse);
    assert!(rev.iter().all(|&s| s == SpliceStrand::Reverse) && rev_total == 0);
}

/// `#368` `--count-multimappers unique`: `chr3` is a copy of `chr0`, so `chr0` reads align with
/// `NH > 1` and are no longer counted, while `chr1`/`chr2` counts and the mapping stats stay as by
/// default. `--count-ambiguous drop` is wired through [`PairedStreamState::with_gene_quant`] and
/// changes nothing here (no two fixture genes overlap).
#[test]
fn unique_only_drops_multimapped_fragments_from_gene_counts() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x0368_0002);
    let (mut ctgs, txs, qtxs) = fixture(&mut rng);
    ctgs.push(IndexContig {
        name: "chr3".into(),
        seq: ctgs[0].seq.clone(),
    });
    let idx = VariantSplicedIndex::build(&ctgs, &[], &txs);
    let pairs = random_pairs(&mut rng, &ctgs, &txs, 900);
    let names: Vec<String> = ctgs.iter().map(|c| c.name.clone()).collect();
    let run = |count_unique_only, count_drop_ambiguous| {
        let cfg = AlignConfig {
            count_drop_ambiguous,
            count_unique_only,
            ..AlignConfig::default()
        };
        let quant = GeneQuantIndex::build(ctgs.len(), &qtxs);
        let mut st = PairedStreamState::with_gene_quant(&cfg, quant);
        st.align_and_record_chunk(&idx, &pairs, &cfg, &mut Vec::new());
        let (sum, recs) = st.finish_with_gene_quant(&idx, &cfg, &[]);
        let per_chrom = |c: u8| -> Vec<u32> {
            recs.iter()
                .filter(|r| r.chrom_id == c)
                .map(|r| r.raw_fragments)
                .collect()
        };
        let chr0: u32 = per_chrom(0).iter().sum();
        let rest = (per_chrom(1), per_chrom(2));
        let tsv = format_gene_quant_tsv(&recs, &names);
        ((sum.total_fragments, sum.mapped_fragments), chr0, rest, tsv)
    };
    let (stats, chr0, rest, tsv) = run(false, false);
    let (u_stats, u_chr0, u_rest, _) = run(true, false);
    assert!(
        chr0 > 50 && rest.0.iter().sum::<u32>() > 50,
        "{chr0} {rest:?}"
    );
    assert!(u_chr0 * 2 < chr0, "{u_chr0} vs {chr0}"); // some chr0 reads still align with NH = 1
    assert_eq!((u_stats, u_rest), (stats, rest));
    assert_eq!(run(false, true).3, tsv);
}

/// `#368` block-level ambiguity: gene `GB` (`1_250..1_350`) nests inside gene `GA`'s exon
/// (`1_000..1_600`), and every pair here has one mate on each side of `GB`, so `GB` lies only in
/// the unsequenced insert. Spans overlap both genes (span lookup drops every pair under
/// `--count-ambiguous drop`); aligned blocks overlap only `GA`, which keeps every pair.
#[test]
fn insert_gap_over_nested_gene_is_not_ambiguous() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x0368_0003);
    let seq: Vec<u8> = (0..5_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let ctgs = [IndexContig {
        name: "chr0".into(),
        seq: seq.clone(),
    }];
    let qtx = |id: &str, strand, exon| QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand,
        exons: vec![exon],
    };
    let qtxs = [
        qtx("GA", SpliceStrand::Forward, (1_000, 1_600)),
        qtx("GB", SpliceStrand::Reverse, (1_250, 1_350)),
    ];
    let idx = VariantSplicedIndex::build(&ctgs, &[], &[]);
    let q = [b'I'; 100];
    let pairs: Vec<_> = (1_000..=1_150usize)
        .step_by(5)
        .flat_map(|s| [300usize, 350, 400].map(|fl| (s, s + fl)))
        .filter(|&(s, e)| e <= 1_600 && e - 100 >= 1_350 && s + 100 <= 1_250)
        .map(|(s, e)| {
            let r1 = PackedRead2Bit::from_ascii(&seq[s..s + 100], &q);
            (
                r1,
                PackedRead2Bit::from_ascii(&seq[e - 100..e], &q).revcomp(),
            )
        })
        .collect();
    let cfg = AlignConfig {
        count_drop_ambiguous: true,
        ..AlignConfig::default()
    };
    let mut st = PairedStreamState::with_gene_quant(&cfg, GeneQuantIndex::build(1, &qtxs));
    st.align_and_record_chunk(&idx, &pairs, &cfg, &mut Vec::new());
    let (sum, recs) = st.finish_with_gene_quant(&idx, &cfg, &[]);
    let counts: Vec<(&str, u32)> = (recs.iter())
        .map(|r| (r.gene_id.as_str(), r.raw_fragments))
        .collect();
    assert!(pairs.len() >= 20 && sum.mapped_fragments == pairs.len());
    assert_eq!(
        counts,
        [("GA", u32::try_from(pairs.len()).unwrap_or(0)), ("GB", 0)]
    );
}
