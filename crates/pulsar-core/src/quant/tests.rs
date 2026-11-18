use super::*;
use crate::aligner::FragmentLocus;
use crate::aligner_mate::MateAlignment;
use crate::splicing::{AlignedSpan, Fraser2JaccardRow, OutriggerEventSummary, PackedJunctionKey};

fn fixture_index() -> GeneQuantIndex {
    let t1 = QuantTranscript {
        transcript_id: "T1".into(),
        gene_id: "ENSG1".into(),
        gene_name: "G1".into(),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_200), (100_000, 100_300)],
    };
    let t2 = QuantTranscript {
        transcript_id: "T2".into(),
        gene_id: "ENSG_I".into(),
        gene_name: "GI".into(),
        chrom_id: 0,
        strand: SpliceStrand::Reverse,
        exons: vec![(3_000, 4_500)],
    };
    GeneQuantIndex::build(1, &[t1, t2])
}

fn loc(start: u32, end: u32, is_spliced: bool) -> FragmentLocus {
    FragmentLocus {
        chrom_id: 0,
        start,
        end,
        edit_distance: 0,
        is_spliced,
        strand: SpliceStrand::Unknown,
    }
}

/// `#368`: `GA` (`+`, `10_000..11_000`) and `GB` (`-`, `10_200..11_500`) overlap. A stranded
/// fragment goes to the same-strand gene even when the antisense one overlaps more, and is
/// unassigned where only the antisense gene lies; an unstranded fragment keeps max overlap.
#[test]
fn stranded_fragment_skips_overlapping_antisense_gene() {
    let tx = |id: &str, strand, exons| QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand,
        exons,
    };
    let qidx = GeneQuantIndex::build(
        1,
        &[
            tx("GA", SpliceStrand::Forward, vec![(10_000, 11_000)]),
            tx("GB", SpliceStrand::Reverse, vec![(10_200, 11_500)]),
        ],
    );
    let gene = |start, end, strand| {
        let l = FragmentLocus {
            strand,
            ..loc(start, end, false)
        };
        unspliced_gene(&qidx, &l).map(|g| qidx.genes[g as usize].gene_id.as_str())
    };
    // 10_900..11_200: 100 bp on GA, 300 bp on GB.
    assert_eq!(gene(10_900, 11_200, SpliceStrand::Unknown), Some("GB"));
    assert_eq!(gene(10_900, 11_200, SpliceStrand::Forward), Some("GA"));
    assert_eq!(gene(10_900, 11_200, SpliceStrand::Reverse), Some("GB"));
    assert_eq!(gene(11_100, 11_400, SpliceStrand::Unknown), Some("GB"));
    assert_eq!(gene(11_100, 11_400, SpliceStrand::Forward), None);
}

/// `#368` `--count-ambiguous drop`: a fragment on exons of two genes (after the strand filter) is
/// unassigned; one gene left after the strand filter, or a gene only in a spliced fragment's
/// intron (no endpoint overlap), keeps the fragment assigned.
#[test]
fn drop_ambiguous_unassigns_fragments_on_two_genes_only() {
    let tx = |id: &str, strand, exons| QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand,
        exons,
    };
    let mut qidx = GeneQuantIndex::build(
        1,
        &[
            tx("GA", SpliceStrand::Forward, vec![(10_000, 11_000)]),
            tx("GB", SpliceStrand::Reverse, vec![(10_200, 11_500)]),
        ],
    );
    let both = loc(10_900, 11_200, false);
    let fwd = FragmentLocus {
        strand: SpliceStrand::Forward,
        ..both
    };
    assert_eq!(unspliced_gene(&qidx, &both), Some(1));
    qidx.drop_ambiguous = true;
    assert_eq!(unspliced_gene(&qidx, &both), None);
    assert_eq!(unspliced_gene(&qidx, &fwd), Some(0));
    assert_eq!(unspliced_gene(&qidx, &loc(11_100, 11_400, false)), Some(1));
    let mut nested = fixture_index();
    nested.drop_ambiguous = true;
    // a spliced fragment's blocks miss `GI` in its intron (#368: blocks, not the span)
    let blocks = [(1_100, 1_200), (100_000, 100_100)];
    let spl = loc(1_100, 100_100, true);
    assert_eq!(nested.lookup_blocks_gene(&spl, &blocks), Some(0));
}

#[test]
fn tpm_cpm_spliced_blocks_and_ase_fdr_are_exact() {
    let qidx = fixture_index();
    let (spl, nst) = (loc(1_100, 100_100, true), loc(3_200, 3_450, false));
    let blocks = [(1_100, 1_200), (100_000, 100_100)];
    assert_eq!(qidx.lookup_blocks_gene(&spl, &blocks), Some(0));
    assert_eq!(unspliced_gene(&qidx, &nst), Some(1));
    let key = PackedJunctionKey::new(0, 1_200, 100_000, SpliceStrand::Forward)
        .unwrap_or(PackedJunctionKey(0));
    let jrow = Fraser2JaccardRow {
        key,
        split_count: 20,
        h1_alt_count: 18,
        h2_ref_count: 2,
        donor_split_sum: 20,
        acceptor_split_sum: 20,
        unsplit_donor: 0,
        unsplit_acceptor: 0,
        jaccard: 1.0,
    };
    let acc_snp = CalledVariant {
        pos_0b: 100_100,
        ref_count: 2,
        alt_count: 18,
        genotype: "1|0".into(),
        phase_set_1b: Some(1),
        ..CalledVariant::default()
    };
    let sum = AlignBatchSummary {
        total_fragments: 4,
        mapped_fragments: 4,
        spliced_fragments: 3,
        tier0_verifications: 4,
        vcf_alt_phased_fragments: 3,
        loci: vec![Some(spl), Some(spl), Some(spl), Some(nst)],
        jaccard_rows: vec![jrow],
        outrigger_events: OutriggerEventSummary::default(),
        variant_calls: vec![acc_snp],
    };
    // a stored locus keeps only its span, which also covers `GI`: fold the blocks' genes instead
    let mut counts = GeneFragmentCounts::default();
    let g_spl = qidx.lookup_blocks_gene(&spl, &blocks);
    let frags = [
        (spl, g_spl),
        (spl, g_spl),
        (spl, g_spl),
        (nst, unspliced_gene(&qidx, &nst)),
    ];
    qidx.fold_assigned(&mut counts, frags.map(Some));
    let recs = qidx.quantify_counts(counts, &sum);
    let cpm_s: f64 = recs.iter().map(|r| r.cpm).sum();
    let tpm_s: f64 = recs.iter().map(|r| r.tpm).sum();
    assert!((cpm_s - 1_000_000.0).abs() < 1e-6 && (tpm_s - 1_000_000.0).abs() < 1e-6);
    assert_eq!((recs[0].raw_fragments, recs[0].h1_alt_count), (3, 18));
    assert!((recs[0].ase_alt_fraction - 0.90).abs() < 1e-9 && recs[0].ase_padj_fdr < 1e-3);
    let tsv = format_gene_quant_tsv(&recs, &["chrX".into()]);
    assert!(tsv.contains("ENSG1\tG1\tchrX\t+\t500\t3\t3") && recs[0].is_mae());
    let p0 = recs[0].ase_p_value;
    assert!((p0..p0 * 10.0).contains(&recs[0].aneva_dot_p(0.02)));
}

fn tx_on(id: &str, strand: SpliceStrand, exons: Vec<(u32, u32)>) -> QuantTranscript {
    QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand,
        exons,
    }
}

/// More than 16 genes in the probe bins: the one gene the fragment overlaps, seen again in a later
/// bin after the `seen` buffer is full, is still a single gene (not ambiguous).
#[test]
fn drop_ambiguous_keeps_single_gene_fragment_among_many_bin_genes() {
    let mut txs: Vec<QuantTranscript> = (0..20)
        .map(|i| {
            let s = 9_300 + i * 10;
            tx_on(&format!("D{i:02}"), SpliceStrand::Forward, vec![(s, s + 5)])
        })
        .collect();
    txs.push(tx_on(
        "TARGET",
        SpliceStrand::Forward,
        vec![(10_000, 12_500)],
    ));
    let mut qidx = GeneQuantIndex::build(1, &txs);
    qidx.drop_ambiguous = true;
    let g = unspliced_gene(&qidx, &loc(10_100, 12_200, false));
    assert_eq!(
        g.map(|g| qidx.genes[g as usize].gene_id.as_str()),
        Some("TARGET")
    );
}

/// A gene of unknown strand (`.` in the GTF) still counts stranded fragments.
#[test]
fn stranded_fragment_counts_for_unknown_strand_gene() {
    let txs = [tx_on("GU", SpliceStrand::Unknown, vec![(10_000, 11_000)])];
    let qidx = GeneQuantIndex::build(1, &txs);
    let l = FragmentLocus {
        strand: SpliceStrand::Reverse,
        ..loc(10_100, 10_400, false)
    };
    assert_eq!(unspliced_gene(&qidx, &l), Some(0));
}

/// `#368`: block lookup. `GA` has exons `1_000..1_200` / `5_000..5_200`, `GN` sits in its intron
/// (`3_000..3_100`) and `GO` overlaps its first exon (`1_150..1_400`). A spliced fragment on both
/// `GA` exons is `GA`'s alone; a block reaching into `GO` is ambiguous (`GA` wins on overlap
/// unless `--count-ambiguous drop`); intron-only blocks hit `GN` alone.
#[test]
fn block_lookup_ignores_intron_and_flags_block_overlap() {
    let mut qidx = GeneQuantIndex::build(
        1,
        &[
            utx("GA", vec![(1_000, 1_200), (5_000, 5_200)]),
            utx("GN", vec![(3_000, 3_100)]),
            utx("GO", vec![(1_150, 1_400)]),
        ],
    );
    let spliced = [(1_050, 1_140), (5_000, 5_060)];
    let into_go = [(1_100, 1_190), (5_000, 5_010)];
    let intronic = [(3_010, 3_090)];
    let look = |q: &GeneQuantIndex, b: &[(u32, u32)]| {
        let l = loc(b[0].0, b[b.len() - 1].1, b.len() > 1);
        gene_id(q, q.lookup_blocks_gene(&l, b))
    };
    assert_eq!(look(&qidx, &spliced).as_deref(), Some("GA"));
    assert_eq!(look(&qidx, &into_go).as_deref(), Some("GA"));
    assert_eq!(look(&qidx, &intronic).as_deref(), Some("GN"));
    qidx.drop_ambiguous = true;
    assert_eq!(look(&qidx, &spliced).as_deref(), Some("GA"));
    assert_eq!(look(&qidx, &into_go), None);
    assert_eq!(look(&qidx, &intronic).as_deref(), Some("GN"));
    assert_eq!(look(&qidx, &[(2_000, 2_500)]), None); // no exon at all
}

fn utx(id: &str, exons: Vec<(u32, u32)>) -> QuantTranscript {
    QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand: SpliceStrand::Unknown,
        exons,
    }
}

fn gene_id(q: &GeneQuantIndex, g: Option<u32>) -> Option<String> {
    g.map(|g| q.genes[g as usize].gene_id.clone())
}

fn mate(start: u32, end: u32) -> MateAlignment {
    let tier = crate::realign::RealignTier::Tier0HammingVcf;
    MateAlignment::single_span(
        (0, false, tier),
        (0, 0, 0, 0),
        (0, 100),
        AlignedSpan::new(start, end, 0),
    )
}

/// `#368` review: overlapping mates `1_000..1_100` / `1_050..1_150` cover `GX`'s `1_050..1_100`
/// twice. Scored on the union of the blocks, `GX` has 50 bases and `GY` (`1_000..1_049` +
/// `1_101..1_150`) 98, so `GY` wins; counting each mate's overlap would give `GX` 100.
#[test]
fn overlapping_mates_score_union_of_blocks() {
    let qidx = GeneQuantIndex::build(
        1,
        &[
            utx("GX", vec![(1_050, 1_100)]),
            utx("GY", vec![(1_000, 1_049), (1_101, 1_150)]),
        ],
    );
    let (r1, r2) = (mate(1_000, 1_100), mate(1_050, 1_150));
    let l = loc(1_000, 1_150, false);
    let g = qidx.lookup_mates_gene(&l, (Some(&r1), Some(&r2)));
    assert_eq!(gene_id(&qidx, g).as_deref(), Some("GY"));
}

/// `#368` review: a pair with 50 bases on each of `GA` and `GB` is a tie, broken towards the lower
/// gene index (`GA`) whichever mate is read 1, and is ambiguous under `--count-ambiguous drop`.
#[test]
fn tied_pair_picks_same_gene_for_either_read_order() {
    let mut qidx = GeneQuantIndex::build(
        1,
        &[
            utx("GA", vec![(1_000, 1_100)]),
            utx("GB", vec![(1_200, 1_300)]),
        ],
    );
    let (ma, mb) = (mate(1_050, 1_100), mate(1_200, 1_250));
    let l = loc(1_050, 1_250, false);
    for pair in [(Some(&ma), Some(&mb)), (Some(&mb), Some(&ma))] {
        assert_eq!(
            gene_id(&qidx, qidx.lookup_mates_gene(&l, pair)).as_deref(),
            Some("GA")
        );
    }
    qidx.drop_ambiguous = true;
    assert_eq!(qidx.lookup_mates_gene(&l, (Some(&mb), Some(&ma))), None);
}

/// What `--out-counts` assigns an unspliced fragment: its span is its one aligned block.
fn unspliced_gene(q: &GeneQuantIndex, l: &FragmentLocus) -> Option<u32> {
    assert!(!l.is_spliced, "a spliced fragment needs its real blocks");
    q.lookup_blocks_gene(l, &[(l.start, l.end)])
}
