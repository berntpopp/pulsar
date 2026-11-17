use super::*;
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
        qidx.lookup_fragment_gene(&l)
            .map(|g| qidx.genes[g as usize].gene_id.as_str())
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
    assert_eq!(qidx.lookup_fragment_gene(&both), Some(1));
    qidx.drop_ambiguous = true;
    assert_eq!(qidx.lookup_fragment_gene(&both), None);
    assert_eq!(qidx.lookup_fragment_gene(&fwd), Some(0));
    assert_eq!(
        qidx.lookup_fragment_gene(&loc(11_100, 11_400, false)),
        Some(1)
    );
    let mut nested = fixture_index();
    nested.drop_ambiguous = true;
    assert_eq!(
        nested.lookup_fragment_gene(&loc(1_100, 100_100, true)),
        Some(0)
    );
}

#[test]
fn tpm_cpm_spliced_endpoint_and_ase_fdr_are_exact() {
    let qidx = fixture_index();
    let (spl, nst) = (loc(1_100, 100_100, true), loc(3_200, 3_450, false));
    assert_eq!(qidx.lookup_fragment_gene(&spl), Some(0));
    assert_eq!(qidx.lookup_fragment_gene(&nst), Some(1));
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
    let recs = qidx.quantify_batch(&sum);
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
    let g = qidx.lookup_fragment_gene(&loc(10_100, 12_200, false));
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
    assert_eq!(qidx.lookup_fragment_gene(&l), Some(0));
}

/// `#368`: block lookup. `GA` has exons `1_000..1_200` / `5_000..5_200`, `GN` sits in its intron
/// (`3_000..3_100`) and `GO` overlaps its first exon (`1_150..1_400`). A spliced fragment on both
/// `GA` exons is `GA`'s alone; a block reaching into `GO` is ambiguous (`GA` wins on overlap
/// unless `--count-ambiguous drop`); intron-only blocks hit `GN` alone.
#[test]
fn block_lookup_ignores_intron_and_flags_block_overlap() {
    let tx = |id: &str, exons| QuantTranscript {
        transcript_id: format!("T{id}"),
        gene_id: id.into(),
        gene_name: id.into(),
        chrom_id: 0,
        strand: SpliceStrand::Unknown,
        exons,
    };
    let mut qidx = GeneQuantIndex::build(
        1,
        &[
            tx("GA", vec![(1_000, 1_200), (5_000, 5_200)]),
            tx("GN", vec![(3_000, 3_100)]),
            tx("GO", vec![(1_150, 1_400)]),
        ],
    );
    let sp = |s, e| AlignedSpan::new(s, e, 0);
    let spliced = [sp(1_050, 1_140), sp(5_000, 5_060)];
    let into_go = [sp(1_100, 1_190), sp(5_000, 5_010)];
    let intronic = [sp(3_010, 3_090)];
    let look = |q: &GeneQuantIndex, b: &[AlignedSpan]| {
        let l = loc(b[0].start, b[b.len() - 1].end, b.len() > 1);
        let g = q.lookup_blocks_gene(&l, &b.iter());
        g.map(|g| q.genes[g as usize].gene_id.clone())
    };
    let ga = Some("GA".to_string());
    assert_eq!(look(&qidx, &spliced), ga);
    assert_eq!(look(&qidx, &into_go), ga);
    assert_eq!(look(&qidx, &intronic).as_deref(), Some("GN"));
    qidx.drop_ambiguous = true;
    assert_eq!(look(&qidx, &spliced), ga);
    assert_eq!(look(&qidx, &into_go), None);
    assert_eq!(look(&qidx, &intronic).as_deref(), Some("GN"));
    assert_eq!(look(&qidx, &[sp(2_000, 2_500)]), None); // no exon at all
}
