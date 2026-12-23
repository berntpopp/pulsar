//! Library-only case/control expression comparison and toxic-exon / `NMD` calls: correctness of
//! strand, haplotype direction, gene identity and null calibration.
use pulsar_core::fmath;
use pulsar_core::quant::{
    GeneQuantIndex, GeneQuantRecord, QuantTranscript, compare_case_control_expression,
    detect_toxic_exons_and_nmd,
};
use pulsar_core::splicing::{Fraser2JaccardRow, PackedJunctionKey, SpliceStrand};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn rec(gene: &str, chrom_id: u8, tpm: f64, (h1, h2): (u32, u32), padj: f64) -> GeneQuantRecord {
    GeneQuantRecord {
        gene_id: gene.into(),
        gene_name: gene.into(),
        chrom_id,
        strand: SpliceStrand::Forward,
        exonic_length: 1_500,
        raw_fragments: 100,
        spliced_fragments: 50,
        cpm: tpm,
        tpm,
        h1_alt_count: h1,
        h2_ref_count: h2,
        ase_alt_fraction: f64::from(h1) / f64::from((h1 + h2).max(1)),
        ase_p_value: padj,
        ase_padj_fdr: padj,
    }
}

fn tx(gene: &str, strand: SpliceStrand, exons: &[(u32, u32)]) -> QuantTranscript {
    QuantTranscript {
        transcript_id: gene.into(),
        gene_id: gene.into(),
        gene_name: gene.into(),
        chrom_id: 0,
        strand,
        exons: exons.to_vec(),
    }
}

fn row(d: u32, a: u32, (split, h1, h2): (u32, u32, u32)) -> Fraser2JaccardRow {
    Fraser2JaccardRow {
        key: PackedJunctionKey::new(0, d, a, SpliceStrand::Forward)
            .unwrap_or_else(|| unreachable!("valid junction")),
        split_count: split,
        ambiguous_split: 0,
        h1_alt_count: h1,
        h2_ref_count: h2,
        donor_split_sum: split,
        acceptor_split_sum: split,
        unsplit_donor: 0,
        unsplit_acceptor: 0,
        jaccard: 0.5,
    }
}

const PSEUDOEXON: [(u32, u32); 2] = [(1_200, 3_000), (3_079, 5_000)];

#[test]
fn toxic_exon_of_a_plus_junction_is_not_given_to_the_antisense_gene() {
    let host = tx(
        "HOST",
        SpliceStrand::Forward,
        &[(1_190, 1_200), (5_000, 5_010)],
    );
    let anti = tx(
        "ANTI",
        SpliceStrand::Reverse,
        &[(1_100, 1_200), (5_000, 5_300)],
    );
    let idx = GeneQuantIndex::build(1, &[host, anti]);
    let rows = PSEUDOEXON.map(|(d, a)| row(d, a, (18, 0, 0)));
    let got = detect_toxic_exons_and_nmd(&idx, &rows, &[]);
    let ids: Vec<&str> = got.iter().map(|c| c.gene_id.as_str()).collect();
    assert_eq!(ids, ["HOST"]);
}

/// NMD removes the haplotype that carries the toxic exon, so the gene must lean to the other one.
#[test]
fn nmd_coupling_needs_gene_level_ase_against_the_toxic_haplotype() {
    let idx = GeneQuantIndex::build(
        1,
        &[tx(
            "G",
            SpliceStrand::Forward,
            &[(1_000, 1_200), (5_000, 5_300)],
        )],
    );
    let rows = PSEUDOEXON.map(|(d, a)| row(d, a, (18, 17, 1)));
    let coupled = |h: (u32, u32), padj: f64| {
        let got = detect_toxic_exons_and_nmd(&idx, &rows, &[rec("G", 0, 10.0, h, padj)]);
        assert_eq!(got.len(), 1);
        got[0].nmd_coupled_ase
    };
    assert!(coupled((4, 36), 1e-6), "toxic H1 is depleted");
    assert!(!coupled((36, 4), 1e-6), "toxic H1 is enriched: not NMD");
    assert!(
        !coupled((20, 20), 1.0),
        "balanced gene: no ASE to couple to"
    );
}

#[test]
fn same_gene_id_on_two_contigs_stays_two_genes() {
    let sample = |x: f64, y: f64| {
        vec![
            rec("PAR", 22, x, (0, 0), 1.0),
            rec("PAR", 23, y, (0, 0), 1.0),
        ]
    };
    let ctrl = [sample(100.0, 1.0), sample(101.0, 1.1), sample(99.0, 0.9)];
    let calls = compare_case_control_expression(&ctrl, &ctrl);
    let means: Vec<(u8, bool)> = calls
        .iter()
        .map(|c| (c.chrom_id, c.control_mean_tpm > 50.0))
        .collect();
    assert_eq!(means, [(22, true), (23, false)]);
}

#[test]
fn unphased_noise_at_low_depth_is_not_nmd_coupled() {
    let ctrl = vec![vec![rec("G", 0, 100.0, (3, 3), 1.0)]; 3];
    let case = vec![vec![rec("G", 0, 40.0, (5, 0), 0.8)]; 3];
    assert!(!compare_case_control_expression(&ctrl, &case)[0].nmd_coupled_ase);
}

#[test]
fn one_sample_per_group_has_no_variance_and_no_call() {
    let (c, k) = (
        [vec![rec("G", 0, 10.0, (0, 0), 1.0)]],
        [vec![rec("G", 0, 80.0, (0, 0), 1.0)]],
    );
    let call = &compare_case_control_expression(&c, &k)[0];
    assert!(call.log2_fold_change > 2.0);
    assert!((call.p_value - 1.0).abs() < 1e-12 && !call.is_significant_de);
}

/// Standard normal deviate (Marsaglia's polar method).
fn normal(rng: &mut ChaCha8Rng) -> f64 {
    loop {
        let (x, y): (f64, f64) = (rng.gen_range(-1.0..1.0), rng.gen_range(-1.0..1.0));
        let r2 = x * x + y * y;
        if r2 > 0.0 && r2 < 1.0 {
            return x * (-2.0 * fmath::ln(r2) / r2).sqrt();
        }
    }
}

/// One case that is four times as variable as the ten controls, no gene changed: with the controls'
/// variance as prior, about half of the genes had `p < 0.05`.
#[test]
fn a_group_of_one_sample_is_not_tested() {
    let mut rng = ChaCha8Rng::seed_from_u64(47);
    let mut sample = |sd: f64| -> Vec<GeneQuantRecord> {
        (0..500)
            .map(|g| {
                let tpm = fmath::powf(2.0, 7.0 + sd * normal(&mut rng));
                rec(&format!("G{g:05}"), 0, tpm, (0, 0), 1.0)
            })
            .collect()
    };
    let one = vec![sample(0.8)];
    let ten: Vec<_> = (0..10).map(|_| sample(0.2)).collect();
    for calls in [
        compare_case_control_expression(&ten, &one),
        compare_case_control_expression(&one, &ten),
    ] {
        assert_eq!(calls.len(), 500);
        assert!(
            calls
                .iter()
                .all(|c| c.p_value >= 1.0 && !c.is_significant_de)
        );
        assert!(calls.iter().any(|c| c.log2_fold_change.abs() > 1.0));
    }
}

#[expect(clippy::cast_precision_loss, reason = "gene counts fit in f64")]
/// `(share of null genes with p < 0.05, false discovery proportion, power)` at BH 5 %.
fn simulate((n_ctrl, n_case): (usize, usize), sd: f64, seed: u64) -> (f64, f64, f64) {
    const GENES: usize = 3_000;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let genes: Vec<(f64, f64, f64)> = (0..GENES)
        .map(|g| {
            let shift = if g % 20 == 0 { 2.0 } else { 0.0 };
            (
                rng.gen_range(3.0..10.0),
                sd * fmath::exp(0.3 * normal(&mut rng)),
                shift,
            )
        })
        .collect();
    let mut cohort = |n: usize, case: bool| -> Vec<Vec<GeneQuantRecord>> {
        (0..n)
            .map(|_| {
                genes
                    .iter()
                    .enumerate()
                    .map(|(g, &(m, s, shift))| {
                        let y = m + s * normal(&mut rng) + if case { shift } else { 0.0 };
                        rec(
                            &format!("G{g:05}"),
                            0,
                            (fmath::powf(2.0, y) - 1.0).max(0.0),
                            (0, 0),
                            1.0,
                        )
                    })
                    .collect()
            })
            .collect()
    };
    let (ctrl, case) = (cohort(n_ctrl, false), cohort(n_case, true));
    let calls = compare_case_control_expression(&ctrl, &case);
    let count = |de: bool, f: &dyn Fn(&pulsar_core::quant::DifferentialGeneCall) -> bool| {
        calls
            .iter()
            .enumerate()
            .filter(|(g, c)| (g % 20 == 0) == de && f(c))
            .count() as f64
    };
    let (fp, tp) = (
        count(false, &|c| c.padj_fdr <= 0.05),
        count(true, &|c| c.padj_fdr <= 0.05),
    );
    let null_rate = count(false, &|c| c.p_value < 0.05) / count(false, &|_| true);
    (
        null_rate,
        fp / (fp + tp).max(1.0),
        tp / count(true, &|_| true),
    )
}

#[test]
fn case_control_null_is_calibrated_and_four_fold_shifts_are_found() {
    let designs = [((3, 3), 0.4), ((3, 3), 0.1), ((5, 5), 0.6), ((2, 10), 0.4)];
    let res = designs.map(|(n, sd)| {
        // The FDR is a mean over experiments: one run of 150 shifted genes is too noisy.
        let runs = [42, 43, 44, 45, 46].map(|seed| simulate(n, sd, seed));
        let mean = |f: fn(&(f64, f64, f64)) -> f64| runs.iter().map(f).sum::<f64>() / 5.0;
        let r = (mean(|r| r.0), mean(|r| r.1), mean(|r| r.2));
        eprintln!(
            "n={n:?} sd={sd}: null p<0.05 {:.4}, FDP {:.4}, power {:.4}",
            r.0, r.1, r.2
        );
        r
    });
    for (((n, sd), (null_rate, fdp, power)), min_power) in
        designs.iter().zip(res).zip([0.9, 0.95, 0.85, 0.9])
    {
        assert!(
            (0.04..=0.06).contains(&null_rate),
            "n={n:?} sd={sd}: null p<0.05 rate {null_rate}"
        );
        assert!(fdp <= 0.06, "n={n:?} sd={sd}: FDP {fdp}");
        assert!(power >= min_power, "n={n:?} sd={sd}: power {power}");
    }
}
