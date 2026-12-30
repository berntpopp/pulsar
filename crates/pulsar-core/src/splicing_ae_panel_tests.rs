//! Unit tests for [`crate::splicing_ae_panel`].

use rayon::ThreadPoolBuilder as Pool;

use super::*;
use crate::splicing_ae_screen::{SpliceAeConfig, prepare_bb_ae, screen_bb_ae};

fn mk(don: u32, acc: u32, sp: u32, u: u32) -> Fraser2JaccardRow {
    let key = PackedJunctionKey::new(0, don, acc, SpliceStrand::Forward).expect("key");
    let jaccard = f64::from(sp) / f64::from((sp + u).max(1));
    Fraser2JaccardRow {
        key,
        split_count: sp,
        ambiguous_split: 0,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: sp,
        acceptor_split_sum: sp,
        unsplit_donor: u,
        unsplit_acceptor: 0,
        jaccard,
    }
}

#[test]
fn bed_parser_handles_headers_comments_and_rejects_invalid() {
    let bed = "# c\ntrack p\nbrowser x\n\nchr1\t1000\t2000\tG1\nchr2 3000 4000\n";
    let ivs = parse_gene_panel_bed(bed).expect("bed");
    assert_eq!(
        (ivs.len(), ivs[0].start, ivs[0].end, ivs[0].name.as_deref()),
        (2, 1000, 2000, Some("G1"))
    );
    assert_eq!(ivs[1].name, None);
    for bad in ["#\n", "c\t2\t2\n", "c\t3\t2\n", "c\t1\n", "c\tx\t2\n"] {
        assert!(parse_gene_panel_bed(bad).is_err(), "{bad}");
    }
}

#[test]
fn panel_detects_low_cov_outlier_missed_by_genome_wide_bb_ae_and_is_deterministic() {
    let chroms = vec![String::from("chr1")];
    let cohort: Vec<Vec<_>> = (0..30usize)
        .map(|s| {
            let (sp, u) = if s == 0 { (12, 8) } else { (0, 18) };
            vec![
                mk(1200, 1500, 60, 20),
                mk(2000, 2500, sp, u),
                mk(9000, 9500, sp, u),
            ]
        })
        .collect();
    let cfg = Fraser2OutlierConfig::default();
    let ae = SpliceAeConfig {
        latent_q: Some(1),
        ..Default::default()
    };
    let gw = screen_bb_ae(&cohort, &cfg, &ae, 5);
    assert!(gw.junctions == 1 && gw.cells.iter().all(|c| c.row.key.donor_pos() == 1200));

    let prep = prepare_bb_ae(&cohort, &cfg, &ae, 5);
    let frozen_latent = prep.latent().expect("fitted bb-ae exposes latent factors");
    assert_eq!(frozen_latent.len(), 30);

    let ivs = parse_gene_panel_bed("1\t1000\t5000\tG1\n").expect("bed");
    assert_eq!(count_matching_panel_intervals(&ivs, &chroms), 1);
    assert_eq!(
        count_matching_panel_intervals(
            &parse_gene_panel_bed("NC_000001.11\t1000\t5000\n").expect("bed"),
            &chroms
        ),
        0
    );

    let run = |th, lat| {
        Pool::new()
            .num_threads(th)
            .build()
            .expect("p")
            .install(|| screen_gene_panel(&cohort, &chroms, &ivs, &cfg, (5, lat)))
    };
    let (r1, r16) = (run(1, Some(frozen_latent)), run(16, Some(frozen_latent)));
    assert!(r1 == r16 && r1.junctions == 1);
    for res in [r1, run(4, None)] {
        assert!(res.cells.iter().any(|c| {
            c.sample_idx == 0
                && c.row.key.donor_pos() == 2000
                && c.padj_fdr < 0.01
                && c.delta_jaccard > 0.5
        }));
    }
}

#[test]
fn exon_target_bed_captures_canonical_boundary_touch_junctions() {
    let chroms = vec![String::from("chr1")];
    // Exon-capture BED: exon1=[100, 200), exon2=[500, 600).
    // Canonical intron [200, 500) touches both exon boundaries; [200, 350) touches exon1 only;
    // [700, 800) is strictly outside.
    let ivs = parse_gene_panel_bed("chr1\t100\t200\tEX1\nchr1\t500\t600\tEX2\n").expect("bed");
    let cohort: Vec<Vec<_>> = (0..30usize)
        .map(|s| {
            let (sp, u) = if s == 0 { (12, 8) } else { (0, 18) };
            vec![
                mk(200, 500, sp, u),
                mk(200, 350, sp, u),
                mk(700, 800, sp, u),
            ]
        })
        .collect();
    let res = screen_gene_panel(
        &cohort,
        &chroms,
        &ivs,
        &Fraser2OutlierConfig::default(),
        (5, None),
    );
    assert_eq!(res.junctions, 2);
    assert!(res.cells.iter().any(|c| c.sample_idx == 0
        && c.row.key.donor_pos() == 200
        && c.row.key.acceptor_pos() == 500
        && c.padj_fdr < 0.01));
    assert!(res.cells.iter().any(|c| c.sample_idx == 0
        && c.row.key.donor_pos() == 200
        && c.row.key.acceptor_pos() == 350
        && c.padj_fdr < 0.01));
    assert!(res.cells.iter().all(|c| c.row.key.donor_pos() != 700));
}
