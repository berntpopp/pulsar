//! `splice-screen --null bb-ae` (the default null, #363): argument checks and the printed cells of the
//! `pulsar_core::splicing_ae` screen.

use std::io;

use pulsar_core::outrider_ae::MAX_Q;
use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig};
use pulsar_core::splicing_ae::{SpliceAeConfig, screen_bb_ae};

use super::{Mode, SpliceScreenArgs};
use crate::CliError;

/// `--null bb-ae` (default) `| loo-bb`; `--latent-q` and `--fdr-method` only apply to `bb-ae`.
pub(super) fn bb_ae_opts(
    null: &str,
    mut ae: SpliceAeConfig,
    fdr: Option<&str>,
) -> Result<Option<SpliceAeConfig>, CliError> {
    let bad = |m: &str| Err(CliError::InvalidArgs(m.to_owned()));
    match null {
        "loo-bb" if ae.latent_q.is_none() && fdr.is_none() => return Ok(None),
        "loo-bb" => return bad("--latent-q and --fdr-method need --null bb-ae"),
        "bb-ae" => {}
        _ => return bad("invalid --null (expected loo-bb | bb-ae)"),
    }
    ae.fdr_method = match fdr {
        None | Some("by") => FdrMethod::By,
        Some("bh") => FdrMethod::Bh,
        Some(_) => return bad("invalid --fdr-method (expected bh | by)"),
    };
    if ae.latent_q.is_some_and(|q| q == 0 || q > MAX_Q) {
        return bad(&format!("--latent-q must be in 1..={MAX_Q}"));
    }
    Ok(Some(ae))
}

/// `--null bb-ae` cells to print: `padj <= max_fdr` and `|dJ| >= min` under `cfg` (every tested
/// cell with `--all`), and in rank mode the `top_k` smallest-`p` cells per sample. An
/// `InvalidInput` error when no junction passes the bb-ae filter (nothing would be tested).
#[expect(clippy::print_stderr, reason = "user-facing log of the bb-ae fit")]
pub(super) fn bb_ae_cells(
    a: &SpliceScreenArgs,
    ae: &SpliceAeConfig,
    cohort: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    mode: Mode,
) -> io::Result<Vec<Fraser2CohortOutlier>> {
    let res = screen_bb_ae(cohort, cfg, ae, a.samples.len());
    if res.junctions == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--null bb-ae: no junction has >= 20 split reads in a sample and a 25 % quantile \
             denominator >= 10, so nothing can be tested; use --null loo-bb for shallow cohorts",
        ));
    }
    let how = res.q_choice.as_ref().map_or_else(
        || String::from("--latent-q"),
        |c| format!("Gavish-Donoho {}, injected AUPRC {:?}", c.gd_rank, c.scores),
    );
    eprintln!(
        "pulsar splice-screen: bb-ae q = {} ({how}), {} junctions, {} rounds, {} tested cells",
        res.q,
        res.junctions,
        res.rounds,
        res.cells.len()
    );
    let mut cells = res.cells;
    cells.retain(|c| c.padj_fdr <= cfg.max_fdr && c.delta_jaccard.abs() >= cfg.min_delta_jaccard);
    if mode == Mode::Rank && !a.all {
        let mut seen = vec![0usize; a.samples.len()];
        cells.retain(|c| {
            seen[c.sample_idx] += 1;
            seen[c.sample_idx] <= a.top_k
        });
    }
    Ok(cells)
}
