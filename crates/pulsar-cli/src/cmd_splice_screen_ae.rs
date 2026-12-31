//! `splice-screen --null bb-ae` (the default null, #363): argument checks and streaming per-sample
//! output of the `pulsar_core::splicing_ae` screen (#377).

use std::io;

use pulsar_core::outrider_ae::MAX_Q;
use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{Fraser2JaccardRow, Fraser2OutlierConfig};
use pulsar_core::splicing_ae_screen::{PreparedBbAe, SpliceAeConfig, prepare_bb_ae};

use super::write::output_order;
use super::{Mode, ScreenOut, SpliceScreenArgs, no_data_names};
use crate::CliError;
use crate::cohort_out::stands_apart_messages;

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

/// Fit the `bb-ae` model before opening output files; returns `InvalidArgs` when zero junctions pass
/// (naming the samples without data, which count in the 25 % quantile).
#[expect(
    clippy::print_stderr,
    reason = "user-facing warning about samples that stand apart"
)]
pub(super) fn bb_ae_prepare<'a>(
    ae: &SpliceAeConfig,
    cohort: &'a [Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    a: &SpliceScreenArgs,
) -> Result<PreparedBbAe<'a>, CliError> {
    let prep = prepare_bb_ae(cohort, cfg, ae, a.samples.len());
    if prep.junctions == 0 {
        let empty = no_data_names(cohort, a, cfg.min_coverage);
        let empty = if empty.is_empty() {
            String::new()
        } else {
            format!("; samples without data, remove them: {}", empty.join(", "))
        };
        return Err(CliError::InvalidArgs(format!(
            "--null bb-ae: no junction has >= 20 split reads in a sample and a 25 % quantile \
             denominator >= 10, so nothing can be tested; use --null loo-bb for shallow cohorts{empty}"
        )));
    }
    for message in stands_apart_messages(&prep.standing_apart, cohort.len(), |s| a.name(s)) {
        eprintln!("pulsar splice-screen: warning: {message}");
    }
    Ok(prep)
}

/// Stream per-sample `bb-ae` rows directly to `out` without materializing all `J x N` cells (#377).
#[expect(clippy::print_stderr, reason = "user-facing log of the bb-ae fit")]
pub(super) fn bb_ae_write(
    prep: &PreparedBbAe<'_>,
    a: &SpliceScreenArgs,
    ae: &SpliceAeConfig,
    (cfg, mode): (&Fraser2OutlierConfig, Mode),
    out: &mut ScreenOut<'_, '_, '_>,
) -> io::Result<Vec<usize>> {
    let mut per_sample = vec![0usize; a.samples.len()];
    let tested = prep.stream_samples(
        cfg,
        ae.fdr_method,
        &output_order(&a.rank),
        |sample_idx, cells| {
            if let Some(gene) = out.gene.as_deref_mut() {
                gene.observe_sample(sample_idx, cells);
            }
            for c in cells {
                if c.padj_fdr <= cfg.max_fdr && c.delta_jaccard.abs() >= cfg.min_delta_jaccard {
                    if mode == Mode::Rank && !a.all && per_sample[sample_idx] >= a.top_k {
                        break;
                    }
                    per_sample[sample_idx] += 1;
                    out.fmt.row(out.w, c, per_sample[sample_idx])?;
                }
            }
            Ok::<(), io::Error>(())
        },
    )?;
    let how = prep.q_choice.as_ref().map_or_else(
        || String::from("--latent-q"),
        |c| format!("Gavish-Donoho {}, injected AUPRC {:?}", c.gd_rank, c.scores),
    );
    eprintln!(
        "pulsar splice-screen: bb-ae q = {} ({how}), {} junctions, {} rounds, {tested} tested cells",
        prep.q, prep.junctions, prep.rounds
    );
    Ok(per_sample)
}
