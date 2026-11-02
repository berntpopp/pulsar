//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`), real-data
//! human RNA-seq + VCF + `FRASER 2.0` validation (`H5`, `H7`, `H8`), and 20-sample whole-genome cohort benchmarks (`H9`).

pub mod h9_cohort;
pub(crate) mod h9_giab;
pub mod long_read;
pub mod phasing_eval;
pub mod real_data;
pub mod smoke;
mod smoke_realign_splice;
