//! `pulsar-eval`: Reproducible hardware smoke tests (`H1`..`H4`) and real-data
//! human RNA-seq + VCF + `FRASER 2.0` validation harness (`H5`).

pub mod long_read;
pub mod phasing_eval;
pub mod real_data;
pub mod smoke;
mod smoke_realign_splice;
