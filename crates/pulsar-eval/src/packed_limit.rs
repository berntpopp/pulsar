//! The `<= 192 bp` limit of the outputs built from packed reads: PCRM, the short-read VCF, and the
//! gene table when `--ase-from-calls` needs that VCF's genotypes.
//!
//! Reads that are too long are looked for before the run. One that turns up later costs only these
//! outputs: they are dropped, the others are completed, and the run ends with an error.

use std::path::{Path, PathBuf};

use pulsar_core::seq::MAX_PACKED_READ_LEN;
use pulsar_io::error::IoError;
use pulsar_io::fastq::read_long_fastq;

use crate::FastqPair;
use crate::custom_bench::{CustomGenomeBenchSpec, fastq_inputs};
use crate::real_data::EvalError;

/// Records of each FASTQ checked before the run.
const PEEK: usize = 1_000;

/// The outputs of a run that cannot be written because of a read `> 192 bp`; never empty.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RefusedOutputs {
    outputs: Vec<(&'static str, PathBuf)>,
    hint: &'static str,
}

impl RefusedOutputs {
    /// What a too long read would cost this run; `ase_calls`: ASE sites come from the run's own calls.
    pub(crate) fn of(spec: &CustomGenomeBenchSpec, ase_calls: bool) -> Option<Self> {
        let ase = spec.out_counts.as_ref().filter(|_| ase_calls);
        let outputs: Vec<_> = [
            ("--out-vcf", spec.out_vcf.as_ref()),
            ("--out-cram", spec.out_cram.as_ref()),
            ("--ase-from-calls", ase),
        ]
        .into_iter()
        .filter_map(|(flag, p)| Some((flag, p?.clone())))
        .collect();
        (!outputs.is_empty()).then_some(Self {
            hint: if ase.is_some() {
                "; --ase-from-calls can be replaced by --vcf with pre-called SNPs"
            } else {
                ""
            },
            outputs,
        })
    }

    #[must_use]
    pub fn contains(&self, path: &Path) -> bool {
        self.outputs.iter().any(|o| o.1 == path)
    }

    /// The error of a run that `completed` its other outputs, or that was not started because of
    /// the reads in `fastq`.
    fn error(&self, fastq: Option<&Path>) -> EvalError {
        let flags: Vec<&str> = self.outputs.iter().map(|o| o.0).collect();
        let what = if fastq.is_some() {
            "nothing was written"
        } else {
            "this file was not written, the other outputs are complete"
        };
        EvalError::Io(IoError::Parse {
            path: fastq.map_or_else(|| self.outputs[0].1.clone(), Path::to_path_buf),
            detail: format!(
                "a read is longer than {MAX_PACKED_READ_LEN} bp, but {} supports reads <= {MAX_PACKED_READ_LEN} bp only \
                 (packed short-read limit); {what}; drop {} \
                 (--out-sam/--out-bam/--out-counts/--out-fraser/--out-bedgraph/--out-qc support longer reads) \
                 or trim the reads{}",
                flags.join(", "),
                flags.join(", "),
                self.hint
            ),
        })
    }

    /// The error that ends a run which has written its other outputs.
    #[must_use]
    pub fn after_run(&self) -> EvalError {
        self.error(None)
    }
}

pub(crate) fn has_long_read(chunk: &[FastqPair]) -> bool {
    chunk.iter().any(|p| p.long_seqs.is_some())
}

/// Look at the first reads of every FASTQ that is a regular file (a pipe can be read only once).
/// Unreadable files are left for the run to report.
///
/// # Errors
/// If a read is too long for an output of `spec`.
pub(crate) fn check_first_reads(spec: &CustomGenomeBenchSpec) -> Result<(), EvalError> {
    let ase_calls = spec.align_cfg.ase_from_calls && spec.vcf.is_none();
    let Some(refused) = RefusedOutputs::of(spec, ase_calls) else {
        return Ok(());
    };
    for p in fastq_inputs(spec).filter(|p| p.is_file()) {
        let first = read_long_fastq(p, Some(PEEK)).unwrap_or_default();
        if first.iter().any(|r| r.seq.len() > MAX_PACKED_READ_LEN) {
            return Err(refused.error(Some(p)));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_outputs_that_need_packed_reads_are_refused() {
        let mut spec = CustomGenomeBenchSpec {
            out_counts: Some(PathBuf::from("counts.tsv")),
            out_sam: Some(PathBuf::from("o.sam")),
            ..CustomGenomeBenchSpec::default()
        };
        assert_eq!(RefusedOutputs::of(&spec, false), None);
        let ase = RefusedOutputs::of(&spec, true).map(|r| r.after_run().to_string());
        assert!(ase.is_some_and(|e| e.contains("counts.tsv") && e.contains("--ase-from-calls")));
        spec.out_cram = Some(PathBuf::from("o.pcrm"));
        let r = RefusedOutputs::of(&spec, false);
        assert!(r.is_some_and(|r| {
            r.contains(Path::new("o.pcrm")) && !r.contains(Path::new("counts.tsv"))
        }));
    }
}
