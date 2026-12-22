//! Checks shared by the cohort commands (`splice-screen`, `outrider`).

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use pulsar_core::cohort_guard::StandingApart;
use pulsar_io::error::IoError;
use pulsar_io::partial_file::{PartialFile, is_device_path};

use crate::CliError;

/// Smallest cohort (reported + panel) that gets any output; below it no null is calibrated and a
/// lost gene or junction cannot reach significance.
pub(crate) const MIN_COHORT: usize = 25;

/// A filesystem error naming `path`.
pub(crate) fn file_err(path: &Path, source: io::Error) -> CliError {
    CliError::PulsarIo(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

/// Warnings on the samples that stand apart: one per group, or a single one on the design if they are
/// too many of the `total` samples to be exceptions.
pub(crate) fn stands_apart_messages<'a>(
    apart: &StandingApart,
    total: usize,
    name: impl Fn(usize) -> &'a str,
) -> Vec<String> {
    if apart.unmarked > 0 {
        return vec![format!(
            "{} of {total} samples share their profile with at most two others. That describes the \
             design, not failed samples, so none is marked: several libraries per person, several \
             tissues or batches? The background should be one comparable library per person; an \
             event that all libraries of a person share can be missed",
            apart.unmarked
        )];
    }
    (apart.groups.iter())
        .map(|g| stands_apart_message(&g.iter().map(|&s| name(s)).collect::<Vec<_>>()))
        .collect()
}

/// Warning for samples (`names`, one to three) whose profile no other sample of the cohort shares.
fn stands_apart_message(names: &[&str]) -> String {
    let (who, model) = if let [one] = names {
        (format!("sample '{one}' stands apart from the cohort"), "it")
    } else {
        let all = names.join("', '");
        let who = format!("samples '{all}' share a profile found in no other sample");
        (who, "them")
    };
    format!(
        "{who}: failed or swapped libraries, another tissue or batch, or far fewer reads than the \
         others? The model can adapt to {model}, so few calls there are not evidence of a normal sample"
    )
}

/// Create the parent directory of `out` and check that `out` can be written, before a cohort is
/// loaded and fitted for minutes.
pub(crate) fn check_output(out: &Path) -> Result<(), CliError> {
    if let Some(parent) = out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| file_err(parent, e))?;
    }
    if out.is_dir() {
        let is_dir = io::Error::new(io::ErrorKind::IsADirectory, "is a directory");
        return Err(file_err(out, is_dir));
    }
    // Removed again when dropped.
    if let Some(probe) = PartialFile::for_output(out).map_err(|e| file_err(out, e))? {
        fs::File::create(probe.path()).map_err(|e| file_err(out, e))?;
    }
    Ok(())
}

/// The path of the extra table `<out><ext>`; `None`, with a note, for a device or stream, which has no
/// name to extend.
#[expect(clippy::print_stderr, reason = "user-facing note")]
pub(crate) fn extra_table(out: &Path, ext: &str) -> Option<PathBuf> {
    if is_device_path(out) {
        eprintln!(
            "[pulsar::warning] the extra table <out>{ext} is not written for -o {}; give -o a file name to get it",
            out.display()
        );
        return None;
    }
    let mut name = out.as_os_str().to_owned();
    name.push(ext);
    Some(PathBuf::from(name))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extra_tables_extend_file_names_only() {
        let extra = |out: &str| extra_table(Path::new(out), ".aberrant.tsv");
        assert_eq!(extra("a/o.tsv"), Some("a/o.tsv.aberrant.tsv".into()));
        assert!(extra("/dev/shm/o.tsv").is_some());
        assert_eq!((extra("/dev/stdout"), extra("/dev/fd/3")), (None, None));
    }

    #[test]
    fn output_check_creates_parents_and_names_the_failing_path() {
        let dir = std::env::temp_dir().join(format!("pulsar_check_out_{}", std::process::id()));
        let out = dir.join("a/b/o.tsv");
        assert!(check_output(&out).is_ok());
        assert!(out.parent().is_some_and(Path::is_dir));
        assert!(!out.exists() && !dir.join("a/b/o.tsv.partial").exists());
        // A file where a directory is needed, and a directory where a file is needed.
        assert!(fs::write(dir.join("file"), b"x").is_ok());
        for bad in [dir.join("file/o.tsv"), dir.join("a")] {
            let msg = check_output(&bad)
                .err()
                .map(|e| e.to_string())
                .unwrap_or_default();
            assert!(msg.contains(&dir.display().to_string()), "{bad:?}: {msg}");
        }
        let _ = fs::remove_dir_all(&dir);
    }
}
