//! Write an output to `<out>.partial` and publish it under `<out>` only when it is complete, so a
//! failed or killed run never leaves a complete-looking file behind.

use std::path::{Path, PathBuf};

use crate::bam_sort::with_path;

/// `<out>.partial`; removed on drop unless `commit` renamed it to `target`.
#[derive(Debug)]
pub struct PartialFile {
    partial: PathBuf,
    target: PathBuf,
}

impl PartialFile {
    /// `None` for a special output (`/dev/stdout`, a pipe, ...), which is written in place.
    #[must_use]
    pub fn for_output(out: &Path) -> Option<Self> {
        let mut name = out.as_os_str().to_owned();
        name.push(".partial");
        (!is_special_file(out)).then(|| Self {
            partial: PathBuf::from(name),
            target: out.to_path_buf(),
        })
    }

    /// The path to write to.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.partial
    }

    /// Rename the finished (flushed and closed) file to its target.
    pub fn commit(self) -> std::io::Result<()> {
        std::fs::rename(&self.partial, &self.target).map_err(|e| with_path(&self.partial, &e))
    }
}

impl Drop for PartialFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.partial); // best effort; NotFound after the rename
    }
}

/// `/dev/*`, `/proc/*` or an existing path that is not itself a regular file (a symlink such as
/// `/dev/stdout` redirected to a file, a FIFO, a device): written in place through the path,
/// never renamed over it.
pub(crate) fn is_special_file(out: &Path) -> bool {
    (out.starts_with("/dev") && !out.starts_with("/dev/shm")) // /dev/shm is a normal tmpfs
        || out.starts_with("/proc")
        || std::fs::symlink_metadata(out).is_ok_and(|m| !m.is_file())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn commit_publishes_and_drop_removes() -> std::io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-partial-{}.sam", std::process::id()));
        let p = PartialFile::for_output(&out).ok_or_else(|| std::io::Error::other("special"))?;
        std::fs::write(p.path(), b"x")?;
        let partial = p.path().to_path_buf();
        drop(p);
        assert!(
            !partial.exists() && !out.exists(),
            "an uncommitted output is removed"
        );
        let p = PartialFile::for_output(&out).ok_or_else(|| std::io::Error::other("special"))?;
        std::fs::write(p.path(), b"x")?;
        p.commit()?;
        assert!(
            out.exists() && !partial.exists(),
            "commit renames to the target"
        );
        std::fs::remove_file(&out)?;
        assert!(PartialFile::for_output(Path::new("/dev/stdout")).is_none());
        Ok(())
    }
}
