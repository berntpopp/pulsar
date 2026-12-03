//! Write an output to `<out>.partial` and publish it under `<out>` only when it is complete, so a
//! failed or killed run never leaves a complete-looking file behind.

use std::path::{Path, PathBuf};

use crate::bam_sort::with_path;
use crate::retry_io::write_file;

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

/// Write `contents` to `out` through `<out>.partial` (in place for a special output), retrying
/// transient `WouldBlock` (`EAGAIN`) errors on network filesystems.
pub fn write_output(out: &Path, contents: impl AsRef<[u8]>) -> std::io::Result<()> {
    let Some(p) = PartialFile::for_output(out) else {
        return write_file(out, contents);
    };
    write_file(p.path(), contents)?;
    p.commit()
}

/// `/dev/*`, `/proc/*` or an existing path that is not itself a regular file (a symlink such as
/// `/dev/stdout` redirected to a file, a FIFO, a device): written in place through the path,
/// never renamed over it.
#[must_use]
pub fn is_special_file(out: &Path) -> bool {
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
        write_output(&out, b"y")?;
        assert!(std::fs::read(&out)? == b"y" && !partial.exists());
        std::fs::remove_file(&out)?;
        assert!(PartialFile::for_output(Path::new("/dev/stdout")).is_none());
        Ok(())
    }
}
