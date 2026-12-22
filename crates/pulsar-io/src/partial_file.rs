//! Write an output to `<out>.partial` and publish it under `<out>` only when it is complete, so a
//! failed or killed run never leaves a complete-looking file behind.

use std::fs::{File, TryLockError};
use std::io::{self, BufWriter, Write};
use std::os::unix::fs::MetadataExt as _;
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;

use crate::retry_io::{RetryIo, write_file};
use crate::sha_writer::Sha256Writer;

/// `<out>.partial`; removed on drop unless `commit` renamed it to `target`.
///
/// It is locked (`flock`) while it is owned, so two runs with the same output cannot write into
/// one file; the partial of a killed run is unlocked and is simply taken over by the next run.
#[derive(Debug)]
pub struct PartialFile {
    partial: PathBuf,
    target: PathBuf,
    /// Holds the lock until the file is renamed or removed.
    _lock: File,
}

impl PartialFile {
    /// Create (or take over) and lock `<out>.partial`, empty. `None` for a special output
    /// (`/dev/stdout`, a pipe, ...), which is written in place.
    ///
    /// # Errors
    /// If the file cannot be created or another run is writing it.
    pub fn for_output(out: &Path) -> io::Result<Option<Self>> {
        let Some(target) = publish_target(out) else {
            return Ok(None);
        };
        let mut name = target.as_os_str().to_owned();
        name.push(".partial");
        let partial = PathBuf::from(name);
        let lock = lock_empty(&partial).map_err(|e| with_path(&partial, &e))?;
        Ok(Some(Self {
            partial,
            target,
            _lock: lock,
        }))
    }

    /// The path to write to.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.partial
    }

    /// Rename the finished (flushed and closed) file to its target.
    pub fn commit(self) -> io::Result<()> {
        std::fs::rename(&self.partial, &self.target).map_err(|e| with_path(&self.partial, &e))
    }
}

impl Drop for PartialFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.partial); // best effort; NotFound after the rename
    }
}

/// Open and lock `path`, then empty it. Filesystems without `flock` go unlocked.
fn lock_empty(path: &Path) -> io::Result<File> {
    // Its previous owner can rename or remove the file between our open and our lock: retry then.
    for _ in 0..16 {
        let f = File::options()
            .write(true)
            .create(true)
            .truncate(false)
            .open(path)?;
        if matches!(f.try_lock(), Err(TryLockError::WouldBlock)) {
            break;
        }
        let ours = f.metadata()?;
        if std::fs::metadata(path).is_ok_and(|m| (m.dev(), m.ino()) == (ours.dev(), ours.ino())) {
            f.set_len(0)?;
            return Ok(f);
        }
    }
    Err(io::Error::new(
        io::ErrorKind::ResourceBusy,
        "locked: another run is writing this output",
    ))
}

/// A buffered output file that appears under its name only when [`OutputFile::finish`] succeeds;
/// a special output (`/dev/stdout`, a pipe, ...) is written in place.
#[derive(Debug)]
pub struct OutputFile {
    w: Out,
    partial: Option<PartialFile>, // dropped after `w`, which flushes into it
}

#[derive(Debug)]
enum Out {
    Plain(BufWriter<RetryIo<File>>),
    Hashed(Sha256Writer<BufWriter<RetryIo<File>>>),
}

impl OutputFile {
    /// Create `<out>.partial` (or open a special `out`). With `hash`, a regular file's SHA-256 is
    /// computed as it is written, so its provenance needs no second read.
    ///
    /// # Errors
    /// If the file cannot be created or another run is writing it.
    pub fn create(out: &Path, hash: bool) -> io::Result<Self> {
        let partial = PartialFile::for_output(out)?;
        let f = File::create(partial.as_ref().map_or(out, PartialFile::path))?;
        let w = BufWriter::with_capacity(4 << 20, RetryIo::new(f));
        let w = if hash && partial.is_some() {
            Out::Hashed(Sha256Writer::new(w)?)
        } else {
            Out::Plain(w)
        };
        Ok(Self { w, partial })
    }

    /// Flush, close and publish the file; returns its SHA-256 (hex) and size if it was hashed.
    ///
    /// # Errors
    /// If the last bytes cannot be written or the file cannot be renamed.
    pub fn finish(self) -> io::Result<Option<(String, u64)>> {
        let digest = match self.w {
            Out::Plain(mut w) => w.flush().map(|()| None)?, // `w` closes here
            Out::Hashed(w) => {
                let (file, sha, bytes) = w.finish()?;
                drop(file); // closed before the rename
                Some((sha, bytes))
            }
        };
        self.partial.map_or(Ok(()), PartialFile::commit)?;
        Ok(digest)
    }
}

impl Write for OutputFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.w {
            Out::Plain(w) => w.write(buf),
            Out::Hashed(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.w {
            Out::Plain(w) => w.flush(),
            Out::Hashed(w) => w.flush(),
        }
    }
}

/// [`write_output`] for a text produced in pieces: published only by [`TextOutput::finish`], and
/// gzip-compressed for a `.gz` name.
#[derive(Debug)]
pub enum TextOutput {
    Plain(OutputFile),
    Gzip(Box<GzEncoder<OutputFile>>),
}

impl TextOutput {
    /// # Errors
    /// See [`OutputFile::create`].
    pub fn create(out: &Path) -> io::Result<Self> {
        let f = OutputFile::create(out, false)?;
        Ok(if has_gz_name(out) {
            Self::Gzip(Box::new(GzEncoder::new(f, Compression::fast())))
        } else {
            Self::Plain(f)
        })
    }

    /// Complete, close and publish the file.
    ///
    /// # Errors
    /// See [`OutputFile::finish`].
    pub fn finish(self) -> io::Result<()> {
        let f = match self {
            Self::Plain(f) => f,
            Self::Gzip(enc) => enc.finish()?,
        };
        f.finish().map(drop)
    }
}

impl Write for TextOutput {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
        }
    }
}

fn has_gz_name(out: &Path) -> bool {
    out.extension().is_some_and(|e| e == "gz")
}

/// Write `contents` to `out` through `<out>.partial` (in place for a special output), retrying
/// transient `WouldBlock` (`EAGAIN`) errors on network filesystems. A `.gz` name gets gzip.
pub fn write_output(out: &Path, contents: impl AsRef<[u8]>) -> io::Result<()> {
    let gz;
    let mut contents = contents.as_ref();
    if has_gz_name(out) {
        let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(contents)?;
        gz = enc.finish()?;
        contents = &gz;
    }
    let Some(p) = PartialFile::for_output(out)? else {
        return write_file(out, contents);
    };
    write_file(p.path(), contents)?;
    p.commit()
}

/// A new read-write scratch file at `path`, already unlinked: the open handle keeps the data and
/// the kernel frees it however the process ends (error, `SIGKILL`, ...).
pub fn create_unlinked(path: &Path) -> io::Result<File> {
    let open = || {
        let f = File::options()
            .read(true)
            .write(true)
            .create_new(true)
            .open(path)?;
        std::fs::remove_file(path)?;
        Ok(f)
    };
    open().map_err(|e| with_path(path, &e))
}

/// `e` with `path` in its message.
pub(crate) fn with_path(path: &Path, e: &io::Error) -> io::Error {
    io::Error::new(e.kind(), format!("{}: {e}", path.display()))
}

/// The file to publish `out` as: `out` itself, or what it links to for a symlink to a regular
/// file (so the link survives and the old target is kept until the new one is complete).
/// `None` for a special output.
pub(crate) fn publish_target(out: &Path) -> Option<PathBuf> {
    if !is_special_file(out) {
        return Some(out.to_path_buf());
    }
    let is_link = std::fs::symlink_metadata(out).is_ok_and(|m| m.is_symlink());
    if !is_link || is_device_path(out) {
        return None;
    }
    std::fs::canonicalize(out)
        .ok()
        .filter(|p| !is_special_file(p))
}

pub(crate) fn is_device_path(p: &Path) -> bool {
    (p.starts_with("/dev") && !p.starts_with("/dev/shm")) // /dev/shm is a normal tmpfs
        || p.starts_with("/proc")
}

/// `/dev/*`, `/proc/*` or an existing path that is not itself a regular file (a symlink such as
/// `/dev/stdout` redirected to a file, a FIFO, a device): never renamed over.
#[must_use]
pub fn is_special_file(out: &Path) -> bool {
    is_device_path(out) || std::fs::symlink_metadata(out).is_ok_and(|m| !m.is_file())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read as _;

    fn open(out: &Path) -> io::Result<PartialFile> {
        PartialFile::for_output(out)?.ok_or_else(|| io::Error::other("special"))
    }

    #[test]
    fn commit_publishes_and_drop_removes() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-partial-{}.sam", std::process::id()));
        let p = open(&out)?;
        std::fs::write(p.path(), b"x")?;
        let partial = p.path().to_path_buf();
        drop(p);
        assert!(
            !partial.exists() && !out.exists(),
            "an uncommitted output is removed"
        );
        let p = open(&out)?;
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
        assert!(PartialFile::for_output(Path::new("/dev/stdout"))?.is_none());
        Ok(())
    }

    /// IO-14: two runs with one `-o` used to share `<out>.partial` and publish a mixed file.
    #[test]
    fn a_second_writer_is_refused_and_a_killed_runs_partial_is_taken_over() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-lock-{}.sam", std::process::id()));
        let mut first = OutputFile::create(&out, true)?;
        let second = OutputFile::create(&out, true).map(drop);
        let msg = second.err().map(|e| e.to_string()).unwrap_or_default();
        assert!(msg.contains("another run is writing"), "{msg}");
        first.write_all(b"first")?;
        let sha = pulsar_core::config::sha256_hex(b"first");
        assert_eq!(first.finish()?, Some((sha, 5)));
        assert_eq!(std::fs::read(&out)?, b"first");
        let partial = PathBuf::from(format!("{}.partial", out.display()));
        std::fs::write(&partial, b"left by a killed run")?;
        let mut next = OutputFile::create(&out, false)?;
        next.write_all(b"next")?;
        assert_eq!(std::fs::read(&out)?, b"first", "old output kept until done");
        assert_eq!(next.finish()?, None);
        assert_eq!(std::fs::read(&out)?, b"next");
        assert!(!partial.exists());
        // Through a symlink: the link stays, its target is replaced only by a finished file.
        let link = PathBuf::from(format!("{}.link", out.display()));
        std::os::unix::fs::symlink(&out, &link)?;
        let mut w = OutputFile::create(&link, false)?;
        w.write_all(b"half")?;
        w.flush()?;
        drop(w);
        assert_eq!(
            std::fs::read(&out)?,
            b"next",
            "a failed run changes nothing"
        );
        write_output(&link, b"via link")?;
        assert!(std::fs::symlink_metadata(&link)?.is_symlink());
        assert_eq!(std::fs::read(&out)?, b"via link");
        std::fs::remove_file(&link)?;
        std::fs::remove_file(&out)
    }

    #[test]
    fn gz_outputs_are_gzip_and_scratch_files_leave_no_name() -> io::Result<()> {
        let pid = std::process::id();
        let out = std::env::temp_dir().join(format!("pulsar-gz-{pid}.tsv.gz"));
        write_output(&out, "a\tb\n")?;
        let mut text = String::new();
        flate2::read::GzDecoder::new(File::open(&out)?).read_to_string(&mut text)?;
        std::fs::remove_file(&out)?;
        assert_eq!(text, "a\tb\n");
        let p = std::env::temp_dir().join(format!("pulsar-scratch-{pid}"));
        let mut f = create_unlinked(&p)?;
        f.write_all(b"z")?;
        assert!(!p.exists());
        Ok(())
    }
}
