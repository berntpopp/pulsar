//! I/O error types and transparent gzip/BGZF buffered reader opening.

use std::fs::File;
use std::io::{self, BufRead, BufReader, ErrorKind, Read};
use std::path::{Path, PathBuf};

use flate2::bufread::GzDecoder;

use crate::retry_io::RetryIo;

/// Unified error type for `pulsar-io` parsers and memory loaders.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    /// Underlying filesystem or stream error with path context.
    #[error("I/O error on {}: {source}", path.display())]
    File {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    /// Malformed genomic record (FASTA, FASTQ, GTF, VCF, or BAM).
    #[error("parse error in {}: {detail}", path.display())]
    Parse { path: PathBuf, detail: String },
}

/// Open a plain or gzip/BGZF-compressed file transparently by peeking magic bytes `0x1f 0x8b`.
///
/// Reads up to 2 header bytes without seeking so non-seekable FIFOs and pipes work seamlessly.
///
/// # Errors
/// Returns [`IoError::File`] if the path cannot be opened or read, or if a `.gz` file is empty
/// (a failed transfer, not an empty input: gzip of nothing has a header).
pub fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead>, IoError> {
    let mut file = RetryIo::new(File::open(path).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })?);
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < 2 {
        match file.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(source) => {
                return Err(IoError::File {
                    path: path.to_path_buf(),
                    source,
                });
            }
        }
    }
    if n < 2
        && path
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
    {
        return Err(IoError::File {
            path: path.to_path_buf(),
            source: io::Error::new(ErrorKind::UnexpectedEof, "empty or truncated .gz file"),
        });
    }
    let buf = BufReader::with_capacity(
        128 * 1024,
        io::Cursor::new(magic).take(n as u64).chain(file),
    );
    if n == 2 && magic == [0x1F, 0x8B] {
        let members = GzMembers(GzDecoder::new(Box::new(buf)));
        Ok(Box::new(BufReader::with_capacity(128 * 1024, members)))
    } else {
        Ok(Box::new(buf))
    }
}

/// All members of a gzip stream; unlike `MultiGzDecoder` it accepts zero padding after the last
/// one (tape and block-device copies), as `gzip` does.
struct GzMembers(GzDecoder<Box<dyn BufRead>>);

impl Read for GzMembers {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while !buf.is_empty() {
            let n = self.0.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
            let rest = self.0.get_mut();
            let mut padded = false;
            loop {
                let next = rest.fill_buf()?;
                if next.is_empty() {
                    return Ok(0);
                }
                let zeros = next.iter().take_while(|&&b| b == 0).count();
                if zeros == 0 {
                    break;
                }
                rest.consume(zeros);
                padded = true;
            }
            if padded {
                return Err(io::Error::new(
                    ErrorKind::InvalidData,
                    "garbage after the zero padding of a gzip file",
                ));
            }
            // Start the next member in the same decoder: BGZF has one per 64 KiB.
            let rest = std::mem::replace(rest, Box::new(io::empty()));
            drop(self.0.reset(rest));
        }
        Ok(0)
    }
}
