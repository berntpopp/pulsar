//! I/O error types and transparent gzip/BGZF buffered reader opening.

use std::fs::File;
use std::io::{self, BufRead, BufReader, ErrorKind, Read};
use std::path::{Path, PathBuf};

use flate2::bufread::MultiGzDecoder;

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
/// Returns [`IoError::File`] if the path cannot be opened or read.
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
    let buf = BufReader::with_capacity(
        128 * 1024,
        io::Cursor::new(magic).take(n as u64).chain(file),
    );
    if n == 2 && magic == [0x1F, 0x8B] {
        Ok(Box::new(BufReader::with_capacity(
            128 * 1024,
            MultiGzDecoder::new(buf),
        )))
    } else {
        Ok(Box::new(buf))
    }
}
