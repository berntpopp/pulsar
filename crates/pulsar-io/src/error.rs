//! I/O error types and transparent gzip/BGZF buffered reader opening.

use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;

/// Unified error type for `pulsar-io` parsers and memory loaders.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    /// Underlying filesystem or stream error with path context.
    #[error("I/O error on {}: {source}", path.display())]
    File {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    /// Malformed genomic record (FASTA, FASTQ, GTF, VCF, or BAM).
    #[error("parse error in {}: {detail}", path.display())]
    Parse { path: PathBuf, detail: String },
}

/// Open a plain or gzip/BGZF-compressed file transparently by inspecting magic bytes `0x1f 0x8b`.
///
/// # Errors
/// Returns [`IoError::File`] if the path cannot be opened or rewound.
pub fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead>, IoError> {
    let mut file = File::open(path).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })?;
    file.seek(SeekFrom::Start(0))
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;

    if n == 2 && magic == [0x1F, 0x8B] {
        Ok(Box::new(BufReader::with_capacity(
            128 * 1024,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(128 * 1024, file)))
    }
}
