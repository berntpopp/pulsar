//! Visible skips for tests that need downloaded data (`scripts/fetch_data.py`), shared by the test
//! crates of `pulsar-io`, `pulsar-eval` and `pulsar-cli` through `#[path]`.

use std::io::Write as _;
use std::path::{Path, PathBuf};

/// True when `root/rel` exists for every `rel`; otherwise reports that `test` is skipped.
///
/// The report goes to the real stderr (libtest captures only `eprintln!`) and, because `nextest`
/// captures that too, to the file `PULSAR_SKIP_LOG` names (`scripts/check.sh test` prints it).
///
/// # Panics
/// With `PULSAR_REQUIRE_DATA=1`, missing data is a failure.
pub(crate) fn data_or_skip(test: &str, root: &Path, rels: &[&str]) -> bool {
    let Some(missing) = rels.iter().map(|r| root.join(r)).find(|p| !p.exists()) else {
        return true;
    };
    let line = format!("SKIPPED {test}: no {}\n", missing.display());
    assert!(
        std::env::var_os("PULSAR_REQUIRE_DATA").is_none_or(|v| v != "1"),
        "{line}"
    );
    let _ = std::io::stderr().write_all(line.as_bytes());
    if let Some(log) = std::env::var_os("PULSAR_SKIP_LOG").map(PathBuf::from) {
        let file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(log);
        let _ = file.and_then(|mut f| f.write_all(line.as_bytes()));
    }
    false
}
