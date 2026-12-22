//! Input and output safety of the `pulsar` binary: what a failed or mistaken run may leave behind.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::Command;

/// A scratch directory, removed on drop.
struct Tmp(PathBuf);

impl Tmp {
    fn new(tag: &str) -> io::Result<Self> {
        let dir = std::env::temp_dir().join(format!("pulsar_io_{tag}_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir)?;
        Ok(Self(dir))
    }

    fn p(&self, name: &str) -> String {
        self.0.join(name).display().to_string()
    }

    fn names(&self) -> io::Result<Vec<String>> {
        let mut v = fs::read_dir(&self.0)?
            .map(|e| Ok(e?.file_name().to_string_lossy().into_owned()))
            .collect::<io::Result<Vec<_>>>()?;
        v.sort();
        Ok(v)
    }
}

impl Drop for Tmp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The binary under test; `PULSAR_BIN` selects another build (e.g. to compare two versions).
fn bin() -> String {
    std::env::var("PULSAR_BIN").unwrap_or_else(|_| env!("CARGO_BIN_EXE_pulsar").to_owned())
}

fn golden(name: &str) -> String {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/golden");
    root.join(name).display().to_string()
}

/// `(exit code, stdout, stderr)` of `pulsar <args>`.
fn run<S: AsRef<str>>(args: &[S]) -> io::Result<(Option<i32>, String, String)> {
    let out = Command::new(bin())
        .args(args.iter().map(AsRef::as_ref))
        .output()?;
    let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    Ok((out.status.code(), text(&out.stdout), text(&out.stderr)))
}

/// IO-4: a run that fails after its outputs were opened leaves nothing under their final names.
#[test]
fn a_failed_run_leaves_no_output_and_keeps_the_old_one() -> io::Result<()> {
    let t = Tmp::new("atomic")?;
    let fa = golden("reference.fa");
    let read = |i: usize| format!("@r{i}\n{}\n+\n{}\n", "ACGT".repeat(20), "I".repeat(80));
    let fq = |n: usize| (0..n).map(read).collect::<String>();
    fs::write(t.p("r1.fq"), fq(50))?;
    fs::write(t.p("r2.fq"), fq(49))?; // detected only at the end of the input
    fs::write(t.p("old.sam"), "previous result")?;
    let mut args = vec![
        "align".to_owned(),
        "--fasta".to_owned(),
        fa,
        "--pair".to_owned(),
        t.p("r1.fq"),
        t.p("r2.fq"),
    ];
    let before = t.names()?;
    for (flag, name) in [
        ("--out-sam", "new.sam"),
        ("--out-cram", "new.cram"),
        ("--out-bam", "new.bam"),
        ("--out-sam", "old.sam"),
    ] {
        args.truncate(6);
        args.extend([flag.to_owned(), t.p(name)]);
        let (code, _, err) = run(&args)?;
        assert_eq!(code, Some(1), "{err}");
        assert_eq!(t.names()?, before, "{name}: {err}");
    }
    assert_eq!(fs::read_to_string(t.p("old.sam"))?, "previous result");
    Ok(())
}

/// IO-4: an index rebuild that dies half way (here: a file-size limit) keeps the old index.
#[test]
fn an_interrupted_index_rebuild_keeps_the_old_index() -> io::Result<()> {
    let t = Tmp::new("rebuild")?;
    let (fa, idx) = (golden("reference.fa"), t.p("r.pidx"));
    let (code, _, err) = run(&["index", "--fasta", &fa, "-o", &idx])?;
    assert_eq!(code, Some(0), "{err}");
    let good = fs::read(&idx)?;
    let script = "ulimit -f 16; trap '' XFSZ; exec \"$0\" index --fasta \"$1\" -o \"$2\"";
    let st = Command::new("bash")
        .args(["-c", script, &bin(), &fa, &idx])
        .output()?;
    assert!(!st.status.success());
    assert!(fs::read(&idx)? == good, "the old index must survive");
    Ok(())
}
