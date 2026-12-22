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

/// IO-1, IO-6, IO-8: `align` refuses an index of another FASTA or GTF and a damaged index.
#[test]
fn align_refuses_an_index_that_does_not_fit() -> io::Result<()> {
    let t = Tmp::new("fit")?;
    let (fa, gtf, idx) = (
        golden("reference.fa"),
        golden("transcripts.gtf"),
        t.p("r.pidx"),
    );
    let (code, _, err) = run(&["index", "--fasta", &fa, "--gtf", &gtf, "-o", &idx])?;
    assert_eq!(code, Some(0), "{err}");
    let align = |fa: &str, gtf: &str, idx: &str| {
        let (r1, r2) = (golden("sr/R1.fq.gz"), golden("sr/R2.fq.gz"));
        let (sam, idx) = (t.p("o.sam"), idx.to_owned());
        let args = [
            "align", "--fasta", fa, "--gtf", gtf, "--index", &idx, "--pair", &r1, &r2,
        ];
        run(&[&args[..], &["-o", &sam]].concat())
    };
    let (code, _, err) = align(&fa, &gtf, &idx)?;
    assert_eq!(code, Some(0), "{err}");

    let text = fs::read_to_string(&fa)?;
    let second = text[1..].find('>').map_or(0, |i| i + 1);
    fs::write(
        t.p("swapped.fa"),
        format!("{}{}", &text[second..], &text[..second]),
    )?;
    let renamed = fs::read_to_string(&gtf)?.replacen("gene_id \"G", "gene_id \"X", 1);
    fs::write(t.p("renamed.gtf"), renamed)?;
    let mut bytes = fs::read(&idx)?;
    let mid = bytes.len() >> 1;
    bytes[mid] ^= 4;
    fs::write(t.p("damaged.pidx"), bytes)?;
    for (fa, gtf, idx, want) in [
        (&t.p("swapped.fa"), &gtf, &idx, "was not built from"),
        (
            &fa,
            &t.p("renamed.gtf"),
            &idx,
            "not built with the annotation",
        ),
        (&fa, &gtf, &t.p("damaged.pidx"), "damaged .pidx"),
    ] {
        let (code, _, err) = align(fa, gtf, idx)?;
        assert_eq!(code, Some(1), "{want}: {err}");
        assert!(err.contains(want) && err.contains("pulsar index"), "{err}");
    }
    Ok(())
}

/// IO-7: the sidecar names the build's commit, whatever repository the run was started in, and
/// never reuses a digest of a file that was replaced.
#[test]
fn the_sidecar_describes_this_build_and_these_inputs() -> io::Result<()> {
    let t = Tmp::new("prov")?;
    let sh = |cmd: &str| {
        Command::new("bash")
            .args(["-c", cmd])
            .current_dir(&t.0)
            .output()
    };
    let init = sh(
        "git init -q . && git -c user.name=t -c user.email=t@t commit -q --allow-empty -m x && git rev-parse --short=12 HEAD",
    )?;
    let foreign = String::from_utf8_lossy(&init.stdout).trim().to_owned();
    assert_eq!(foreign.len(), 12);
    let text = fs::read_to_string(golden("reference.fa"))?;
    fs::write(t.p("r.fa"), &text)?;
    fs::write(t.p("other.fa"), text.replacen('A', "C", 1))?;
    let index = || {
        Command::new(bin())
            .args(["index", "--fasta", "r.fa", "-o", "r.pidx"])
            .current_dir(&t.0)
            .output()
    };
    let sha = || -> io::Result<String> {
        let prov: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(t.p("r.pidx.prov.json"))?)?;
        assert_ne!(prov["pulsar"]["git_sha"].as_str(), Some(foreign.as_str()));
        Ok(prov["inputs"][0]["sha256"].to_string())
    };
    assert!(index()?.status.success());
    let first = sha()?;
    // The same size and an older mtime than the sidecar, as after `cp -p` or `rsync -t`.
    let swapped = sh(
        "touch -d '2001-01-01' other.fa && mv other.fa r.fa && cp r.pidx.prov.json r.fa.prov.json",
    )?;
    assert!(swapped.status.success());
    assert!(index()?.status.success());
    assert_ne!(sha()?, first);
    Ok(())
}

/// IO-14: `SEQ` of a zero-length read is `*`, never an empty column.
#[test]
fn zero_length_long_reads_have_a_star_sequence() -> io::Result<()> {
    let t = Tmp::new("empty_read")?;
    fs::write(t.p("l.fq"), "@empty\n\n+\n\n")?;
    let fa = golden("reference.fa");
    let (code, _, err) = run(&[
        "align",
        "--fasta",
        &fa,
        "--long",
        &t.p("l.fq"),
        "-o",
        &t.p("o.sam"),
    ])?;
    assert_eq!(code, Some(0), "{err}");
    let sam = fs::read_to_string(t.p("o.sam"))?;
    let rec = sam
        .lines()
        .find(|l| l.starts_with("empty"))
        .unwrap_or_default();
    let cols: Vec<&str> = rec.split('\t').collect();
    assert_eq!(cols.get(9..11), Some(&["*", "*"][..]), "{rec}");
    Ok(())
}
