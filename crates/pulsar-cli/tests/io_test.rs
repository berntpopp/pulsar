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
        // The limit would also truncate this child's coverage profile and break `check.sh cov`.
        .env("LLVM_PROFILE_FILE", "/dev/null")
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

/// Rows of a VCF with a het SNP every 700 bp of the first contig of `fasta`.
fn snp_rows(fasta: &str) -> io::Result<Vec<String>> {
    let text = fs::read_to_string(fasta)?;
    let mut lines = text.lines();
    let name = lines.next().and_then(|l| l[1..].split_whitespace().next());
    let seq: String = lines.take_while(|l| !l.starts_with('>')).collect();
    let row = |(i, r): (usize, char)| {
        let alt = if r.eq_ignore_ascii_case(&'A') {
            'C'
        } else {
            'A'
        };
        let name = name.unwrap_or_default();
        format!("{name}\t{}\t.\t{r}\t{alt}\t.\tPASS\t.\tGT\t0|1\n", i + 1)
    };
    let at = seq.chars().enumerate().skip(350).step_by(700);
    Ok(at.filter(|x| x.1 != 'N').map(row).collect())
}

/// An index with a VCF is refused by a run without one (its ALT alleles would count as reference
/// bases); another VCF is a warning; the same SNPs in another file are neither.
#[test]
fn align_checks_the_variants_of_an_index() -> io::Result<()> {
    let t = Tmp::new("variants")?;
    let (fa, r1, r2) = (
        golden("reference.fa"),
        golden("sr/R1.fq.gz"),
        golden("sr/R2.fq.gz"),
    );
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let rows = snp_rows(&fa)?;
    let same: String = (rows.iter().rev())
        .map(|r| r.replace("0|1", "1/0"))
        .collect();
    fs::write(t.p("a.vcf"), format!("{head}{}", rows.concat()))?;
    fs::write(t.p("same.vcf"), format!("##x=y\n{head}{same}"))?;
    fs::write(t.p("other.vcf"), format!("{head}{}", rows[1..].concat()))?;
    let vcf = |name: &str| match name {
        "" => Vec::new(),
        n => vec!["--vcf".to_owned(), t.p(n)],
    };
    for (idx, v) in [("a.pidx", "a.vcf"), ("plain.pidx", "")] {
        let args = ["index", "--fasta", &fa, "-o", &t.p(idx)].map(str::to_owned);
        let (code, _, err) = run(&[&args[..], &vcf(v)].concat())?;
        assert_eq!(code, Some(0), "{err}");
    }
    let short = ["--pair", &r1, &r2];
    let long = ["--preset", "hifi", "--long", &golden("hifi/R1.fq.gz")];
    let (refused, warned) = ("give the --vcf", "built with other variants");
    for (idx, v, reads, want_code, want) in [
        ("a.pidx", "a.vcf", &short[..], 0, ""),
        ("a.pidx", "same.vcf", &short, 0, ""),
        ("a.pidx", "other.vcf", &short, 0, warned),
        ("a.pidx", "", &short, 1, refused),
        ("a.pidx", "", &long, 0, warned), // long reads never use the stored planes
        ("plain.pidx", "", &short, 0, ""),
        ("plain.pidx", "a.vcf", &short, 0, warned),
    ] {
        let args = ["align", "--fasta", &fa, "--index", &t.p(idx)].map(str::to_owned);
        let reads: Vec<String> = reads.iter().map(|&s| s.to_owned()).collect();
        let out = ["-o".to_owned(), t.p("o.sam")];
        let (code, _, err) = run(&[&args[..], &vcf(v), &reads, &out].concat())?;
        let ctx = format!("{idx} with '{v}' {reads:?}: {err}");
        assert_eq!(code, Some(want_code), "{ctx}");
        for msg in [refused, warned] {
            assert_eq!(err.contains(msg), msg == want, "{ctx}");
        }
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

/// The input files of the path and option tests, written into `t`.
fn small_inputs(t: &Tmp) -> io::Result<()> {
    let seq = "ACGTTGCAAGCCGGTTAGCTAATTCCGG".repeat(20);
    let fq = |id: usize, at: usize| {
        let (bases, qual) = (&seq[at..at + 80], "I".repeat(80));
        format!("@r{id}\n{bases}\n+\n{qual}\n")
    };
    fs::write(t.p("ref.fa"), format!(">chr1\n{seq}\n"))?;
    fs::write(t.p("r1.fq"), fq(1, 5) + &fq(2, 6))?;
    fs::write(t.p("r2.fq"), fq(1, 90) + &fq(2, 91))?;
    fs::write(
        t.p("g.gtf"),
        "chr1\tx\texon\t1\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n",
    )?;
    fs::write(
        t.p("v.vcf"),
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t20\t.\tG\tA\t.\t.\t.\n",
    )?;
    fs::write(t.p("c.toml"), "threads = 1\n")?;
    fs::write(t.p("x.sam.config.toml"), "# user comments\nthreads = 1\n")?;
    #[cfg(unix)]
    std::os::unix::fs::symlink("v.vcf", t.p("link.vcf"))?;
    fs::hard_link(t.p("r1.fq"), t.p("hard.fq"))?;
    let genes = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\nG\tG\tchr1\t+\t5\t1\t1\n";
    fs::write(t.p("s0.tsv"), genes)
}

/// `cmd` with every `@name` replaced by the path of `name` in `t`.
fn args_in(t: &Tmp, cmd: &str) -> Vec<String> {
    cmd.split_whitespace()
        .map(|w| w.replacen('@', &format!("{}/", t.0.display()), 1))
        .collect()
}

fn contents(t: &Tmp) -> io::Result<Vec<(String, Vec<u8>)>> {
    let names = t.names()?;
    names
        .into_iter()
        .map(|n| Ok((n.clone(), fs::read(t.0.join(&n))?)))
        .collect()
}

/// IO-3: a run whose output would replace an input or another output stops before it opens anything.
#[test]
fn outputs_never_replace_an_input_or_each_other() -> io::Result<()> {
    let t = Tmp::new("clash")?;
    small_inputs(&t)?;
    let before = contents(&t)?;
    let sr = "align -t 1 --fasta @ref.fa --pair @r1.fq @r2.fq";
    for (cmd, named) in [
        (
            "index -t 1 --fasta @ref.fa -o @ref.fa".to_owned(),
            "--fasta",
        ),
        (
            "index -t 1 --fasta @ref.fa --gtf @g.gtf -o @./g.gtf".to_owned(),
            "--gtf",
        ),
        (format!("{sr} --vcf @v.vcf --out-vcf @v.vcf"), "--vcf"),
        (format!("{sr} --vcf @v.vcf --out-vcf @link.vcf"), "--vcf"),
        (format!("{sr} --out-sam @r1.fq"), "--pair"),
        (format!("{sr} -o @hard.fq"), "--pair"),
        (format!("{sr} --config @c.toml -o @c.toml"), "--config"),
        (
            format!("{sr} --config @x.sam.config.toml -o @x.sam"),
            "--config",
        ),
        (
            format!("{sr} --gtf @g.gtf --out-counts @x.tsv --out-fraser @x.tsv"),
            "--out-counts",
        ),
        (
            format!("{sr} -o @x.sam --out-qc @x.sam.prov.json"),
            "--out-qc",
        ),
        (format!("{sr} -o @none/../ref.fa"), "--fasta"),
        (
            "bench -t 1 --fasta @ref.fa --single @r1.fq --json @r1.fq".to_owned(),
            "--single",
        ),
        (
            "bench -t 1 --fasta @ref.fa --save-index @ref.fa".to_owned(),
            "--fasta",
        ),
        (
            "align --fasta @ref.fa --long @r1.fq --out-asj @r1.fq".to_owned(),
            "--long",
        ),
        ("outrider -o @s0.tsv s0=@s0.tsv".to_owned(), "input s0"),
        ("splice-screen -o @s0.tsv s0=@s0.tsv".to_owned(), "input s0"),
    ] {
        let (code, _, err) = run(&args_in(&t, &cmd))?;
        assert_eq!(code, Some(1), "{cmd}: {err}");
        assert!(err.contains(named), "{cmd}: {err}");
        assert!(contents(&t)? == before, "{cmd} changed a file");
    }
    Ok(())
}

/// A read file given twice used to double the counts, or to pair every read with itself.
#[test]
fn a_read_file_given_twice_is_refused() -> io::Result<()> {
    let t = Tmp::new("twice")?;
    small_inputs(&t)?;
    std::os::unix::fs::symlink("r1.fq", t.p("soft.fq"))?;
    let before = contents(&t)?;
    for reads in [
        "align --pair @r1.fq @r1.fq",
        "align --pair @r1.fq @soft.fq",
        "align --pair @r1.fq @hard.fq",
        "align --pair @r1.fq @r2.fq --fq1 @r1.fq --fq2 @r2.fq",
        "align --single @r1.fq --single @./r1.fq",
        "align --pair @r1.fq @r2.fq --single @r2.fq",
        "align --long @r1.fq --long @r1.fq",
        "bench --single @r1.fq --single @r1.fq",
    ] {
        let (code, _, err) = run(&args_in(
            &t,
            &format!("{reads} --fasta @ref.fa --out-sam @o.sam"),
        ))?;
        assert_eq!(code, Some(1), "{reads}: {err}");
        assert!(err.contains("is given twice"), "{reads}: {err}");
        assert!(contents(&t)? == before, "{reads} changed a file");
    }
    let (code, _, err) = run(&args_in(
        &t,
        "align --fasta @ref.fa --single @r1.fq --single @r2.fq -o @o.sam",
    ))?;
    assert_eq!(code, Some(0), "{err}");
    Ok(())
}

/// IO-3: the check leaves devices and reruns over old outputs alone (but never overwrites `--config`).
#[test]
fn devices_and_reruns_are_not_a_clash() -> io::Result<()> {
    let t = Tmp::new("noclash")?;
    small_inputs(&t)?;
    let sr = "align -t 1 --fasta @ref.fa --pair @r1.fq @r2.fq";
    for cmd in [
        format!("{sr} -o /dev/null --out-bam /dev/null --out-qc /dev/null"),
        format!("{sr} -o @new/dir/x.SAM"),
        format!("{sr} -o @new/dir/x.SAM --config @c.toml"),
        format!("{sr} -o @x.BAM"),
    ] {
        let (code, _, err) = run(&args_in(&t, &cmd))?;
        assert_eq!(code, Some(0), "{cmd}: {err}");
    }
    let bam = fs::read(t.p("x.BAM"))?;
    assert_eq!(bam.get(..2), Some(&[0x1f, 0x8b][..]), "-o x.BAM is BAM");
    let (code, out, _) = run(&args_in(&t, sr))?;
    assert!(code == Some(0) && out.starts_with("@HD\t"), "SAM to stdout");
    Ok(())
}

/// `#416`: SIGINT/SIGTERM removes live `<out>.partial` files instead of stranding them on disk.
#[cfg(unix)]
#[test]
fn sigint_and_sigterm_clean_up_partial_outputs() -> io::Result<()> {
    use std::os::unix::process::ExitStatusExt as _;
    use std::time::{Duration, Instant};

    let t = Tmp::new("sigclean")?;
    small_inputs(&t)?;
    let fifo = t.p("in.fq");
    let mk = Command::new("mkfifo").arg(&fifo).status()?;
    assert!(mk.success(), "mkfifo failed");
    for (sig_flag, sig_num, name) in [("-INT", 2, "int.sam"), ("-TERM", 15, "term.sam")] {
        let out = t.0.join(name);
        let partial = t.0.join(format!("{name}.partial"));
        let mut child = Command::new(bin())
            .args([
                "align",
                "-t",
                "1",
                "--fasta",
                &t.p("ref.fa"),
                "--single",
                &fifo,
                "-o",
                &out.display().to_string(),
            ])
            .env("LLVM_PROFILE_FILE", "/dev/null")
            .spawn()?;
        let deadline = Instant::now() + Duration::from_secs(10);
        while !partial.exists() && Instant::now() < deadline {
            std::thread::sleep(Duration::from_millis(10));
        }
        assert!(partial.exists(), "{sig_flag}: expected partial to exist");
        let kill = Command::new("kill")
            .args([sig_flag, &child.id().to_string()])
            .status()?;
        assert!(kill.success(), "kill {sig_flag} failed");
        let status = child.wait()?;
        assert_eq!(status.signal(), Some(sig_num), "{sig_flag}: {status:?}");
        assert!(
            !partial.exists() && !out.exists(),
            "{sig_flag}: partial or final output left behind"
        );
    }
    Ok(())
}

/// IO-13: options that would be ignored, or that contradict each other, are errors.
#[test]
fn ignored_options_are_errors() -> io::Result<()> {
    let t = Tmp::new("ignored")?;
    small_inputs(&t)?;
    let before = t.names()?;
    let sr = "align -t 1 --fasta @ref.fa --pair @r1.fq @r2.fq";
    let long = "align -t 1 --fasta @ref.fa --long @r1.fq -o @l.sam";
    let bench_long = "bench -t 1 --fasta @ref.fa --long @r1.fq";
    let (fa, counts) = ("--fasta @ref.fa", "--gtf @g.gtf --out-counts @c.tsv");
    for (cmd, wanted) in [
        (
            format!("{sr} --vcf-sample S1"),
            "--vcf-sample requires --vcf",
        ),
        (
            format!("index {fa} --vcf-sample S1 -o @i.pidx"),
            "--vcf-sample requires --vcf",
        ),
        (format!("{long} --two-pass"), "--two-pass applies to short"),
        (
            format!("{long} --out-sj @sj.tab"),
            "--out-sj requires short reads",
        ),
        (
            format!("{long} --learn-single-fragment"),
            "--learn-single-fragment applies",
        ),
        (
            format!("{sr} {counts} --ase-from-calls --vcf @v.vcf"),
            "--ase-from-calls is for",
        ),
        (
            format!("{bench_long} --index @none.pidx"),
            "--index is not supported",
        ),
        (
            format!("{bench_long} --low-mem"),
            "--low-mem is not supported",
        ),
        (format!("{sr} -o -"), "/dev/stdout"),
        (format!("{sr} -o @x.sam.gz"), "not compressed"),
        (
            format!("{sr} --out-qc @a.json --out-qc @b.json"),
            "duplicate --out-qc",
        ),
        (format!("{sr} -t 100000"), "at most 1024"),
        (format!("index {fa} -t 100000 -o @i.pidx"), "at most 1024"),
        (format!("{sr} --out-qc @"), "is a directory"),
    ] {
        let (code, _, err) = run(&args_in(&t, &cmd))?;
        assert!(
            code == Some(1) && err.contains(wanted),
            "{cmd}: {code:?} {err}"
        );
        assert_eq!(t.names()?, before, "{cmd} wrote a file");
    }
    Ok(())
}

/// Every text output named `*.gz` is gzip, streamed ones included, with the plain file's content.
#[test]
fn gz_names_give_gzip_with_the_same_content() -> io::Result<()> {
    let t = Tmp::new("gz")?;
    small_inputs(&t)?;
    let outs = [("--out-vcf", "v.vcf"), ("--out-bedgraph", "b.bg")];
    for gz in ["", ".gz"] {
        let mut cmd = "align -t 1 --fasta @ref.fa --pair @r1.fq @r2.fq -o @o.sam".to_owned();
        for (flag, name) in outs {
            for part in [" ", flag, " @", name, gz] {
                cmd.push_str(part);
            }
        }
        let (code, _, err) = run(&args_in(&t, &cmd))?;
        assert_eq!(code, Some(0), "{err}");
    }
    for (_, name) in outs {
        let raw = fs::read(t.p(&format!("{name}.gz")))?;
        assert_eq!(raw.get(..2), Some(&[0x1f, 0x8b][..]), "{name}.gz is gzip");
        let mut text = Vec::new();
        io::Read::read_to_end(
            &mut pulsar_io::error::open_maybe_gzip(Path::new(&t.p(&format!("{name}.gz"))))
                .map_err(io::Error::other)?,
            &mut text,
        )?;
        assert_eq!(text, fs::read(t.p(name))?, "{name}");
    }
    Ok(())
}

/// The index of a replaced BAM points at wrong offsets: a run without `--write-bai` removes it. A
/// failed run, a BAM that replaces nothing and other output types leave `<out>.bai` alone.
#[test]
fn a_new_bam_removes_the_index_of_the_one_it_replaces() -> io::Result<()> {
    let t = Tmp::new("old_bai")?;
    small_inputs(&t)?;
    for (reads, bad) in [
        ("--pair @r1.fq @r2.fq", "--pair @r1.fq @none.fq"),
        (
            "--preset hifi --long @r1.fq",
            "--preset hifi --long @none.fq",
        ),
    ] {
        let align = |reads: &str, out: &str, code: i32| {
            let cmd = format!("align -t 1 --fasta @ref.fa {reads} {out}");
            let (got, _, err) = run(&args_in(&t, &cmd))?;
            assert_eq!(got, Some(code), "{cmd}: {err}");
            io::Result::Ok(err)
        };
        let bai = t.p("x.bam.bai");
        align(reads, "-o @x.bam --write-bai", 0)?;
        align(bad, "-o @x.bam", 1)?;
        assert!(fs::exists(&bai)?, "a failed run changes nothing");
        align(reads, "-o @x.bam", 0)?;
        assert!(!fs::exists(&bai)?, "{reads}: outdated index");
        for out in ["y.bam", "y.sam"] {
            fs::write(t.p(&format!("{out}.bai")), "not pulsar's")?;
        }
        align(reads, "-o @y.bam", 0)?;
        fs::write(t.p("y.sam"), "")?;
        align(reads, "-o @y.sam", 0)?;
        assert!(fs::exists(t.p("y.bam.bai"))? && fs::exists(t.p("y.sam.bai"))?);
        fs::create_dir(&bai)?; // cannot be removed as a file
        let err = align(reads, "-o @x.bam", 1)?;
        assert!(
            err.contains("outdated index") && err.contains(&bai),
            "{err}"
        );
        fs::remove_dir(&bai)?;
        fs::remove_file(t.p("y.bam"))?;
    }
    Ok(())
}

/// Options without effect in this run are harmless: they warn, and the run succeeds.
#[test]
fn options_without_effect_warn() -> io::Result<()> {
    let t = Tmp::new("count_warn")?;
    small_inputs(&t)?;
    let cmd = "align -t 1 --fasta @ref.fa --pair @r1.fq @r2.fq -o @o.sam --library-strand reverse";
    let (code, _, err) = run(&args_in(&t, cmd))?;
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("no effect without --out-counts"), "{err}");
    let (code, _, err) = run(&args_in(&t, "index --fasta @ref.fa --low-mem -o @r.pidx"))?;
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("warning"), "{err}");
    let cmd = "align -t 1 --fasta @ref.fa --index @r.pidx --low-mem --single @r1.fq -o @o.sam";
    let (code, _, err) = run(&args_in(&t, cmd))?;
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.contains("--low-mem has no effect with --index"),
        "{err}"
    );
    Ok(())
}

/// IO-13: `--help` works after every subcommand and prints its own usage.
#[test]
fn every_subcommand_has_help() -> io::Result<()> {
    for cmd in [
        "index",
        "align",
        "smoke",
        "bench",
        "outrider",
        "splice-screen",
        "ga4gh-header",
    ] {
        for flag in ["--help", "-h"] {
            let (code, out, err) = run(&[cmd, flag])?;
            assert_eq!(code, Some(0), "{cmd} {flag}: {err}");
            assert!(out.contains(&format!("pulsar {cmd} ")), "{cmd}: {out}");
        }
    }
    Ok(())
}
