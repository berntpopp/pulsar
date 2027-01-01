//! Where and how the `pulsar` binary publishes its outputs: permissions, links, mounts, streams, and
//! what a run keeps when one output cannot be written. `PULSAR_BIN` selects another build.

use std::fs;
use std::io::{self, Write as _};
use std::os::unix::ffi::OsStrExt as _;
use std::os::unix::fs::{MetadataExt as _, PermissionsExt as _, chown, symlink};
use std::path::PathBuf;
use std::process::{Command, Stdio};

/// A scratch directory, removed on drop.
struct Tmp(PathBuf);

impl Drop for Tmp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The exit code and stderr of a run.
type Ran = (Option<i32>, String);

impl Tmp {
    /// With a reference (`ref.fa`), two read pairs (`r1.fq`, `r2.fq`) and a GTF (`g.gtf`).
    fn new(tag: &str) -> io::Result<Self> {
        let dir = std::env::temp_dir().join(format!("pulsar_out_{tag}_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir)?;
        let t = Self(dir);
        let seq = genome(1);
        fs::write(t.p("ref.fa"), format!(">chr1\n{seq}\n"))?;
        fs::write(t.p("r1.fq"), read(1, &seq[5..85]) + &read(2, &seq[6..86]))?;
        fs::write(
            t.p("r2.fq"),
            read(1, &seq[90..170]) + &read(2, &seq[91..171]),
        )?;
        let gtf = "chr1\tx\texon\t1\t300\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n";
        fs::write(t.p("g.gtf"), gtf)?;
        Ok(t)
    }

    fn p(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    fn mode(&self, name: &str) -> io::Result<u32> {
        Ok(fs::metadata(self.p(name))?.mode() & 0o7777)
    }

    /// `pulsar <cmd>` in the scratch directory, with standard input from the file `stdin`.
    fn run_with_stdin(&self, cmd: &str, stdin: Stdio) -> io::Result<Ran> {
        let mut c = Command::new(bin());
        c.args(cmd.split_whitespace()).current_dir(&self.0);
        ran(c.stdin(stdin))
    }

    fn run(&self, cmd: &str) -> io::Result<Ran> {
        self.run_with_stdin(cmd, Stdio::null())
    }

    /// The shell `script` in the scratch directory and a private mount namespace; `$PULSAR` is the
    /// binary. `None`, with a note, where mounting is not allowed.
    fn run_mounted(&self, script: &str) -> io::Result<Option<Ran>> {
        let in_ns = |script: &str| {
            let mut c = Command::new("unshare");
            c.args(["-m", "sh", "-c", script]);
            c.env("PULSAR", bin()).current_dir(&self.0);
            c
        };
        let probe = in_ns("mkdir -p mnt && mount -t tmpfs none mnt").output();
        if !probe.is_ok_and(|o| o.status.success()) {
            // Unlike `eprintln!`, also shown for a passing test.
            let note = "SKIPPED: a test that needs the right to mount (root with CAP_SYS_ADMIN)\n";
            io::stderr().write_all(note.as_bytes())?;
            return Ok(None);
        }
        ran(&mut in_ns(script)).map(Some)
    }
}

fn ran(c: &mut Command) -> io::Result<Ran> {
    let out = c.output()?;
    Ok((
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    ))
}

fn bin() -> String {
    std::env::var("PULSAR_BIN").unwrap_or_else(|_| env!("CARGO_BIN_EXE_pulsar").to_owned())
}

/// 600 deterministic bases.
fn genome(seed: u32) -> String {
    let mut x = seed;
    let next = |_| {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        char::from(b"ACGT"[(x >> 16) as usize & 3])
    };
    (0..600).map(next).collect()
}

fn read(id: usize, bases: &str) -> String {
    format!("@r{id}\n{bases}\n+\n{}\n", "I".repeat(bases.len()))
}

const SR: &str = "align -t 1 --fasta ref.fa --pair r1.fq r2.fq";
/// Fails at the end of the input: R1 has more reads than R2.
const FAILS: &str = "align -t 1 --fasta ref.fa --pair more.fq r2.fq";

/// IO-R1: a rerun keeps the permissions (and, for root, the owner) of the files it replaces.
#[test]
fn a_rerun_keeps_the_permissions_of_an_existing_output() -> io::Result<()> {
    let t = Tmp::new("mode")?;
    let outs = [
        "o.sam",
        "o.bam",
        "o.pcrm",
        "o.vcf",
        "c.tsv.gz",
        "o.sam.prov.json",
    ];
    let cmd = format!(
        "{SR} --gtf g.gtf -o o.sam --out-bam o.bam --out-pcrm o.pcrm --out-vcf o.vcf --out-counts c.tsv.gz"
    );
    let (code, err) = t.run(&cmd)?;
    assert_eq!(code, Some(0), "{err}");
    fs::write(t.p("plain"), "")?;
    let default = t.mode("plain")?;
    let root = chown(t.p("plain"), Some(12_345), Some(12_346)).is_ok();
    for name in outs {
        assert_eq!(t.mode(name)?, default, "a new {name}");
    }
    for mode in [0o600, 0o640, 0o444] {
        for name in outs {
            fs::set_permissions(t.p(name), fs::Permissions::from_mode(mode))?;
            if root {
                chown(t.p(name), Some(12_345), Some(12_346))?;
            }
        }
        // Left by a killed run, open to everyone.
        fs::write(t.p("o.sam.partial"), "")?;
        fs::set_permissions(t.p("o.sam.partial"), fs::Permissions::from_mode(0o666))?;
        let (code, err) = t.run(&cmd)?;
        assert_eq!(code, Some(0), "{err}");
        for name in outs {
            assert_eq!(t.mode(name)?, mode, "{name}");
            let m = fs::metadata(t.p(name))?;
            assert!(!root || (m.uid(), m.gid()) == (12_345, 12_346), "{name}");
        }
    }
    Ok(())
}

/// The old provenance does not outlive the first new output, so a run that stops half way is not
/// taken for a complete one. Until then, and behind links, nothing of the old result is lost.
#[test]
fn a_half_published_rerun_leaves_an_empty_provenance() -> io::Result<()> {
    let t = Tmp::new("half")?;
    let more = fs::read_to_string(t.p("r1.fq"))? + &read(3, &genome(1)[7..87]);
    fs::write(t.p("more.fq"), more)?;
    let long = "align -t 1 --fasta ref.fa --preset hifi --long r1.fq -o o.sam";
    let index = "index -t 1 --fasta ref.fa -o o.sam";
    for (good, early, half) in [
        (
            format!("{SR} -o o.sam"),
            format!("{FAILS} -o o.sam"),
            format!("{SR} -o o.sam --out-qc /dev/full"),
        ),
        (
            long.to_owned(),
            format!("{long} --long none.fq"),
            format!("{long} --out-fraser f.tsv --out-qc /dev/full"),
        ),
        (
            index.to_owned(),
            format!("{index} --gtf none.gtf"),
            index.to_owned(),
        ),
    ] {
        let prov = || fs::read_to_string(t.p("o.sam.prov.json"));
        for name in ["o.sam.prov.json", "o.sam.config.toml", "real", "backup"] {
            let _ = fs::remove_file(t.p(name));
        }
        symlink("real", t.p("o.sam.prov.json"))?;
        let (code, err) = t.run(&good)?;
        assert_eq!(code, Some(0), "{err}");
        fs::set_permissions(t.p("real"), fs::Permissions::from_mode(0o600))?;
        fs::hard_link(t.p("real"), t.p("backup"))?;
        let old = prov()?;
        assert!(old.contains("sha256"));
        let (code, err) = t.run(&early)?;
        assert_eq!(code, Some(1), "{err}");
        assert_eq!(prov()?, old, "{early}: nothing was replaced");
        if good == index {
            fs::remove_file(t.p("o.sam.config.toml"))?;
            symlink("/dev/full", t.p("o.sam.config.toml"))?;
        }
        let (code, err) = t.run(&half)?;
        assert_eq!(code, Some(1), "{half}: {err}");
        assert_eq!(prov()?, "", "{half}");
        assert!(fs::symlink_metadata(t.p("o.sam.prov.json"))?.is_symlink());
        assert_eq!(t.mode("real")?, 0o600);
        assert_eq!(fs::read_to_string(t.p("backup"))?, old);
    }
    Ok(())
}

/// IO-R2: an output file that is bind-mounted (`docker -v file:file`) gets the result, and keeps the
/// old one if the run fails.
#[test]
fn a_bind_mounted_output_file_gets_the_result() -> io::Result<()> {
    let t = Tmp::new("bind")?;
    let more = fs::read_to_string(t.p("r1.fq"))? + &read(3, &genome(1)[7..87]);
    fs::write(t.p("more.fq"), more)?;
    fs::write(t.p("host.sam"), "old\n".repeat(5_000))?;
    fs::set_permissions(t.p("host.sam"), fs::Permissions::from_mode(0o600))?;
    fs::write(t.p("in a box.sam"), "")?;
    let script = format!(
        "mount --bind host.sam 'in a box.sam' && ln -s 'in a box.sam' o.sam || exit 9
         \"$PULSAR\" {FAILS} -o o.sam && exit 8
         [ \"$(wc -l < host.sam)\" = 5000 ] || exit 7
         \"$PULSAR\" {SR} -o o.sam"
    );
    let Some((code, err)) = t.run_mounted(&script)? else {
        return Ok(());
    };
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = t.run(&format!("{SR} -o plain.sam"))?;
    assert_eq!(code, Some(0), "{err}");
    let records = |name: &str| -> io::Result<Vec<String>> {
        let text = fs::read_to_string(t.p(name))?;
        let lines = text.lines().filter(|l| !l.starts_with("@PG"));
        Ok(lines.map(str::to_owned).collect())
    };
    assert_eq!(records("host.sam")?, records("plain.sam")?);
    assert_eq!(t.mode("host.sam")?, 0o600);
    assert!(!t.p("in a box.sam.partial").exists());
    // Whatever cannot be written stays available as the partial.
    let script = format!(
        "mount -t tmpfs -o size=4k none mnt && : > mnt/small && mount --bind mnt/small 'in a box.sam' &&
         \"$PULSAR\" {SR} -o 'in a box.sam'; rc=$?; mv 'in a box.sam.partial' kept.sam; exit $rc"
    );
    fs::write(
        t.p("r1.fq"),
        (0..40)
            .map(|i| read(i, &genome(1)[5..85]))
            .collect::<String>(),
    )?;
    fs::write(
        t.p("r2.fq"),
        (0..40)
            .map(|i| read(i, &genome(1)[90..170]))
            .collect::<String>(),
    )?;
    if let Some((code, err)) = t.run_mounted(&script)? {
        assert_eq!(code, Some(1), "{err}");
        assert!(
            err.contains("the finished output is kept as") && err.contains(".partial"),
            "{err}"
        );
        assert!(
            records("kept.sam")?
                .last()
                .is_some_and(|l| l.starts_with("r39\t"))
        );
    }
    Ok(())
}

/// IO-N2: a failed run writes nothing through a link whose target does not exist yet.
#[test]
fn an_output_through_a_dangling_link_is_complete_or_absent() -> io::Result<()> {
    let t = Tmp::new("dangling")?;
    let more = fs::read_to_string(t.p("r1.fq"))? + &read(3, &genome(1)[7..87]);
    fs::write(t.p("more.fq"), more)?;
    fs::create_dir(t.p("nx"))?;
    symlink("nx/real.sam", t.p("d.sam"))?;
    symlink("d.sam", t.p("dd.sam"))?;
    let (code, err) = t.run(&format!("{FAILS} -o dd.sam"))?;
    assert_eq!(code, Some(1), "{err}");
    assert_eq!(fs::read_dir(t.p("nx"))?.count(), 0, "{err}");
    let (code, err) = t.run(&format!("{SR} -o dd.sam"))?;
    assert_eq!(code, Some(0), "{err}");
    assert!(fs::symlink_metadata(t.p("d.sam"))?.is_symlink());
    let names: Vec<_> = fs::read_dir(t.p("nx"))?
        .map(|e| e.map(|e| e.file_name()))
        .collect::<io::Result<_>>()?;
    assert_eq!(names, ["real.sam"]);
    // A link that leads nowhere is an error, not a file to replace.
    symlink("loop.sam", t.p("loop.sam"))?;
    let (code, _) = t.run(&format!("{SR} -o loop.sam"))?;
    assert_eq!(code, Some(1));
    assert!(fs::symlink_metadata(t.p("loop.sam"))?.is_symlink());
    Ok(())
}

/// IO-R4: only the contigs that are used must have a sequence and a unique name.
#[test]
fn primary_only_ignores_empty_contigs_it_drops() -> io::Result<()> {
    let t = Tmp::new("primary")?;
    let seq = genome(1);
    fs::write(
        t.p("ref.fa"),
        format!(">chr1\n{seq}\n>chrE_alt\n>chrE_alt\n"),
    )?;
    let (code, err) = t.run(&format!("{SR} --primary-only -o o.sam"))?;
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = t.run("bench -t 1 --fasta ref.fa --primary-only --long r1.fq")?;
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = t.run(&format!("{SR} -o o.sam"))?;
    assert!(
        code == Some(1) && err.contains("contig 'chrE_alt' has no sequence"),
        "{err}"
    );
    fs::write(t.p("ref.fa"), format!(">chr1_alt\n{seq}\n"))?;
    let (code, err) = t.run(&format!("{SR} --primary-only -o o.sam"))?;
    assert!(
        code == Some(1) && err.contains("no contig is left"),
        "{err}"
    );
    Ok(())
}

/// IO-P1: an index replaced while it is being loaded is never mixed with the new one.
#[test]
fn an_index_replaced_during_the_load_is_not_mixed() -> io::Result<()> {
    let t = Tmp::new("swap")?;
    fs::write(t.p("other.fa"), format!(">chr1\n{}\n", genome(77)))?;
    for (fa, idx) in [("ref.fa", "i.pidx"), ("other.fa", "other.pidx")] {
        let (code, err) = t.run(&format!("index -t 1 --fasta {fa} -o {idx}"))?;
        assert_eq!(code, Some(0), "{err}");
    }
    let fifo = Command::new("mkfifo").arg(t.p("v.vcf")).status()?;
    assert!(fifo.success());
    let args = format!("{SR} --index i.pidx --vcf v.vcf -o o.sam");
    let child = Command::new(bin())
        .args(args.split_whitespace())
        .current_dir(&t.0)
        .stderr(Stdio::piped())
        .spawn()?;
    // Opens when the run does: after it has checked the index, before it reads the seed table.
    let mut vcf = fs::File::options().write(true).open(t.p("v.vcf"))?;
    fs::rename(t.p("other.pidx"), t.p("i.pidx"))?;
    vcf.write_all(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")?;
    drop(vcf);
    let out = child.wait_with_output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let sam = fs::read_to_string(t.p("o.sam"))?;
    let mapped = sam.lines().filter(|l| l.contains("\tchr1\t")).count();
    assert_eq!(mapped, 4, "{sam}");
    Ok(())
}

/// IO-P3: an input is recognised behind `/proc` and as the redirected standard input.
#[test]
fn an_input_is_recognised_behind_proc_and_stdin() -> io::Result<()> {
    let t = Tmp::new("proc")?;
    let reads = fs::read(t.p("r1.fq"))?;
    let single = "align -t 1 --fasta ref.fa --single";
    for out in ["/proc/self/cwd/r1.fq", "/proc/self/root/@/r1.fq"] {
        let out = out.replace("/@", &t.0.display().to_string());
        let (code, err) = t.run(&format!("{single} r1.fq -o {out}"))?;
        assert!(
            code == Some(1) && err.contains("overwrite the input"),
            "{err}"
        );
        assert_eq!(fs::read(t.p("r1.fq"))?, reads);
    }
    let stdin = || fs::File::open(t.p("r1.fq")).map(Stdio::from);
    let (code, err) = t.run_with_stdin(&format!("{single} /dev/stdin -o r1.fq"), stdin()?)?;
    assert!(
        code == Some(1) && err.contains("overwrite the input"),
        "{err}"
    );
    let (code, err) = t.run_with_stdin(&format!("{single} /dev/stdin -o new.sam"), stdin()?)?;
    assert_eq!(code, Some(0), "{err}");
    // An ordinary file behind /proc is published like any other.
    let (code, err) = t.run(&format!("{single} r1.fq -o /proc/self/cwd/p.sam"))?;
    assert_eq!(code, Some(0), "{err}");
    assert!(t.p("p.sam").is_file() && t.p("p.sam.prov.json").is_file());
    Ok(())
}

/// IO-P4: an argument that is not UTF-8 is an error message, not an abort.
#[test]
fn a_non_utf8_argument_is_a_clean_error() -> io::Result<()> {
    let name = std::ffi::OsStr::from_bytes(b"r\xff.fa");
    let (code, err) = ran(Command::new(bin())
        .args(["index", "-o", "x", "--fasta"])
        .arg(name))?;
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("pulsar error") && err.contains("not valid UTF-8"),
        "{err}"
    );
    Ok(())
}

/// IO-P6 / `#416`: a read `> 192 bp` when a packed-read output (`--out-vcf` / `--out-cram`) is
/// requested aborts atomically before publishing any output, so a late error never writes a new
/// SAM while leaving an older `--out-vcf` or `--out-cram` intact.
#[test]
fn a_too_long_read_aborts_atomically_without_partial_publish() -> io::Result<()> {
    let t = Tmp::new("long")?;
    let seq = genome(1);
    let short: String = (0..1_500).map(|i| read(i, &seq[5..85])).collect();
    let mate: String = (0..1_500).map(|i| read(i, &seq[90..170])).collect();
    let long = read(1_500, &seq[100..350]);
    fs::write(t.p("late1.fq"), short + &long)?;
    fs::write(t.p("late2.fq"), mate + &long)?;
    fs::write(t.p("early.fq"), &long)?;
    fs::write(t.p("o.pcrm"), "old_pcrm")?;
    fs::write(t.p("o.vcf"), "old_vcf")?;
    let rest = "--gtf g.gtf -o o.pcrm --out-vcf o.vcf --out-sam o.sam --out-counts c.tsv --out-qc q.json --out-fraser f.tsv";
    let (code, err) = t.run(&format!(
        "align -t 1 --fasta ref.fa --single early.fq {rest}"
    ))?;
    assert!(
        code == Some(1) && err.contains("192 bp") && err.contains("early.fq"),
        "{err}"
    );
    assert!(!t.p("o.sam").exists());
    for two_pass in ["", "--two-pass"] {
        let (code, err) = t.run(&format!(
            "align -t 1 --fasta ref.fa --pair late1.fq late2.fq {rest} {two_pass}"
        ))?;
        let ok = code == Some(1)
            && err.contains("192 bp")
            && err.contains("--out-vcf, --out-cram")
            && err.contains("nothing was written");
        assert!(ok, "{err}");
        // Existing files stay untouched; no new SAM, tables, sidecars, or `.partial` files exist.
        assert_eq!(
            (fs::read(t.p("o.pcrm"))?, fs::read(t.p("o.vcf"))?),
            (b"old_pcrm".to_vec(), b"old_vcf".to_vec())
        );
        for f in [
            "o.sam",
            "o.sam.partial",
            "o.pcrm.partial",
            "o.sam.prov.json",
            "c.tsv",
            "q.json",
            "f.tsv",
        ] {
            assert!(!t.p(f).exists(), "{two_pass}: unexpected {f}");
        }
        // Without packed-read outputs, reads > 192 bp succeed normally via tiled alignment.
        let (code, err) = t.run(&format!(
            "align -t 1 --fasta ref.fa --pair late1.fq late2.fq --gtf g.gtf --out-sam w.sam --out-counts w.tsv --out-qc w.json --out-fraser w.f {two_pass}"
        ))?;
        assert_eq!(code, Some(0), "{err}");
        let sam = fs::read_to_string(t.p("w.sam"))?;
        assert_eq!(sam.lines().filter(|l| !l.starts_with('@')).count(), 3_002);
        for f in ["w.sam", "w.tsv", "w.json", "w.f"] {
            let _ = fs::remove_file(t.p(f));
        }
    }
    Ok(())
}

/// IO-P6 / `#416`: with `--ase-from-calls`, a late read `> 192 bp` aborts atomically before
/// publishing SAM or counts; without `--ase-from-calls`, both succeed.
#[test]
fn a_too_long_read_aborts_with_ase_from_calls_and_succeeds_without() -> io::Result<()> {
    let t = Tmp::new("longase")?;
    let seq = genome(1);
    let long = read(1_500, &seq[100..350]);
    let short: String = (0..1_500).map(|i| read(i, &seq[5..85])).collect();
    fs::write(t.p("late.fq"), short + &long)?;
    fs::write(t.p("early.fq"), &long)?;
    let run = |fq: &str, ase: &str| {
        t.run(&format!(
            "align -t 1 --fasta ref.fa --single {fq} --gtf g.gtf --out-sam o.sam --out-counts c.tsv {ase}"
        ))
    };
    for fq in ["early.fq", "late.fq"] {
        let (code, err) = run(fq, "--ase-from-calls")?;
        assert!(
            code == Some(1) && err.contains("--ase-from-calls supports"),
            "{fq}: {err}"
        );
        assert!(
            !t.p("o.sam").exists() && !t.p("o.sam.partial").exists() && !t.p("c.tsv").exists(),
            "{fq}: partial publish on failed run"
        );
    }
    let (code, err) = run("late.fq", "")?;
    assert_eq!(code, Some(0), "{err}");
    assert!(t.p("o.sam").exists() && t.p("c.tsv").exists());
    Ok(())
}

/// IO-P8, IO-P2: nothing is created next to `/dev/stdout`, and `/dev/shm` holds ordinary files.
/// `/dev` is a private tmpfs here.
#[test]
fn streams_get_no_extra_files_and_dev_shm_gets_its_sidecars() -> io::Result<()> {
    let t = Tmp::new("dev")?;
    let header = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";
    let mut cohort = String::new();
    for i in 0..25 {
        fs::write(
            t.p(&format!("s{i}.tsv")),
            format!("{header}G\tG\tchr1\t+\t5\t1\t1\n"),
        )?;
        cohort = format!("{cohort} s{i}=s{i}.tsv");
    }
    let script = format!(
        "mount -t tmpfs none /dev && mkdir /dev/shm &&
         ln -s /proc/self/fd/1 /dev/stdout && : > /dev/null && cp ref.fa /dev/shm || exit 9
         \"$PULSAR\" outrider -o /dev/stdout{cohort} >o.tsv && ls /dev >dev.txt || exit 8
         \"$PULSAR\" {SR} --fasta /dev/shm/ref.fa -o /dev/shm/o.sam && cp /dev/shm/* ."
    )
    .replace("--fasta ref.fa ", "");
    let Some((code, err)) = t.run_mounted(&script)? else {
        return Ok(());
    };
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("<out>.aberrant.tsv is not written"), "{err}");
    assert_eq!(fs::read_to_string(t.p("dev.txt"))?, "null\nshm\nstdout\n");
    assert!(fs::read_to_string(t.p("o.tsv"))?.starts_with("sample\t"));
    let prov = fs::read_to_string(t.p("o.sam.prov.json"))?;
    let inputs = prov.split("\"inputs\"").nth(1).unwrap_or_default();
    assert!(inputs.contains("\"path\": \"/dev/shm/ref.fa\""), "{prov}");
    Ok(())
}
