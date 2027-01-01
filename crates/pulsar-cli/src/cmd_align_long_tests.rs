use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::*;
use crate::align_args::parse_align_args;
use crate::cmd_align::{execute_align, run_with_threads};

#[test]
fn long_sam_is_published_only_when_complete() -> io::Result<()> {
    let out = std::env::temp_dir().join(format!("pulsar-lr-{}.sam", std::process::id()));
    let mut spill = open_id_qual_spill(&out, None)?
        .into_inner()
        .map(RetryIo::into_inner)
        .map_err(io::IntoInnerError::into_error)?;
    let (sha, bytes) = write_long_sam_file(
        &out,
        &[],
        (&SpilledReads::new(None), &mut spill),
        (&[], &BTreeMap::new()),
        (&PulsarConfig::default(), None),
    )?;
    let partial = PathBuf::from(format!("{}.partial", out.display()));
    assert!(out.exists() && !partial.exists(), "SAM renamed into place");
    assert_eq!(sha, pulsar_core::config::sha256_hex(&fs::read(&out)?));
    assert_eq!(bytes, fs::metadata(&out)?.len());
    fs::remove_file(&out)
}

#[test]
fn spill_batches_come_in_input_order_and_a_truncated_spill_fails() -> io::Result<()> {
    let n = 2 * LONG_SAM_BATCH + 3;
    let dir = std::env::temp_dir().join(format!("pulsar-spill-batch-{}", std::process::id()));
    let mut w = open_id_qual_spill(&dir, None)?;
    for i in 0..n {
        write!(w, "r{i}\n{}\n", "I".repeat(i % 5))?;
    }
    let mut spill = w.into_inner().map(RetryIo::into_inner)?;
    let mut seen = 0;
    for_each_spill_batch(&mut spill, n, |base, batch| {
        assert_eq!(base, seen);
        for (id, qual) in batch {
            assert_eq!(*id, format!("r{seen}").into_bytes());
            assert_eq!(qual.len(), seen % 5);
            seen += 1;
        }
        Ok(())
    })?;
    assert_eq!(seen, n);
    for_each_spill_batch(&mut spill, 0, |_, _| Err(io::Error::other("no batch")))?;
    assert!(for_each_spill_batch(&mut spill, n + 1, |_, _| Ok(())).is_err());
    Ok(())
}

/// IO-14: an unmapped read without bases has `*` in both SEQ and QUAL.
#[test]
fn empty_long_read_has_a_placeholder_sequence() -> io::Result<()> {
    let mut out = Vec::new();
    let read = ("r", &b""[..], &b""[..]);
    write_long_sam_line(&mut out, &mut String::new(), read, None, (&[], "", None))?;
    assert_eq!(out, b"r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tNH:i:0\n");
    Ok(())
}

const TEST_SEQ: &str = concat!(
    "ACGTTGCAACGTTGCAAGCCGGTTAGCCGGTTAATTCCGGAATTCCGGCTAGCTGACTAGCTGA",
    "TCGATCGATCGATCGAGGCCAATTGGCCAATTCCGGAATTCCGGAATTGCATGCATGCATGCAT",
    "TATATATACGCGCGCGCTCTCTCTAGAGAGAGGTGTGTGTACACACACCACACACAGTGAGTGA",
    "CAACCAACTGGTTGGTCCATCCAAGGTTGGAAGCTAGCTTTGCATGCAACGTTGCAAGCCGGTT"
);

#[test]
fn long_align_single_pass_writes_phased_vcf_asj_sam_and_prov_outputs() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_long_pass_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let (fa, fq) = (dir.join("ref.fa"), dir.join("reads.fq"));
    let (vcf_p, asj_p, sam_p) = (
        dir.join("phased.vcf"),
        dir.join("asj.tsv"),
        dir.join("out.sam"),
    );
    fs::write(&fa, format!(">chr1\n{TEST_SEQ}\n"))?;
    let (qual, unmapped) = ("I".repeat(TEST_SEQ.len()), "N".repeat(TEST_SEQ.len()));
    let qual2 = "5".repeat(TEST_SEQ.len());
    fs::write(
        &fq,
        format!("@r1\n{TEST_SEQ}\n+\n{qual}\n@r2_unmapped\n{unmapped}\n+\n{qual2}\n"),
    )?;
    let raw_args = format!(
        "--preset hifi --fasta {} --long {} --rg @RG\\tID:rgL1\\tSM:s1 --out-phased-vcf {} --out-asj {} -o {}",
        fa.display(),
        fq.display(),
        vcf_p.display(),
        asj_p.display(),
        sam_p.display()
    );
    let args: Vec<String> = raw_args.split_whitespace().map(str::to_owned).collect();
    let opts = parse_align_args(&args).map_err(io::Error::other)?;
    execute_align(&opts).map_err(io::Error::other)?;
    assert!(vcf_p.exists() && asj_p.exists() && sam_p.exists());
    let vcf_txt = fs::read_to_string(&vcf_p)?;
    assert!(vcf_txt.contains("##contig=<ID=chr1,length=256>"));
    assert!(vcf_txt.contains("\tFORMAT\ts1\n"), "{vcf_txt}");
    let sam_txt = fs::read_to_string(&sam_p)?;
    assert_eq!(sam_txt.matches("@PG\tID:pulsar").count(), 1);
    assert!(sam_txt.contains("DS:config_sha256=") && sam_txt.contains("@RG\tID:rgL1\tSM:s1\n"));
    assert_eq!(sam_txt.matches("\tRG:Z:rgL1").count(), 2);
    // ids and qualities come back from the unlinked spill file (#369), which leaves no file
    let r2 = format!("r2_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t{unmapped}\t{qual2}\tNH:i:0");
    let r1_ok = |l: &str| l.starts_with("r1\t") && l.contains(&qual);
    assert!(sam_txt.contains(&r2) && sam_txt.lines().any(r1_ok));
    let names: Vec<_> = fs::read_dir(&dir)?
        .flatten()
        .map(|e| e.file_name())
        .collect();
    assert!(!names.iter().any(|n| n.to_string_lossy().contains("idqual")));
    let cfg_txt = fs::read_to_string(format!("{}.config.toml", sam_p.display()))?;
    assert!(cfg_txt.contains("min_depth = 2") && cfg_txt.contains("min_alt_count = 1"));
    let prov_txt = fs::read_to_string(format!("{}.prov.json", sam_p.display()))?;
    assert!(prov_txt.contains("phased.vcf") && prov_txt.contains("asj.tsv"));
    assert!(prov_txt.contains("reads.fq") && prov_txt.contains("ref.fa"));
    let sam_digest = pulsar_core::config::sha256_hex(sam_txt.as_bytes());
    assert!(
        prov_txt.contains(&sam_digest),
        "prov.json lacks the SAM sha256"
    );
    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

fn assert_samtools_lr_bam(bam_p: &Path) -> io::Result<()> {
    if Command::new("samtools").arg("--version").output().is_err() {
        return Ok(());
    }
    assert!(
        Command::new("samtools")
            .args(["quickcheck"])
            .arg(bam_p)
            .status()?
            .success()
    );
    let v = Command::new("samtools")
        .args(["view"])
        .arg(bam_p)
        .output()?;
    assert!(v.status.success());
    let txt = String::from_utf8_lossy(&v.stdout);
    assert!(
        txt.contains("r1\t0\tchr1\t1\t") && txt.contains(TEST_SEQ),
        "{txt}"
    );
    assert!(txt.contains("r2_unmapped\t4\t*\t0\t"), "{txt}");
    let idxstats = Command::new("samtools")
        .args(["idxstats"])
        .arg(bam_p)
        .output()?;
    assert!(idxstats.status.success());
    let st = String::from_utf8_lossy(&idxstats.stdout);
    assert!(
        st.contains("chr1\t256\t1\t0\n") && st.contains("*\t0\t0\t1\n"),
        "{st}"
    );
    Ok(())
}

#[test]
fn long_align_out_bam_with_write_bai_is_deterministic_across_threads() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_long_bam_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let (fa, fq) = (dir.join("ref.fa"), dir.join("reads.fq"));
    fs::write(&fa, format!(">chr1\n{TEST_SEQ}\n"))?;
    let (qual, unmapped) = ("I".repeat(TEST_SEQ.len()), "N".repeat(TEST_SEQ.len()));
    fs::write(
        &fq,
        format!(
            "@r1\n{}\n+\n{qual}\n@r2_unmapped\n{unmapped}\n+\n{qual}\n",
            TEST_SEQ.to_ascii_lowercase()
        ),
    )?;
    let (mut bams, mut bai_list) = (Vec::new(), Vec::new());
    for t in [1usize, 4, 16] {
        let bam_p = dir.join(format!("out_t{t}.bam"));
        let raw = format!(
            "--preset hifi -t 1 --fasta {} --long {} --rg @RG\\tID:rgL1\\tSM:s1 -o {} --write-bai",
            fa.display(),
            fq.display(),
            bam_p.display(),
        );
        let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
        let opts = parse_align_args(&args).map_err(io::Error::other)?;
        run_with_threads(t, || execute_long_align(&opts))?.map_err(io::Error::other)?;
        let idx_p = pulsar_io::bai::bai_path(&bam_p);
        bams.push(fs::read(&bam_p)?);
        bai_list.push(fs::read(&idx_p)?);
    }
    assert!(bams[0] == bams[1] && bams[0] == bams[2], "1T==4T==16T BAM");
    assert!(
        bai_list[0] == bai_list[1] && bai_list[0] == bai_list[2],
        "1T==4T==16T BAI"
    );
    let bam_p = dir.join("out_prov.bam");
    let raw = format!(
        "--preset hifi -t 2 --fasta {} --long {} --rg @RG\\tID:rgL1\\tSM:s1 -o {} --write-bai",
        fa.display(),
        fq.display(),
        bam_p.display(),
    );
    let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
    execute_align(&parse_align_args(&args).map_err(io::Error::other)?).map_err(io::Error::other)?;
    let prov = fs::read_to_string(format!("{}.prov.json", bam_p.display()))?;
    assert!(prov.contains(&pulsar_core::config::sha256_hex(&fs::read(&bam_p)?)));
    assert_samtools_lr_bam(&bam_p)?;
    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn long_id_qual_spill_honors_tmp_dir_unique_tag_and_partial_stays_beside_out() -> io::Result<()> {
    let root = std::env::temp_dir().join(format!("pulsar_lr_tmpdir_{}", std::process::id()));
    let (out_dir, tmp_dir) = (root.join("out"), root.join("scratch"));
    fs::create_dir_all(&out_dir)?;
    fs::create_dir_all(&tmp_dir)?;
    let out_sam = out_dir.join("reads.sam");
    let open_f = || -> io::Result<File> {
        open_id_qual_spill(&out_sam, Some(&tmp_dir))?
            .into_inner()
            .map(RetryIo::into_inner)
            .map_err(io::IntoInnerError::into_error)
    };
    let (sp1, sp2) = (open_f()?, open_f()?);
    #[cfg(target_os = "linux")]
    {
        use std::os::fd::AsRawFd as _;
        let fd_path = |f: &File| -> io::Result<String> {
            Ok(fs::read_link(format!("/proc/self/fd/{}", f.as_raw_fd()))?
                .to_string_lossy()
                .into_owned())
        };
        let (p1, p2) = (fd_path(&sp1)?, fd_path(&sp2)?);
        let prefix = format!(
            "{}/pulsar-idqual.{}.",
            tmp_dir.display(),
            std::process::id()
        );
        assert!(
            p1.starts_with(&prefix) && p2.starts_with(&prefix),
            "{p1} / {p2}"
        );
        assert_ne!(p1, p2, "id/qual spill tags must be unique");
    }
    assert!(fs::read_dir(&tmp_dir)?.next().is_none(), "spills unlinked");
    drop((sp1, sp2));

    let partial = PartialFile::for_output(&out_sam)?.expect("regular file partial");
    assert_eq!(partial.path().parent(), Some(out_dir.as_path()));
    drop(partial);
    let _ = fs::remove_dir_all(&root);
    Ok(())
}

fn assert_lr_sort_spill_in_tmp_dir(out_dir: &Path, tmp_dir: &Path, qual: &str) -> io::Result<()> {
    let bam_s = out_dir.join("spilled.bam");
    let contigs = [pulsar_io::fasta::FastaContig {
        name: "chr1".to_owned(),
        seq: TEST_SEQ.as_bytes().to_vec(),
    }];
    let mut w =
        LongSortingBamWriter::create_with_scratch(&bam_s, &contigs, (None, None), 1, Some(tmp_dir))
            .map_err(io::Error::other)?;
    let mut rec = Vec::new();
    for r_idx in 0..24u64 {
        let k = encode_long_primary_record(
            &mut rec,
            ("r1", TEST_SEQ.as_bytes(), qual.as_bytes()),
            None,
            (None, None),
            r_idx,
        )?;
        w.push_encoded(k, &rec)?;
    }
    assert!(
        out_dir.join("spilled.bam.partial").exists(),
        "<out>.partial must stay beside <out>"
    );
    #[cfg(target_os = "linux")]
    {
        let needle = format!("{}/pulsar-sort.{}.", tmp_dir.display(), std::process::id());
        let found = fs::read_dir("/proc/self/fd")?
            .flatten()
            .filter_map(|e| fs::read_link(e.path()).ok())
            .any(|t| t.to_string_lossy().starts_with(&needle));
        assert!(found, "LR sort spill fd must live in --tmp-dir");
    }
    w.finish()?;
    assert!(bam_s.exists() && fs::read_dir(tmp_dir)?.next().is_none());
    Ok(())
}

#[test]
fn long_align_bam_routes_sort_spill_to_tmp_dir_and_stays_bit_exact() -> io::Result<()> {
    let root = std::env::temp_dir().join(format!("pulsar_lr_bam_tmp_{}", std::process::id()));
    let (out_dir, tmp_dir) = (root.join("out"), root.join("scratch"));
    fs::create_dir_all(&out_dir)?;
    fs::create_dir_all(&tmp_dir)?;
    let (fa, fq) = (root.join("ref.fa"), root.join("reads.fq"));
    fs::write(&fa, format!(">chr1\n{TEST_SEQ}\n"))?;
    let qual = "I".repeat(TEST_SEQ.len());
    fs::write(&fq, format!("@r1\n{TEST_SEQ}\n+\n{qual}\n"))?;
    let (bam_a, bam_b) = (out_dir.join("a.bam"), out_dir.join("b.bam"));
    let run = |bam: &Path, extra: &str| -> io::Result<()> {
        let raw = format!(
            "--preset hifi -t 1 --fasta {} --long {} -o {} {extra}",
            fa.display(),
            fq.display(),
            bam.display()
        );
        let args: Vec<String> = raw.split_whitespace().map(str::to_owned).collect();
        execute_align(&parse_align_args(&args).map_err(io::Error::other)?).map_err(io::Error::other)
    };
    run(&bam_a, "")?;
    run(&bam_b, &format!("--tmp-dir {}", tmp_dir.display()))?;
    assert_eq!(fs::read(&bam_a)?, fs::read(&bam_b)?);
    assert!(fs::read_dir(&tmp_dir)?.next().is_none());
    assert_lr_sort_spill_in_tmp_dir(&out_dir, &tmp_dir, &qual)?;
    let _ = fs::remove_dir_all(&root);
    Ok(())
}
