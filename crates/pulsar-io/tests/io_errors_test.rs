//! `open_maybe_gzip` and the VCF readers: plain/gzip/multi-member input, and I/O and decode
//! errors that name the offending file.

use std::fs;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;
use pulsar_core::causal_splice::SvType;
use pulsar_io::error::{IoError, open_maybe_gzip};
use pulsar_io::vcf::{read_cohort_cis_variants, read_vcf_variants};
use rustc_hash::FxHashMap;

fn tmp(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("pulsar_ioerr_{}_{name}", std::process::id()))
}

fn gz(text: &[u8]) -> io::Result<Vec<u8>> {
    let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(text)?;
    enc.finish()
}

fn read_all(path: &Path) -> Result<String, IoError> {
    let mut s = String::new();
    open_maybe_gzip(path)?
        .read_to_string(&mut s)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
    Ok(s)
}

/// `Err` whose message names `path` (and is an `IoError::File` of `kind`).
fn assert_file_err<T>(res: Result<T, IoError>, path: &Path, kind: io::ErrorKind) {
    let err = res.err();
    let msg = err.as_ref().map(ToString::to_string).unwrap_or_default();
    assert!(
        msg.contains(&path.display().to_string()),
        "{}: '{msg}'",
        path.display()
    );
    assert!(
        matches!(&err, Some(IoError::File { source, .. }) if source.kind() == kind),
        "{err:?}"
    );
}

#[test]
fn open_maybe_gzip_reads_plain_short_and_multi_member_gzip_files() -> io::Result<()> {
    let p = tmp("open.txt");
    for plain in ["", "A", "AB", "plain text\n"] {
        fs::write(&p, plain)?;
        assert_eq!(read_all(&p).ok().as_deref(), Some(plain));
    }
    // Two concatenated members (as bgzip writes): both must be decoded.
    let mut two = gz(b"first\n")?;
    two.extend(gz(b"second\n")?);
    fs::write(&p, two)?;
    assert_eq!(read_all(&p).ok().as_deref(), Some("first\nsecond\n"));
    let _ = fs::remove_file(&p);
    Ok(())
}

/// IO-14, P10: zero padding after the last member is fine (as for `gzip -t`); other trailing
/// bytes, a cut member and an empty `.gz` are not.
#[test]
fn gzip_padding_is_accepted_and_damaged_or_empty_gz_files_are_not() -> io::Result<()> {
    let p = tmp("pad.gz");
    let good = [gz(b"first\n")?, gz(b"second\n")?].concat();
    for zeros in [1, 9, 10, 512, 300_000] {
        fs::write(&p, [&good[..], &vec![0; zeros]].concat())?;
        assert_eq!(
            read_all(&p).ok().as_deref(),
            Some("first\nsecond\n"),
            "{zeros}"
        );
    }
    let garbage = [&good[..], &[0, 0, 7]].concat();
    for bad in [
        &garbage[..],
        &[&good[..], b"x"].concat(),
        &good[..good.len() - 3],
        b"",
        b"\x1f",
    ] {
        fs::write(&p, bad)?;
        assert!(read_all(&p).is_err(), "{} bytes", bad.len());
    }
    fs::write(&p, "plain text\n")?; // wrongly named, but complete
    assert_eq!(read_all(&p).ok().as_deref(), Some("plain text\n"));
    fs::remove_file(&p)
}

#[test]
fn open_maybe_gzip_errors_name_the_path() {
    let missing = tmp("does_not_exist.vcf");
    assert_file_err(open_maybe_gzip(&missing), &missing, io::ErrorKind::NotFound);
    // A directory opens but cannot be read: the peek error must still carry the path.
    let dir = tmp("a_dir");
    let _ = fs::create_dir_all(&dir);
    assert_file_err(open_maybe_gzip(&dir), &dir, io::ErrorKind::IsADirectory);
    let _ = fs::remove_dir(&dir);
    let parse = IoError::Parse {
        path: PathBuf::from("x/genes.gtf"),
        detail: String::from("bad row 7"),
    };
    assert_eq!(parse.to_string(), "parse error in x/genes.gtf: bad row 7");
}

#[test]
fn vcf_readers_report_missing_corrupt_and_non_utf8_files_with_their_path() -> io::Result<()> {
    let lookup = FxHashMap::default();
    let missing = tmp("missing.vcf");
    assert_file_err(
        read_vcf_variants(&missing),
        &missing,
        io::ErrorKind::NotFound,
    );
    assert_file_err(
        read_cohort_cis_variants(&missing, &lookup, &[], 1.0),
        &missing,
        io::ErrorKind::NotFound,
    );
    let bad_utf8 = tmp("latin1.vcf");
    fs::write(&bad_utf8, b"chr1\t5\t.\tA\tG\t.\tPASS\tNOTE=\xff\n")?;
    let corrupt_gz = tmp("corrupt.vcf.gz");
    fs::write(
        &corrupt_gz,
        [0x1F, 0x8B, 0x08, 0x00, 0xDE, 0xAD, 0xBE, 0xEF],
    )?;
    for (p, kind) in [
        (&bad_utf8, io::ErrorKind::InvalidData),
        (&corrupt_gz, io::ErrorKind::UnexpectedEof),
    ] {
        assert_file_err(read_vcf_variants(p), p, kind);
        assert_file_err(read_cohort_cis_variants(p, &lookup, &[], 1.0), p, kind);
    }
    let _ = (fs::remove_file(&bad_utf8), fs::remove_file(&corrupt_gz));
    Ok(())
}

#[test]
fn cohort_vcf_keeps_rare_pass_variants_of_the_named_samples_sorted() -> io::Result<()> {
    let body = "\
##fileformat=VCFv4.3
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOTHER\tS2\tS1
chr1\t50\trsB\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/1\t0/0
1\t20\t.\tC\tT\t.\t.\tAC=1;AN=200\tGT\t0/0\t0/0\t0|1
chr1\t30\t.\tG\tA\t.\tPASS\tAF=0.4\tGT\t0/0\t0/1\t0/0
chr1\t40\t.\tG\tA\t.\tLowQual\t.\tGT\t0/0\t0/1\t0/0
chr1\t45\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t0/0\t0/0
chrUn\t10\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0
";
    let p = tmp("cohort.vcf");
    fs::write(&p, body)?;
    let lookup: FxHashMap<String, u8> = [(String::from("chr1"), 3)].into_iter().collect();
    let names = [String::from("S1"), String::from("S2")];
    let got = read_cohort_cis_variants(&p, &lookup, &names, 0.3).map_err(io::Error::other)?;
    let _ = fs::remove_file(&p);
    // "1" resolves to chr1; AF 0.4 and FILTER=LowQual drop out; OTHER is not a cohort sample, so
    // chr1:45 has no carrier; chr1:50 has AF = 1 alt of 4 called S1/S2 alleles = 0.25.
    let rows: Vec<_> = got
        .iter()
        .map(|v| (v.chrom_id, v.pos_0b, v.variant_id.as_str(), &v.carriers[..]))
        .collect();
    assert_eq!(
        rows,
        [
            (3, 19, "1:20:C:T", &[(0, 1)][..]),
            (3, 49, "rsB", &[(1, 1)][..])
        ]
    );
    assert!((got[0].af - 0.005).abs() < 1e-12 && (got[1].af - 0.25).abs() < 1e-12);
    Ok(())
}

/// An SV's reference interval and signed length follow from its type, not only from `SVLEN`: an
/// insertion covers no reference base after its padding base.
#[test]
fn cohort_vcf_sv_bounds_and_lengths() -> io::Result<()> {
    let row = |pos: u32, r: &str, a: &str, info: &str| {
        format!("chr1\t{pos}\t.\t{r}\t{a}\t.\tPASS\t{info}\tGT\t0/1\n")
    };
    let body = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n".to_owned(),
        row(100, "N", "<INS>", "SVTYPE=INS;SVLEN=300"),
        row(200, "N", "<INS:ME:ALU>", "SVLEN=280"),
        row(300, "N", "<DEL>", "END=400"),
        row(500, "N", "<DUP:TANDEM>", "SVLEN=50"),
        row(600, "ACGT", "A", "SVTYPE=DEL"),
        row(700, "A", "ACGT", "SVTYPE=INS"),
    ]
    .concat();
    let p = tmp("sv.vcf");
    fs::write(&p, body)?;
    let lookup: FxHashMap<String, u8> = [(String::from("chr1"), 0)].into_iter().collect();
    let got = read_cohort_cis_variants(&p, &lookup, &[String::from("S1")], 1.0);
    let _ = fs::remove_file(&p);
    let rows: Vec<_> = got
        .map_err(io::Error::other)?
        .iter()
        .map(|v| (v.pos_0b, v.end_0b, v.sv_type, v.sv_len))
        .collect();
    let want = [
        (99, 100, SvType::Ins, 300),
        (199, 200, SvType::Ins, 280),
        (299, 400, SvType::Del, -100),
        (499, 550, SvType::Dup, 50),
        (599, 603, SvType::Del, -3),
        (699, 700, SvType::Ins, 3),
    ];
    assert_eq!(rows, want);
    Ok(())
}

#[test]
fn vcf_gz_skips_filtered_malformed_and_non_snv_rows_and_keeps_phase() -> io::Result<()> {
    let body = "\
##fileformat=VCFv4.3
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1

chr1\t10\t.\tA\tG\t.\tLowQual\t.\tGT\t0/1
chr1\t0\t.\tA\tG\t.\tPASS\t.\tGT\t0/1
chr1\tten\t.\tA\tG\t.\tPASS\t.\tGT\t0/1
chr1\t11\t.\tA\tG\t.\tPASS\t.\tGT
chr1\t12\t.\tA\tG\t.\tPASS\t.\tDP\t9
chr1\t13\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1
chr1\t14\t.\tA\t<DEL>,*\t.\tPASS\t.\tGT\t1/2
chr1\t30\t.\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:77
chr1\t20\t.\tG\tA,C\t.\t.\t.\tGT\t1/2
chr2\t9\t.\tA\tG
chr2\t5\t.\tA\tG,T
chr2\t9\t.\tA\tT
chr3\t5\t.\tA\tG\t.\tPASS\t.\tGT\t1/1
";
    let p = tmp("rows.vcf.gz");
    fs::write(&p, gz(body.as_bytes())?)?;
    let set = read_vcf_variants(&p).map_err(io::Error::other)?;
    let _ = fs::remove_file(&p);
    let mut chr1 = set.snps_by_chrom.get("chr1").cloned().unwrap_or_default();
    chr1.sort_unstable();
    // The 0|1 SNV (ALT on H2, lowercase), the unphased 1/2 multi-allelic row, and the two rows
    // without a genotype, which are ungenotyped sites.
    let genotyped = [(19, b'G', b'A'), (19, b'G', b'C'), (29, b'C', b't')];
    assert_eq!(chr1[..2], [(10, b'A', b'G'), (11, b'A', b'G')]);
    assert_eq!(chr1[2..], genotyped);
    assert_eq!(set.ungenotyped_by_chrom.get("chr1"), Some(&vec![10, 11]));
    assert_eq!(set.phase_set_by_chrom.get("chr1"), Some(&vec![(29, 77)]));
    assert_eq!(
        set.unphased_het_by_chrom.get("chr1"),
        Some(&vec![10, 11, 19])
    );
    // Site-only rows: every ALT is an unphased het; positions 9, 5, 9 come out sorted and unique.
    assert_eq!(set.snps_by_chrom.get("chr2").map(Vec::len), Some(4));
    assert_eq!(set.unphased_het_by_chrom.get("chr2"), Some(&vec![4, 8]));
    assert_eq!(set.hom_alt_by_chrom.get("chr3"), Some(&vec![4]));
    Ok(())
}
