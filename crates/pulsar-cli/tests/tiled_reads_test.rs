//! End-to-end alignment of reads longer than one 192 bp tile.

use std::fs;
use std::process::Command;

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Deterministic xorshift64 `ACGT` sequence (fixed seed; no RNG dependency in the CLI crate).
fn pseudo_random_dna(len: usize, mut state: u64) -> Vec<u8> {
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[usize::try_from(state >> 62).unwrap_or(0)]
        })
        .collect()
}

/// SAM fields of the first `frag1` record whose FLAG has `(flag & mask) == want`.
fn sam_fields(sam: &str, mask: u32, want: u32) -> Vec<&str> {
    sam.lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[0] == "frag1" && f[1].parse::<u32>().is_ok_and(|x| x & mask == want))
        .unwrap_or_default()
}

#[test]
fn cli_align_tiles_2x250_pairs_and_300bp_single_end_reads() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let tmp = std::env::temp_dir().join(format!("pulsar_cli_pe250_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    // chr1 = pad(300) + exon1(400) + GT..AG intron(500) + exon2(400) + pad(300).
    let mut chr = pseudo_random_dna(1_900, 0x9E37_79B9_7F4A_7C15);
    chr[700..702].copy_from_slice(b"GT");
    chr[1_198..1_200].copy_from_slice(b"AG");
    let tx: Vec<u8> = chr[300..700]
        .iter()
        .chain(&chr[1_200..1_600])
        .copied()
        .collect();
    let _ = fs::write(
        tmp.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&chr)),
    );
    let _ = fs::write(
        tmp.join("genes.gtf"),
        "chr1\tENSEMBL\texon\t301\t700\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tENSEMBL\texon\t1201\t1600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    let fq = |name: &str, seq: &[u8]| {
        let q = "I".repeat(seq.len());
        let rec = format!("@frag1\n{}\n+\n{q}\n", String::from_utf8_lossy(seq));
        let _ = fs::write(tmp.join(name), rec);
    };
    fq("r1.fq", &tx[250..500]);
    fq("r2.fq", &revcomp(&tx[350..600]));
    fq("se.fq", &chr[1_400..1_700]);
    let p = |n: &str| tmp.join(n).display().to_string();
    let out = Command::new(bin)
        .args(["align", "--threads", "2", "--fasta", &p("ref.fa")])
        .args(["--gtf", &p("genes.gtf"), "--pair", &p("r1.fq"), &p("r2.fq")])
        .args(["--single", &p("se.fq"), "--out-sam", &p("o.sam")])
        .args(["--out-bam", &p("o.bam"), "--out-counts", &p("c.tsv")])
        .output();
    assert!(
        out.is_ok_and(|o| o.status.success()),
        "pulsar align on PE250/SE300 failed"
    );
    let sam = fs::read_to_string(tmp.join("o.sam")).unwrap_or_default();
    let (r1, r2, se) = (
        sam_fields(&sam, 0xC1, 0x41),
        sam_fields(&sam, 0xC1, 0x81),
        sam_fields(&sam, 0x1, 0),
    );
    assert_eq!(&r1[2..6], ["chr1", "551", "60", "150M500N100M"], "{sam}");
    assert_eq!(&r2[2..6], ["chr1", "651", "60", "50M500N200M"], "{sam}");
    assert_eq!(r1[9].as_bytes(), &tx[250..500]);
    assert_eq!(r2[9].as_bytes(), &tx[350..600]);
    assert_eq!((r1[8], r2[8]), ("850", "-850"));
    assert_eq!(&se[2..6], ["chr1", "1401", "60", "300M"], "{sam}");
    assert_eq!(se[9].as_bytes(), &chr[1_400..1_700]);
    assert!(fs::metadata(tmp.join("o.bam")).is_ok_and(|m| m.len() > 0));
    let counts = fs::read_to_string(tmp.join("c.tsv")).unwrap_or_default();
    assert!(counts.lines().any(|l| l.contains("G1")), "{counts}");
    let _ = fs::remove_dir_all(&tmp);
}
