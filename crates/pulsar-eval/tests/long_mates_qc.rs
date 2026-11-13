//! 2x250 reads (over the 192-bp packed limit) run with `--out-qc` and report their true length.

use pulsar_eval::real_data::{CustomGenomeBenchSpec, run_custom_genome_benchmark};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

#[test]
fn qc_report_covers_250bp_mates() {
    let dir = std::env::temp_dir().join(format!("pulsar_long_qc_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let mut rng = ChaCha8Rng::seed_from_u64(250);
    let g: Vec<u8> = (0..4_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let rc: Vec<u8> = g[1_200..1_450]
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let fq = |s: &[u8]| {
        format!(
            "@p\n{}\n+\n{}\n",
            String::from_utf8_lossy(s),
            "I".repeat(250)
        )
    };
    let _ = std::fs::write(
        dir.join("ref.fa"),
        format!(">c1\n{}\n", String::from_utf8_lossy(&g)),
    );
    let _ = std::fs::write(dir.join("r1.fq"), fq(&g[1_000..1_250]));
    let _ = std::fs::write(dir.join("r2.fq"), fq(&rc));
    let spec = CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        fastq_pairs: vec![(dir.join("r1.fq"), dir.join("r2.fq"))],
        out_qc: Some(dir.join("qc.json")),
        ..CustomGenomeBenchSpec::default()
    };
    assert!(
        run_custom_genome_benchmark(&spec).is_ok(),
        "--out-qc rejected 250-bp mates"
    );
    let qc = std::fs::read_to_string(dir.join("qc.json")).unwrap_or_default();
    let _ = std::fs::remove_dir_all(&dir);
    for want in [
        "\"total_reads\": 2",
        "\"min_read_len\": 250",
        "\"max_read_len\": 250",
    ] {
        assert!(qc.contains(want), "{want} missing in {qc}");
    }
}
