//! Paired FASTQ streaming: chunk order and early stop.

use std::fs;

use pulsar_io::fastq::FastqPair;

#[test]
fn paired_fastq_chunks_arrive_in_order_and_a_consumer_error_stops_the_reader() -> std::io::Result<()>
{
    use pulsar_io::error::IoError;
    use pulsar_io::fastq::for_each_paired_fastq_chunk_with_ids;
    use std::fmt::Write as _;
    let pid = std::process::id();
    let (r1, r2) = (
        std::env::temp_dir().join(format!("pulsar_ord1_{pid}.fq")),
        std::env::temp_dir().join(format!("pulsar_ord2_{pid}.fq")),
    );
    let fq = |m: u8| {
        (0..5).fold(String::new(), |mut s, i| {
            let _ = writeln!(s, "@r{i}/{m}\nACGT\n+\nIIII");
            s
        })
    };
    fs::write(&r1, fq(1))?;
    fs::write(&r2, fq(2))?;
    let mut ids = Vec::new();
    for_each_paired_fastq_chunk_with_ids(&r1, &r2, 2, |c: &mut Vec<FastqPair>| {
        ids.push(c.iter().map(|p| p.id.clone()).collect::<Vec<_>>().join(","));
        Ok::<(), IoError>(())
    })
    .map_err(std::io::Error::other)?;
    assert_eq!(ids, ["r0,r1", "r2,r3", "r4"]);
    let mut calls = 0;
    let stop = for_each_paired_fastq_chunk_with_ids(&r1, &r2, 1, |_: &mut Vec<FastqPair>| {
        calls += 1;
        Err(IoError::Parse {
            path: r1.clone(),
            detail: "stop".to_owned(),
        })
    });
    assert!(stop.is_err() && calls == 1, "returns at the first error");
    let _ = (fs::remove_file(&r1), fs::remove_file(&r2));
    Ok(())
}

/// IO-2: every streaming reader must return when its consumer fails while the input still has more
/// batches than its channels hold (a reader thread blocked in `send` used to hang the caller).
#[test]
fn a_failing_consumer_never_deadlocks_a_reader() -> std::io::Result<()> {
    use pulsar_io::error::IoError;
    use pulsar_io::fastq::{
        for_each_paired_fastq_chunk_with_ids, for_each_single_fastq_chunk_with_ids,
        stream_long_fastq,
    };
    use std::fmt::Write as _;
    use std::path::Path;
    use std::sync::mpsc::channel;
    use std::time::Duration;

    type Run = fn(&Path) -> Result<(), IoError>;
    fn fail(p: &Path) -> Result<(), IoError> {
        Err(IoError::Parse {
            path: p.to_path_buf(),
            detail: "disk full".to_owned(),
        })
    }
    let runs: [(&str, Run); 3] = [
        ("single", |p| {
            for_each_single_fastq_chunk_with_ids(p, 10, |_| fail(p))
        }),
        ("paired", |p| {
            for_each_paired_fastq_chunk_with_ids(p, p, 10, |_| fail(p))
        }),
        ("long", |p| stream_long_fastq(p, 10, |_| fail(p))),
    ];
    let p = std::env::temp_dir().join(format!("pulsar_hang_{}.fq", std::process::id()));
    let text = (0..200).fold(String::new(), |mut s, i| {
        let _ = writeln!(s, "@r{i}\nACGT\n+\nIIII");
        s
    });
    fs::write(&p, text)?;
    for (name, run) in runs {
        let (tx, rx) = channel();
        let q = p.clone();
        std::thread::spawn(move || tx.send(run(&q).is_err()));
        let got = rx.recv_timeout(Duration::from_secs(20));
        assert_eq!(got, Ok(true), "{name} reader deadlocked");
    }
    fs::remove_file(&p)
}

/// Longer names went into SAM files, which `samtools` then refused ("query name too long").
#[test]
fn read_names_are_cut_to_the_254_bytes_that_sam_allows() -> std::io::Result<()> {
    use pulsar_io::fastq::{read_fastq_pairs, read_long_fastq};
    let p = std::env::temp_dir().join(format!("pulsar_name_{}.fq", std::process::id()));
    fs::write(&p, format!("@{}/1 x\nACGT\n+\nIIII\n", "n".repeat(300)))?;
    let pairs = read_fastq_pairs(&p, &p, None).map_err(std::io::Error::other)?;
    let long = read_long_fastq(&p, None).map_err(std::io::Error::other)?;
    let want = "n".repeat(254);
    assert_eq!((&pairs[0].id, &long[0].id), (&want, &want));
    // A two-byte character across the limit: cut before it, not to half of it.
    fs::write(&p, format!("@{}é\nACGT\n+\nIIII\n", "n".repeat(253)))?;
    let pairs = read_fastq_pairs(&p, &p, None).map_err(std::io::Error::other)?;
    assert_eq!(pairs[0].id, "n".repeat(253));
    // Mates whose names differ only after the cut are still not a pair.
    let p2 = p.with_extension("2.fq");
    for (path, end) in [(&p, 'a'), (&p2, 'b')] {
        fs::write(path, format!("@{}{end}\nACGT\n+\nIIII\n", "n".repeat(254)))?;
    }
    let got = read_fastq_pairs(&p, &p2, None);
    fs::remove_file(&p)?;
    fs::remove_file(&p2)?;
    assert!(got.is_err_and(|e| e.to_string().contains("mate IDs")));
    Ok(())
}
