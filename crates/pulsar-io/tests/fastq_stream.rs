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
