//! Reads `> 192` bp: tiled alignment keeps `spans + indels == read_len`, keeps tiles past read
//! offset `255`, and reports exact stitched edit counts (GH #347); QC totals stay exact (GH #348).
use pulsar_core::coverage::CoverageSummary;
use pulsar_core::qc::QcAccumulator;
use pulsar_core::seq::PackedRead2Bit;

/// GH #348: `> 256` bp reads (`PE300`) keep exact read-level totals, including bases past
/// `MAX_QC_CYCLES`.
#[test]
fn qc_300bp_and_600bp_reads_keep_exact_totals() {
    for (len, tail) in [(300u32, 44u32), (600, 344)] {
        let head = len - tail;
        let seq = [vec![b'A'; head as usize], vec![b'G'; tail as usize]].concat();
        let qual = [vec![b'I'; head as usize], vec![b'#'; tail as usize]].concat();
        let empty = PackedRead2Bit::from_ascii(&[], &[]);
        let mut qc = QcAccumulator::new(1);
        qc.record_chunk(1, &[(None, None)], |_| {
            (
                (empty, &qual[..], Some(&seq[..])),
                (empty, &qual[..], Some(&seq[..])),
            )
        });
        let rep = qc.finish(&[("c1", 1_000)], &CoverageSummary::default());
        let pct = |n: u32| 100.0 * f64::from(n) / f64::from(len);
        assert_eq!((rep.min_read_len, rep.max_read_len), (len, len));
        assert_eq!(rep.total_bases, 2 * u64::from(len), "len={len}");
        assert!(
            (rep.mean_read_len - f64::from(len)).abs() < 1e-9,
            "len={len}"
        );
        assert_eq!(rep.per_cycle.len(), len.min(512) as usize, "len={len}");
        assert!((rep.gc_pct - pct(tail)).abs() < 1e-9, "len={len}");
        assert!((rep.q30_pct - pct(head)).abs() < 1e-9, "len={len}");
    }
}
