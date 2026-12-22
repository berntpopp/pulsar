//! Reads `> 192` bp: tiled alignment keeps `spans + indels == read_len`, keeps tiles past read
//! offset `255`, and reports exact stitched edit counts (GH #347); QC totals stay exact (GH #348).
use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexTranscript, MateAlignment, VariantSplicedIndex,
};
use pulsar_core::coverage::CoverageSummary;
use pulsar_core::qc::QcAccumulator;
use pulsar_core::realign::{RealignTier, align_tiled_short_read, merge_tiled_mate_alignments};
use pulsar_core::seq::{PackedRead2Bit, mix64};
use pulsar_core::splicing::{AlignedSpan, SpliceStrand};

fn rand_seq(n: u64, salt: u64) -> Vec<u8> {
    (0..n)
        .map(|i| b"ACGT"[(mix64(i ^ salt) & 3) as usize])
        .collect()
}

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

fn index(seq: &[u8], exons: Vec<(u32, u32)>) -> VariantSplicedIndex {
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.to_vec(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons,
    }];
    VariantSplicedIndex::build(&ctg, &[], &txs)
}

fn query_bases(m: &MateAlignment) -> i64 {
    let sp: i64 = m
        .spans_slice()
        .iter()
        .map(|s| i64::from(s.end - s.start))
        .sum();
    let (ind, n) = m.indels_u16();
    sp - ind[..n].iter().map(|&(_, d)| i64::from(d)).sum::<i64>()
}

#[test]
fn tile_edge_intron_overhang_keeps_span_read_length_invariant() {
    let seq = rand_seq(1_200, 0x9E37_79B9);
    let idx = index(&seq, vec![(100, 350), (600, 950)]);
    let cfg = AlignConfig::default();
    for len in [250usize, 300] {
        for j in 12..len - 12 {
            if j > 250 || len - j > 350 {
                continue;
            }
            let fwd = [&seq[350 - j..350], &seq[600..600 + (len - j)]].concat();
            for (rc, read) in [(false, fwd.clone()), (true, revcomp(&fwd))] {
                let m = align_tiled_short_read(&idx, &read, &vec![b'I'; len], &cfg)
                    .unwrap_or_else(|| panic!("len={len} j={j} rc={rc} unmapped"));
                let got = (
                    m.r_start,
                    usize::from(m.r_end_u16()),
                    usize::try_from(query_bases(&m)).unwrap(),
                    m.junc_cnt,
                );
                assert_eq!(
                    got,
                    (0, len, len, 1),
                    "len={len} j={j} rc={rc} {:?}",
                    m.spans_slice()
                );
                let sp = (
                    m.spans[0].start,
                    m.spans[0].end,
                    m.spans[1].start,
                    m.spans[1].end,
                );
                let (j32, len32) = (u32::try_from(j).unwrap(), u32::try_from(len).unwrap());
                let want = (350 - j32, 350, 600, 600 + len32 - j32);
                assert_eq!(
                    (sp, m.soft_clipped, m.nm()),
                    (want, 0, 0),
                    "len={len} j={j} rc={rc}"
                );
            }
        }
    }
}

#[test]
fn tile_merge_edit_distance_matches_truth() {
    let seq = rand_seq(1_200, 0x9E37_79B9);
    let idx = index(&seq, vec![(100, 350), (600, 950)]);
    let cfg = AlignConfig::default();
    let base = seq[620..920].to_vec();
    for ps in [
        vec![120usize, 150, 180],
        vec![20, 60, 230, 270],
        vec![186, 188, 190],
        vec![185, 187, 189, 191],
    ] {
        let mut r = base.clone();
        for &p in &ps {
            r[p] = if r[p] == b'A' { b'C' } else { b'A' };
        }
        let m = align_tiled_short_read(&idx, &r, &[b'I'; 300], &cfg).unwrap();
        let k = u8::try_from(ps.len()).unwrap();
        assert_eq!(
            (
                m.r_start,
                m.r_end_u16(),
                m.soft_clipped,
                m.edit_distance,
                m.core_edits,
                m.nm()
            ),
            (0, 300, 0, k, k, k),
            "ps={ps:?} {:?}",
            m.spans_slice()
        );
    }
}

/// Variant/ASE/indel callers walk the read by `AlignedSpan::q_len` (`matched_bases`): on a
/// stitched short read it must stay the span's base length, not "bases minus mismatches".
#[test]
fn stitched_spans_keep_query_length_with_mismatches() {
    let seq = rand_seq(1_200, 0x9E37_79B9);
    let idx = index(&seq, vec![(100, 350), (600, 950)]);
    let mut fwd = [&seq[200..350], &seq[600..750]].concat();
    for p in [20usize, 60, 100, 140, 170, 230] {
        fwd[p] = if fwd[p] == b'A' { b'C' } else { b'A' };
    }
    for (rc, read) in [(false, fwd.clone()), (true, revcomp(&fwd))] {
        let m = align_tiled_short_read(&idx, &read, &[b'I'; 300], &AlignConfig::default()).unwrap();
        let q: Vec<u32> = m.spans_slice().iter().map(AlignedSpan::q_len).collect();
        assert_eq!(
            (q, m.nm()),
            (vec![150, 150], 6),
            "rc={rc} {:?}",
            m.spans_slice()
        );
    }
}

/// A true indel anywhere in the tile overlap survives stitching (CIGAR indel recall).
#[test]
fn overlap_indel_survives_stitching_at_every_offset() {
    let seq = rand_seq(3_000, 0x5151);
    let idx = index(&seq, vec![(100, 2_500)]);
    let mut bad = Vec::new();
    for (len, d) in [
        (250usize, 2i8),
        (250, 13),
        (250, -1),
        (250, -10),
        (300, 3),
        (300, -1),
        (300, -8),
    ] {
        let (k, len32) = (usize::from(d.unsigned_abs()), u32::try_from(len).unwrap());
        for off in (30..len - 30).step_by(3) {
            // d > 0: delete `d` reference bases after read offset `off`; d < 0: insert `-d` bases.
            let read = if d > 0 {
                [
                    &seq[1_000..1_000 + off],
                    &seq[1_000 + off + k..1_000 + len + k],
                ]
                .concat()
            } else {
                [
                    &seq[1_000..1_000 + off],
                    &seq[2_900..2_900 + k],
                    &seq[1_000 + off..1_000 + len - k],
                ]
                .concat()
            };
            for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
                let m = align_tiled_short_read(&idx, &r, &vec![b'I'; len], &AlignConfig::default());
                let ok = m.is_some_and(|m| {
                    let (ind, n) = m.indels_u16();
                    // `matched_bases` (`q_len`) counts the span's read bases, inserted ones included.
                    let q: u32 = m.spans_slice().iter().map(AlignedSpan::q_len).sum();
                    n == 1
                        && ind[0].1 == d
                        && usize::from(m.r_end_u16()) == len
                        && m.soft_clipped == 0
                        && q == len32
                });
                if !ok {
                    bad.push((len, d, off, rc));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:?}", bad.len());
}

/// Simulated H11 PE250 read `CASE_01:R044170/1` (`pulsar-sim`, truth `250M` at `chrX:49877553`) on
/// `GRCh38` `chrX:49877053-49878053`: the 5' tile ends in a `2I` edge artefact (v0.19.0 emitted
/// `186M2I62M`), the 3' tile aligns the overlap ungapped; the stitched read follows the 3' tile.
#[test]
fn stitched_read_drops_5p_tile_edge_insertion() {
    let r = b"\
    TGTGAGGCAGAGATGGTAACATTTGCTAGGATCTGGGTCCAGATCCACATAAGGACAAAGCATCTAAAGATTTTGGTGACACCCTCCACA\
    CGTGATTCAAAACAAAAGCATCATGTAATCAGGAAATGAATGTAAGGAAGTACAACAAAGTTCTGATTTTTCCCACGAGGACTACTTAAA\
    AAAAATCAAATGTCAAACTGTTTCTGGTATTTTTTCTTTTTTGATTTTTTGTCTTTGGTGCCTCTTCTCTGCTAGTGACATAGACTTTCC\
    TTAGTGTGCCTTTTGGGGAAGCCATCCCTGATTTCAGTAGCCCTGGAGTAAGTTGGAGTGCTGTGTCCACAGCTCTTGGTACATCTGGCC\
    CTCGGTCAGTGCAGAATAAACATTTGTTGAGTGAATGGTGACAGAGCCCTCCATTTTCAGAACACGCTGGCCTGGGCAGAGTCCAGGTGG\
    ACCTATGGGCTTCTGCAGGAAGTTGATCACTAAGTCAACAAGTTACCATGGCTAATCTTCAATGGTAGACAGTCCCAGGTACACAGAGAT\
    CTTTAGGTCTTTTTGTTGTCAGTCTGGAGGTGGGATGAGAGTATCCTCCACCCCCTCATCCATGACCTCGGTTGTTTTTAGCAGCAGCAG\
    CAGCAGCAGGATTCCTTCAGTGAGTGTGCTAGTTGCAGTTCCTCTGGTTGCAGGCCACAAAGGGCAGGCATTTATTGAAAGGATGCTGGG\
    GTGCTTCAAGGAATTGAAGCAAGAGCTGACTCAGGAAGGGTAGGGCCCAGGGCAACCCTCAGTTTTATGGGAACCACGCATCCTCCTTTC\
    AAGGGCTCCTGATTCCTGAGGCCCAACTCCTGCTGCTAACCCTAGGAGGCCTCCCCATCCCCTCCCTAGAGGAAGGGGCCAGGTGGAGAG\
    CTGATGTCCAGTGCTGAGCAAGGAGAATGTTGCTAGGGTATGTATACTCAGGCAGCACAGCCACACAAGCCAGACAGCGTGCACTAGGCT\
    ACAGCCAGCCA";
    let q =
        b"GCTAATCTTCAATGGTAGACAGTCCCAGGTACACGGAGATCTTTAGGTCTTTTTGTTGTCAGTCTGGAGGTGGGATGAGAGTATCC\
              TCCATCCCCTCATCCATGACCTCGGTTCTTTTTAGCAGCAGCAGCAGCAGCAGGATTCCTTCAGTGAGTGTGCTAGTTGCAGTC\
              CCTCTGGTTGCAGGCCACACAAGAGAGGCATTTATTGAAAGGATGCTGGGGTCTTTCAAGGAATTGAAGCAACAGCTGAC";
    let idx = index(r, vec![(0, 1_001)]);
    let m = align_tiled_short_read(&idx, q, &[b'I'; 250], &AlignConfig::default()).unwrap();
    let (ind, n) = m.indels_u16();
    let sp = m.spans_slice();
    assert_eq!(
        (
            n,
            ind[0],
            sp.len(),
            sp[0].start,
            sp[0].end,
            sp[0].q_len(),
            m.r_end_u16()
        ),
        (0, (0, 0), 1, 500, 750, 250, 250),
        "{sp:?} ed={}",
        m.edit_distance
    );
}

/// A mate holds two inline indels: a stitch that would need a third keeps the 5' tile (rest
/// soft-clipped) instead of silently dropping one and walking every later base off by its length.
#[test]
fn stitch_needing_three_indels_keeps_5p_tile() {
    let seq = rand_seq(3_000, 0x5151);
    let idx = index(&seq, vec![(100, 2_500)]);
    // 2D after read offset 30, 1I after 90 (5' tile), 3D after 200 (3' tile only).
    let read = [
        &seq[1_000..1_030],
        &seq[1_032..1_092],
        b"T",
        &seq[1_092..1_202],
        &seq[1_205..1_254],
    ]
    .concat();
    assert_eq!(read.len(), 250);
    for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
        let m = align_tiled_short_read(&idx, &r, &[b'I'; 250], &AlignConfig::default()).unwrap();
        let (r0, r1) = (usize::from(m.r_start), usize::from(m.r_end_u16()));
        let q = usize::try_from(query_bases(&m)).unwrap();
        assert_eq!(
            (r0 + q, m.indels_u16().1),
            (r1, 2),
            "rc={rc} {:?}",
            m.spans_slice()
        );
        assert!(
            m.core_edits <= 3 + 6 && r1 < 250,
            "rc={rc} core={} r_end={r1}",
            m.core_edits
        );
    }
}

#[test]
fn tiles_past_read_offset_255_are_kept() {
    let seq = rand_seq(3_000, 0x5151);
    let idx = index(&seq, vec![(100, 2_500)]);
    let cfg = AlignConfig::default();
    for len in [300usize, 400, 450, 480, 512] {
        let r = seq[1_000..1_000 + len].to_vec();
        for (rc, read) in [(false, r.clone()), (true, revcomp(&r))] {
            let m = align_tiled_short_read(&idx, &read, &vec![b'I'; len], &cfg).unwrap();
            assert_eq!(
                (
                    m.r_start,
                    usize::from(m.r_end_u16()),
                    m.soft_clipped,
                    m.edit_distance
                ),
                (0, len, 0, 0),
                "len={len} rc={rc}"
            );
            assert_eq!(
                (m.spans[0].start, m.spans[0].end),
                (1_000, 1_000 + u32::try_from(len).unwrap())
            );
        }
    }
}

/// `spans - indels == aligned read bases`, inside the read, every indel with an aligned base
/// on both sides.
fn assert_stitch_invariants(m: &MateAlignment, len: usize, ctx: &str) {
    let (rs, re) = (i64::from(m.r_start), i64::from(m.r_end_u16()));
    let (ind, n) = m.indels_u16();
    let inside = ind[..n].iter().all(|&(p, d)| {
        let ins = i64::from(d.min(0).unsigned_abs());
        rs < i64::from(p) && i64::from(p) + ins < re
    });
    let clip = usize::from(m.r_start) + len.saturating_sub(usize::from(m.r_end_u16()));
    let clip = u16::try_from(clip).unwrap_or(u16::MAX);
    let sums = query_bases(m) == re - rs && usize::from(m.r_end_u16()) <= len;
    assert!(
        inside && sums && m.soft_clipped == clip && m.spans_slice().iter().all(|s| s.end > s.start),
        "{ctx}: r={rs}..{re} len={len} clip={} {:?} {:?}",
        m.soft_clipped,
        m.spans_slice(),
        &ind[..n]
    );
}

/// A tile past read offset 255 (reads `> 447` bp) used to enter the merge with `r_start` clamped
/// to 255: indels of the tile before it were dropped and every later base compared off-diagonal.
#[test]
fn indels_survive_stitching_past_read_offset_255() {
    let seq = rand_seq(6_000, 0x5151);
    let idx = index(&seq, vec![(100, 5_900)]);
    let mut bad = Vec::new();
    for (len, step) in [
        (460usize, 7usize),
        (512, 7),
        (600, 11),
        (800, 13),
        (1_500, 37),
        (2_000, 41),
    ] {
        for (case, off) in (30..len - 30).step_by(step).enumerate() {
            let d = [1i8, -1, 3, -4, 13, -10][case % 6];
            let indel_bp = usize::from(d.unsigned_abs());
            let (at, tail) = (1_000 + off, len - off);
            let read = if d > 0 {
                [&seq[1_000..at], &seq[at + indel_bp..at + indel_bp + tail]].concat()
            } else {
                [
                    &seq[1_000..at],
                    &seq[5_000..5_000 + indel_bp],
                    &seq[at..at + tail - indel_bp],
                ]
                .concat()
            };
            for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
                let m = align_tiled_short_read(&idx, &r, &vec![b'I'; len], &AlignConfig::default())
                    .unwrap();
                assert_stitch_invariants(&m, len, &format!("len={len} off={off} d={d} rc={rc}"));
                let (ind, n) = m.indels_u16();
                let near = usize::from(ind[0].0).abs_diff(off) <= 8;
                // An inserted base can equal the reference base it displaces: `NM <= indel_bp`.
                if (n, ind[0].1, m.r_start, m.soft_clipped) != (1, d, 0, 0)
                    || !near
                    || usize::from(m.nm()) > indel_bp
                {
                    bad.push((len, off, d, rc, m.nm()));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} lost: {bad:?}", bad.len());
}

/// A read whose first aligned base lies past offset 255 used to be unmapped (`r_start` was `u8`).
/// Foreign ends of 0-700 bp around a spliced insert with a deletion, on both strands: the read maps
/// with its junction and deletion in place, and each clip ends at the foreign bases or, when the
/// tile there holds too many of them to align (clip penalty), at the next tile, `<= 111` bp inward.
#[test]
fn reads_clipped_by_more_than_255_bp_at_either_end_map() {
    let seq = rand_seq(6_000, 0x5151);
    let idx = index(&seq, vec![(100, 1_200), (3_000, 5_900)]);
    // 200 bp, an intron, 100 bp, a 2 bp deletion, 180 bp.
    let insert = [&seq[1_000..1_200], &seq[3_000..3_100], &seq[3_102..3_282]].concat();
    let foreign = rand_seq(700, 0xF0F0);
    for (lead, tail) in [
        (240usize, 0usize),
        (256, 0),
        (300, 0),
        (400, 0),
        (700, 0),
        (0, 300),
        (0, 700),
        (300, 300),
        (513, 257),
    ] {
        let read = [&foreign[..lead], &insert, &foreign[..tail]].concat();
        for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
            let ctx = format!("lead={lead} tail={tail} rc={rc}");
            let len = r.len();
            let m = align_tiled_short_read(&idx, &r, &vec![b'I'; len], &AlignConfig::default())
                .unwrap_or_else(|| panic!("{ctx}: unmapped"));
            assert_stitch_invariants(&m, len, &ctx);
            assert!(m.is_consistent(len, seq.len()), "{ctx}");
            assert_eq!(m.is_rc, rc, "{ctx}");
            let sp = m.spans_slice();
            assert_eq!((sp.len(), m.junc_cnt), (2, 1), "{ctx}");
            assert_eq!((sp[0].end, sp[1].start), (1_200, 3_000), "{ctx}");
            let (rs, re) = (usize::from(m.r_start), usize::from(m.r_end));
            // The deletion lies 300 bp into the insert.
            let at = u16::try_from(lead + 300).unwrap();
            let (ind, n) = m.indels_u16();
            assert!(
                ind[..n].iter().any(|&(p, d)| d == 2 && p.abs_diff(at) <= 4),
                "{ctx}"
            );
            let end = lead + insert.len();
            assert!(rs + 20 > lead && rs < lead + 112, "{ctx}: r_start={rs}");
            assert!(re < end + 20 && re + 112 > end, "{ctx}: r_end={re}");
        }
    }
}

/// An indel past offset 255 needs no block slot: all six blocks of the read stay.
#[test]
fn an_indel_past_offset_255_keeps_the_sixth_block() {
    let seq = rand_seq(9_000, 0x5151);
    let exons: Vec<(u32, u32)> = (0..6)
        .map(|i| (1_000 + i * 1_000, 1_100 + i * 1_000))
        .collect();
    let idx = index(&seq, exons.clone());
    let mut read: Vec<u8> = (exons.iter())
        .flat_map(|&(s, e)| seq[s as usize..e as usize].to_vec())
        .collect();
    read.drain(350..352);
    for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
        let m = align_tiled_short_read(&idx, &r, &[b'I'; 598], &AlignConfig::default()).unwrap();
        assert_stitch_invariants(&m, 598, "six blocks");
        let (ind, n) = m.indels_u16();
        let got = (m.span_cnt, m.junc_cnt, m.soft_clipped, m.nm());
        assert_eq!((got, n, ind[0].1), ((6, 5, 0, 2), 1, 2), "rc={rc} {ind:?}");
    }
    assert!(size_of::<MateAlignment>() <= 176, "copied per candidate");
}

/// Two indels in tiles past offset 255 are both kept, on both strands.
#[test]
fn two_indels_survive_stitching_past_read_offset_255() {
    let seq = rand_seq(6_000, 0x5151);
    let idx = index(&seq, vec![(100, 5_900)]);
    for (a, b, tail) in [
        (300usize, 40usize, 200usize),
        (310, 330, 400),
        (700, 600, 650),
    ] {
        // 2D after `a` bases, 1I another `b` bases later.
        let (g1, g2) = (1_002 + a, 1_002 + a + b);
        let ins = if seq[g2] == b'A' { b"C" } else { b"A" };
        let read = [
            &seq[1_000..1_000 + a],
            &seq[g1..g2],
            ins,
            &seq[g2..g2 + tail],
        ]
        .concat();
        for (rc, r) in [(false, read.clone()), (true, revcomp(&read))] {
            let len = r.len();
            let m = align_tiled_short_read(&idx, &r, &vec![b'I'; len], &AlignConfig::default())
                .unwrap();
            assert_stitch_invariants(&m, len, &format!("a={a} b={b} rc={rc}"));
            let (ind, n) = m.indels_u16();
            let got = (n, ind[0].1, ind[1].1, m.soft_clipped, m.nm());
            assert_eq!(got, (2, 2, -1, 0, 3), "a={a} b={b} rc={rc} {ind:?}");
        }
    }
}

/// Random indels (0-6 per read) in unique, tandem-repeat and many-exon sequence: a stitch that
/// cannot be placed is soft-clipped, never emitted off-diagonal.
#[test]
fn stitched_reads_stay_on_their_diagonal() {
    let mut state = 0x1D1D_u64;
    let mut below = |n: usize| {
        state = state.wrapping_add(1);
        usize::try_from(mix64(state) % (n as u64)).unwrap()
    };
    let mut seq = rand_seq(60_000, 0x7777);
    // 20 kb of tandem repeats (1-59 bp units), 30 kb onwards in short exons.
    let mut at = 10_000;
    while at < 29_000 {
        let (unit, l) = (1 + below(59), 20 + below(230));
        (at + unit..at + unit + l).for_each(|i| seq[i] = seq[i - unit]);
        at += unit + l + 50 + below(400);
    }
    let exons: Vec<(u32, u32)> = (0..90)
        .map(|i| (30_000 + i * 330, 30_100 + i * 330))
        .collect();
    let idx = index(&seq, exons.clone());
    let spliced: Vec<usize> = exons
        .iter()
        .flat_map(|&(s, e)| s as usize..e as usize)
        .collect();
    for it in 0..6_000 {
        let len = [200usize, 250, 300, 400, 480, 512, 800, 2_000][it % 8];
        let (k, span) = (below(7), len + 60);
        let path: Vec<usize> = match it % 3 {
            0 => (100..100 + span).map(|g| g + (it * 7) % 7_000).collect(),
            1 => (10_000..10_000 + span)
                .map(|g| g + (it * 13) % 17_000)
                .collect(),
            _ => spliced[(it * 5) % 6_900..][..span].to_vec(),
        };
        let (mut read, mut g) = (Vec::with_capacity(len + 60), 0);
        for _ in 0..=k {
            let run = len.div_ceil(k + 1);
            read.extend(path[g..g + run].iter().map(|&x| seq[x]));
            g += run + below(6);
            (0..below(6)).for_each(|_| read.push(b"ACGT"[below(4)]));
        }
        read.truncate(len);
        let r = if it % 2 == 0 { read } else { revcomp(&read) };
        let qual = vec![b'I'; r.len()];
        if let Some(m) = align_tiled_short_read(&idx, &r, &qual, &AlignConfig::default()) {
            assert_stitch_invariants(&m, r.len(), &format!("it={it} k={k}"));
            assert!(m.nm() <= 40, "it={it} k={k} nm={}", m.nm());
        }
    }
}

#[test]
fn stitched_alt_alleles_count_like_single_tile_mates() {
    let seq = rand_seq(1_200, 0x9E37_79B9);
    // Het H1 ALT, het H2 ALT (stored lower case, `0x20`) in the tile overlap, and a `1/1` ALT
    // (`0x80`): read offsets 30, 150, 200. Like single-tile mates (`finish_mate`), the
    // `1/1` match is a core edit (NM) but neither an ASE ALT hit nor an alignment-score edit.
    let snp = |p: usize, flag: u8| IndexSnp {
        chrom_id: 0,
        pos_0b: u32::try_from(p).unwrap(),
        alt_base: (if seq[p] == b'A' { b'C' } else { b'A' }) | flag,
    };
    let snps = [snp(650, 0), snp(770, 0x20), snp(820, 0x80)];
    let mut soft_masked = seq.clone();
    soft_masked[700..740].make_ascii_lowercase();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: soft_masked,
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &txs);
    let mut r = seq[620..920].to_vec();
    for s in &snps {
        r[s.pos_0b as usize - 620] = (s.alt_base & 0x7F).to_ascii_uppercase();
    }
    for (rc, read) in [(false, r.clone()), (true, revcomp(&r))] {
        let m = align_tiled_short_read(&idx, &read, &[b'I'; 300], &AlignConfig::default()).unwrap();
        let got = (
            m.r_end_u16(),
            m.edit_distance,
            m.core_edits,
            m.alt_matches,
            m.nm(),
        );
        assert_eq!(got, (300, 0, 1, 2, 3), "rc={rc}");
    }
}

/// A `1/2` site in the tile overlap: like in single-tile mates, either ALT counts in `NM` and costs
/// nothing in the score.
#[test]
fn stitched_reads_pay_for_neither_alt_of_a_triallelic_site() {
    let mut seq = rand_seq(1_200, 0x9E37_79B9);
    seq[770] = b'G';
    let snps = b"AT".map(|alt_base| IndexSnp {
        chrom_id: 0,
        pos_0b: 770,
        alt_base,
    });
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &[]);
    for (base, nm, score) in [(b'G', 0, 0), (b'A', 1, 0), (b'T', 1, 0), (b'C', 1, 1)] {
        let mut r = seq[620..870].to_vec();
        r[150] = base;
        for read in [r.clone(), revcomp(&r)] {
            let cfg = AlignConfig::default();
            let m = align_tiled_short_read(&idx, &read, &[b'I'; 250], &cfg).unwrap();
            let got = (m.r_end_u16(), m.nm(), m.edit_distance);
            assert_eq!(got, (250, nm, score), "{}", base as char);
        }
    }
}

/// The second tile of a 250 bp read starts 1-8 bases before the junction that skips a micro-exon.
/// Those bases may land in the micro-exon or the intron; the read is stitched in full either way.
#[test]
fn second_tile_starting_just_before_a_skip_junction_is_stitched() {
    for salt in 0..40 {
        let mut seq = rand_seq(6_000, 0x5449_4C45 + salt);
        let exons = [(500, 700), (1_800, 1_806), (3_000, 3_068), (3_200, 3_500)];
        for w in exons.windows(2) {
            seq[w[0].1..w[0].1 + 2].copy_from_slice(b"GT");
            seq[w[1].0 - 2..w[1].0].copy_from_slice(b"AG");
        }
        let v = |x: usize| u32::try_from(x).unwrap();
        let idx = index(&seq, exons.map(|(s, e)| (v(s), v(e))).to_vec());
        for before in 1..=8 {
            let left = 250 - 192 + before; // the second tile starts at 58
            let rest = 250 - left - 68;
            let read = [
                &seq[700 - left..700],
                &seq[3_000..3_068],
                &seq[3_200..3_200 + rest],
            ];
            let cfg = AlignConfig::default();
            let m = align_tiled_short_read(&idx, &read.concat(), &[b'I'; 250], &cfg).unwrap();
            let blocks: Vec<_> = m.spans_slice().iter().map(|s| (s.start, s.end)).collect();
            let want = [
                (v(700 - left), 700),
                (3_000, 3_068),
                (3_200, v(3_200 + rest)),
            ];
            assert_eq!(blocks, want, "salt {salt}, {before} bp");
            assert_eq!((m.soft_clipped, m.nm()), (0, 0), "salt {salt}, {before} bp");
        }
    }
}

/// One block from `start`, tile offsets `0..192`, with one indel (`r_pos`, `delta`).
fn tile_with_indel(start: u32, (r_pos, delta): (u8, i8)) -> MateAlignment {
    let end = (start + 192).strict_add_signed(i32::from(delta));
    let mut m = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, delta.unsigned_abs(), 0, 0),
        (0, 192),
        AlignedSpan::new(start, end, 192),
    );
    m.push_indel(r_pos, delta);
    m
}

/// Two tiles that place one deletion on either side of the cut in the middle of their overlap: the
/// middle cut keeps neither, the fallback takes the placement of the later tile.
#[test]
fn an_indel_placed_on_both_sides_of_the_cut_is_kept_once() {
    let lo = tile_with_indel(1_000, (130, 3));
    let hi = tile_with_indel(1_058, (62, 3)); // read offset 120, the cut is 125
    let m = merge_tiled_mate_alignments(lo, (58, &hi)).unwrap();
    let (inds, n) = m.indels_u16();
    assert_eq!(inds[..n], [(120, 3)]);
    assert_eq!((m.spans[0].end, m.r_end_u16()), (1_253, 250));
    assert_eq!(query_bases(&m), 250);
}

/// Tiles that disagree about an indel near their ends: the one that reads further defines the end of
/// the alignment, and one that reads no further adds nothing.
#[test]
fn the_tile_that_reads_further_defines_the_end() {
    let lo = tile_with_indel(1_000, (152, 3));
    let hi = tile_with_indel(1_008, (144, -7));
    let m = merge_tiled_mate_alignments(lo, (8, &hi)).unwrap();
    let (inds, n) = m.indels_u16();
    assert_eq!(inds[..n], [(152, -7)]);
    assert_eq!((m.spans[0].end, m.r_end_u16()), (1_193, 200));
    assert_eq!(query_bases(&m), 200);

    let mut inner = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (0, 0, 0, 0),
        (0, 133),
        AlignedSpan::new(1_008, 1_141, 133),
    );
    assert!(merge_tiled_mate_alignments(lo, (8, &inner)).is_none());
    inner.r_end = 192;
    inner.spans[0].end = 1_200;
    assert!(merge_tiled_mate_alignments(lo, (8, &inner)).is_some());
}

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
        qc.record_chunk(&[], 1, &[(None, None)], |_| {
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

/// GH #348 review: `> 192` bp mates reach QC as raw FASTQ bytes, which may be lower case.
#[test]
fn qc_long_read_counts_lower_case_bases() {
    let seq = [vec![b'a'; 125], vec![b'g'; 125]].concat();
    let qual = vec![b'I'; 250];
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let mut qc = QcAccumulator::new(1);
    qc.record_chunk(&[], 1, &[(None, None)], |_| {
        ((empty, &qual[..], Some(&seq[..])), (empty, &[][..], None))
    });
    let rep = qc.finish(&[("c1", 1_000)], &CoverageSummary::default());
    assert!(
        (rep.gc_pct - 50.0).abs() < 1e-9 && rep.n_pct.abs() < 1e-9,
        "gc={} n={}",
        rep.gc_pct,
        rep.n_pct
    );
}
