//! Property test over every SAM record of a stress simulation (genes with 3-40 bp exons, indels,
//! substitutions, `0/1`, `1/1` and `1/2` SNP sites, reads of 60-300 bp, contigs ending at the last
//! exon): the CIGAR has the read's length, stays inside the contig, reproduces `NM` against the
//! reference, holds exactly the mate's junctions with their anchors, and scores no clipped base.

#![expect(
    clippy::unwrap_used,
    clippy::cast_possible_truncation,
    clippy::many_single_char_names,
    reason = "small simulated genomes, SAM field names"
)]

use pulsar_core::aligner::{
    AlignConfig, HOM_ALT_FLAG, IndexContig, IndexSnp, IndexTranscript, MateAlignment,
    VariantSplicedIndex, align_pair_mates, align_tiled_short_read,
};
use pulsar_core::seq::{PackedRead2Bit, mix64};
use pulsar_core::splicing::SpliceStrand;
use pulsar_io::fastq::FastqPair;
use pulsar_io::ga4gh::append_paired_sam_records;

struct Rng(u64);

impl Rng {
    /// Uniform in `lo..hi`.
    fn at(&mut self, lo: usize, hi: usize) -> usize {
        self.0 += 1;
        lo + usize::try_from(mix64(self.0) % (hi - lo) as u64).unwrap()
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.at(0, 4)]
    }
    fn chance(&mut self, per_mille: usize) -> bool {
        self.at(0, 1_000) < per_mille
    }
}

type Exons = Vec<(usize, usize)>;

struct Sim {
    seqs: Vec<Vec<u8>>,
    genes: Vec<(usize, Exons)>,
    snps: Vec<IndexSnp>,
    idx: VariantSplicedIndex,
}

fn gene(rng: &mut Rng, start: usize) -> Exons {
    let (mut p, mut ex) = (start, Vec::new());
    let n = rng.at(2, 10);
    for i in 0..n {
        let len = match (i, rng.at(0, 3)) {
            (0, _) => rng.at(20, 200),
            (i, _) if i == n - 1 => rng.at(120, 300),
            (_, 0) => rng.at(3, 13),
            (_, 1) => rng.at(13, 40),
            _ => rng.at(40, 250),
        };
        ex.push((p, p + len));
        p += len + rng.at(50, 1_500);
    }
    ex
}

fn sim(seed: u64) -> Sim {
    let mut rng = Rng(seed);
    let (mut seqs, mut genes, mut txs, mut snps) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for c in 0..3 {
        let (mut p, first) = (rng.at(0, 40), genes.len());
        for _ in 0..12 {
            let g = gene(&mut rng, p);
            p = g[g.len() - 1].1 + rng.at(60, 900);
            genes.push((c, g));
        }
        let last = &genes[genes.len() - 1].1;
        let len = last[last.len() - 1].1 + rng.at(0, 4); // reads reach the contig end
        let mut seq: Vec<u8> = (0..len).map(|_| rng.base()).collect();
        for (i, (_, g)) in genes[first..].iter().enumerate() {
            let fwd = i % 2 == 0;
            for w in g.windows(2) {
                let (d, a) = (w[0].1, w[1].0);
                seq[d..d + 2].copy_from_slice(if fwd { b"GT" } else { b"CT" });
                seq[a - 2..a].copy_from_slice(if fwd { b"AG" } else { b"AC" });
            }
            txs.push(IndexTranscript {
                chrom_id: u8::try_from(c).unwrap(),
                strand: [SpliceStrand::Reverse, SpliceStrand::Forward][usize::from(fwd)],
                exons: g.iter().map(|&(s, e)| (s as u32, e as u32)).collect(),
            });
        }
        for pos in (0..len).step_by(150) {
            let pos = (pos + rng.at(0, 140)).min(len - 1);
            let alt = |k: usize| {
                let i = b"ACGT".iter().position(|&b| b == seq[pos]).unwrap();
                b"ACGT"[(i + k) % 4]
            };
            let mut push = |alt_base| {
                snps.push(IndexSnp {
                    chrom_id: u8::try_from(c).unwrap(),
                    pos_0b: pos as u32,
                    alt_base,
                });
            };
            match rng.at(0, 3) {
                0 => push(alt(1)),
                1 => push(alt(1) | HOM_ALT_FLAG),
                _ => [1, 2].into_iter().for_each(|k| push(alt(k))),
            }
        }
        seqs.push(seq);
    }
    let ctgs: Vec<IndexContig> = (seqs.iter().enumerate())
        .map(|(i, s)| IndexContig {
            name: format!("c{i}"),
            seq: s.clone(),
        })
        .collect();
    let idx = VariantSplicedIndex::build(&ctgs, &snps, &txs);
    Sim {
        seqs,
        genes,
        snps,
        idx,
    }
}

/// A fragment of one gene: optional exon skip, sample alleles, then errors at one of four rates.
fn fragment(sim: &Sim, rng: &mut Rng, len: usize) -> Vec<u8> {
    let (c, exons) = &sim.genes[rng.at(0, sim.genes.len())];
    let mut exons = exons.clone();
    if exons.len() > 3 && rng.chance(300) {
        exons.remove(rng.at(1, exons.len() - 1));
    }
    let mut hap = sim.seqs[*c].clone();
    for s in sim.snps.iter().filter(|s| usize::from(s.chrom_id) == *c) {
        if rng.chance(500) {
            hap[s.pos_0b as usize] = s.alt_base & 0x7F;
        }
    }
    let tx: Vec<u8> = exons
        .iter()
        .flat_map(|&(s, e)| hap[s..e].to_vec())
        .collect();
    let start = match rng.at(0, 6) {
        0 => tx.len().saturating_sub(len),
        1 => 0,
        _ => rng.at(0, tx.len().saturating_sub(len) + 1),
    };
    let (sub, indel) = [(0, 0), (2, 1), (10, 3), (20, 8)][rng.at(0, 4)];
    let mut out = Vec::new();
    let mut src = tx[start..(start + len).min(tx.len())].iter().copied();
    while let Some(b) = src.next() {
        if rng.chance(indel) {
            let k = rng.at(1, 12);
            if rng.chance(500) {
                src.by_ref().take(k - 1).for_each(drop);
                continue;
            }
            out.extend((0..k).map(|_| rng.base()));
        }
        out.push(if rng.chance(sub) { rng.base() } else { b });
    }
    out
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    let comp = |b: &u8| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()];
    s.iter().rev().map(comp).collect()
}

/// `(length, op)` pairs of a CIGAR string.
fn parse_cigar(s: &str) -> Vec<(usize, u8)> {
    let (mut out, mut n) = (Vec::new(), 0);
    for b in s.bytes() {
        if b.is_ascii_digit() {
            n = n * 10 + usize::from(b - b'0');
        } else {
            out.push((n, b));
            n = 0;
        }
    }
    out
}

/// What a CIGAR says about a record: read and reference end, edits, bases of `M`/`I`, and each
/// junction with the read bases of its flanking blocks.
#[derive(Default)]
struct Walk {
    q: usize,
    g: usize,
    nm: usize,
    aligned: usize,
    juncs: Vec<(usize, usize)>,
    blocks: Vec<usize>,
}

fn walk(rf: &[u8], seq: &[u8], pos: usize, ops: &[(usize, u8)]) -> Result<Walk, String> {
    let mut w = Walk {
        g: pos,
        blocks: vec![0],
        ..Walk::default()
    };
    for (i, &(n, op)) in ops.iter().enumerate() {
        if n == 0 || (i > 0 && ops[i - 1].1 == op) {
            return Err("empty or repeated operation".into());
        }
        match op {
            b'M' => {
                let (Some(r), Some(s)) = (rf.get(w.g..w.g + n), seq.get(w.q..w.q + n)) else {
                    return Err("past the contig or read end".into());
                };
                w.nm += r.iter().zip(s).filter(|(a, b)| a != b).count();
                w.g += n;
            }
            b'I' => w.nm += n,
            b'D' => (w.g, w.nm) = (w.g + n, w.nm + n),
            b'N' => {
                w.juncs.push((w.g, w.g + n));
                w.blocks.push(0);
                w.g += n;
            }
            b'S' if i == 0 || i + 1 == ops.len() => w.q += n,
            _ => return Err("unexpected operation".into()),
        }
        if matches!(op, b'M' | b'I') {
            (w.q, w.aligned) = (w.q + n, w.aligned + n);
            *w.blocks.last_mut().unwrap() += n;
        }
    }
    Ok(w)
}

/// Check one mapped record against the reference and the mate it was written from.
fn check(rf: &[u8], line: &str, m: &MateAlignment) -> Result<(), String> {
    let f: Vec<&str> = line.split('\t').collect();
    let tag = |k: &str| -> i64 {
        let v = f.iter().find_map(|x| x.strip_prefix(k));
        v.and_then(|v| v.parse().ok()).unwrap_or(i64::MIN)
    };
    let pos = f[3].parse::<usize>().unwrap() - 1;
    let w = walk(rf, f[9].as_bytes(), pos, &parse_cigar(f[5]))?;
    if w.q != f[9].len() {
        return Err(format!("query length {}, read {}", w.q, f[9].len()));
    }
    if w.g != m.end_pos() as usize || w.g > rf.len() {
        return Err(format!("ends at {}, mate at {}", w.g, m.end_pos()));
    }
    if tag("NM:i:") != i64::try_from(w.nm).unwrap().min(255) {
        return Err(format!("NM:i:{}, CIGAR has {}", tag("NM:i:"), w.nm));
    }
    if tag("AS:i:") > i64::try_from(w.aligned).unwrap() {
        return Err(format!("AS:i:{} over {}", tag("AS:i:"), w.aligned));
    }
    let want: Vec<_> = (w.juncs.iter().zip(w.blocks.windows(2)))
        .map(|(&(d, a), b)| (d, a, b[0], b[1]))
        .collect();
    let got: Vec<_> = (m.junctions_slice().iter())
        .map(|j| {
            let (d, a) = (j.donor_pos as usize, j.acceptor_pos as usize);
            (
                d,
                a,
                usize::from(j.left_anchor),
                usize::from(j.right_anchor),
            )
        })
        .collect();
    if want != got {
        return Err(format!("CIGAR junctions {want:?}, mate {got:?}"));
    }
    Ok(())
}

/// Run `n` pairs of `len`-bp reads and collect `(failures, mapped, spliced with an indel)`.
fn run(seed: u64, n: usize, lens: (usize, usize)) -> (Vec<String>, usize, usize) {
    let s = sim(seed);
    let mut rng = Rng(mix64(seed));
    let cfg = AlignConfig::default();
    let (mut bad, mut mapped, mut complex) = (Vec::new(), 0, 0);
    let names: Vec<String> = (0..s.seqs.len()).map(|i| format!("c{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    for i in 0..n {
        let len = rng.at(lens.0, lens.1);
        let ins = len + rng.at(0, 200);
        let frag = fragment(&s, &mut rng, ins);
        let a = frag[..len.min(frag.len())].to_vec();
        let b = revcomp(&frag)[..len.min(frag.len())].to_vec();
        let (a, b) = if rng.chance(500) { (a, b) } else { (b, a) };
        let (qa, qb) = (vec![b'I'; a.len()], vec![b'I'; b.len()]);
        let long = a.len().max(b.len()) > 192;
        let pack = |s: &[u8], q: &[u8]| PackedRead2Bit::from_ascii(if long { &[] } else { s }, q);
        let (r1, r2) = (pack(&a, &qa), pack(&b, &qb));
        let (m1, m2) = if long {
            (
                align_tiled_short_read(&s.idx, &a, &qa, &cfg),
                align_tiled_short_read(&s.idx, &b, &qb, &cfg),
            )
        } else {
            align_pair_mates(&s.idx, &r1, &r2, &cfg)
        };
        let pair = FastqPair {
            id: format!("r{i}"),
            r1,
            r2,
            q1: qa,
            q2: qb,
            long_seqs: long.then(|| Box::new((a, b))),
        };
        let mut sam = String::new();
        append_paired_sam_records(&mut sam, &pair, (m1.as_ref(), m2.as_ref()), &names);
        for (line, m) in sam.lines().zip([m1, m2]) {
            let Some(m) = m else { continue };
            mapped += 1;
            complex += usize::from(m.junc_cnt > 0 && m.indel_delta != 0);
            if let Err(e) = check(&s.seqs[usize::from(m.chrom_id)], line, &m) {
                bad.push(format!("{e}: {line}"));
            }
        }
    }
    (bad, mapped, complex)
}

fn assert_all_consistent(n: usize, lens: (usize, usize)) {
    let (mut mapped, mut complex) = (0, 0);
    for seed in 1..=4 {
        let (bad, m, c) = run(seed << 32, n, lens);
        assert!(
            bad.is_empty(),
            "seed {seed}: {} of {m} records\n{}",
            bad.len(),
            bad[..bad.len().min(20)].join("\n")
        );
        (mapped, complex) = (mapped + m, complex + c);
    }
    assert!(
        mapped > 6 * n && complex * 10 > n,
        "too few cases: {mapped} mapped, {complex} spliced with an indel"
    );
}

#[test]
fn every_short_read_record_is_consistent() {
    assert_all_consistent(3_000, (60, 193));
}

#[test]
fn every_tiled_read_record_is_consistent() {
    assert_all_consistent(600, (193, 301));
}
