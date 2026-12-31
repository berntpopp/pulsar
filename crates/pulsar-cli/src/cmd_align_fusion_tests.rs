use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::SpliceStrand;
use pulsar_eval::fusion_annot::FusionAnnot;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::{fs, io};

use crate::align_args::parse_align_args;
use crate::cmd_align::execute_align;

fn pseudo_random_seq(len: usize, mut x: u64) -> String {
    (0..len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            char::from(b"ACGT"[usize::try_from(x >> 62).unwrap_or(0)])
        })
        .collect()
}

fn run(args: &str) -> io::Result<()> {
    let args: Vec<String> = args.split_whitespace().map(str::to_owned).collect();
    let opts = parse_align_args(&args).map_err(io::Error::other)?;
    execute_align(&opts).map_err(io::Error::other)
}

fn records(sam: &str) -> Vec<&str> {
    sam.lines().filter(|l| !l.starts_with('@')).collect()
}

/// `chr1`/`chr2`, two chimeric reads with breakpoints jittered by a few bp (chr1:..900 or
/// ..904 joined to chr2:1500.. or 1497..), and a `plain` read.
fn write_fixture(dir: &Path) -> io::Result<(PathBuf, PathBuf)> {
    let (fa, fq) = (dir.join("ref.fa"), dir.join("reads.fq"));
    let (c1, c2) = (
        pseudo_random_seq(3000, 0x9E37),
        pseudo_random_seq(3000, 0x51ED),
    );
    fs::write(&fa, format!(">chr1\n{c1}\n>chr2\n{c2}\n"))?;
    // `chim1` has one mismatch in its `chr2` part, the supplementary record.
    let snv = if &c2[1700..1701] == "A" { "C" } else { "A" };
    let c2_part = format!("{}{snv}{}", &c2[1500..1700], &c2[1701..1900]);
    let reads = [
        ("chim1", format!("{}{c2_part}", &c1[500..900])),
        ("chim2", format!("{}{}", &c1[520..904], &c2[1497..1880])),
        ("plain", c1[1500..2300].to_owned()),
    ];
    let mut fq_txt = String::new();
    for (n, s) in &reads {
        let _ = write!(fq_txt, "@{n}\n{s}\n+\n{}\n", "I".repeat(s.len()));
    }
    fs::write(&fq, fq_txt)?;
    Ok((fa, fq))
}

#[test]
fn out_fusions_writes_tsv_row_sa_tags_and_supplementary_only_when_set() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_lr_fusion_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let (fa, fq) = write_fixture(&dir)?;
    let (base_sam, fus_sam, tsv) = (dir.join("b.sam"), dir.join("f.sam"), dir.join("f.tsv"));
    let common = format!(
        "--preset hifi --fasta {} --long {}",
        fa.display(),
        fq.display()
    );
    run(&format!("{common} -o {}", base_sam.display()))?;
    run(&format!(
        "{common} -o {} --out-fusions {}",
        fus_sam.display(),
        tsv.display()
    ))?;

    let tsv_txt = fs::read_to_string(&tsv)?;
    let rows: Vec<&str> = tsv_txt.lines().collect();
    assert_eq!(rows.len(), 2, "{tsv_txt}");
    assert_eq!(rows[0], super::FUSION_TSV_HEADER.trim_end());
    let cols: Vec<&str> = rows[1].split('\t').collect();
    assert_eq!(cols.len(), 12, "{tsv_txt}");
    assert_eq!(
        (cols[0], cols[3], cols[6], cols[7], cols[10], cols[11]),
        ("chr1", "chr2", "2", "chim1,chim2", "2", "0")
    );

    let (base, fus) = (
        fs::read_to_string(&base_sam)?,
        fs::read_to_string(&fus_sam)?,
    );
    assert!(!base.contains("SA:Z:"));
    let supp: Vec<&str> = records(&fus)
        .into_iter()
        .filter(|l| l.contains("\t2048\t") || l.contains("\t2064\t"))
        .collect();
    assert_eq!(supp.len(), 2, "{fus}");
    // Each chimeric read's primary and supplementary point at each other (chr1 <-> chr2).
    assert!(
        supp.iter()
            .all(|l| l.starts_with("chim") && l.contains("\tSA:Z:chr"))
    );
    let sa_lines = records(&fus)
        .into_iter()
        .filter(|l| l.contains("\tSA:Z:chr"));
    assert_eq!(sa_lines.count(), 4);
    // Removing what --out-fusions adds gives back the flag-less records byte for byte.
    let stripped: Vec<String> = records(&fus)
        .into_iter()
        .filter(|l| !supp.contains(l))
        .map(|l| {
            l.split('\t')
                .filter(|t| !t.starts_with("SA:Z:"))
                .collect::<Vec<_>>()
                .join("\t")
        })
        .collect();
    assert_eq!(stripped, records(&base));
    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

/// The mismatch in the `chr2` part of `chim1` is in its supplementary `NM` and its primary's `SA:Z`.
#[test]
fn supplementary_records_have_their_own_nm() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_lr_supp_nm_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let (fa, fq) = write_fixture(&dir)?;
    let (sam, tsv) = (dir.join("f.sam"), dir.join("f.tsv"));
    let [fa, fq, out, tsv] = [&fa, &fq, &sam, &tsv].map(|p| p.display());
    run(&format!(
        "--preset hifi --fasta {fa} --long {fq} -o {out} --out-fusions {tsv}"
    ))?;
    let txt = fs::read_to_string(&sam)?;
    let recs = records(&txt);
    for (k, want) in [(0, ",1;"), (1, "NM:i:1"), (2, ",0;"), (3, "NM:i:0")] {
        let has = |t: &str| t == want || (t.starts_with("SA:Z:") && t.ends_with(want));
        assert!(recs[k].split('\t').any(has), "{want}: {}", recs[k]);
    }
    fs::remove_dir_all(&dir)
}

fn revcomp(s: &str) -> String {
    let c = |b: char| match b {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    };
    s.chars().rev().map(c).collect()
}

/// `chr1`/`chr2`; fusion transcript `chr1[1000..1300) + chr2[2000..2300)` (junction at 300).
/// PE100 fragments `(name, start, len)` on it: R1 split 70/30, 50/50 (unmapped by the aligner),
/// 35/65, 26/74 and 21/79 (clip below `MIN_CLIP`, proper pair: no evidence), two spanning
/// pairs, then two plain pairs on chr1/chr2. `c1[1299] == c2[1999]`: the aligner extends the
/// chr2 part by that base, so `1299/1999` is the same junction and the 26 bp clip is 25 bp.
fn write_pe_fixture(dir: &Path) -> io::Result<()> {
    let (c1, c2) = (
        pseudo_random_seq(5000, 0x9E37),
        pseudo_random_seq(5000, 0x51ED),
    );
    fs::write(dir.join("ref.fa"), format!(">chr1\n{c1}\n>chr2\n{c2}\n"))?;
    let t = format!("{}{}", &c1[1000..1300], &c2[2000..2300]);
    let frags = [
        ("split70", &t, 230, 250),
        ("split50", &t, 250, 250),
        ("split35", &t, 265, 235),
        ("split26", &t, 274, 226),
        ("split21", &t, 279, 221),
        ("span1", &t, 120, 300),
        ("span2", &t, 150, 280),
        ("norm1", &c1, 3000, 250),
        ("norm2", &c2, 500, 300),
    ];
    let (mut r1, mut r2) = (String::new(), String::new());
    for (n, s, f, l) in frags {
        let q = "I".repeat(100);
        let _ = write!(r1, "@{n}\n{}\n+\n{q}\n", &s[f..f + 100]);
        let _ = write!(r2, "@{n}\n{}\n+\n{q}\n", revcomp(&s[f + l - 100..f + l]));
    }
    fs::write(dir.join("r1.fq"), r1)?;
    fs::write(dir.join("r2.fq"), r2)
}

#[test]
fn short_read_out_fusions_counts_split_and_spanning_fragments_sam_unchanged() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_sr_fusion_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    write_pe_fixture(&dir)?;
    let d = dir.display();
    let common = format!("--fasta {d}/ref.fa --pair {d}/r1.fq {d}/r2.fq");
    run(&format!("{common} -o {d}/b.sam"))?;
    run(&format!("{common} -o {d}/f.sam --out-fusions {d}/f.tsv"))?;
    run(&format!(
        "{common} --out-fusions {d}/g.tsv --fusion-min-reads 7"
    ))?;
    let tsv = fs::read_to_string(dir.join("f.tsv"))?;
    let rows: Vec<&str> = tsv.lines().collect();
    assert_eq!(rows.len(), 2, "{tsv}");
    assert_eq!(
        rows[1],
        "chr1\t1299\t+\tchr2\t1999\t+\t6\tsplit70,split50,split35,split26,span1,span2\t.\t.\t3\t3"
    );
    // TSV-only: the SAM is byte-identical with and without --out-fusions.
    assert_eq!(fs::read(dir.join("b.sam"))?, fs::read(dir.join("f.sam"))?);
    // 6 supporting fragments < 7: header only.
    assert_eq!(
        fs::read_to_string(dir.join("g.tsv"))?,
        super::FUSION_TSV_HEADER
    );
    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn jittered_breakpoints_collapse_into_one_row_and_min_reads_filters() {
    use pulsar_core::splicing::SpliceStrand::Forward;
    let cand = |read_idx, chrom_b, bp_a, bp_b| FusionCandidate {
        read_idx,
        chrom_a: 0,
        breakpoint_a_0b: bp_a,
        strand_a: Forward,
        chrom_b,
        breakpoint_b_0b: bp_b,
        strand_b: Forward,
        split_query_offset: 0,
        sa_tag: String::new(),
    };
    // 0-1-2 chain within 10 bp on both sides (0 and 2 are 12 bp apart: single linkage).
    let fus = [
        cand(2, 1, 912, 1505),
        cand(0, 1, 900, 1500),
        cand(1, 1, 904, 1497),
        cand(3, 1, 2000, 1500),
        cand(4, 2, 901, 1500),
    ];
    let rows = super::cluster_fusions(&fus, super::FUSION_BP_TOL, 2);
    assert_eq!(rows.len(), 1);
    let r = &rows[0];
    assert_eq!(
        (r.chrom_b, r.bp_a, r.bp_b, r.reads.clone()),
        (1, 904, 1500, vec![0, 1, 2])
    );
    assert_eq!(
        super::cluster_fusions(&fus, super::FUSION_BP_TOL, 1).len(),
        3
    );
}

fn row(a: (u8, u32, char), b: (u8, u32, char), reads: Vec<usize>) -> super::FusionRow {
    let mut split_reads = reads.clone();
    split_reads.sort_unstable();
    split_reads.dedup();
    super::FusionRow {
        chrom_a: a.0,
        bp_a: a.1,
        strand_a: a.2,
        chrom_b: b.0,
        bp_b: b.1,
        strand_b: b.2,
        reads,
        split_reads,
        cands: Vec::new(),
    }
}

#[test]
fn reciprocal_orientations_merge_into_the_larger_row() {
    let rows = [
        // Long-read cDNA: one junction from both strands (same coordinates, strands flipped).
        row((0, 900, '+'), (1, 1500, '+'), vec![0, 1, 2]),
        row((0, 902, '-'), (1, 1499, '-'), vec![3, 4]),
        // Short-read reverse complement: a/b swapped, both strands flipped.
        row((1, 1501, '-'), (0, 899, '-'), vec![9]),
        // Same breakpoints, opposite relative orientation: another junction.
        row((0, 900, '+'), (1, 1500, '-'), vec![5]),
    ];
    let merged = super::merge_reciprocal(&rows, super::FUSION_BP_TOL);
    assert_eq!(
        merged,
        vec![
            row((0, 900, '+'), (1, 1500, '+'), vec![0, 1, 2, 3, 4, 9]),
            row((0, 900, '+'), (1, 1500, '-'), vec![5]),
        ]
    );
}

#[test]
fn annotation_filters_keep_exon_joining_fusions_only() {
    use pulsar_core::quant::QuantTranscript;
    use pulsar_core::splicing::SpliceStrand::Forward;
    let tx = |gene: &str, chrom_id: u8, exons: Vec<(u32, u32)>| QuantTranscript {
        transcript_id: format!("{gene}.1"),
        gene_id: gene.to_owned(),
        gene_name: gene.to_owned(),
        chrom_id,
        strand: Forward,
        exons,
    };
    // Splice sites: A 1000/2000 (chr0), B 5000/6000 (chr1), C 2_400_000/2_401_000 (chr0),
    // D 1_500_000/1_501_000 (chr0); chr2 is chrM.
    let annot = FusionAnnot::new(
        3,
        &[
            tx("A", 0, vec![(500, 1000), (2000, 2500)]),
            tx("B", 1, vec![(4000, 5000), (6000, 7000)]),
            tx("C", 0, vec![(2_399_000, 2_400_000), (2_401_000, 2_402_000)]),
            tx("D", 0, vec![(1_499_000, 1_500_000), (1_501_000, 1_502_000)]),
            tx("M", 2, vec![(0, 500)]),
        ],
    );
    let contigs = ["chr1", "chr2", "chrM"];
    let keep = |a, b, n: usize| {
        let rows = [row(a, b, (0..n).collect())];
        super::finalize_rows(&rows, &annot, &contigs, 1).len() == 1
    };
    assert!(keep((0, 1000, '+'), (1, 6000, '+'), 2), "exon A -> exon B");
    assert!(
        keep((0, 1000, '+'), (1, 6800, '+'), 2),
        "one side at a splice site"
    );
    assert!(
        !keep((0, 700, '+'), (1, 6800, '+'), 2),
        "neither side at a splice site"
    );
    assert!(!keep((0, 1000, '+'), (0, 2000, '-'), 2), "same gene");
    assert!(
        !keep((0, 1000, '+'), (1, 9000, '+'), 2),
        "intergenic partner"
    );
    assert!(
        !keep((0, 1000, '+'), (2, 100, '+'), 2),
        "mitochondrial partner"
    );
    // Same strand within 1 Mb: both ends at splice sites, else read-through/long intron.
    assert!(keep((0, 1_500_000, '+'), (0, 2_401_000, '+'), 2));
    assert!(!keep((0, 1_500_000, '+'), (0, 2_401_500, '+'), 2));
    assert!(keep((0, 1000, '+'), (0, 1_500_800, '+'), 2), "> 1 Mb apart");
    // Reads of the antisense cDNA strand: `a` is still the 5' partner, on its gene's strand.
    let anti = [row((1, 6000, '-'), (0, 1000, '-'), vec![0, 1])];
    let sense = [row((0, 1000, '+'), (1, 6000, '+'), vec![0, 1])];
    assert_eq!(super::finalize_rows(&anti, &annot, &contigs, 1), sense);
    // Without GTF genes only the mitochondrial filter applies.
    let bare = FusionAnnot::default();
    let rows = [row((0, 700, '+'), (0, 900, '-'), vec![0])];
    assert_eq!(super::finalize_rows(&rows, &bare, &contigs, 1).len(), 1);
    // A gene in 3 calls of >= 2 reads is a hub: its calls need 5 reads.
    let hub = [
        row((0, 1000, '+'), (1, 6000, '+'), vec![0, 1]),
        row((0, 1000, '+'), (1, 6000, '-'), vec![2, 3, 4, 5, 6]),
        row((0, 1000, '+'), (0, 2_401_000, '-'), vec![7, 8]),
    ];
    let kept = super::finalize_rows(&hub, &annot, &contigs, 1);
    assert_eq!(kept, vec![hub[1].clone()]);
}

fn xorshift(x: &mut u64) -> u64 {
    *x ^= *x << 13;
    *x ^= *x >> 7;
    *x ^= *x << 17;
    *x
}

fn cand(read_idx: usize, chrom_b: u8, bp_a: u32, bp_b: u32) -> FusionCandidate {
    FusionCandidate {
        read_idx,
        chrom_a: 0,
        breakpoint_a_0b: bp_a,
        strand_a: SpliceStrand::Forward,
        chrom_b,
        breakpoint_b_0b: bp_b,
        strand_b: SpliceStrand::Forward,
        split_query_offset: 0,
        sa_tag: format!("SA:Z:{read_idx},{chrom_b},{bp_a};"),
    }
}

/// The pre-review clustering: single linkage over every candidate (no point merging).
fn cluster_reference(fus: &[FusionCandidate], min_reads: usize) -> Vec<super::FusionRow> {
    let mut rows = Vec::new();
    for chrom_b in 0..3 {
        let mut c: Vec<(u32, u32, usize)> = (fus.iter().enumerate())
            .filter(|(_, f)| f.chrom_b == chrom_b)
            .map(|(k, f)| (f.breakpoint_a_0b, f.breakpoint_b_0b, k))
            .collect();
        c.sort_unstable();
        for m in super::single_linkage(&c, super::FUSION_BP_TOL) {
            if m.len() < min_reads {
                continue;
            }
            let med = |mut v: Vec<u32>| {
                v.sort_unstable();
                v[(v.len() - 1) >> 1]
            };
            let mut reads: Vec<usize> = m.iter().map(|&k| fus[c[k].2].read_idx).collect();
            reads.sort_unstable();
            reads.dedup();
            let split_reads = reads.clone();
            rows.push(super::FusionRow {
                bp_a: med(m.iter().map(|&k| c[k].0).collect()),
                bp_b: med(m.iter().map(|&k| c[k].1).collect()),
                reads,
                split_reads,
                cands: m.iter().map(|&k| c[k].2).collect(),
                ..row((0, 0, '+'), (chrom_b, 0, '+'), Vec::new())
            });
        }
    }
    rows.sort_by_key(|r| (r.chrom_a, r.bp_a, r.chrom_b, r.bp_b));
    rows
}

#[test]
fn point_merged_clustering_equals_per_candidate_single_linkage() {
    let mut x = 0x5EED_u64;
    // Hotspots: many candidates share a breakpoint pair; others are jittered around it.
    let fus: Vec<FusionCandidate> = (0..600)
        .map(|i| {
            let r = xorshift(&mut x);
            let hot = u32::try_from(r % 4).unwrap_or(0) * 40;
            let jit =
                |s: u64| u32::try_from((r >> s) % 7).unwrap_or(0) * u32::from(r.is_multiple_of(3));
            let cb = u8::try_from((r >> 20) % 3).unwrap_or(0);
            cand(i % 97, cb, 1000 + hot + jit(8), 5000 + hot + jit(12))
        })
        .collect();
    for min_reads in [1, 2, 5] {
        let mut got = super::cluster_fusions(&fus, super::FUSION_BP_TOL, min_reads);
        for r in &mut got {
            r.cands.sort_unstable();
        }
        let mut want = cluster_reference(&fus, min_reads);
        for r in &mut want {
            r.cands.sort_unstable();
        }
        assert_eq!(got, want);
    }
}

#[test]
fn sa_tags_describe_only_candidates_of_reported_rows() {
    let fus = [
        cand(0, 1, 900, 1500), // read 0: reported (with read 1)
        cand(1, 1, 902, 1501),
        cand(0, 2, 300, 7000), // read 0's second split: a 1-read cluster, filtered
    ];
    let rows = super::cluster_fusions(&fus, super::FUSION_BP_TOL, 1);
    let rows = super::finalize_rows(&rows, &FusionAnnot::default(), &["c0", "c1", "c2"], 2);
    let kept = super::reported_candidates(fus.to_vec(), &rows);
    assert_eq!(kept, fus[..2].to_vec());
    let tags = super::sa_tags_by_read(&kept);
    assert_eq!(tags.get(&0).copied(), Some(fus[0].sa_tag.as_str()));
}

#[test]
fn windowed_discordant_matching_equals_brute_force() {
    use pulsar_eval::sr_fusion::DiscordantPair;
    let mut x = 0xD15C_u64;
    let place = |x: &mut u64| {
        let r = xorshift(x);
        let s = u32::try_from(r % 400_000).unwrap_or(0);
        (
            u8::try_from((r >> 30) % 2).unwrap_or(0),
            s,
            s + 100,
            (r >> 40).is_multiple_of(2),
        )
    };
    let disc: Vec<DiscordantPair> = (0..3000)
        .map(|frag_idx| DiscordantPair {
            frag_idx,
            mates: [place(&mut x), place(&mut x)],
        })
        .collect();
    let rows: Vec<super::FusionRow> = (0..200)
        .map(|i| {
            let r = xorshift(&mut x);
            let p = |s: u64| u32::try_from((r >> s) % 400_000).unwrap_or(0);
            let st = |s: u64| ['+', '-'][usize::from((r >> s).is_multiple_of(2))];
            let (ca, cb) = (u8::from(r.is_multiple_of(3)), u8::from(r % 5 < 3));
            row((ca, p(4), st(50)), (cb, p(24), st(51)), vec![10_000 + i])
        })
        .collect();
    let mut got = rows.clone();
    super::add_discordant(&mut got, &disc);
    let mut want = rows;
    for r in &mut want {
        r.reads.sort_unstable();
        r.reads.dedup();
    }
    let init: Vec<super::FusionRow> = want.clone();
    for d in &disc {
        let best = (init.iter().enumerate())
            .filter_map(|(i, r)| {
                super::support_dist(r, d.mates).map(|dist| (super::disc_rank(r, dist), i))
            })
            .min_by_key(|&(rank, _)| rank);
        if let Some((_, i)) = best {
            want[i].reads.push(d.frag_idx);
        }
    }
    for r in &mut want {
        r.reads.sort_unstable();
        r.reads.dedup();
    }
    assert!(want.iter().map(|r| r.reads.len()).sum::<usize>() > 2 * want.len());
    assert_eq!(got, want);
}

#[test]
fn discordant_pair_assigned_only_to_single_best_row() {
    use pulsar_eval::sr_fusion::DiscordantPair;
    let mates = [(0, 2900, 3000, false), (1, 3620, 3720, true)];
    let disc = [DiscordantPair {
        frag_idx: 100,
        mates,
    }];
    // Highest initial split-read count wins over closer or downstream rows within 100 kb.
    let mut rows = vec![
        row((0, 3088, '+'), (1, 3091, '+'), vec![4]),
        row((0, 3099, '+'), (1, 3599, '+'), vec![1, 2, 3]),
        row((0, 10_610, '+'), (1, 3612, '+'), vec![5]),
    ];
    super::add_discordant(&mut rows, &disc);
    assert_eq!(rows[0].reads, vec![4]);
    assert_eq!(rows[1].reads, vec![1, 2, 3, 100]);
    assert_eq!(rows[2].reads, vec![5]);

    // Tied initial split-read count -> smallest |bp_a - mate_a| + |bp_b - mate_b| wins.
    let mut dist_tie = vec![
        row((0, 3500, '+'), (1, 3599, '+'), vec![1]),
        row((0, 3099, '+'), (1, 3599, '+'), vec![2]),
    ];
    super::add_discordant(&mut dist_tie, &disc);
    assert_eq!(dist_tie[0].reads, vec![1]);
    assert_eq!(dist_tie[1].reads, vec![2, 100]);

    // Tied split count and tied total distance (both 30 bp) -> canonical coordinates win.
    let mut coord_tie = vec![
        row((0, 3020, '+'), (1, 3610, '+'), vec![1]),
        row((0, 3010, '+'), (1, 3600, '+'), vec![2]),
    ];
    super::add_discordant(&mut coord_tie, &disc);
    assert_eq!(coord_tie[0].reads, vec![1]);
    assert_eq!(coord_tie[1].reads, vec![2, 100]);
}

#[test]
fn bcr_abl1_canonical_isoforms_survive_while_noncanonical_shadow_merges() {
    use pulsar_core::quant::QuantTranscript;
    use pulsar_core::splicing::SpliceStrand::Forward;
    let tx = |gene: &str, chrom_id: u8, exons: Vec<(u32, u32)>| QuantTranscript {
        transcript_id: format!("{gene}.1"),
        gene_id: gene.to_owned(),
        gene_name: gene.to_owned(),
        chrom_id,
        strand: Forward,
        exons,
    };
    // BCR e13 ends at 1000, e14 ends at 1075 (75 bp apart); ABL1 a2 starts at 5000.
    let annot = FusionAnnot::new(
        2,
        &[
            tx("BCR", 0, vec![(800, 1000), (1015, 1075), (2000, 2200)]),
            tx("ABL1", 1, vec![(4000, 4200), (5000, 6000)]),
        ],
    );
    let e13a2 = row((0, 1000, '+'), (1, 5000, '+'), vec![0, 1]); // 2 reads (1:8 vs e14a2)
    let e14a2 = row((0, 1075, '+'), (1, 5000, '+'), (10..26).collect()); // 16 reads
    // Non-canonical stray-anchor shadow shifted 508 bp inside ABL1 (not at a splice site).
    let shadow_b = row((0, 1075, '+'), (1, 5508, '+'), vec![30, 31]);
    // Non-canonical shadow shifted 30 bp inside BCR e14 (not at a splice site: 30 bp from 1015/1075).
    let shadow_a = row((0, 1045, '+'), (1, 5000, '+'), vec![40, 41]);

    let merged = super::merge_sr_shadows(vec![e13a2, e14a2, shadow_b, shadow_a], &annot);
    assert_eq!(merged.len(), 2, "both canonical BCR-ABL1 isoforms survive");
    assert_eq!(
        (merged[0].bp_a, merged[0].bp_b, merged[0].reads.len()),
        (1000, 5000, 2)
    );
    assert_eq!(
        (merged[1].bp_a, merged[1].bp_b, merged[1].reads.len()),
        (1075, 5000, 20)
    );
    assert!(merged[1].reads.contains(&30) && merged[1].reads.contains(&40));
}

#[test]
fn split_and_discordant_counts_cover_split_only_disc_only_and_overlap() {
    use pulsar_eval::sr_fusion::DiscordantPair;
    use std::collections::BTreeMap;

    // Split-only (with duplicate split candidate for read 2), overlapping, and discordant-only.
    let split_only = super::cluster_fusions(
        &[
            cand(1, 1, 1000, 5000),
            cand(2, 1, 1000, 5000),
            cand(2, 1, 1001, 5000),
            cand(3, 1, 1000, 5000),
        ],
        super::FUSION_BP_TOL,
        1,
    );
    assert_eq!(
        (
            split_only[0].reads.len(),
            split_only[0].discordant_pair_count()
        ),
        (3, 0)
    );
    let mut rows = vec![
        split_only[0].clone(),
        row((0, 3000, '+'), (1, 8000, '+'), vec![4, 5]),
        row((0, 6000, '+'), (1, 12000, '+'), vec![]),
    ];
    let pair = |frag_idx, a: u32, b: u32| DiscordantPair {
        frag_idx,
        mates: [(0, a - 100, a - 10, false), (1, b + 10, b + 110, true)],
    };
    let disc = [
        pair(5, 3000, 8000),  // overlaps split read 5 on row[1]
        pair(6, 2980, 8010),  // discordant-only on row[1]
        pair(7, 2960, 8020),  // discordant-only on row[1]
        pair(8, 6000, 12000), // discordant-only on row[2] (duplicated frag)
        pair(8, 6000, 12000),
        pair(9, 5980, 12010),
    ];
    super::add_discordant(&mut rows, &disc);
    let counts: Vec<_> = rows
        .iter()
        .map(|r| {
            (
                r.reads.len(),
                r.split_read_count(),
                r.discordant_pair_count(),
            )
        })
        .collect();
    assert_eq!(counts, vec![(3, 3, 0), (4, 2, 2), (2, 0, 2)]);
    let ids: BTreeMap<usize, String> = (1..=9).map(|i| (i, format!("r{i}"))).collect();
    let tsv = super::format_fusion_tsv(&rows, &["chr1", "chr2"], &ids, &FusionAnnot::default());
    let lines: Vec<&str> = tsv.lines().collect();
    assert_eq!(
        lines,
        vec![
            "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\tsplit_reads\tdiscordant_pairs",
            "chr1\t1000\t+\tchr2\t5000\t+\t3\tr1,r2,r3\t.\t.\t3\t0",
            "chr1\t3000\t+\tchr2\t8000\t+\t4\tr4,r5,r6,r7\t.\t.\t2\t2",
            "chr1\t6000\t+\tchr2\t12000\t+\t2\tr8,r9\t.\t.\t0\t2",
        ]
    );
}

#[test]
fn reciprocal_and_shadow_merges_preserve_split_discordant_invariant() {
    use pulsar_core::quant::QuantTranscript;

    let mut rec_a = row((0, 900, '+'), (1, 1500, '+'), vec![1, 2, 10]);
    rec_a.split_reads = vec![1, 2];
    let mut rec_b = row((1, 1500, '-'), (0, 900, '-'), vec![2, 3, 10, 11]);
    rec_b.split_reads = vec![3, 10];
    let rec = super::merge_reciprocal(&[rec_a, rec_b], super::FUSION_BP_TOL);
    assert_eq!(rec.len(), 1);
    assert_eq!(
        (
            rec[0].reads.len(),
            rec[0].split_read_count(),
            rec[0].discordant_pair_count()
        ),
        (5, 4, 1)
    );

    let tx = |g: &str, chrom_id, exons| QuantTranscript {
        transcript_id: format!("{g}.1"),
        gene_id: g.to_owned(),
        gene_name: g.to_owned(),
        chrom_id,
        strand: SpliceStrand::Forward,
        exons,
    };
    let annot = FusionAnnot::new(
        2,
        &[
            tx("A", 0, vec![(800, 1000), (2000, 2200)]),
            tx("B", 1, vec![(4000, 4200), (5000, 6000)]),
        ],
    );
    let mut major = row((0, 1000, '+'), (1, 5000, '+'), vec![1, 2, 20]);
    major.split_reads = vec![1, 2];
    let mut shadow = row((0, 1000, '+'), (1, 5500, '+'), vec![2, 20, 21]);
    shadow.split_reads = vec![20];
    let sh = super::merge_sr_shadows(vec![major, shadow], &annot);
    assert_eq!(sh.len(), 1);
    assert_eq!(
        (
            sh[0].reads.len(),
            sh[0].split_read_count(),
            sh[0].discordant_pair_count()
        ),
        (4, 3, 1)
    );
}
