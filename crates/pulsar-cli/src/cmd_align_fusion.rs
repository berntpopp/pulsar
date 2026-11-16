//! Opt-in long-read fusion output for `pulsar align --long --out-fusions <tsv>` (#364): a sorted
//! breakpoint-pair TSV plus, in the SAM, reciprocal `SA:Z` tags and one supplementary (`0x800`) record.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use pulsar_core::aligner::IndexedChrom;
use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::SpliceStrand;

/// `--out-fusions` columns; breakpoints are 0-based (`a` = 5' partner, `b` = 3' partner), the
/// lower median over the row's reads; `read_ids` are in input order.
pub(crate) const FUSION_TSV_HEADER: &str =
    "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\n";

const fn strand_char(s: SpliceStrand) -> char {
    match s {
        SpliceStrand::Forward => '+',
        SpliceStrand::Reverse => '-',
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
    }
}

/// Breakpoints within this many bp on both sides (same contigs and strands) are one fusion call.
pub(crate) const FUSION_BP_TOL: u32 = 10;

/// One `--out-fusions` row: lower-median breakpoints of a cluster and its supporting reads.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct FusionRow {
    pub(crate) chrom_a: u8,
    pub(crate) bp_a: u32,
    pub(crate) strand_a: char,
    pub(crate) chrom_b: u8,
    pub(crate) bp_b: u32,
    pub(crate) strand_b: char,
    pub(crate) reads: Vec<usize>,
}

/// Single-linkage clusters of candidates (same contigs/strands, both breakpoints within `tol`),
/// keeping those with `>= min_reads` reads; sorted by `(chrom_a, bp_a, strand_a, chrom_b, bp_b)`.
pub(crate) fn cluster_fusions(
    fusions: &[FusionCandidate],
    tol: u32,
    min_reads: usize,
) -> Vec<FusionRow> {
    let mut by_pair: BTreeMap<_, Vec<(u32, u32, usize)>> = BTreeMap::new();
    for f in fusions {
        let (sa, sb) = (strand_char(f.strand_a), strand_char(f.strand_b));
        let bp = (f.breakpoint_a_0b, f.breakpoint_b_0b, f.read_idx);
        by_pair
            .entry((f.chrom_a, sa, f.chrom_b, sb))
            .or_default()
            .push(bp);
    }
    let mut rows = Vec::new();
    for ((chrom_a, strand_a, chrom_b, strand_b), mut c) in by_pair {
        c.sort_unstable();
        for members in single_linkage(&c, tol) {
            if members.len() < min_reads {
                continue;
            }
            let med = |mut v: Vec<u32>| {
                v.sort_unstable();
                v[(v.len() - 1) >> 1]
            };
            let bp_a = med(members.iter().map(|&k| c[k].0).collect());
            let bp_b = med(members.iter().map(|&k| c[k].1).collect());
            let mut reads: Vec<usize> = members.iter().map(|&k| c[k].2).collect();
            reads.sort_unstable();
            rows.push(FusionRow {
                chrom_a,
                bp_a,
                strand_a,
                chrom_b,
                bp_b,
                strand_b,
                reads,
            });
        }
    }
    rows.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    rows
}

/// Index groups of `c` (sorted by `.0`) linked when both coordinates differ by `<= tol`.
fn single_linkage(c: &[(u32, u32, usize)], tol: u32) -> Vec<Vec<usize>> {
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..c.len()).collect();
    for i in 0..c.len() {
        for j in i + 1..c.len() {
            if c[j].0 - c[i].0 > tol {
                break;
            }
            if c[j].1.abs_diff(c[i].1) <= tol {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a.max(b)] = a.min(b);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..c.len() {
        groups.entry(root(&mut parent, i)).or_default().push(i);
    }
    groups.into_values().collect()
}

/// The TSV for `rows`; `ids` maps read index to read name (comma-joined in index order).
pub(crate) fn format_fusion_tsv(
    rows: &[FusionRow],
    contigs: &[IndexedChrom],
    ids: &BTreeMap<usize, String>,
) -> String {
    let name = |c: u8| contigs.get(usize::from(c)).map_or("*", |c| c.name.as_str());
    let mut out = FUSION_TSV_HEADER.to_owned();
    for r in rows {
        let (na, nb, n) = (name(r.chrom_a), name(r.chrom_b), r.reads.len());
        let names: Vec<&str> = r
            .reads
            .iter()
            .map(|i| ids.get(i).map_or("*", String::as_str))
            .collect();
        let (pa, sa, pb, sb, names) = (r.bp_a, r.strand_a, r.bp_b, r.strand_b, names.join(","));
        let _ = writeln!(out, "{na}\t{pa}\t{sa}\t{nb}\t{pb}\t{sb}\t{n}\t{names}");
    }
    out
}

/// Per-read `SA:Z` tag (indexed like `reads`); empty when there are no fusion calls.
pub(crate) fn sa_tags_by_read(fusions: &[FusionCandidate], n_reads: usize) -> Vec<Option<&str>> {
    let mut tags = vec![None; if fusions.is_empty() { 0 } else { n_reads }];
    for f in fusions {
        if let Some(t) = tags.get_mut(f.read_idx) {
            *t = Some(f.sa_tag.as_str());
        }
    }
    tags
}

/// Supplementary record described by the primary's `sa_tag`, with the reciprocal `SA:Z` back to the
/// primary line. ponytail: `SEQ`/`QUAL` are `*` and the CIGAR is the detector's ungapped `SA` CIGAR.
pub(crate) fn format_supplementary(primary_line: &str, sa_tag: &str) -> Option<String> {
    let f: Vec<&str> = primary_line.split('\t').collect();
    let (qname, rname, pos, mapq, cigar) = (f.first()?, f.get(2)?, f.get(3)?, f.get(4)?, f.get(5)?);
    let flag = f.get(1)?.parse::<u16>().ok()?;
    let nm = f
        .iter()
        .find_map(|t| t.strip_prefix("NM:i:"))
        .unwrap_or("0");
    let sa = sa_tag.strip_prefix("SA:Z:")?.trim_end_matches(';');
    let s: Vec<&str> = sa.split(',').collect();
    let (chr_b, pos_b, strand_b, cig_b, mq_b) =
        (s.first()?, s.get(1)?, s.get(2)?, s.get(3)?, s.get(4)?);
    let p_strand = ['+', '-'][usize::from(flag & 0x10 != 0)];
    let s_flag = 0x800 | [0, 0x10][usize::from(*strand_b == "-")];
    Some(format!(
        "{qname}\t{s_flag}\t{chr_b}\t{pos_b}\t{mq_b}\t{cig_b}\t*\t0\t0\t*\t*\tSA:Z:{rname},{pos},{p_strand},{cigar},{mapq},{nm};"
    ))
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::path::{Path, PathBuf};
    use std::{fs, io};

    use crate::cmd_align::{execute_align, parse_align_args};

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
        let reads = [
            ("chim1", format!("{}{}", &c1[500..900], &c2[1500..1900])),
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
        assert_eq!(
            (cols[0], cols[3], cols[6], cols[7]),
            ("chr1", "chr2", "2", "chim1,chim2")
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

    #[test]
    fn jittered_breakpoints_collapse_into_one_row_and_min_reads_filters() {
        use pulsar_core::splice_refine::FusionCandidate;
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
}
