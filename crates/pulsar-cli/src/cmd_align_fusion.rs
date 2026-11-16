//! Opt-in long-read fusion output for `pulsar align --long --out-fusions <tsv>` (#364): a sorted
//! breakpoint-pair TSV plus, in the SAM, reciprocal `SA:Z` tags and one supplementary (`0x800`) record.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::{fs, io};

use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::SpliceStrand;
use pulsar_eval::fusion_annot::FusionAnnot;
use pulsar_eval::sr_fusion::{DiscordantPair, MatePlace, SrFusionEvidence};

/// `--out-fusions` columns; breakpoints are 0-based (`a` = 5' partner, `b` = 3' partner), the
/// lower median over the row's reads; `read_ids` are in input order; `gene_a`/`gene_b` are the
/// GTF genes at the breakpoints (comma-joined, `.` for none).
pub(crate) const FUSION_TSV_HEADER: &str =
    "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\n";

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
#[derive(Debug, Clone, PartialEq, Eq)]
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

/// Rows of one junction seen from both strands become one: the reverse complement swaps `a`/`b`
/// (short reads, flipped strands) or, for long reads oriented to their primary, keeps the
/// coordinates and flips both strand columns (unstranded cDNA). Rows match on unordered
/// breakpoints within `tol` and the same relative orientation (`strand_a == strand_b`); the row
/// with the most reads gives the merged row's breakpoints and strands.
pub(crate) fn merge_reciprocal(rows: &[FusionRow], tol: u32) -> Vec<FusionRow> {
    let mut by_key: BTreeMap<_, Vec<(u32, u32, usize)>> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        let (mut lo, mut hi) = ((r.chrom_a, r.bp_a), (r.chrom_b, r.bp_b));
        if hi < lo {
            (lo, hi) = (hi, lo);
        }
        let key = (lo.0, hi.0, r.strand_a == r.strand_b);
        by_key.entry(key).or_default().push((lo.1, hi.1, i));
    }
    let mut out = Vec::with_capacity(rows.len());
    for mut c in by_key.into_values() {
        c.sort_unstable();
        for members in single_linkage(&c, tol) {
            let idx = members.iter().map(|&k| c[k].2);
            let Some(best) = idx
                .clone()
                .max_by_key(|&i| (rows[i].reads.len(), Reverse(i)))
            else {
                continue;
            };
            let mut reads: Vec<usize> = idx.flat_map(|i| rows[i].reads.iter().copied()).collect();
            reads.sort_unstable();
            reads.dedup();
            out.push(FusionRow {
                reads,
                ..rows[best].clone()
            });
        }
    }
    out.sort_by_key(|r| (r.chrom_a, r.bp_a, r.strand_a, r.chrom_b, r.bp_b, r.strand_b));
    out
}

/// A breakpoint this close to an annotated splice site counts as at an exon boundary (fusion
/// transcripts join exons; long-read breakpoints shift a few bp in repeats/microhomology).
const SPLICE_SITE_TOL: u32 = 10;
/// Same contig and strand closer than this is a read-through/long-intron candidate (#364).
const READ_THROUGH_BP: u32 = 1_000_000;
/// A gene in this many calls (of `>= 2` reads) is a promiscuous artefact hub (chimeric library
/// molecules, repeats) ...
const HUB_CALLS: usize = 3;
/// ... whose calls need this many reads.
const HUB_MIN_READS: usize = 5;

/// Filters of a call (#364): no mitochondrial partner and, with GTF genes, both breakpoints in
/// genes, no gene shared by the two sides, at least one breakpoint at a splice site, a same-strand
/// pair within [`READ_THROUGH_BP`] only with both at splice sites, and [`HUB_MIN_READS`] reads
/// when a side's gene is one of the `hubs`.
fn keep_fusion(r: &FusionRow, annot: &FusionAnnot, contigs: &[&str], hubs: &[usize]) -> bool {
    let mito = |c: u8| {
        let n = contigs.get(usize::from(c)).copied().unwrap_or("");
        matches!(n.strip_prefix("chr").unwrap_or(n), "M" | "MT")
    };
    if mito(r.chrom_a) || mito(r.chrom_b) {
        return false;
    }
    if annot.is_empty() {
        return true;
    }
    let (ga, gb) = (
        annot.genes_at(r.chrom_a, r.bp_a),
        annot.genes_at(r.chrom_b, r.bp_b),
    );
    if ga.is_empty() || gb.is_empty() || ga.iter().any(|g| gb.contains(g)) {
        return false;
    }
    if r.reads.len() < HUB_MIN_READS && ga.iter().chain(&gb).any(|g| hubs.binary_search(g).is_ok())
    {
        return false;
    }
    let at_site = |c: u8, p: u32| annot.splice_site_dist(c, p) <= SPLICE_SITE_TOL;
    let (sa, sb) = (at_site(r.chrom_a, r.bp_a), at_site(r.chrom_b, r.bp_b));
    let read_through = r.chrom_a == r.chrom_b
        && r.strand_a == r.strand_b
        && r.bp_a.abs_diff(r.bp_b) < READ_THROUGH_BP;
    (sa || sb) && (!read_through || (sa && sb))
}

/// Sorted genes in [`HUB_CALLS`] or more of the `rows` with `>= 2` reads.
fn hub_genes(rows: &[FusionRow], annot: &FusionAnnot) -> Vec<usize> {
    let mut calls: BTreeMap<usize, usize> = BTreeMap::new();
    for r in rows.iter().filter(|r| r.reads.len() >= 2) {
        let mut g = annot.genes_at(r.chrom_a, r.bp_a);
        g.extend(annot.genes_at(r.chrom_b, r.bp_b));
        g.sort_unstable();
        g.dedup();
        for g in g {
            *calls.entry(g).or_default() += 1;
        }
    }
    (calls.into_iter())
        .filter_map(|(g, n)| (n >= HUB_CALLS).then_some(g))
        .collect()
}

/// `rows` after [`merge_reciprocal`] and [`keep_fusion`], keeping those with `>= min_reads` reads.
pub(crate) fn finalize_rows(
    rows: &[FusionRow],
    annot: &FusionAnnot,
    contigs: &[&str],
    min_reads: usize,
) -> Vec<FusionRow> {
    let mut rows = merge_reciprocal(rows, FUSION_BP_TOL);
    let hubs = hub_genes(&rows, annot);
    rows.retain(|r| r.reads.len() >= min_reads && keep_fusion(r, annot, contigs, &hubs));
    rows
}

/// The TSV for `rows`; `ids` maps read index to read name (comma-joined in index order).
pub(crate) fn format_fusion_tsv(
    rows: &[FusionRow],
    contigs: &[&str],
    ids: &BTreeMap<usize, String>,
    annot: &FusionAnnot,
) -> String {
    let name = |c: u8| contigs.get(usize::from(c)).copied().unwrap_or("*");
    let genes = |c: u8, p: u32| {
        let g: Vec<&str> = (annot.genes_at(c, p).into_iter())
            .map(|g| annot.name(g))
            .collect();
        if g.is_empty() {
            ".".to_owned()
        } else {
            g.join(",")
        }
    };
    let mut out = FUSION_TSV_HEADER.to_owned();
    for r in rows {
        let (na, nb, n) = (name(r.chrom_a), name(r.chrom_b), r.reads.len());
        let names: Vec<&str> = r
            .reads
            .iter()
            .map(|i| ids.get(i).map_or("*", String::as_str))
            .collect();
        let (pa, sa, pb, sb, names) = (r.bp_a, r.strand_a, r.bp_b, r.strand_b, names.join(","));
        let (ga, gb) = (genes(r.chrom_a, pa), genes(r.chrom_b, pb));
        let _ = writeln!(
            out,
            "{na}\t{pa}\t{sa}\t{nb}\t{pb}\t{sb}\t{n}\t{names}\t{ga}\t{gb}"
        );
    }
    out
}

/// A discordant mate may lie this far from its breakpoint (introns between it and the junction).
const DISC_WINDOW: u32 = 100_000;

/// `true` when one mate of `mates` lies on the 5' side of the row's `a` breakpoint and the other on
/// the 3' side of `b`, each within [`DISC_WINDOW`] and oriented as a fragment of the fused transcript
/// (either strand: the `a` mate has `is_rc == minus_a`, the `b` mate `is_rc == !minus_b`).
fn supports(row: &FusionRow, [x, y]: [MatePlace; 2]) -> bool {
    let side = |(c, s, e, rc): MatePlace, (chrom, bp, minus): (u8, u32, bool), five: bool| {
        let left = five != minus; // the mate lies before `bp` on the genome
        let near = if left {
            e <= bp.saturating_add(FUSION_BP_TOL) && s.saturating_add(DISC_WINDOW) >= bp
        } else {
            s.saturating_add(FUSION_BP_TOL) >= bp && e <= bp.saturating_add(DISC_WINDOW)
        };
        c == chrom && rc == (minus == five) && near
    };
    let a = (row.chrom_a, row.bp_a, row.strand_a == '-');
    let b = (row.chrom_b, row.bp_b, row.strand_b == '-');
    (side(x, a, true) && side(y, b, false)) || (side(y, a, true) && side(x, b, false))
}

/// Short-read `--out-fusions` TSV: split-read rows (any count) plus the consistent discordant pairs,
/// counted per fragment, keeping rows with `>= min_reads` fragments.
pub(crate) fn write_sr_fusions(
    path: &Path,
    ev: &SrFusionEvidence,
    min_reads: usize,
) -> io::Result<()> {
    let mut by_contigs: BTreeMap<(u8, u8), Vec<&DiscordantPair>> = BTreeMap::new();
    for d in &ev.discordant {
        let (c0, c1) = (d.mates[0].0, d.mates[1].0);
        by_contigs
            .entry((c0.min(c1), c0.max(c1)))
            .or_default()
            .push(d);
    }
    let mut rows = cluster_fusions(&ev.splits, FUSION_BP_TOL, 1);
    for r in &mut rows {
        let key = (r.chrom_a.min(r.chrom_b), r.chrom_a.max(r.chrom_b));
        let disc = by_contigs.get(&key).map_or(&[][..], Vec::as_slice);
        let more: Vec<usize> = disc
            .iter()
            .filter(|d| supports(r, d.mates))
            .map(|d| d.frag_idx)
            .collect();
        r.reads.extend(more);
        r.reads.sort_unstable();
        r.reads.dedup(); // both mates split, or split and discordant: one fragment
    }
    let names: Vec<&str> = ev.contigs.iter().map(String::as_str).collect();
    let rows = finalize_rows(&rows, &ev.annot, &names, min_reads);
    fs::write(path, format_fusion_tsv(&rows, &names, &ev.ids, &ev.annot))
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
    fn short_read_out_fusions_counts_split_and_spanning_fragments_sam_unchanged() -> io::Result<()>
    {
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
            "chr1\t1299\t+\tchr2\t1999\t+\t6\tsplit70,split50,split35,split26,span1,span2\t.\t."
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

    fn row(a: (u8, u32, char), b: (u8, u32, char), reads: Vec<usize>) -> super::FusionRow {
        super::FusionRow {
            chrom_a: a.0,
            bp_a: a.1,
            strand_a: a.2,
            chrom_b: b.0,
            bp_b: b.1,
            strand_b: b.2,
            reads,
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
        use pulsar_eval::fusion_annot::FusionAnnot;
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
}
