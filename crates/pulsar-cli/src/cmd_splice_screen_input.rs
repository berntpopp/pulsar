//! `splice-screen` input: the cohort's `--out-fraser` tables as screen rows.

use std::collections::BTreeMap;
use std::io::Read as _;
use std::path::Path;

use pulsar_core::index::rayon::prelude::*;
use pulsar_core::splicing::{
    AMBIGUOUS_UNKNOWN, Fraser2JaccardRow, PackedJunctionKey, SpliceStrand, drop_unsplit_junctions,
};
use pulsar_io::error::{IoError, open_maybe_gzip};

use super::SpliceScreenArgs;
use crate::CliError;
use crate::cmd_outrider::protocol::{check_cohort_protocols, detect_table_protocol};

#[path = "cmd_splice_screen_paralog.rs"]
pub(super) mod paralog;

type Site = (u8, u32);
type ParsedSample = (
    Vec<Fraser2JaccardRow>,
    BTreeMap<PackedJunctionKey, String>,
    Vec<String>,
    Option<String>,
    bool,
);

/// Loaded cohort ready for `splice-screen`, carrying deterministic paralog group metadata
/// (`PG_0001`, ...) computed pre-`drop_unsplit_junctions` (`#408`).
pub(super) struct LoadedCohort {
    pub(super) cohort: Vec<Vec<Fraser2JaccardRow>>,
    pub(super) chroms: Vec<String>,
    #[cfg_attr(
        not(test),
        expect(
            dead_code,
            reason = "post-merge wire-up into cmd_splice_screen_write.rs for trailing paralog_group column"
        )
    )]
    pub(super) paralog_groups: BTreeMap<PackedJunctionKey, String>,
}

struct FraserCols {
    core: [usize; 6],
    u_cols: (usize, Option<usize>),
    ambiguous: Option<usize>,
    paralog_group: Option<usize>,
}

/// One `--out-fraser` table as screen rows; site split sums are rebuilt from the sample's rows
/// (the file has no per-site columns). When `u_donor` and `u_acceptor` columns are present they
/// populate `unsplit_donor`/`unsplit_acceptor`; legacy files fall back to `(u_nonsplit, 0)`
/// and have an unknown `n_split_ambiguous`.
#[cfg(test)]
pub(super) fn parse_fraser_tsv(
    text: &str,
    chroms: &mut Vec<String>,
) -> Result<Vec<Fraser2JaccardRow>, CliError> {
    Ok(parse_fraser_tsv_with_groups(text, chroms)?.0)
}

fn parse_fraser_tsv_with_groups(
    text: &str,
    chroms: &mut Vec<String>,
) -> Result<(Vec<Fraser2JaccardRow>, BTreeMap<PackedJunctionKey, String>), CliError> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let col = |name: &str| {
        head.iter()
            .position(|h| *h == name)
            .ok_or_else(|| CliError::InvalidArgs(format!("fraser table lacks column '{name}'")))
    };
    let split_u = head
        .iter()
        .position(|h| *h == "u_donor")
        .zip(head.iter().position(|h| *h == "u_acceptor"));
    let u_cols = match split_u {
        Some((ud, ua)) => Ok((ud, Some(ua))),
        None => col("u_nonsplit").map(|u| (u, None)),
    }?;
    let cols = FraserCols {
        core: [
            col("chrom")?,
            col("donor_0b")?,
            col("acceptor_0b")?,
            col("strand")?,
            col("n_split")?,
            col("jaccard")?,
        ],
        u_cols,
        ambiguous: head.iter().position(|h| *h == "n_split_ambiguous"),
        paralog_group: head.iter().position(|h| *h == "paralog_group"),
    };
    let (mut rows, mut groups) = (Vec::new(), BTreeMap::new());
    for line in lines.filter(|l| !l.is_empty()) {
        let (row, pg) = parse_fraser_row(line, &cols, chroms)?;
        if let Some(label) = pg {
            groups.entry(row.key).or_insert(label);
        }
        rows.push(row);
    }
    rows.sort_unstable_by_key(|r| r.key);
    rows.dedup_by_key(|r| r.key);
    fill_site_sums(&mut rows);
    Ok((rows, groups))
}

fn parse_fraser_row(
    line: &str,
    cols: &FraserCols,
    chroms: &mut Vec<String>,
) -> Result<(Fraser2JaccardRow, Option<String>), CliError> {
    let f: Vec<&str> = line.split('\t').collect();
    let at = |idx: usize| f.get(idx).copied().unwrap_or_default();
    let bad = |what: &str| CliError::InvalidArgs(format!("bad {what} in fraser row '{line}'"));
    let chr_name = at(cols.core[0]);
    let chrom = chroms
        .iter()
        .position(|c| c == chr_name)
        .unwrap_or_else(|| {
            chroms.push(chr_name.to_owned());
            chroms.len() - 1
        });
    let strand = match at(cols.core[3]) {
        "+" => SpliceStrand::Forward,
        "-" => SpliceStrand::Reverse,
        _ => SpliceStrand::Unknown,
    };
    let chrom = u8::try_from(chrom).map_err(|_| bad("chrom (more than 256 contigs)"))?;
    let u32_at = |idx: usize, what: &str| at(idx).parse::<u32>().map_err(|_| bad(what));
    let key = PackedJunctionKey::new(
        chrom,
        u32_at(cols.core[1], "donor_0b")?,
        u32_at(cols.core[2], "acceptor_0b")?,
        strand,
    )
    .ok_or_else(|| bad("junction coordinates"))?;
    let (unsplit_donor, unsplit_acceptor) = match cols.u_cols {
        (ud, Some(ua)) => (u32_at(ud, "u_donor")?, u32_at(ua, "u_acceptor")?),
        (u_non, None) => (u32_at(u_non, "u_nonsplit")?, 0),
    };
    let split_count = u32_at(cols.core[4], "n_split")?;
    let ambiguous_split = match cols.ambiguous {
        Some(i) => Some(u32_at(i, "n_split_ambiguous")?)
            .filter(|&n| n <= split_count)
            .ok_or_else(|| bad("n_split_ambiguous (more than n_split)"))?,
        None => AMBIGUOUS_UNKNOWN,
    };
    let pg = cols
        .paralog_group
        .map(at)
        .filter(|s| !s.is_empty() && *s != "." && *s != "NA")
        .map(str::to_owned);
    let row = Fraser2JaccardRow {
        key,
        split_count,
        ambiguous_split,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: 0,
        acceptor_split_sum: 0,
        unsplit_donor,
        unsplit_acceptor,
        jaccard: at(cols.core[5]).parse().map_err(|_| bad("jaccard"))?,
    };
    Ok((row, pg))
}

fn fill_site_sums(rows: &mut [Fraser2JaccardRow]) {
    let (mut donors, mut acceptors) = (BTreeMap::<Site, u32>::new(), BTreeMap::<Site, u32>::new());
    for r in rows.iter() {
        let (c, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        let d_sum = donors.entry((c, d)).or_default();
        *d_sum = d_sum.saturating_add(r.split_count);
        let a_sum = acceptors.entry((c, a)).or_default();
        *a_sum = a_sum.saturating_add(r.split_count);
    }
    for r in rows.iter_mut() {
        let c = r.key.chrom_id();
        r.donor_split_sum = donors.get(&(c, r.key.donor_pos())).copied().unwrap_or(0);
        r.acceptor_split_sum = acceptors
            .get(&(c, r.key.acceptor_pos()))
            .copied()
            .unwrap_or(0);
    }
}

pub(super) type Cohort = (Vec<Vec<Fraser2JaccardRow>>, Vec<String>);

fn load_one_fraser(path: &Path) -> Result<ParsedSample, CliError> {
    let at = path.display();
    let mut reader = open_maybe_gzip(path)?;
    let mut text = String::new();
    reader
        .read_to_string(&mut text)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
    let proto = detect_table_protocol(&text).map_err(|e| match e {
        CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
        other => other,
    })?;
    let mut local_chroms = Vec::new();
    let (rows, groups) =
        parse_fraser_tsv_with_groups(&text, &mut local_chroms).map_err(|e| match e {
            CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
            other => other,
        })?;
    let has_groups = (text.lines().next())
        .is_some_and(|head| head.split('\t').any(|name| name == "paralog_group"));
    Ok((rows, groups, local_chroms, proto, has_groups))
}

fn remap_key(key: PackedJunctionKey, remap: &[u8]) -> PackedJunctionKey {
    let new_c = remap[usize::from(key.chrom_id())];
    PackedJunctionKey::new(new_c, key.donor_pos(), key.acceptor_pos(), key.strand()).unwrap_or(key)
}

fn remap_sample_chroms(
    path: &Path,
    rows: &mut [Fraser2JaccardRow],
    local_groups: BTreeMap<PackedJunctionKey, String>,
    local_chroms: Vec<String>,
    (chroms, explicit_groups): (&mut Vec<String>, &mut BTreeMap<PackedJunctionKey, String>),
) -> Result<(), CliError> {
    let mut remap = Vec::with_capacity(local_chroms.len());
    for name in local_chroms {
        let idx = chroms.iter().position(|c| c == &name).unwrap_or_else(|| {
            chroms.push(name);
            chroms.len() - 1
        });
        let cid = u8::try_from(idx).map_err(|_| {
            CliError::InvalidArgs(format!(
                "{}: bad chrom (more than 256 contigs across cohort)",
                path.display()
            ))
        })?;
        remap.push(cid);
    }
    if remap.iter().enumerate().any(|(i, &g)| usize::from(g) != i) {
        for r in rows.iter_mut() {
            r.key = remap_key(r.key, &remap);
        }
        rows.sort_unstable_by_key(|r| r.key);
    }
    for (k, label) in local_groups {
        explicit_groups.entry(remap_key(k, &remap)).or_insert(label);
    }
    Ok(())
}

/// Warn if only some tables (`old`) come from a version that pooled gene copies per sample.
#[expect(clippy::print_stderr, reason = "warning of the CLI command")]
fn warn_mixed_tables(old: &[&str], total: usize) {
    if let Some(first) = old.first().filter(|_| old.len() < total) {
        eprintln!(
            "pulsar splice-screen: warning: {} of {total} tables have no column 'paralog_group' \
             (older pulsar version), for example '{first}'. Near-identical genes are counted \
             differently there, which can look like an event: run align again for these samples",
            old.len()
        );
    }
}

#[cfg(test)]
pub(super) fn load_cohort_with_paralog_groups(
    a: &SpliceScreenArgs,
) -> Result<LoadedCohort, CliError> {
    load_cohort_with_paralog_groups_and_frac(a, 0.5, false)
}

pub(super) fn load_cohort_with_paralog_groups_and_frac(
    a: &SpliceScreenArgs,
    paralog_ambig_frac: f64,
    allow_mixed_protocol: bool,
) -> Result<LoadedCohort, CliError> {
    let entries: Vec<(&str, &Path)> = a
        .samples
        .iter()
        .chain(&a.panel)
        .map(|(n, p)| (n.as_str(), p.as_path()))
        .collect();
    let parsed: Vec<Result<_, CliError>> = entries
        .par_iter()
        .map(|(_, p)| load_one_fraser(p))
        .collect();
    let (mut chroms, mut explicit_groups) = (Vec::new(), BTreeMap::new());
    let mut cohort = Vec::with_capacity(entries.len());
    let mut protos = Vec::with_capacity(entries.len());
    let mut old = Vec::new();
    for ((name, path), res) in entries.into_iter().zip(parsed) {
        let (mut rows, local_groups, local_chroms, proto, has_groups) = res?;
        if !has_groups {
            old.push(name);
        }
        protos.push((name.to_owned(), proto));
        remap_sample_chroms(
            path,
            &mut rows,
            local_groups,
            local_chroms,
            (&mut chroms, &mut explicit_groups),
        )?;
        cohort.push(rows);
    }
    check_cohort_protocols(&protos, allow_mixed_protocol, "splice-screen")?;
    warn_mixed_tables(&old, cohort.len());
    let paralog_groups =
        paralog::group_cohort_paralogs_with_frac(&mut cohort, &explicit_groups, paralog_ambig_frac);
    drop_unsplit_junctions(&mut cohort);
    Ok(LoadedCohort {
        cohort,
        chroms,
        paralog_groups,
    })
}

#[cfg(test)]
pub(super) fn load_cohort(a: &SpliceScreenArgs) -> Result<Cohort, CliError> {
    load_cohort_with_frac_and_protocol(a, 0.5, false)
}

pub(super) fn load_cohort_with_frac_and_protocol(
    a: &SpliceScreenArgs,
    paralog_ambig_frac: f64,
    allow_mixed_protocol: bool,
) -> Result<Cohort, CliError> {
    let loaded =
        load_cohort_with_paralog_groups_and_frac(a, paralog_ambig_frac, allow_mixed_protocol)?;
    Ok((loaded.cohort, loaded.chroms))
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::splicing::Fraser2CohortOutlier;
    use pulsar_io::ga4gh::{build_fraser2_records, format_fraser2_tsv};
    use std::fs;
    use std::path::PathBuf;

    #[test]
    fn parallel_load_remaps_out_of_order_contigs_deterministically() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_par_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let hdr = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
        let s1 = dir.join("s1.tsv");
        let s2 = dir.join("s2.tsv");
        let _ = fs::write(
            &s1,
            format!("{hdr}chrA\t100\t200\t+\t10\t5\t0.666\nchrB\t300\t400\t+\t8\t2\t0.800\n"),
        );
        let _ = fs::write(
            &s2,
            format!("{hdr}chrB\t300\t400\t+\t12\t3\t0.800\nchrA\t100\t200\t+\t6\t4\t0.600\n"),
        );
        let args = SpliceScreenArgs {
            samples: vec![("S1".into(), s1), ("S2".into(), s2)],
            rank: vec![0, 1],
            panel: Vec::new(),
            out: PathBuf::from("o.tsv"),
            top_k: 10,
            all: false,
            bb_ae: None,
        };
        let (cohort, chroms) = load_cohort(&args).expect("load cohort");
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(chroms, ["chrA", "chrB"]);
        let keys0: Vec<_> = cohort[0].iter().map(|r| r.key).collect();
        let keys1: Vec<_> = cohort[1].iter().map(|r| r.key).collect();
        assert_eq!(keys0, keys1);
        assert_eq!(keys1[0].chrom_id(), 0);
        assert_eq!(keys1[1].chrom_id(), 1);
    }

    #[test]
    fn load_cohort_applies_paralog_groups_pre_drop_and_keeps_low_ambig_unmerged() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_pg_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let hdr = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard\tn_split_ambiguous\tparalog_group\n";
        let s1 = dir.join("s1.tsv");
        let s2 = dir.join("s2.tsv");
        // I5: 90% ambig + 0% ambig => pooled (group ~78% >= 50%), including zero-split copy2 IR.
        // I7: 25% ambig + 0% ambig => unmerged (group < 50%, c.840C>T safe).
        let _ = fs::write(
            &s1,
            format!(
                "{hdr}chr5\t5000\t6100\t+\t200\t10\t4\t0.93\t180\tSMN_I5\n\
                 chr5\t105000\t106100\t+\t0\t6\t2\t0.01\t0\tSMN_I5\n\
                 chr5\t7934\t9134\t+\t200\t5\t5\t0.95\t50\tSMN_I7\n\
                 chr5\t107934\t109134\t+\t30\t2\t1\t0.90\t0\tSMN_I7\n"
            ),
        );
        let _ = fs::write(
            &s2,
            format!(
                "{hdr}chr5\t5000\t6100\t+\t180\t8\t2\t0.95\t160\tSMN_I5\n\
                 chr5\t105000\t106100\t+\t0\t4\t1\t0.01\t0\tSMN_I5\n\
                 chr5\t7934\t9134\t+\t190\t5\t5\t0.95\t45\tSMN_I7\n\
                 chr5\t107934\t109134\t+\t25\t2\t1\t0.90\t0\tSMN_I7\n"
            ),
        );
        let args = SpliceScreenArgs {
            samples: vec![("S1".into(), s1), ("S2".into(), s2)],
            rank: vec![0, 1],
            panel: Vec::new(),
            out: PathBuf::from("o.tsv"),
            top_k: 10,
            all: false,
            bb_ae: None,
        };
        let loaded = load_cohort_with_paralog_groups(&args).expect("load cohort");
        let _ = fs::remove_dir_all(&dir);
        let i5_key = PackedJunctionKey::new(0, 5_000, 6_100, SpliceStrand::Forward).expect("k");
        assert_eq!(
            loaded.paralog_groups.get(&i5_key).map(String::as_str),
            Some("PG_0001")
        );
        assert_eq!(loaded.paralog_groups.len(), 1);
        assert_eq!(loaded.cohort[0].len(), 3, "I5 pooled + I7x2 unmerged");
        let p5 = loaded.cohort[0]
            .iter()
            .find(|r| r.key == i5_key)
            .expect("pooled I5");
        assert_eq!(
            (p5.unsplit_donor, p5.unsplit_acceptor),
            (16, 6),
            "copy2 zero-split u_donor/u_acceptor folded pre-drop_unsplit_junctions"
        );
    }

    /// An `--out-fraser` table with `(donor, acceptor, strand, split, ambiguous)` junctions.
    fn write_table(path: &Path, seq: &[u8], rows: &[(u32, u32, SpliceStrand, u32, u32)]) {
        let contig = pulsar_io::fasta::FastaContig {
            name: "c".into(),
            seq: seq.to_vec(),
        };
        let outlier = |&(d, a, strand, split_count, ambiguous_split)| Fraser2CohortOutlier {
            sample_idx: 0,
            row: Fraser2JaccardRow {
                key: PackedJunctionKey::new(0, d, a, strand).expect("key"),
                split_count,
                ambiguous_split,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: split_count,
                acceptor_split_sum: split_count,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: 1.0,
            },
            total_denom: split_count,
            cohort_mean_jaccard: 1.0,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        };
        let outliers: Vec<_> = rows.iter().map(outlier).collect();
        let recs = build_fraser2_records("s", &[contig], &outliers, &[]);
        let _ = fs::write(path, format_fraser2_tsv(&recs));
    }

    /// A gene and its inverted copy: 60% of the junction reads fit both in one sample, 40% in the
    /// other. Both samples must get the same junction, or a screen calls the switch an event.
    #[test]
    fn gene_copies_are_pooled_alike_in_every_sample() {
        let code = |i: u32| (i.pow(2).wrapping_mul(2_654_435_761) >> 30) as usize;
        let gene = (0..1_000).map(|i| b"ACGT"[code(i)]);
        let copy = (0..1_000).rev().map(|i| b"TGCA"[code(i)]);
        let seq: Vec<u8> = gene.chain(copy).collect();
        let dir = std::env::temp_dir().join(format!("pulsar_ss_copies_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let samples = [60, 40].map(|ambiguous| {
            let path = dir.join(format!("{ambiguous}.tsv"));
            let rows = [
                (200, 700, SpliceStrand::Forward, 80, ambiguous),
                (400, 600, SpliceStrand::Forward, 30, 0),
                (1_300, 1_800, SpliceStrand::Reverse, 20, 0),
            ];
            write_table(&path, &seq, &rows);
            (format!("s{ambiguous}"), path)
        });
        let args = SpliceScreenArgs {
            samples: samples.to_vec(),
            rank: vec![0, 1],
            panel: Vec::new(),
            out: PathBuf::from("o.tsv"),
            top_k: 10,
            all: false,
            bb_ae: None,
        };
        let (cohort, _) = load_cohort(&args).expect("load cohort");
        let _ = fs::remove_dir_all(&dir);
        for rows in cohort {
            let got = rows.iter().map(|r| (r.key.donor_pos(), r.split_count));
            assert_eq!(got.collect::<Vec<_>>(), [(200, 100), (400, 30)]);
        }
    }
}
