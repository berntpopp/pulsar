//! `splice-screen` input: the cohort's `--out-fraser` tables as screen rows.

use std::collections::BTreeMap;
use std::io::Read as _;

use pulsar_core::splicing::{
    AMBIGUOUS_UNKNOWN, Fraser2JaccardRow, PackedJunctionKey, SpliceStrand, drop_unsplit_junctions,
};
use pulsar_io::error::{IoError, open_maybe_gzip};

use super::SpliceScreenArgs;
use crate::CliError;

type Site = (u8, u32);

/// One `--out-fraser` table as screen rows; site split sums are rebuilt from the sample's rows
/// (the file has no per-site columns). When `u_donor` and `u_acceptor` columns are present they
/// populate `unsplit_donor`/`unsplit_acceptor`; legacy files fall back to `(u_nonsplit, 0)`
/// and have an unknown `n_split_ambiguous`.
pub(super) fn parse_fraser_tsv(
    text: &str,
    chroms: &mut Vec<String>,
) -> Result<Vec<Fraser2JaccardRow>, CliError> {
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
    let ambiguous = head.iter().position(|h| *h == "n_split_ambiguous");
    let cols = [
        col("chrom")?,
        col("donor_0b")?,
        col("acceptor_0b")?,
        col("strand")?,
        col("n_split")?,
        col("jaccard")?,
    ];
    let mut rows = Vec::new();
    for line in lines.filter(|l| !l.is_empty()) {
        rows.push(parse_fraser_row(line, &cols, (u_cols, ambiguous), chroms)?);
    }
    rows.sort_unstable_by_key(|r| r.key);
    rows.dedup_by_key(|r| r.key);
    fill_site_sums(&mut rows);
    Ok(rows)
}

fn parse_fraser_row(
    line: &str,
    cols: &[usize; 6],
    (u_cols, ambiguous): ((usize, Option<usize>), Option<usize>),
    chroms: &mut Vec<String>,
) -> Result<Fraser2JaccardRow, CliError> {
    let f: Vec<&str> = line.split('\t').collect();
    let at = |idx: usize| f.get(idx).copied().unwrap_or_default();
    let bad = |what: &str| CliError::InvalidArgs(format!("bad {what} in fraser row '{line}'"));
    let chr_name = at(cols[0]);
    let chrom = chroms
        .iter()
        .position(|c| c == chr_name)
        .unwrap_or_else(|| {
            chroms.push(chr_name.to_owned());
            chroms.len() - 1
        });
    let strand = match at(cols[3]) {
        "+" => SpliceStrand::Forward,
        "-" => SpliceStrand::Reverse,
        _ => SpliceStrand::Unknown,
    };
    let chrom = u8::try_from(chrom).map_err(|_| bad("chrom (more than 256 contigs)"))?;
    let u32_at = |idx: usize, what: &str| at(idx).parse::<u32>().map_err(|_| bad(what));
    let key = PackedJunctionKey::new(
        chrom,
        u32_at(cols[1], "donor_0b")?,
        u32_at(cols[2], "acceptor_0b")?,
        strand,
    )
    .ok_or_else(|| bad("junction coordinates"))?;
    let (unsplit_donor, unsplit_acceptor) = match u_cols {
        (ud, Some(ua)) => (u32_at(ud, "u_donor")?, u32_at(ua, "u_acceptor")?),
        (u_non, None) => (u32_at(u_non, "u_nonsplit")?, 0),
    };
    let split_count = u32_at(cols[4], "n_split")?;
    let ambiguous_split = match ambiguous {
        Some(i) => Some(u32_at(i, "n_split_ambiguous")?)
            .filter(|&n| n <= split_count)
            .ok_or_else(|| bad("n_split_ambiguous (more than n_split)"))?,
        None => AMBIGUOUS_UNKNOWN,
    };
    Ok(Fraser2JaccardRow {
        key,
        split_count,
        ambiguous_split,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: 0,
        acceptor_split_sum: 0,
        unsplit_donor,
        unsplit_acceptor,
        jaccard: at(cols[5]).parse().map_err(|_| bad("jaccard"))?,
    })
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

pub(super) fn load_cohort(a: &SpliceScreenArgs) -> Result<Cohort, CliError> {
    let mut chroms = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len() + a.panel.len());
    for (_, path) in a.samples.iter().chain(&a.panel) {
        let at = path.display();
        let mut reader = open_maybe_gzip(path)?;
        let mut text = String::new();
        reader
            .read_to_string(&mut text)
            .map_err(|source| IoError::File {
                path: path.clone(),
                source,
            })?;
        cohort.push(parse_fraser_tsv(&text, &mut chroms).map_err(|e| match e {
            CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
            other => other,
        })?);
    }
    drop_unsplit_junctions(&mut cohort);
    Ok((cohort, chroms))
}
