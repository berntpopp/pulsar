//! `splice-screen` output: rows, the streamed `--all` table and the (gzip) output file.

use std::fs;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::splicing::{
    AMBIGUOUS_UNKNOWN, BhPadj, CohortScreen, Fraser2CohortOutlier, Fraser2JaccardRow,
    Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
};
use pulsar_io::partial_file::PartialFile;
use pulsar_io::retry_io::RetryIo;

use super::gene::GeneCollector;

/// Shared sink for junction rows and optional `--gtf` gene-level aggregation.
pub(super) struct ScreenOut<'a, 'b, 'g> {
    pub(super) fmt: &'a RowFmt<'a>,
    pub(super) w: &'b mut dyn Write,
    pub(super) gene: Option<&'b mut GeneCollector<'g>>,
}

/// Row formatting context shared by the default and `--all` writers.
pub(super) struct RowFmt<'a> {
    pub(super) samples: &'a [(String, PathBuf)],
    /// Output position of each sample.
    pub(super) rank: &'a [usize],
    pub(super) chroms: &'a [String],
    pub(super) padj: bool,
}

/// Sample indices in output order.
pub(super) fn output_order(rank: &[usize]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..rank.len()).collect();
    order.sort_by_key(|&s| rank[s]);
    order
}

impl RowFmt<'_> {
    pub(super) fn header(&self, w: &mut dyn Write) -> io::Result<()> {
        let last = if self.padj { "padj_fdr" } else { "rank" };
        writeln!(
            w,
            "sample\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\ttotal_denom\tjaccard\tdelta_jaccard\tp_value\t{last}\tn_split_ambiguous"
        )
    }

    pub(super) fn row(
        &self,
        w: &mut dyn Write,
        c: &Fraser2CohortOutlier,
        rank: usize,
    ) -> io::Result<()> {
        let k = c.row.key;
        let strand = match k.strand() {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let chrom = self
            .chroms
            .get(usize::from(k.chrom_id()))
            .map_or("?", String::as_str);
        write!(
            w,
            "{}\t{chrom}\t{}\t{}\t{strand}\t{}\t{}\t{:.6}\t{:.6}\t{:.6e}\t",
            self.samples[c.sample_idx].0,
            k.donor_pos(),
            k.acceptor_pos(),
            c.row.split_count,
            c.total_denom,
            c.row.jaccard,
            c.delta_jaccard,
            c.p_value
        )?;
        if self.padj {
            write!(w, "{:.6e}\t", c.padj_fdr)?;
        } else {
            write!(w, "{rank}\t")?;
        }
        match c.row.ambiguous_split {
            AMBIGUOUS_UNKNOWN => writeln!(w, "NA"),
            n => writeln!(w, "{n}"),
        }
    }
}

/// The fields an `--all` row prints (48 bytes instead of the 104-byte outlier record).
struct AllCell {
    sample: u32,
    split: u32,
    ambiguous: u32,
    denom: u32,
    key: PackedJunctionKey,
    p: f64,
    jaccard: f64,
    delta: f64,
}

impl AllCell {
    fn new(c: &Fraser2CohortOutlier) -> Self {
        Self {
            sample: u32::try_from(c.sample_idx).unwrap_or(u32::MAX),
            split: c.row.split_count,
            ambiguous: c.row.ambiguous_split,
            denom: c.total_denom,
            key: c.row.key,
            p: c.p_value,
            jaccard: c.row.jaccard,
            delta: c.delta_jaccard,
        }
    }

    /// Back to an outlier record carrying every printed field.
    fn expand(&self, padj_fdr: f64) -> Fraser2CohortOutlier {
        Fraser2CohortOutlier {
            sample_idx: self.sample as usize,
            row: Fraser2JaccardRow {
                key: self.key,
                split_count: self.split,
                ambiguous_split: self.ambiguous,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: 0,
                acceptor_split_sum: 0,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: self.jaccard,
            },
            total_denom: self.denom,
            cohort_mean_jaccard: 0.0,
            delta_jaccard: self.delta,
            z_score: 0.0,
            p_value: self.p,
            padj_fdr,
        }
    }
}

/// `--all` without holding every cell: pass 1 keeps only each tested cell's `p` (BH needs the
/// whole family; one sweep), pass 2 rescores `batch` samples at a time and writes them in the materialised
/// (sample, `p`, junction) order with `padj` looked up from pass 1.
pub(super) fn write_all(
    cohort: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    out: &mut ScreenOut<'_, '_, '_>,
    batch: usize,
) -> io::Result<()> {
    let screen = CohortScreen::new(cohort, cfg);
    let (tested, p_vals) = screen.cells(|_| true, cfg.max_fdr, |c| c.p_value);
    let m = tested.max(p_vals.len());
    let bh = BhPadj::new(p_vals, m);
    let rank = out.fmt.rank;
    for samples in output_order(rank).chunks(batch) {
        let mut cells = screen
            .cells(|s| samples.contains(&s), cfg.max_fdr, AllCell::new)
            .1;
        // (sample, key) is unique, so the unstable sort is deterministic
        cells.par_sort_unstable_by(|a, b| {
            rank[a.sample as usize]
                .cmp(&rank[b.sample as usize])
                .then(a.p.total_cmp(&b.p))
                .then(a.key.cmp(&b.key))
        });
        if let Some(gene) = out.gene.as_deref_mut() {
            for block in cells.chunk_by(|a, b| a.sample == b.sample) {
                let sample_idx = block[0].sample as usize;
                let expanded: Vec<Fraser2CohortOutlier> =
                    block.iter().map(|c| c.expand(bh.padj(c.p))).collect();
                gene.observe_sample(sample_idx, &expanded);
            }
        }
        for window in cells.chunks(1 << 20) {
            let bufs: Vec<io::Result<Vec<u8>>> = window
                .par_chunks(1 << 14)
                .map(|part| {
                    let mut buf = Vec::with_capacity(part.len() * 96);
                    for c in part {
                        out.fmt.row(&mut buf, &c.expand(bh.padj(c.p)), 0)?;
                    }
                    Ok(buf)
                })
                .collect();
            for buf in bufs {
                out.w.write_all(&buf?)?;
            }
        }
    }
    Ok(())
}

/// Write through a 1 MiB buffer, gzip (fast level) when `path` ends in `.gz`; via `<path>.partial`,
/// renamed when complete, so a failed run leaves no output.
pub(super) fn with_output_err<T, E>(
    path: &Path,
    on_io: impl Fn(io::Error) -> E,
    body: impl FnOnce(&mut dyn Write) -> Result<T, E>,
) -> Result<T, E> {
    let partial = PartialFile::for_output(path).map_err(&on_io)?;
    let file = RetryIo::new(
        fs::File::create(partial.as_ref().map_or(path, PartialFile::path)).map_err(&on_io)?,
    );
    let out = if path.extension().is_some_and(|e| e == "gz") {
        let mut w = BufWriter::with_capacity(1 << 20, GzEncoder::new(file, Compression::fast()));
        let out = body(&mut w)?;
        w.into_inner()
            .map_err(|e| on_io(e.into_error()))?
            .finish()
            .map_err(&on_io)?;
        out
    } else {
        let mut w = BufWriter::with_capacity(1 << 20, file);
        let out = body(&mut w)?;
        w.flush().map_err(&on_io)?;
        out
    };
    partial
        .map_or(Ok(()), PartialFile::commit)
        .map_err(&on_io)?;
    Ok(out)
}

/// [`with_output_err`] specialized to [`io::Result`].
#[cfg(test)]
pub(super) fn with_output<T>(
    path: &Path,
    body: impl FnOnce(&mut dyn Write) -> io::Result<T>,
) -> io::Result<T> {
    with_output_err(path, |e| e, body)
}
