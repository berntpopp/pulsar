//! Median-of-ratios size factors of a count cohort (Anders & Huber 2010; Love 2014).

use crate::fmath;

/// Genes the size factors need at least (or half of the genes, if fewer).
const MIN_RATIO_GENES: usize = 100;

/// Median-of-ratios size factors of `n` samples over the genes (`counts[gene][sample]`) without a
/// zero count.
///
/// One shallow sample can leave hardly any gene without a zero. The genes with the fewest zeros are
/// then used, as many as needed, each ratio against the geometric mean of the gene's positive counts
/// and each sample over the genes it has reads in. A sample without any read gets factor 1.
pub(crate) fn size_factors(counts: &[&[f64]], n: usize) -> Vec<f64> {
    let zeros = |row: &[f64]| row.iter().filter(|&&c| c <= 0.0).count();
    let mut sorted: Vec<usize> = counts.iter().map(|r| zeros(r)).collect();
    sorted.sort_unstable();
    let need = MIN_RATIO_GENES.min(sorted.len().div_ceil(2));
    let max_zeros = sorted.get(need.saturating_sub(1)).copied().unwrap_or(0);
    let mut ratios = ln_ratios(counts.iter().filter(|r| zeros(r) <= max_zeros), n);
    if ratios.iter().any(Vec::is_empty) {
        ratios = ln_ratios(counts.iter(), n);
    }
    ratios.iter().map(|r| fmath::exp(median(r))).collect()
}

/// Per sample `ln(K / geometric mean of the positive counts)` of the genes it has reads in.
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn ln_ratios<'a>(genes: impl Iterator<Item = &'a &'a [f64]>, n: usize) -> Vec<Vec<f64>> {
    let mut ratios: Vec<Vec<f64>> = vec![Vec::new(); n];
    for row in genes {
        let positive = || row.iter().copied().filter(|&c| c > 0.0);
        let mean_log = positive().map(fmath::ln).sum::<f64>() / positive().count().max(1) as f64;
        for (dst, &c) in ratios.iter_mut().zip(*row) {
            if c > 0.0 {
                dst.push(fmath::ln(c) - mean_log);
            }
        }
    }
    ratios
}

pub(crate) fn median(v: &[f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    let mid = s.len() >> 1;
    if s.len() % 2 == 1 {
        s[mid]
    } else {
        f64::midpoint(s[mid - 1], s[mid])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 400 genes at depth factors `depth`; sample `s` has no reads in the genes `empty(s, g)`.
    fn genes(depth: &[f64], empty: impl Fn(usize, usize) -> bool) -> Vec<Vec<f64>> {
        (0..400)
            .map(|g| {
                let level = 20.0 * f64::from(1 + u32::try_from(g % 17).unwrap_or(0));
                (depth.iter().enumerate())
                    .map(|(s, d)| if empty(s, g) { 0.0 } else { level * d })
                    .collect()
            })
            .collect()
    }

    fn factors(rows: &[Vec<f64>], n: usize) -> Vec<f64> {
        size_factors(&rows.iter().map(Vec::as_slice).collect::<Vec<_>>(), n)
    }

    #[test]
    fn depth_is_recovered_without_a_gene_detected_in_every_sample() {
        let depth = [0.5, 1.0, 2.0, 1.0, 1.5];
        // Every gene has a zero in exactly one of the samples: the classic estimator has no gene.
        let rows = genes(&depth, |s, g| g % 5 == s);
        assert!(rows.iter().all(|r| r.contains(&0.0)));
        let sf = factors(&rows, 5);
        for (s, d) in sf.iter().zip(depth) {
            let rel = s / sf[1] / d;
            assert!((0.7..1.4).contains(&rel), "{sf:?}");
        }
        assert!(sf[2] / sf[0] > 3.0, "{sf:?}");
    }

    /// A shallow sample detects 40 of 400 genes. On those alone the factor of sample 1, which
    /// expresses exactly them three times as high, would be three times too large.
    #[test]
    fn a_shallow_sample_does_not_restrict_the_genes_to_its_own() {
        let depth = [0.05, 1.5, 1.0, 1.0, 2.0];
        let mut rows = genes(&depth, |s, g| s == 0 && g % 10 != 0);
        for row in rows.iter_mut().step_by(10) {
            row[1] *= 3.0;
        }
        let detected = rows.iter().filter(|r| !r.contains(&0.0)).count();
        assert_eq!(detected, 40);
        let sf = factors(&rows, 5);
        for (s, d) in sf.iter().zip(depth).skip(1) {
            assert!((s / sf[2] / d - 1.0).abs() < 1e-9, "{sf:?}");
        }
    }

    #[test]
    fn genes_without_a_zero_give_the_classic_median_of_ratios() {
        let depth = [0.5, 1.0, 2.0, 1.0];
        // Half of the genes are detected everywhere: only those count.
        let rows = genes(&depth, |s, g| g % 2 == 0 && s == 0);
        let geo = 1.0_f64; // geometric mean of `depth`
        for (s, d) in factors(&rows, 4).iter().zip(depth) {
            assert!((s - d / geo).abs() < 1e-12);
        }
        assert_eq!(factors(&[vec![0.0, 0.0]], 2), [1.0, 1.0]);
        assert_eq!(factors(&[], 2), [1.0, 1.0]);
    }
}
