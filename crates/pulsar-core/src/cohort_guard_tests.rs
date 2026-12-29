use super::*;
use crate::outrider_qsel::std_normal;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

/// `rows x n` noise (SD 0.2) with `factors` cohort factors (loadings of SD 0.3 together); `odd(row,
/// sample)` is added.
#[expect(clippy::cast_precision_loss, reason = "small test sizes")]
fn matrix(
    (n, rows, factors): (usize, usize, usize),
    seed: u64,
    odd: impl Fn(usize, usize) -> f64,
) -> Vec<Vec<f64>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut draw = |len: usize| -> Vec<f64> { (0..len).map(|_| std_normal(&mut rng)).collect() };
    let h: Vec<Vec<f64>> = (0..n).map(|_| draw(factors)).collect();
    let scale = 0.3 / (factors as f64).sqrt();
    (0..rows)
        .map(|r| {
            let (d, noise) = (draw(factors), draw(n));
            (0..n)
                .map(|s| {
                    let shared: f64 = h[s].iter().zip(&d).map(|(a, b)| a * b * scale).sum();
                    shared + 0.2 * noise[s] + odd(r, s)
                })
                .collect()
        })
        .collect()
}

/// Shift of a failed library: 30 % of the rows, up or down.
fn shift(r: usize) -> f64 {
    match r % 20 {
        0..3 => 1.5,
        10..13 => -1.5,
        _ => 0.0,
    }
}

/// The marked groups.
fn apart(rows: &[Vec<f64>], n: usize) -> Vec<Vec<usize>> {
    samples_standing_apart(rows, n).groups
}

const NONE: Vec<Vec<usize>> = Vec::new();

#[test]
fn a_sample_no_other_sample_explains_stands_apart() {
    for (n, factors) in [(25, 8), (40, 2), (60, 15)] {
        let one = |r: usize, s: usize| if s == 7 { shift(r) } else { 0.0 };
        let x = matrix((n, 800, factors), 45, one);
        assert_eq!(apart(&x, n), [[7]], "{n} x {factors}");
        // Two different failures are both found.
        let two = |r: usize, s: usize| match s {
            3 => shift(r),
            9 => shift(r + 5),
            _ => 0.0,
        };
        let x = matrix((n, 800, factors), 46, two);
        assert_eq!(apart(&x, n), [[3], [9]], "{n} x {factors}");
    }
}

#[test]
fn libraries_that_failed_the_same_way_are_named_together_and_batches_are_not() {
    for members in [vec![4, 11], vec![0, 4, 11]] {
        let alike = |r: usize, s: usize| if members.contains(&s) { shift(r) } else { 0.0 };
        let x = matrix((40, 800, 2), 47, alike);
        assert_eq!(apart(&x, 40), [members.as_slice()]);
    }
    let batch = |r: usize, s: usize| if s < 4 { shift(r) } else { 0.0 };
    assert_eq!(apart(&matrix((40, 800, 2), 47, batch), 40), NONE);
}

/// The former guard, leverage on the leading factors alone, left normal samples out here.
#[test]
fn normal_samples_do_not_stand_apart_whatever_the_number_of_factors() {
    for n in [25, 40, 60] {
        for factors in [1, 5, 8, 12, 15] {
            for seed in 0..4 {
                let x = matrix((n, 600, factors), seed, |_, _| 0.0);
                let got = apart(&x, n);
                assert_eq!(got, NONE, "{n} samples, {factors} factors, seed {seed}");
            }
        }
    }
}

#[test]
fn a_few_lost_genes_do_not_make_a_sample_stand_apart() {
    // Six complete losses: together more variation than all the noise of the sample.
    let lost = |r: usize, s: usize| if s == 5 && r < 6 { -8.0 } else { 0.0 };
    assert_eq!(apart(&matrix((25, 800, 2), 48, lost), 25), NONE);
}

#[test]
fn samples_without_data_are_skipped_and_order_does_not_matter() {
    let mut x = matrix(
        (30, 600, 3),
        49,
        |r, s| if s == 20 { shift(r) } else { 0.0 },
    );
    for row in &mut x {
        row[2] = 0.0;
    }
    assert_eq!(apart(&x, 30), [[20]]);
    let reversed: Vec<Vec<f64>> = (x.iter())
        .map(|r| r.iter().rev().copied().collect())
        .collect();
    assert_eq!(apart(&reversed, 30), [[9]]);
    assert_eq!(apart(&x[..50], 30), NONE, "too few rows");
}

#[test]
fn inverse_times_matrix_is_identity() {
    let g = [4.0, 1.0, -2.0, 1.0, 3.0, 0.5, -2.0, 0.5, 5.0];
    let inv = inverse(&g, 3, 0.25);
    for r in 0..3 {
        for c in 0..3 {
            let dot: f64 = (0..3)
                .map(|k| (g[r * 3 + k] + if r == k { 0.25 } else { 0.0 }) * inv[k * 3 + c])
                .sum();
            assert!((dot - f64::from(u8::from(r == c))).abs() < 1e-12);
        }
    }
}

/// `n` samples of `rows` genes; the first `sets * size` are libraries of `sets` persons with `size`
/// libraries each. Between persons SD 0.3, between libraries SD 0.1.
fn replicates(n: usize, (sets, size): (usize, usize), seed: u64) -> Vec<Vec<f64>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let person = |s: usize| {
        if s < sets * size {
            s.div_euclid(size)
        } else {
            s
        }
    };
    (0..800)
        .map(|_| {
            let people: Vec<f64> = (0..n).map(|_| 0.3 * std_normal(&mut rng)).collect();
            (0..n)
                .map(|s| people[person(s)] + 0.1 * std_normal(&mut rng))
                .collect()
        })
        .collect()
}

#[test]
fn a_design_with_several_libraries_per_person_marks_nobody() {
    for (n, design) in [(40, (20, 2)), (39, (13, 3)), (100, (50, 2))] {
        let got = samples_standing_apart(&replicates(n, design, 60), n);
        assert_eq!((got.groups, got.unmarked), (NONE, n), "{n} {design:?}");
    }
}

/// While fewer than half of the samples have a twin, the median sample is one without.
#[test]
fn some_pairs_in_a_cohort_are_neither_marked_nor_a_design() {
    for (n, pairs, unmarked) in [
        (40, 1, 0),
        (40, 5, 0),
        (40, 9, 0),
        (60, 14, 0),
        (40, 12, 40),
    ] {
        let got = samples_standing_apart(&replicates(n, (pairs, 2), 61), n);
        assert_eq!(
            (got.groups, got.unmarked),
            (NONE, unmarked),
            "{n}: {pairs} pairs"
        );
    }
}

#[test]
fn a_failed_library_is_marked_in_a_cohort_with_some_pairs() {
    let mut x = replicates(40, (5, 2), 62);
    for (r, row) in x.iter_mut().enumerate() {
        row[20] += shift(r);
    }
    assert_eq!(apart(&x, 40), [[20]]);
}
