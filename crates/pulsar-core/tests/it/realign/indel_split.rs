//! `best_range_indel_split` (word-parallel) against the per-base scan it replaced.

use pulsar_core::realign::best_range_indel_split;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn ones(w: &[u64; 3], lo: usize, hi: usize) -> usize {
    (lo..hi).filter(|&p| bit(w, p)).count()
}

fn bit(w: &[u64; 3], p: usize) -> bool {
    (w[p >> 6] >> (p & 63)) & 1 != 0
}

/// The pre-optimisation per-base scan, verbatim in behaviour: the oracle.
fn reference(
    l: &[u64; 3],
    r: &[u64; 3],
    (lo, hi): (usize, usize),
    ins: usize,
) -> Option<(usize, usize)> {
    if hi > 192 {
        return None;
    }
    let b_min = lo + 4;
    let b_max = hi.checked_sub(ins + 4)?;
    if b_min > b_max {
        return None;
    }
    let mut cur = ones(l, lo, b_min) + ones(r, b_min + ins, hi);
    let (mut best_b, mut best) = (b_min, cur);
    for b in b_min..b_max {
        cur = cur + usize::from(bit(l, b)) - usize::from(bit(r, b + ins));
        if cur < best {
            (best_b, best) = (b + 1, cur);
        }
    }
    while best_b < b_max && !bit(l, best_b) && !bit(r, best_b + ins) {
        best_b += 1;
    }
    Some((best_b, best))
}

/// Error plane with a mismatch rate of about `1 / density` per base.
fn plane(rng: &mut ChaCha8Rng, density: u32) -> [u64; 3] {
    let mut w = [0u64; 3];
    for p in 0..192 {
        if rng.gen_range(0..density) == 0 {
            w[p >> 6] |= 1 << (p & 63);
        }
    }
    w
}

#[test]
fn word_parallel_split_matches_the_per_base_scan() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    for case in 0..200_000 {
        let (dl, dr) = (rng.gen_range(1..40), rng.gen_range(1..40));
        let (l, r) = (plane(&mut rng, dl), plane(&mut rng, dr));
        let hi = rng.gen_range(0..=200);
        let lo = rng.gen_range(0..=hi.min(150));
        let ins = rng.gen_range(0..=12);
        let want = reference(&l, &r, (lo, hi), ins);
        assert_eq!(
            best_range_indel_split(&l, &r, (lo, hi), ins),
            want,
            "case {case}"
        );
    }
}
