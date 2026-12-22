//! Scalar-reference vs AVX-512 parity of the dense chunk probe (AGENTS.md rule 5).

use super::*;

/// Deterministic xorshift so the core crate needs no RNG dependency in unit tests.
fn next(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}

/// Records drawn from 4 tags x 4 `strobe2` values plus `EMPTY` and chain controls, so full-tag,
/// `tag25`-only, control and no-match lanes all occur.
fn random_record(s: &mut u64) -> PulsarHashRecord {
    let r = next(s);
    match r % 10 {
        0 => PulsarHashRecord::EMPTY,
        1 => {
            let (bloom, idx) = (
                u32::try_from(r >> 32).unwrap(),
                u32::try_from(r & 0xFFFF).unwrap(),
            );
            PulsarHashRecord::new_chain_bloom(bloom, idx)
        }
        _ => PulsarHashRecord::new_hit((r >> 4) & 3, ((r >> 6) & 3) as u8, r & 1 == 1, 77),
    }
}

fn random_query(s: &mut u64) -> ProbeQuery {
    let r = next(s);
    ProbeQuery::new(
        ((r & 3) << 9) | (r & !0x3FF_FFFF_FE00),
        ((r >> 2) & 3) as u8,
    )
}

#[test]
fn chunk_masks_match_scalar_reference() {
    let mut s = 0x9E37_79B9_7F4A_7C15;
    for _ in 0..20_000 {
        let records: [PulsarHashRecord; 8] = std::array::from_fn(|_| random_record(&mut s));
        let q = random_query(&mut s);
        let len = (next(&mut s) % 9) as usize;
        let scalar = tag_match_mask_scalar(&records[..len], &q);
        assert_eq!(chunk_match_mask(&records[..len], &q), scalar);
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx512f") {
            // SAFETY: `avx512f` support was verified just above.
            let chunk = unsafe { chunk_match_mask_avx512(&records[..len], &q) };
            assert_eq!(chunk, scalar);
        }
    }
}
