//! Scalar-reference parity of dense chunk probing and AVX-512 tag matching (AGENTS.md rule 5).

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
fn chunk_hits_match_scalar_reference() {
    let mut s = 0x9E37_79B9_7F4A_7C15;
    let (mut got, mut want) = (Vec::with_capacity(8), Vec::with_capacity(8));
    for _ in 0..20_000 {
        let records: [PulsarHashRecord; 8] = std::array::from_fn(|_| random_record(&mut s));
        let q = random_query(&mut s);
        let len = (next(&mut s) % 9) as usize;
        got.clear();
        want.clear();
        append_chunk_hits(&mut got, &records[..len], &q);
        let mut mask = tag_match_mask_scalar(&records[..len], &q);
        while mask != 0 {
            want.push(records[mask.trailing_zeros() as usize]);
            mask &= mask - 1;
        }
        assert_eq!(got, want);
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx512f") {
            let full_scalar = tag_match_mask_scalar(&records, &q);
            // SAFETY: `avx512f` verified above; `records` holds 8 `u64`s (64 bytes).
            let v = unsafe { core::arch::x86_64::_mm512_loadu_si512(records.as_ptr().cast()) };
            // SAFETY: `avx512f` verified above.
            let full_avx = unsafe { tag_match_mask_avx512(v, 0xFF, &q) };
            assert_eq!(full_avx, full_scalar);
        }
    }
}
