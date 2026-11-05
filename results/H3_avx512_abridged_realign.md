# H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `0bb948eb555b`
- **Seed / Determinism:** `ChaCha8Rng(777)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3`

### `H3` `AVX-512` Realign: 200000 reads
- Cascade: 6.8M (146.2 ns) | Scalar DP: 0.0M (61364.9 ns) | Speedup: 419.67x
- Tier-0: 85.0% | DP Oracle Parity: 2048/2048

| Metric | Value | Gate |
|---|---:|---|
| Bucketed 150-bp reads (`N`) | `200000` | — |
| AVX-512 abridged cascade throughput | `6.84 M reads/s` (`146.22 ns/read`) | — |
| Scalar banded edit/VCF DP oracle | `0.02 M reads/s` (`61364.89 ns/read`) | — |
| Speedup vs scalar banded DP | `419.67x` | `>= 30.0x` |
| Tier-0 (`u64x8` `vpshrdvq` + `vpopcntq`) exit rate | `84.98%` | `~85%` |
| Exact scalar oracle parity | `2048 / 2048` | `100%` |
