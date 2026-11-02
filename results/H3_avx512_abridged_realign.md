# H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `33ed586`
- **Seed / Determinism:** `ChaCha8Rng(777)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3`

### `H3` `AVX-512` Realign: 200000 reads
- Cascade: 6.5M (153.9 ns) | Scalar DP: 0.0M (51593.0 ns) | Speedup: 335.17x
- Tier-0: 85.1% | DP Oracle Parity: 2048/2048

| Metric | Value | Gate |
|---|---:|---|
| Bucketed 150-bp reads (`N`) | `200000` | — |
| AVX-512 abridged cascade throughput | `6.50 M reads/s` (`153.93 ns/read`) | — |
| Scalar banded edit/VCF DP oracle | `0.02 M reads/s` (`51593.03 ns/read`) | — |
| Speedup vs scalar banded DP | `335.17x` | `>= 30.0x` |
| Tier-0 (`u64x8` `vpshrdvq` + `vpopcntq`) exit rate | `85.12%` | `~85%` |
| Exact scalar oracle parity | `2048 / 2048` | `100%` |
