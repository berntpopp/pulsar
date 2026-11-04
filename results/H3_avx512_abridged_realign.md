# H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b9188b9d6351`
- **Seed / Determinism:** `ChaCha8Rng(777)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3`

### `H3` `AVX-512` Realign: 200000 reads
- Cascade: 6.2M (161.7 ns) | Scalar DP: 0.0M (51039.6 ns) | Speedup: 315.63x
- Tier-0: 85.0% | DP Oracle Parity: 2048/2048

| Metric | Value | Gate |
|---|---:|---|
| Bucketed 150-bp reads (`N`) | `200000` | — |
| AVX-512 abridged cascade throughput | `6.18 M reads/s` (`161.71 ns/read`) | — |
| Scalar banded edit/VCF DP oracle | `0.02 M reads/s` (`51039.56 ns/read`) | — |
| Speedup vs scalar banded DP | `315.63x` | `>= 30.0x` |
| Tier-0 (`u64x8` `vpshrdvq` + `vpopcntq`) exit rate | `84.98%` | `~85%` |
| Exact scalar oracle parity | `2048 / 2048` | `100%` |
