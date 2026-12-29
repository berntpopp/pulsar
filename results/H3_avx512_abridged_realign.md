# H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `0x5055_4C53_4152_0003`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3`

### `H3` `AVX-512` Realign: 200000 reads
- Cascade: 6.3M (159.9 ns) | Scalar DP: 0.0M (51819.6 ns) | Speedup: 324.11x
- Tier-0: 85.0% | DP Oracle Parity: 2048/2048

| Metric | Value | Gate |
|---|---:|---|
| Bucketed 150-bp reads (`N`) | `200000` | — |
| AVX-512 abridged cascade throughput | `6.25 M reads/s` (`159.88 ns/read`) | — |
| Scalar banded edit/VCF DP oracle | `0.02 M reads/s` (`51819.63 ns/read`) | — |
| Speedup vs scalar banded DP | `324.11x` | `>= 30.0x` |
| Tier-0 (`u64x8` `vpshrdvq` + `vpopcntq`) exit rate | `84.98%` | `~85%` |
| Exact scalar oracle parity | `2048 / 2048` | `100%` |
