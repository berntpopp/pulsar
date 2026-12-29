# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `0x5055_4C53_4152_0002`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 21.6M | Sync 4K: 68.5M | Coro 4K: 193.4M | Coro `HugePage` 2M: 218.6M
- Speedup vs SA: 10.12x | Coro vs Sync: 3.19x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `21.61 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `68.46 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `193.43 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `218.63 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `3.19x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `10.12x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
