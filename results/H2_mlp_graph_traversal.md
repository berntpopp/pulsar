# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 21.1M | Sync 4K: 55.7M | Coro 4K: 164.1M | Coro `HugePage` 2M: 174.9M
- Speedup vs SA: 8.28x | Coro vs Sync: 3.14x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `21.13 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `55.73 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `164.10 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `174.87 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `3.14x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `8.28x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
