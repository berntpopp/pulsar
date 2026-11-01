# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `CHECK`
- **Scale:** `Full`
- **Git SHA:** `a65cef5`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 18.0M | Sync 4K: 67.3M | Coro 4K: 156.1M | Coro `HugePage` 2M: 143.1M
- Speedup vs SA: 8.69x | Coro vs Sync: 2.32x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `17.97 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `67.29 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `156.09 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `143.14 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `2.32x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `8.69x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
