# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `33ed586`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 18.7M | Sync 4K: 66.9M | Coro 4K: 201.9M | Coro `HugePage` 2M: 230.5M
- Speedup vs SA: 12.32x | Coro vs Sync: 3.45x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `18.71 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `66.90 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `201.91 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `230.49 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `3.45x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `12.32x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
