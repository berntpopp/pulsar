# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `21ca14e`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 21.5M | Sync 4K: 73.2M | Coro 4K: 208.0M | Coro `HugePage` 2M: 221.4M
- Speedup vs SA: 10.30x | Coro vs Sync: 3.03x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `21.50 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `73.18 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `207.97 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `221.38 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `3.03x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `10.30x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
