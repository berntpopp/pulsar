# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `237fbaf`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 19.5M | Sync 4K: 54.0M | Coro 4K: 218.5M | Coro `HugePage` 2M: 196.6M
- Speedup vs SA: 11.20x | Coro vs Sync: 4.04x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `19.50 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `54.02 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `218.50 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `196.59 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `4.04x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `11.20x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
