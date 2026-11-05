# H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `0bb948eb555b`
- **Seed / Determinism:** `ChaCha8Rng(2026)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

### `H2` Graph `MLP`: 1073741824 B, 1000000 probes
- SA: 22.3M | Sync 4K: 49.3M | Coro 4K: 199.6M | Coro `HugePage` 2M: 218.3M
- Speedup vs SA: 9.80x | Coro vs Sync: 4.43x | Exact Parity: true

| Metric | Value | Gate |
|---|---:|---|
| Index table footprint | `1024.00 MiB` (`1073741824` B) | `> 64 MiB` L3 |
| Seed probes (`N`) | `1000000` | — |
| Suffix-array binary search baseline | `22.27 M probes/s` | — |
| Synchronous (`MLP = 1`) 64B bucket probe | `49.28 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (4K) | `199.65 M probes/s` | — |
| 24-slot coroutine `_mm_prefetch` (`MADV_HUGEPAGE`) | `218.26 M probes/s` | — |
| Speedup (Coro+Huge2M vs Sync) | `4.43x` | `>= 2.5x` |
| Speedup (Coro+Huge2M vs SA bsearch) | `9.80x` | `>= 8.0x` |
| Exact hit-count parity (`Sync == Coro == Huge2M`) | `true` | `true` |
