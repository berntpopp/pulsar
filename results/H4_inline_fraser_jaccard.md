# H4 — Streaming Zero-BAM Anchor-Eroded 1D Delta & FRASER 2.0 Jaccard Engine

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `0x5055_4C53_4152_0003`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h4`

### `H4` Inline `FRASER` & `Outrigger`: 4000000 frags (321.1M/s)
- BAMs: 3 (4836 frags) | Split: true | Unsplit: true | Events: 3072 SE, 1024 MXE

| Metric | Value | Gate |
|---|---:|---|
| Synthetic PE fragments (`N`) | `4000000` | — |
| Inline 16-core tensor + Jaccard throughput | `321.11 M frags/s` | `>= 100 M frags/s` |
| Real `FRASER 2.0` clinical BAMs verified | `3` (`4836` frags) | `3` (`sample1..3.bam`) |
| Exact split-read (`n_{d,a}`) oracle parity | `true` | `true` |
| Exact eroded unsplit (`u_d, u_a`) oracle parity | `true` | `true` |
| Oracle (note of 2026-12-22) | brute-force recount of the same BAM fragments, not FRASER output | — |
| Extracted `Outrigger` `SE` / `MXE` events | `3072 SE`, `1024 MXE` | — |
