# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `a65cef5`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 133.2M (WC) vs 67.5M (atomic)
- Zipf: 112.0M (WC) vs 30.9M (atomic) | Speedup: 3.62x | Subshards: 414

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `133.20 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `67.48 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `112.00 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `30.94 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `1.189x` | `< 1.15x` |
| Speedup vs shared `AtomicUsize` | `3.62x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `414` | `> 0` |
