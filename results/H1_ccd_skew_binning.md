# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `82bedbc`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 144.2M (WC) vs 74.1M (atomic)
- Zipf: 133.7M (WC) vs 36.2M (atomic) | Speedup: 3.69x | Subshards: 414

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `144.19 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `74.09 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `133.73 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `36.23 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `1.078x` | `< 1.15x` |
| Speedup vs shared `AtomicUsize` | `3.69x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `414` | `> 0` |
