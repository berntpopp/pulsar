# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 145.1M (WC) vs 77.2M (atomic)
- Zipf: 155.3M (WC) vs 34.7M (atomic) | Speedup: 4.47x | Subshards: 417

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `145.12 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `77.21 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `155.33 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `34.75 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `0.934x` | `<= 1.15x` |
| Speedup vs shared `AtomicUsize` | `4.47x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `417` | `> 0` |
