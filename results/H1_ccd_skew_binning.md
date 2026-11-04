# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `21ca14e`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 137.7M (WC) vs 74.2M (atomic)
- Zipf: 167.4M (WC) vs 32.6M (atomic) | Speedup: 5.14x | Subshards: 414

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `137.69 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `74.18 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `167.38 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `32.56 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `0.823x` | `<= 1.15x` |
| Speedup vs shared `AtomicUsize` | `5.14x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `414` | `> 0` |
