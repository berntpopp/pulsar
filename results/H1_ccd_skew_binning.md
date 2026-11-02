# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `237fbaf`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 143.8M (WC) vs 77.5M (atomic)
- Zipf: 126.9M (WC) vs 34.8M (atomic) | Speedup: 3.64x | Subshards: 414

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `143.83 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `77.48 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `126.91 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `34.84 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `1.133x` | `< 1.15x` |
| Speedup vs shared `AtomicUsize` | `3.64x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `414` | `> 0` |
