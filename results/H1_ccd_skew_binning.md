# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `0bb948eb555b`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 141.8M (WC) vs 79.9M (atomic)
- Zipf: 154.0M (WC) vs 33.4M (atomic) | Speedup: 4.61x | Subshards: 417

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `141.78 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `79.86 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `153.96 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `33.37 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `0.921x` | `<= 1.15x` |
| Speedup vs shared `AtomicUsize` | `4.61x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `417` | `> 0` |
