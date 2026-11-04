# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b5a7ec7c9385`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 128.3M (WC) vs 72.8M (atomic)
- Zipf: 142.7M (WC) vs 31.3M (atomic) | Speedup: 4.56x | Subshards: 417

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `128.27 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `72.76 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `142.66 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `31.26 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `0.899x` | `<= 1.15x` |
| Speedup vs shared `AtomicUsize` | `4.56x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `417` | `> 0` |
