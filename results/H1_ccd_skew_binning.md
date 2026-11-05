# H1 — Two-Stage CCD Write-Combining Radix Binning

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Seed / Determinism:** `ChaCha8Rng(42 / 1337)`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

### `H1` Binning: 4000000 keys
- Uniform: 127.3M (WC) vs 73.0M (atomic)
- Zipf: 145.2M (WC) vs 34.8M (atomic) | Speedup: 4.18x | Subshards: 417

| Metric | Value | Gate |
|---|---:|---|
| Fragment keys (`N`) | `4000000` | — |
| Uniform (`alpha = 0`) WC-radix | `127.29 M keys/s` | — |
| Uniform (`alpha = 0`) `AtomicUsize` | `73.04 M keys/s` | — |
| Zipfian (`alpha = 1.35`) WC-radix | `145.20 M keys/s` | `>= 85 M keys/s` |
| Zipfian (`alpha = 1.35`) `AtomicUsize` | `34.76 M keys/s` | — |
| Skew slowdown (`Uniform / Zipf`) | `0.877x` | `<= 1.15x` |
| Speedup vs shared `AtomicUsize` | `4.18x` | `>= 3.0x` |
| Heavy-hitter sub-shards | `417` | `> 0` |
