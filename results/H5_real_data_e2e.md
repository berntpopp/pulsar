# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `a65cef5`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1944, GTFs: 12
- Frags: 4159 (mapped: 3738, spliced: 39, phased ALT: 23)
- `STAR` Concordance: 3444 / 3445 (99.97%), Discovered junctions: 9
- Throughput: 192630.3 frags/sec (index: 0.8 ms, align: 21.6 ms)

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 38814, spliced: 15072)
- `FRASER` 2.0 junctions: 553, Outrigger SE: 13, Outrigger MXE: 0
- `ERR188383` `STAR` Concordance: 3893 / 3893 (100.00%)
- Throughput: 2040795.8 frags/sec (index: 52.9 ms, align: 19.6 ms)

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 2097152 / 130237 buckets
- Build: 851.3 ms (59.70 Mbp/sec)
