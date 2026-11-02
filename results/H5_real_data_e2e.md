# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `33ed586`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1944, GTFs: 12
- Frags: 4159 (mapped: 3840, spliced: 48, phased ALT: 1500)
- `STAR` Concordance: 3515 / 3516 (99.97%), Discovered junctions: 6
- Throughput: 439018.0 frags/sec (index: 2.5 ms, align: 9.5 ms)

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 39992, spliced: 18492)
- `FRASER` 2.0 junctions: 574, Outrigger SE: 18, Outrigger MXE: 0
- `ERR188383` `STAR` Concordance: 4000 / 4000 (100.00%)
- Throughput: 3405646.6 frags/sec (index: 11.7 ms, align: 11.7 ms)

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 2097152 / 57857 buckets
- Build: 118.8 ms (427.94 Mbp/sec)
