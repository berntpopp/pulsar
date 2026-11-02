# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `237fbaf`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1944, GTFs: 12
- Frags: 4159 (mapped: 3848, spliced: 45, phased ALT: 1488)
- `STAR` Concordance: 3515 / 3516 (99.97%), Discovered junctions: 5
- Throughput: 304522.9 frags/sec (index: 0.7 ms, align: 13.7 ms)

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 39991, spliced: 17290)
- `FRASER` 2.0 junctions: 571, Outrigger SE: 18, Outrigger MXE: 0
- `ERR188383` `STAR` Concordance: 4000 / 4000 (100.00%)
- Throughput: 3691511.8 frags/sec (index: 9.0 ms, align: 10.8 ms)

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 2097152 / 57857 buckets
- Build: 104.8 ms (485.03 Mbp/sec)
