# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1984, GTFs: 12, Frags: 4159 (mapped: 3842, spliced: 48, phased ALT: 3)
- `STAR` Locus Agreement (`±100 bp`): 3497 / 3517 (99.43% both, 90.93% union, 44.70% exact `0 bp`), Exact SJ F1: 23.81%, 202065.2 frags/sec

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 39992, spliced: 18557), Intron-Jaccard junctions: 567, Outrigger SE/MXE: 21/0
- `ERR188383` `STAR` Locus Agreement (`±100 bp`): 4000 / 4000 (100.00% both, 100.00% union, 93.00% exact `0 bp`), Exact SJ F1: 97.21%, 1280134.2 frags/sec

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 4194304 / 45339 buckets, 139.0 ms (365.63 Mbp/sec)
