# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `21ca14e`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1954, GTFs: 12, Frags: 4159 (mapped: 3842, spliced: 48, phased ALT: 1720)
- `STAR` Locus Agreement (`±100 bp`): 3516 / 3517 (99.97% both, 91.42% union, 44.67% exact `0 bp`), Exact SJ F1: 23.81%, 184387.1 frags/sec

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 39992, spliced: 18537), Intron-Jaccard junctions: 569, Outrigger SE/MXE: 22/0
- `ERR188383` `STAR` Locus Agreement (`±100 bp`): 4000 / 4000 (100.00% both, 100.00% union, 93.08% exact `0 bp`), Exact SJ F1: 97.09%, 1371030.0 frags/sec

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 2097152 / 57857 buckets, 127.5 ms (398.57 Mbp/sec)
