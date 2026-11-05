# H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` + `Geuvadis` + `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Seed / Determinism:** `Deterministic input-order frag_id + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

# PULSAR `H5` Real Data Report

## `GIAB` `GM12878` `rnavar`
- Bases: 40001, SNPs: 1984, GTFs: 12, Frags: 4159 (mapped: 3842, spliced: 48, phased ALT: 3)
- `STAR` Locus Agreement (`±100 bp`): 3516 / 3517 (99.97% both, 91.42% union, 44.70% exact `0 bp`), Exact SJ F1: 23.81%, 200601.4 frags/sec

- *Note:* `phased ALT: 3` reflects strict de-novo het-SNP phasing (`#224`): the `rnavar` `chr20.vcf.gz` fixture is an ungenotyped `dbSNP` population catalog (`1,984` sites) rather than a sample-genotyped VCF, so restricting phasing to empirically supported heterozygous sites (`ref >= 2 && alt >= 2`) eliminates false-positive phasing across homozygous reference sites (`390` -> `3`).

## `Geuvadis` `chrX_subset` Cohort
- Samples: 4, Frags: 40000 (mapped: 39992, spliced: 18557), Intron-Jaccard junctions: 568, Outrigger SE/MXE: 21/0
- `ERR188383` `STAR` Locus Agreement (`±100 bp`): 4000 / 4000 (100.00% both, 100.00% union, 93.05% exact `0 bp`), Exact SJ F1: 97.21%, 1242754.7 frags/sec

## `GRCh38` Chr22 Index
- `22`: 50818468 bp (39159777 ACGT), 5632769 seeds, 2097152 / 57857 buckets, 120.8 ms (420.74 Mbp/sec)
