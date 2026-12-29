# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS` (note of 2026-12-22: internal consistency only, no external truth was scored)
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass`/`ESPRESSO_C` Refinement, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `60` germline het SNPs, `5` phased indels/MNPs, `12` `ADAR` `A-to-I` sites, `7` multi-SNP Phase Sets (`PS`), `99` phased reads (mean linkage `R^2 = 0.926`, `MEC` conflict rate `2.94%`), `17` snapped junctions, `2` `1.1-pass` rescued soft-clips, `34` phased `ASJ` splice junctions — **PASS**

| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads (`R^2` / `MEC`) | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1574) | 56 (5) | 11 / 6 | 7 | 56552 bp (7) | 99 (0.93 / 2.9%) | 2 / 2 | 34 (0 / 0) | 23.72 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (203) | 4 (0) | 1 / 6 | 0 | 0 bp (0) | 0 (0.00 / 0.0%) | 1 / 0 | 0 (0 / 0) | 6.57 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (99) | 0 (0) | 0 / 0 | 0 | 0 bp (0) | 0 (0.00 / 0.0%) | 14 / 0 | 0 (0 / 0) | 4.22 |
