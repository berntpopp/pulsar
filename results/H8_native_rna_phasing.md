# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b5a7ec7c9385`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass`/`ESPRESSO_C` Refinement, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `27` germline het SNPs, `3` phased indels/MNPs, `7` `ADAR` `A-to-I` sites, `4` multi-SNP Phase Sets (`PS`), `468` phased reads (mean linkage `R^2 = 0.933`, `MEC` conflict rate `0.00%`), `2` snapped junctions, `2` `1.1-pass` rescued soft-clips, `76` phased `ASJ` splice junctions — **PASS**

| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads (`R^2` / `MEC`) | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1574) | 26 (3) | 7 / 6 | 4 | 45411 bp (5) | 448 (0.93 / 0.0%) | 2 / 2 | 68 (0 / 0) | 16.95 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (203) | 1 (0) | 0 / 5 | 0 | 0 bp (0) | 20 (0.00 / 0.0%) | 0 / 0 | 8 (0 / 0) | 4.31 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (99) | 0 (0) | 0 / 0 | 0 | 0 bp (0) | 0 (0.00 / 0.0%) | 0 / 0 | 0 (0 / 0) | 2.43 |
