# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass`/`ESPRESSO_C` Refinement, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `52` germline het SNPs, `6` phased indels/MNPs, `11` `ADAR` `A-to-I` sites, `7` multi-SNP Phase Sets (`PS`), `456` phased reads (mean linkage `R^2 = 0.880`, `MEC` conflict rate `0.44%`), `4` snapped junctions, `2` `1.1-pass` rescued soft-clips, `99` phased `ASJ` splice junctions — **PASS**

| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads (`R^2` / `MEC`) | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1574) | 49 (6) | 11 / 6 | 7 | 56552 bp (7) | 402 (0.88 / 0.5%) | 2 / 2 | 72 (0 / 0) | 22.47 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (203) | 3 (0) | 0 / 4 | 0 | 0 bp (0) | 54 (0.00 / 0.0%) | 0 / 0 | 27 (0 / 0) | 12.99 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (99) | 0 (0) | 0 / 0 | 0 | 0 bp (0) | 0 (0.00 / 0.0%) | 2 / 0 | 0 (0 / 0) | 5.34 |
