# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `54dfe5a`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `97` germline het SNPs, `2` `ADAR` `A-to-I` sites, `6` multi-SNP Phase Sets (`PS`), `725` phased reads, `61` phased `ASJ` splice junctions — **PASS**

| Cohort | Protocol | Reads (Mapped) | Germline Het SNPs | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1570) | 77 | 1 / 1 | 5 | 52030 bp (48) | 649 | 44 (10 / 2) | 47.20 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (202) | 19 | 1 / 2 | 1 | 21544 bp (19) | 74 | 17 (4 / 1) | 6.71 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (98) | 1 | 0 / 0 | 0 | 0 bp (0) | 2 | 0 (0 / 0) | 4.39 |
