# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22` & Whole-Genome `GRCh38`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full` (`SG-NEx` 4-sample ONT cohort + `100,000`-read `126.50 Mbp` stress benchmark on `GRCh38 chr22` and whole-human-genome `GRCh38` + `GENCODE v33`)
- **Seed / Determinism:** `Deterministic single-pass strand-symmetric syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## 1. `SG-NEx` 4-Sample Cohort (`MCF7` & `K562` ONT `directRNA` + `directcDNA` on `GRCh38 chr22`)

- **Reference:** `Ensembl GRCh38 chr22` (`50,818,468` bp, `178` GTF transcripts, `359` virtual windows, indexed in **`125.90 ms`** on `AMD Ryzen 9 9950X` `Zen 5` / **`308.01 ms`** on `Xeon E5-2667 v4`)
- **Aggregate Cohort (`4` samples):** **`1,772 / 1,785` (`99.27%`) mapped** (`997` spliced, `2,258,929` bases, max read length `15,462 bp`), **`1,692 / 1,772` (`95.49%`) `minimap2` locus concordance**, **`10.41 ms` total align (`171,406 reads/s`, `216.92 Mbp/s`**, peaking at **`393,340 reads/s` / `360.91 Mbp/s`** on `K562_directRNA_replicate6`), **`11` differential `MCF7`/`K562` cancer junctions (`|\Delta J| \ge 0.2`)** — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | `minimap2` Concordance | Exact SJ Match | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`, `Zen 5`) | Throughput (`Zen 5`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1,456 / 6,593 | 110 (`100.0%`) | 66 | 108/110 (**`98.18%`**) | 40/64 | 66 | 7 / 4 | 0.69 | `159,499 r/s` (`232.32 Mbp/s`) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1,943 / 15,462 | 92 (`98.9%`) | 70 | 77/92 (**`83.70%`**) | 40/113 | 172 | 2 / 0 | 2.66 | `34,974 r/s` (`67.98 Mbp/s`) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5,102 | 558 (`98.4%`) | 262 | 537/558 (**`96.24%`**) | 65/101 | 159 | 15 / 1 | 1.44 | **`393,340 r/s` (`360.91 Mbp/s`)** |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1,015 | 1,377 / 8,312 | 1,012 (`99.7%`) | 599 | 970/1,012 (**`95.85%`**) | 175/423 | 664 | 38 / 20 | 5.62 | `180,504 r/s` (`248.55 Mbp/s`) |

## 2. Head-to-Head vs `minimap2 2.31 -ax splice` & Whole-Human-Genome (`GRCh38` + `GENCODE v33`) Scaling

| Benchmark Workload | Hardware | Tool | Index Time | Align Time | Read Throughput | Base Throughput | Speedup vs `minimap2` | Inline Splicing Output |
|---|---|---|---:|---:|---:|---:|---:|---|
| `SG-NEx` 4-sample ONT (`1,785` reads, `2.26 Mbp`, `chr22`) | `AMD Ryzen 9 9950X` (`Zen 5`) | `minimap2 2.31 (-t 16 -ax splice)` | `977.63 ms` | `2,473.18 ms` | `721.7 reads/s` | `0.91 Mbp/s` | `1.00x` | None (SAM/BAM only) |
| `SG-NEx` 4-sample ONT (`1,785` reads, `2.26 Mbp`, `chr22`) | `AMD Ryzen 9 9950X` (`Zen 5`) | **`PULSAR v0.3.0`** | **`125.90 ms`** (`7.76x`) | **`10.41 ms`** | **`171,406 reads/s`** | **`216.92 Mbp/s`** | **`237.58x` align (`22.21x` total)** | `1,061` `FRASER2` SJs, `62 SE`, `25 MXE`, `11` diff SJs |
| `SG-NEx` `100K` ONT (`99,960` reads, `126.50 Mbp`, `chr22`) | `AMD Ryzen 9 9950X` (`Zen 5`) | `minimap2 2.31 (-t 32 -ax splice)` | `977.63 ms` | `90,566.81 ms` | `1,103.7 reads/s` | `1.40 Mbp/s` | `1.00x` | None (SAM/BAM only) |
| `SG-NEx` `100K` ONT (`99,960` reads, `126.50 Mbp`, `chr22`) | `AMD Ryzen 9 9950X` (`Zen 5`) | **`PULSAR v0.3.0`** | **`117.65 ms`** | **`279.22 ms`** | **`357,993 reads/s`** | **`453.04 Mbp/s`** | **`324.35x` align (`230.67x` total)** | `99,232` mapped (`99.27%`), `55,832` spliced, `934` `FRASER2` SJs, `63 SE`, `58 MXE` |
| **Whole-Genome `GRCh38` (`3.09 Gbp`) + `GENCODE v33` (`227,912` tx) + `100K` ONT (`126.50 Mbp`)** | `2x Xeon E5-2667 v4` (`32T`) | **`PULSAR v0.3.0`** | **`18.88 s`** (`565,897` windows) | **`1,239.33 ms`** (`1.24 s`) | **`80,657 reads/s`** | **`102.07 Mbp/s`** | **`73.08x`** (vs `minimap2` `chr22`) | **`99,736 / 99,960` (`99.78%`) mapped**, `54,376` spliced, `914` `FRASER2` SJs, `45 SE`, `22 MXE` |
| **PacBio Iso-Seq `CCS` (`HiFi`, `alz.ccs.fastq.gz` `100` reads, `272.1 kbp`, `chr22`)** | `AMD Ryzen 9 9950X` (`Zen 5`) | `minimap2 2.31 (-t 32 -ax splice:hq)` | `977.63 ms` | `2,135.76 ms` | `46.8 reads/s` | `0.13 Mbp/s` | `1.00x` | None (SAM/BAM only) |
| **PacBio Iso-Seq `CCS` (`HiFi`, `alz.ccs.fastq.gz` `100` reads, `272.1 kbp`, `chr22`)** | `AMD Ryzen 9 9950X` (`Zen 5`) | **`PULSAR v0.3.0`** | **`133.59 ms`** | **`2.60 ms`** | **`38,440 reads/s`** | **`104.61 Mbp/s`** | **`821.0x` align** | **`98 / 100` (`98.0%`) mapped**, `89` spliced, `165` `FRASER2` SJs |
| **PacBio Iso-Seq `CCS` (`HiFi`, `100,000` reads, `272.13 Mbp`, `chr22`)** | `AMD Ryzen 9 9950X` (`Zen 5`) | **`PULSAR v0.3.0`** | **`124.90 ms`** | **`733.53 ms`** | **`136,328 reads/s`** | **`370.99 Mbp/s`** | — | **`98,000 / 100,000` (`98.0%`) mapped**, `89,000` spliced, `165` `FRASER2` SJs |
| **Whole-Genome `GRCh38` (`3.09 Gbp`) + `GENCODE v33` (`227,912` tx) + `100K` PacBio Iso-Seq (`272.13 Mbp`)** | `2x Xeon E5-2667 v4` (`32T`) | **`PULSAR v0.3.0`** | **`18.94 s`** (`565,897` windows) | **`3,666.14 ms`** (`3.67 s`) | **`27,277 reads/s`** | **`74.23 Mbp/s`** | — | **`100,000 / 100,000` (`100.00%`) mapped**, `60,000` spliced, `471` `FRASER2` SJs |
