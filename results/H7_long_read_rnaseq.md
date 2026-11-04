# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `21ca14e`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `116.90 ms`)
- **Aggregate Cohort (`4` samples):** `1777/1785` mapped (`1026` spliced, `2258929` bases), `1699/1777` (`95.61%` both-mapped / `95.18%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.04%` exact `0 bp` boundary agreement, `35.15%` exact `0 bp` SJ F1 (`40.32%` `±10 bp` SJ F1), `13.36 ms` total align (`133649 reads/s`, `169.13 Mbp/s`), `12` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 68 | 108/110 (98.18% / 98.18%) | 36/64 (50.0%) | 38/64 | 80 | 8 / 7 | 1.18 | 92950 r/s (135.39 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 93 | 71 | 75/93 (80.65% / 80.65%) | 39/113 (26.8%) | 42/113 | 178 | 10 / 1 | 2.32 | 40122 r/s (77.99 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 562 | 269 | 543/562 (96.62% / 95.77%) | 57/101 (41.3%) | 64/101 | 175 | 21 / 5 | 1.82 | 311454 r/s (285.77 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 618 | 973/1012 (96.15% / 95.86%) | 125/423 (22.5%) | 175/423 | 689 | 44 / 46 | 8.03 | 126338 r/s (173.97 Mbp/s) |
