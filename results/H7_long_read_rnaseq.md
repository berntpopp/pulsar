# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b5a7ec7c9385`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `124.42 ms`)
- **Aggregate Cohort (`4` samples):** `1777/1785` mapped (`1026` spliced, `2258929` bases), `1699/1777` (`95.61%` both-mapped / `95.18%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.04%` exact `0 bp` boundary agreement, `35.16%` exact `0 bp` SJ F1 (`40.31%` `±10 bp` SJ F1), `17.60 ms` total align (`101399 reads/s`, `128.32 Mbp/s`), `12` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 68 | 108/110 (98.18% / 98.18%) | 36/64 (50.0%) | 38/64 | 80 | 6 / 2 | 1.78 | 61825 r/s (90.05 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 93 | 71 | 75/93 (80.65% / 80.65%) | 39/113 (26.8%) | 42/113 | 178 | 4 / 1 | 2.76 | 33660 r/s (65.43 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 562 | 269 | 543/562 (96.62% / 95.77%) | 57/101 (41.3%) | 64/101 | 175 | 14 / 5 | 3.00 | 189194 r/s (173.60 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 618 | 973/1012 (96.15% / 95.86%) | 125/423 (22.5%) | 174/423 | 686 | 19 / 10 | 10.06 | 100848 r/s (138.87 Mbp/s) |
