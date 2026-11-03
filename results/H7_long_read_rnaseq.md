# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

- **Gate Verdict:** `UNVERIFIED — dirty working tree`
- **Scale:** `Full`
- **Git SHA:** `e4eba71`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `269.64 ms`)
- **Aggregate Cohort (`4` samples):** `1772/1785` mapped (`997` spliced, `2258929` bases), `1693/1772` (`95.54%` both-mapped / `94.85%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.12%` exact `0 bp` boundary agreement, `35.40%` exact `0 bp` SJ F1 (`40.56%` `±10 bp` SJ F1), `7002.89 ms` total align (`255 reads/s`, `0.32 Mbp/s`), `10` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 66 | 108/110 (98.18% / 98.18%) | 35/64 (49.3%) | 37/64 | 78 | 8 / 7 | 55.81 | 1971 r/s (2.87 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 92 | 70 | 77/92 (83.70% / 82.80%) | 40/113 (28.1%) | 43/113 | 171 | 3 / 3 | 115.28 | 807 r/s (1.57 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 558 | 262 | 537/558 (96.24% / 94.71%) | 56/101 (41.6%) | 62/101 | 168 | 21 / 3 | 110.67 | 5123 r/s (4.70 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 599 | 971/1012 (95.95% / 95.67%) | 122/423 (22.6%) | 172/423 | 651 | 43 / 56 | 6721.13 | 151 r/s (0.21 Mbp/s) |
