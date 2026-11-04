# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b9188b9d6351`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `120.28 ms`)
- **Aggregate Cohort (`4` samples):** `1777/1785` mapped (`1023` spliced, `2258929` bases), `1703/1777` (`95.84%` both-mapped / `95.41%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.13%` exact `0 bp` boundary agreement, `35.51%` exact `0 bp` SJ F1 (`39.11%` `±10 bp` SJ F1), `21.99 ms` total align (`81190 reads/s`, `102.75 Mbp/s`), `12` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 68 | 108/110 (98.18% / 98.18%) | 36/64 (50.0%) | 37/64 | 80 | 6 / 2 | 3.77 | 29140 r/s (42.45 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 93 | 71 | 75/93 (80.65% / 80.65%) | 39/113 (26.9%) | 42/113 | 177 | 4 / 1 | 3.34 | 27840 r/s (54.12 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 562 | 266 | 547/562 (97.33% / 96.47%) | 57/101 (41.9%) | 62/101 | 171 | 14 / 5 | 3.47 | 163361 r/s (149.89 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 618 | 973/1012 (96.15% / 95.86%) | 128/423 (23.2%) | 168/423 | 679 | 17 / 9 | 11.40 | 89040 r/s (122.61 Mbp/s) |
