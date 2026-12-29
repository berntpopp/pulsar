# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `FAIL` (corrected 2026-12-22, numbers unchanged: the registered gate is junction F1 `>= 70 %` exact or `>= 80 %` at ±10 bp; this run had been judged with ±10 bp `>= 30 %`)
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `129.33 ms`)
- **Aggregate Cohort (`4` samples):** `1777/1785` mapped (`1026` spliced, `2258929` bases), `1696/1777` (`95.44%` both-mapped / `95.01%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.13%` exact `0 bp` boundary agreement, `34.80%` exact `0 bp` SJ F1 (`38.58%` `±10 bp` SJ F1), `23.43 ms` total align (`76197 reads/s`, `96.43 Mbp/s`), `13` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 68 | 107/110 (97.27% / 97.27%) | 36/64 (50.0%) | 37/64 | 80 | 5 / 2 | 2.10 | 52328 r/s (76.22 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 93 | 71 | 74/93 (79.57% / 79.57%) | 39/113 (26.0%) | 42/113 | 187 | 3 / 1 | 4.78 | 19454 r/s (37.82 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 562 | 269 | 544/562 (96.80% / 95.94%) | 56/101 (40.9%) | 63/101 | 173 | 14 / 6 | 3.61 | 157037 r/s (144.09 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 618 | 971/1012 (95.95% / 95.67%) | 125/423 (22.3%) | 162/423 | 696 | 19 / 11 | 12.93 | 78482 r/s (108.07 Mbp/s) |
