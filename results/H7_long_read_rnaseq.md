# H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Seed / Determinism:** `Deterministic single-pass syncmer DP chaining + BTreeMap reduction`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H7 — Real Human Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`)

- **Reference:** `Ensembl GRCh38 chr22` (`50818468` bp, `178` GTF transcripts, `359` virtual windows, indexed in `116.28 ms`)
- **Aggregate Cohort (`4` samples):** `1777/1785` mapped (`1023` spliced, `2258929` bases), `1703/1777` (`95.84%` both-mapped / `95.41%` union-mapped) `minimap2` locus agreement (`±250 bp`), `24.13%` exact `0 bp` boundary agreement, `35.28%` exact `0 bp` SJ F1 (`39.19%` `±10 bp` SJ F1), `28.52 ms` total align (`62587 reads/s`, `79.20 Mbp/s`), `12` differential `MCF7`/`K562` junctions (`|dJ| >= 0.2`) — **PASS**

| Sample | Protocol | Reads | Mean / Max bp | Mapped | Spliced | Locus Agreement (`±250 bp` Both / Union) | Exact `0 bp` SJ (`F1`) | Relaxed `±10 bp` SJ | `FRASER2` SJs | `SE` / `MXE` | Align (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MCF7_directRNA_replicate4` | ONT directRNA | 110 | 1456 / 6593 | 110 | 68 | 108/110 (98.18% / 98.18%) | 36/64 (50.0%) | 37/64 | 80 | 5 / 2 | 2.21 | 49885 r/s (72.66 Mbp/s) |
| `MCF7_directcDNA_replicate1` | ONT directcDNA | 93 | 1943 / 15462 | 93 | 71 | 75/93 (80.65% / 80.65%) | 39/113 (26.9%) | 42/113 | 177 | 3 / 1 | 8.51 | 10930 r/s (21.25 Mbp/s) |
| `K562_directRNA_replicate6` | ONT directRNA | 567 | 917 / 5102 | 562 | 266 | 547/562 (97.33% / 96.47%) | 56/101 (41.2%) | 63/101 | 171 | 14 / 6 | 3.55 | 159558 r/s (146.40 Mbp/s) |
| `K562_directcDNA_replicate4` | ONT directcDNA | 1015 | 1377 / 8312 | 1012 | 618 | 973/1012 (96.15% / 95.86%) | 127/423 (23.0%) | 166/423 | 680 | 19 / 11 | 14.25 | 71213 r/s (98.06 Mbp/s) |

- *Note:* Distinguished genomic repeat occurrences from virtual isoform splice-window occurrences (`is_excessive_genomic_repeat`, `#196`) and refined candidate locus half-window radius (`pad = max_intron_len >> 1`, `#212`) + canonical motif sites (`#216`), improving `H7` locus agreement from `95.67%` to `95.84%`, exact `0 bp` SJ $F_1$ from `34.27%` to `35.28%`, and alignment speed by `1.77x` (`50.48 ms` -> `28.52 ms`).
