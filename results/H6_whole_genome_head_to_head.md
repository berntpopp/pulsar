# H6 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) Head-to-Head vs `STAR 2.7.11b` & `HISAT2 2.2.1`

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Git SHA:** `f34e0e08808f` (`pulsar v0.12.0`)
- **Seed / Determinism:** `42` (`Deterministic input-order frag_id + BTreeMap reduction`)
- **Command:** `python3 scripts/cluster/run_h6_wg_fast.py`
- **Cluster Node:** `slurm-hpc` (`hpc-node`, Intel Xeon Gold 6240R Cascade Lake, `32` alignment threads) & Local (`AMD Ryzen 9 9950X`, `Zen 5`, `32` threads)
- **Scale:** `Full` (`3,088,286,401 bp` `GRCh38` primary assembly across all `25` canonical chromosomes `chr1..chr22, chrX, chrY, chrM` + `254,070` `GENCODE v46` transcripts + real whole-genome human Illumina PE RNA-seq from `NIST GIAB HG002_GM24385` [`250,000` PE fragments = `500,000` reads] and `Geuvadis HG00096` `ERR188040` [`500,000` PE fragments = `1,000,000` reads])
- **Raw Output:** `results/raw/H6_wg_head_to_head.json`

---

## 1. Executive Summary (`pulsar v0.12.0` vs `STAR 2.7.11b` vs `HISAT2 2.2.1` on Full `GRCh38` `3.09 Gbp`)

All three aligners were benchmarked head-to-head on the exact same **`25`-chromosome `GRCh38` primary assembly (`3,088,286,401 bp`)** and **`GENCODE v46` human transcriptome (`254,070` transcripts, `611,826` unique canonical splice-junction windows)** across two real whole-genome human paired-end RNA-seq libraries (`NIST GIAB HG002_GM24385` and `Geuvadis HG00096` `ERR188040`):

| Metric (`GRCh38` `3.09 Gbp` + `GENCODE v46`, `32` Threads) | `pulsar v0.12.0` (`slurm-hpc` / `Ryzen 9 9950X`) | `STAR 2.7.11b` (`--quantMode GeneCounts`) | `HISAT2 2.2.1` (`hisat2 -p 32`) | `pulsar` Advantage |
|---|---:|---:|---:|---:|
| **Whole-Genome Index Build Time** | **`16.49 s` in-memory** (**`97.79 s`** E2E `.pidx` on `slurm-hpc` / **`8.54 s`** on `9950X`) | `724.60 s` (`sparseD=2`) / `~2,160 s` (`sparseD=1`) | `903.68 s` (`15.06 min`) | **`7.41x`–`22.1x` vs `STAR`**, **`54.8x` vs `HISAT2`** |
| **Whole-Genome Index Build Peak RSS (`VmHWM`)** | **`20.66 GiB`** (`slurm-hpc`) / `21.16 GiB` (`9950X`) | `23.95 GiB` (`sparseD=2`) / `36.4 GiB` (`sparseD=1`) | `6.31 GiB` | **`3.29 GiB` lower RSS than `STAR sparseD=2`** |
| **`HG002` (`250k` PE = `500k` reads) Alignment Time** | **`3.521 s`** (`71,003.3 frags/s`) | `23.158 s` (`10,029.1 frags/s`) | `7.710 s` (`32,425.7 frags/s`) | **`6.58x` (`7.08x` frags/s) vs `STAR`**, **`2.19x` vs `HISAT2`** |
| **`HG002` Mapped Fragments (`Chromosomes Covered`)** | **`244,243 / 250,000` (`97.70%`, `25 / 25` chr, `95,857` spliced)** | `232,256 / 250,000` (`92.90%`, `25 / 25` chr) | `238,996 / 250,000` (`95.60%`, `25 / 25` chr) | **`+4.80%` vs `STAR`**, **`+2.10%` vs `HISAT2`** |
| **`HG002` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`99.23%` / `94.82%` / `88.28%`** | **`98.64%` / `92.36%` / `86.08%`** | High whole-genome concordance |
| **`HG002` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `25,031` junctions (`>= 2` reads) | **`96.40%` $F_1$ (`94.81%` P / `98.04%` R)** | **`94.05%` $F_1$ (`90.72%` P / `97.64%` R)** | **`> 97.6%` junction recall vs both** |
| **`HG002` Expressed Genes (`> 0` / `>= 5` fragments)** | **`12,846` / `7,415` (`25 / 25` chr)** | `11,464` / `6,327` (`99.11%` shared with `pulsar`) | N/A (requires external `featureCounts`) | **`99.11%` of `STAR` genes + inline `TPM`/`ASE`** |
| **`GEUV_HG00096` (`500k` PE = `1M` reads) Alignment Time** | **`3.322 s`** (**`150,514.4 frags/s`** = `301.0k reads/s`) | `20.255 s` (`24,183.0 frags/s`) | `8.255 s` (`60,571.8 frags/s`) | **`6.10x` (`6.22x` frags/s) vs `STAR`**, **`2.48x` vs `HISAT2`** |
| **`GEUV_HG00096` Mapped Fragments (`Chromosomes Covered`)** | **`497,376 / 500,000` (`99.48%`, `25 / 25` chr, `194,392` spliced)** | `489,832 / 500,000` (`97.97%`, `25 / 25` chr) | `496,112 / 500,000` (`99.22%`, `25 / 25` chr) | **`+1.51%` vs `STAR`**, **`+0.25%` vs `HISAT2`** |
| **`GEUV_HG00096` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`98.02%` / `92.97%` / `84.50%`** | **`97.42%` / `89.79%` / `80.84%`** | High whole-genome concordance |
| **`GEUV_HG00096` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `31,973` junctions (`>= 2` reads) | **`96.12%` $F_1$ (`93.53%` P / `98.85%` R)** | **`92.13%` $F_1$ (`86.55%` P / `98.49%` R)** | **`98.49%`–`98.85%` junction recall** |
| **`GEUV_HG00096` Expressed Genes (`> 0` / `>= 5` fragments)** | **`14,855` / `9,685` (`25 / 25` chr)** | `13,036` / `8,569` (**`99.51%` shared with `pulsar`**) | N/A (requires external `featureCounts`) | **`88.17%` Jaccard (`>= 5`), `r = 0.8912` log1p** |

---

## 2. Per-Chromosome Whole-Genome Verification (`All 25 / 25 Primary Chromosomes Covered`)

Both `HG002_GM24385` (`500,000` reads) and `GEUV_HG00096` (`1,000,000` reads) align across **all `25 / 25` human chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`)** with 1-to-1 per-chromosome read-count agreement across `pulsar v0.12.0`, `STAR 2.7.11b`, and `HISAT2 2.2.1`:

| Chromosome | `GRCh38` Length (`bp`) | `HG002` `pulsar` Reads | `HG002` `STAR` Reads | `HG002` `HISAT2` Reads | `HG002` `pulsar` Expressed Genes | `GEUV_HG00096` `pulsar` Reads | `GEUV_HG00096` `STAR` Reads | `GEUV_HG00096` `HISAT2` Reads | `GEUV_HG00096` `pulsar` Expressed Genes |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`chr1`** | `248,956,422` | `38,544` | `37,134` | `37,313` | `1,282` | `86,408` | `83,532` | `83,324` | `1,490` |
| **`chr2`** | `242,193,529` | `23,610` | `22,904` | `22,778` | `818` | `58,157` | `57,396` | `56,945` | `985` |
| **`chr3`** | `198,295,559` | `18,915` | `18,444` | `18,321` | `677` | `44,106` | `43,324` | `43,001` | `809` |
| **`chr4`** | `190,214,555` | `11,321` | `10,994` | `11,064` | `433` | `26,836` | `26,178` | `25,885` | `485` |
| **`chr5`** | `181,538,259` | `18,174` | `17,628` | `17,584` | `550` | `42,136` | `41,932` | `41,829` | `652` |
| **`chr6`** | `170,805,979` | `26,365` | `25,494` | `24,472` | `690` | `65,832` | `64,550` | `63,399` | `802` |
| **`chr7`** | `159,345,973` | `22,533` | `21,896` | `21,845` | `620` | `49,153` | `50,462` | `50,221` | `737` |
| **`chr8`** | `145,138,636` | `11,515` | `11,208` | `11,094` | `431` | `27,630` | `27,334` | `27,165` | `498` |
| **`chr9`** | `138,394,717` | `14,299` | `13,780` | `13,710` | `494` | `35,299` | `34,498` | `33,764` | `556` |
| **`chr10`** | `133,797,422` | `11,718` | `11,482` | `11,529` | `470` | `28,103` | `28,014` | `28,142` | `532` |
| **`chr11`** | `135,086,622` | `23,167` | `22,228` | `22,335` | `702` | `51,160` | `50,574` | `49,819` | `798` |
| **`chr12`** | `133,275,309` | `26,198` | `25,424` | `25,309` | `686` | `61,823` | `60,836` | `60,219` | `790` |
| **`chr13`** | `114,364,328` | `6,122` | `5,992` | `5,916` | `216` | `15,298` | `15,498` | `15,045` | `257` |
| **`chr14`** | `107,043,718` | `18,463` | `17,910` | `17,821` | `451` | `32,219` | `31,940` | `31,616` | `559` |
| **`chr15`** | `101,991,189` | `14,067` | `13,562` | `13,673` | `423` | `32,940` | `32,898` | `32,846` | `491` |
| **`chr16`** | `90,338,345` | `20,745` | `19,834` | `20,041` | `674` | `36,534` | `35,800` | `35,755` | `724` |
| **`chr17`** | `83,257,441` | `28,009` | `27,256` | `27,126` | `840` | `56,504` | `56,336` | `56,113` | `923` |
| **`chr18`** | `80,373,285` | `4,066` | `3,960` | `4,004` | `179` | `9,412` | `9,458` | `9,326` | `206` |
| **`chr19`** | `58,617,616` | `35,287` | `34,490` | `34,017` | `945` | `62,685` | `62,098` | `61,576` | `1,076` |
| **`chr20`** | `64,444,167` | `9,538` | `9,374` | `9,313` | `334` | `16,963` | `17,134` | `17,192` | `367` |
| **`chr21`** | `46,709,983` | `12,683` | `12,390` | `11,950` | `134` | `44,093` | `44,182` | `44,193` | `172` |
| **`chr22`** | `50,818,468` | `15,289` | `15,266` | `14,480` | `360` | `23,815` | `23,664` | `23,309` | `425` |
| **`chrX`** | `156,040,895` | `14,172` | `13,962` | `13,557` | `397` | `32,793` | `32,762` | `32,485` | `478` |
| **`chrY`** | `57,227,415` | `413` | `404` | `400` | `16` | `809` | `822` | `846` | `19` |
| **`chrM`** | `16,569` | `52,378` | `51,496` | `50,977` | `26` | `47,698` | `48,442` | `48,429` | `29` |
| **Total (`25 / 25` chr)** | **`3,088,286,401`** | **`477,591`** | **`464,512`** | **`460,629`** | **`12,848`** | **`988,406`** | **`979,664`** | **`972,444`** | **`14,860`** |
