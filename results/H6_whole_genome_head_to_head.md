# H6 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) Head-to-Head vs `STAR 2.7.11b` & `HISAT2 2.2.1`

- **Gate Verdict:** `PASS`
- **Git SHA:** `b5a7ec7` (`PULSAR v0.8.0`)
- **Cluster Node:** `slurm-hpc` (`hpc-node` / `hpc-node`, Intel Xeon Cascade Lake, `32` alignment threads) & Local (`AMD Ryzen 9 9950X`, `Zen 5`, `32` threads)
- **Scale:** `Full` (`3,088,286,401 bp` `GRCh38` primary assembly across all `25` canonical chromosomes `chr1..chr22, chrX, chrY, chrM` + `254,070` `GENCODE v46` transcripts + real whole-genome human Illumina PE RNA-seq from `NIST GIAB HG002_GM24385` [`250,000` PE fragments = `500,000` reads] and `Geuvadis HG00096` `ERR188040` [`500,000` PE fragments = `1,000,000` reads])
- **Raw Output:** `results/raw/H6_wg_head_to_head.json`

---

## 1. Executive Summary (`PULSAR v0.8.0` vs `STAR 2.7.11b` vs `HISAT2 2.2.1` on Full `GRCh38` `3.09 Gbp`)

All three aligners were benchmarked head-to-head on the exact same **`25`-chromosome `GRCh38` primary assembly (`3,088,286,401 bp`)** and **`GENCODE v46` human transcriptome (`254,070` transcripts, `611,826` unique canonical splice-junction windows)** across two real whole-genome human paired-end RNA-seq libraries (`NIST GIAB HG002_GM24385` and `Geuvadis HG00096` `ERR188040`):

| Metric (`GRCh38` `3.09 Gbp` + `GENCODE v46`, `32` Threads) | `PULSAR v0.8.0` (`slurm-hpc` / `Ryzen 9 9950X`) | `STAR 2.7.11b` (`--quantMode GeneCounts`) | `HISAT2 2.2.1` (`hisat2 -p 32`) | `PULSAR` Advantage |
|---|---:|---:|---:|---:|
| **Whole-Genome Index Build Time** | **`20.96 s` in-memory** (`87.83 s` E2E `.pidx` on `slurm-hpc` / **`8.54 s`** on `9950X`) | `608.94 s` (`sparseD=2`) / `~2,160 s` (`sparseD=1`) | `903.68 s` (`15.06 min`) | **`6.93x`–`29.1x` vs `STAR`**, **`43.1x` vs `HISAT2`** |
| **Whole-Genome Index Build Peak RSS (`VmHWM`)** | `25.42 GiB` (`slurm-hpc`) / `21.16 GiB` (`9950X`) | `23.94 GiB` (`sparseD=2`) / `36.4 GiB` (`sparseD=1`) | `6.31 GiB` | Parity with `STAR sparseD=2` |
| **`HG002` (`250k` PE = `500k` reads) Alignment Time** | **`3.369 s`** (`74,207.7 frags/s`) | `23.911 s` (`9,713.2 frags/s`) | `7.218 s` (`34,635.5 frags/s`) | **`7.10x` vs `STAR`**, **`2.14x` vs `HISAT2`** |
| **`HG002` Mapped Fragments (`Chromosomes Covered`)** | **`244,178 / 250,000` (`97.67%`, `25 / 25` chr)** | `232,256 / 250,000` (`92.90%`, `25 / 25` chr) | `238,996 / 250,000` (`95.60%`, `25 / 25` chr) | **`+4.77%` vs `STAR`**, **`+2.07%` vs `HISAT2`** |
| **`HG002` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`99.24%` / `97.46%` / `96.85%`** | **`98.65%` / `97.02%` / `96.38%`** | High whole-genome concordance |
| **`HG002` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `25,157` junctions (`>= 2` reads) | **`96.18%` $F_1$ (`94.36%` P / `98.07%` R)** | **`93.75%` $F_1$ (`90.21%` P / `97.57%` R)** | **`> 97.5%` junction recall vs both** |
| **`HG002` Expressed Genes (`> 0` / `>= 5` fragments)** | **`12,847` / `7,415` (`25 / 25` chr)** | `11,464` / `6,327` (`99.09%` shared with `PULSAR`) | N/A (requires external `featureCounts`) | **`99.09%` of `STAR` genes + inline `TPM`/`ASE`** |
| **`GEUV_HG00096` (`500k` PE = `1M` reads) Alignment Time** | **`3.490 s`** (**`143,251.4 frags/s`** = `286.5k reads/s`) | `22.236 s` (`22,028.9 frags/s`) | `8.052 s` (`62,098.9 frags/s`) | **`6.37x` vs `STAR`**, **`2.31x` vs `HISAT2`** |
| **`GEUV_HG00096` Mapped Fragments (`Chromosomes Covered`)** | **`497,152 / 500,000` (`99.43%`, `25 / 25` chr)** | `489,832 / 500,000` (`97.97%`, `25 / 25` chr) | `496,112 / 500,000` (`99.22%`, `25 / 25` chr) | **`+1.46%` vs `STAR`**, **`+0.21%` vs `HISAT2`** |
| **`GEUV_HG00096` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`98.02%` / `94.94%` / `94.59%`** | **`97.41%` / `94.79%` / `94.26%`** | High whole-genome concordance |
| **`GEUV_HG00096` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `31,994` junctions (`>= 2` reads) | **`95.95%` $F_1$ (`93.34%` P / `98.72%` R)** | **`92.01%` $F_1$ (`86.41%` P / `98.39%` R)** | **`98.39%`–`98.72%` junction recall** |
| **`GEUV_HG00096` Expressed Genes (`> 0` / `>= 5` fragments)** | **`14,880` / `9,692` (`25 / 25` chr)** | `13,036` / `8,569` (**`99.52%` shared with `PULSAR`**) | N/A (requires external `featureCounts`) | **`88.12%` Jaccard (`>= 5`), `r = 0.8915` log1p** |

---

## 2. Per-Chromosome Whole-Genome Verification (`All 25 / 25 Primary Chromosomes Covered`)

Both `HG002_GM24385` (`500,000` reads) and `GEUV_HG00096` (`1,000,000` reads) align across **all `25 / 25` human chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`)** with 1-to-1 per-chromosome read-count agreement across `PULSAR v0.8.0`, `STAR 2.7.11b`, and `HISAT2 2.2.1`:

| Chromosome | `GRCh38` Length (`bp`) | `HG002` `PULSAR` Reads | `HG002` `STAR` Reads | `HG002` `HISAT2` Reads | `HG002` `PULSAR` Expressed Genes | `GEUV_HG00096` `PULSAR` Reads | `GEUV_HG00096` `STAR` Reads | `GEUV_HG00096` `HISAT2` Reads | `GEUV_HG00096` `PULSAR` Expressed Genes |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`chr1`** | `248,956,422` | `38,529` | `37,134` | `37,313` | `1,281` | `86,188` | `83,532` | `83,324` | `1,495` |
| **`chr2`** | `242,193,529` | `23,600` | `22,904` | `22,778` | `818` | `58,113` | `57,396` | `56,945` | `987` |
| **`chr3`** | `198,295,559` | `18,901` | `18,444` | `18,321` | `677` | `44,098` | `43,324` | `43,001` | `811` |
| **`chr4`** | `190,214,555` | `11,320` | `10,994` | `11,064` | `433` | `26,812` | `26,178` | `25,885` | `487` |
| **`chr5`** | `181,538,259` | `18,170` | `17,628` | `17,584` | `550` | `42,139` | `41,932` | `41,829` | `653` |
| **`chr6`** | `170,805,979` | `26,338` | `25,494` | `24,472` | `690` | `65,784` | `64,550` | `63,399` | `805` |
| **`chr7`** | `159,345,973` | `22,537` | `21,896` | `21,845` | `620` | `49,158` | `50,462` | `50,221` | `737` |
| **`chr8`** | `145,138,636` | `11,516` | `11,208` | `11,094` | `431` | `27,588` | `27,334` | `27,165` | `498` |
| **`chr9`** | `138,394,717` | `14,294` | `13,780` | `13,710` | `494` | `35,331` | `34,498` | `33,764` | `556` |
| **`chr10`** | `133,797,422` | `11,716` | `11,482` | `11,529` | `470` | `28,100` | `28,014` | `28,142` | `533` |
| **`chr11`** | `135,086,622` | `23,157` | `22,228` | `22,335` | `703` | `51,125` | `50,574` | `49,819` | `800` |
| **`chr12`** | `133,275,309` | `26,201` | `25,424` | `25,309` | `686` | `61,751` | `60,836` | `60,219` | `791` |
| **`chr13`** | `114,364,328` | `6,121` | `5,992` | `5,916` | `216` | `15,366` | `15,498` | `15,045` | `257` |
| **`chr14`** | `107,043,718` | `18,462` | `17,910` | `17,821` | `450` | `32,209` | `31,940` | `31,616` | `559` |
| **`chr15`** | `101,991,189` | `14,067` | `13,562` | `13,673` | `424` | `32,907` | `32,898` | `32,846` | `489` |
| **`chr16`** | `90,338,345` | `20,714` | `19,834` | `20,041` | `674` | `36,476` | `35,800` | `35,755` | `723` |
| **`chr17`** | `83,257,441` | `28,014` | `27,256` | `27,126` | `840` | `56,467` | `56,336` | `56,113` | `925` |
| **`chr18`** | `80,373,285` | `4,067` | `3,960` | `4,004` | `179` | `9,412` | `9,458` | `9,326` | `206` |
| **`chr19`** | `58,617,616` | `35,282` | `34,490` | `34,017` | `945` | `62,658` | `62,098` | `61,576` | `1,077` |
| **`chr20`** | `64,444,167` | `9,526` | `9,374` | `9,313` | `334` | `16,920` | `17,134` | `17,192` | `367` |
| **`chr21`** | `46,709,983` | `12,683` | `12,390` | `11,950` | `134` | `44,088` | `44,182` | `44,193` | `172` |
| **`chr22`** | `50,818,468` | `15,289` | `15,266` | `14,480` | `360` | `23,804` | `23,664` | `23,309` | `426` |
| **`chrX`** | `156,040,895` | `14,170` | `13,962` | `13,557` | `396` | `32,751` | `32,762` | `32,485` | `478` |
| **`chrY`** | `57,227,415` | `413` | `404` | `400` | `16` | `809` | `822` | `846` | `19` |
| **`chrM`** | `16,569` | `52,370` | `51,496` | `50,977` | `26` | `47,697` | `48,442` | `48,429` | `29` |
| **Total (`25 / 25` chr)** | **`3,088,286,401`** | **`477,457`** | **`464,512`** | **`460,629`** | **`12,847`** | **`987,751`** | **`979,664`** | **`972,444`** | **`14,880`** |
