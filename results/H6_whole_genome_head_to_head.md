# H6 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) Head-to-Head vs `STAR 2.7.11b` & `HISAT2 2.2.1`

- **Gate Verdict:** `PASS`
- **Git SHA:** `16ac621` (`PULSAR v0.8.0`)
- **Cluster Node:** `slurm-hpc` (`hpc-node` / `hpc-node`, Intel Xeon Cascade Lake, `--exclusive`, `32` alignment threads) & Local (`AMD Ryzen 9 9950X`, `Zen 5`, `32` threads)
- **Scale:** `Full` (`3,088,286,401 bp` `GRCh38` primary assembly across all `25` canonical chromosomes `chr1..chr22, chrX, chrY, chrM` + `254,070` `GENCODE v46` transcripts + real whole-genome human Illumina PE RNA-seq from `NIST GIAB HG002_GM24385` [`250,000` PE fragments = `500,000` reads] and `Geuvadis HG00096` `ERR188040` [`500,000` PE fragments = `1,000,000` reads])
- **Raw Output:** `results/raw/H6_wg_head_to_head.json`

---

## 1. Executive Summary (`PULSAR v0.8.0` vs `STAR 2.7.11b` vs `HISAT2 2.2.1` on Full `GRCh38` `3.09 Gbp`)

All three aligners were benchmarked head-to-head on the exact same **`25`-chromosome `GRCh38` primary assembly (`3,088,286,401 bp`)** and **`GENCODE v46` human transcriptome (`254,070` transcripts, `611,826` unique canonical splice-junction windows)** across two real whole-genome human paired-end RNA-seq libraries (`NIST GIAB HG002_GM24385` and `Geuvadis HG00096` `ERR188040`):

| Metric (`GRCh38` `3.09 Gbp` + `GENCODE v46`, `32` Threads) | `PULSAR v0.8.0` (`slurm-hpc` / `Ryzen 9 9950X`) | `STAR 2.7.11b` (`--quantMode GeneCounts`) | `HISAT2 2.2.1` (`hisat2 -p 32`) | `PULSAR` Advantage |
|---|---:|---:|---:|---:|
| **Whole-Genome Index Build Time** | **`20.71 s`** (`slurm-hpc`) / **`8.54 s`** (`9950X`) | `585.34 s` (`sparseD=2`) / `~2,160 s` (`sparseD=1`) | `903.68 s` (`15.06 min`) | **`28.3x`–`104x` vs `STAR`**, **`43.6x` vs `HISAT2`** |
| **Whole-Genome Index Build Peak RSS (`VmHWM`)** | `24.93 GiB` (`slurm-hpc`) / `21.16 GiB` (`9950X`) | `23.93 GiB` (`sparseD=2`) / `36.4 GiB` (`sparseD=1`) | `6.31 GiB` | Parity with `STAR sparseD=2` |
| **`HG002` (`250k` PE = `500k` reads) Alignment Time** | **`3.642 s`** (`68,639 frags/s`) | `25.090 s` (`9,257 frags/s`) | `7.146 s` (`34,986 frags/s`) | **`6.89x` vs `STAR`**, **`1.96x` vs `HISAT2`** |
| **`HG002` Mapped Fragments (`Chromosomes Covered`)** | **`244,149 / 250,000` (`97.66%`, `25 / 25` chr)** | `232,256 / 250,000` (`92.90%`, `25 / 25` chr) | `238,996 / 250,000` (`95.60%`, `25 / 25` chr) | **`+4.76%` vs `STAR`**, **`+2.06%` vs `HISAT2`** |
| **`HG002` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`99.14%` / `97.39%` / `96.82%`** | **`98.55%` / `96.93%` / `96.35%`** | High whole-genome concordance |
| **`HG002` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `24,616` junctions (`>= 2` reads) | **`96.21%` $F_1$ (`95.41%` P / `97.03%` R)** | **`94.53%` $F_1$ (`91.92%` P / `97.30%` R)** | **`> 97.0%` junction recall vs both** |
| **`HG002` Expressed Genes (`> 0` / `>= 5` fragments)** | **`12,881` / `7,430` (`25 / 25` chr)** | `11,464` / `6,327` (`99.18%` shared with `PULSAR`) | N/A (requires external `featureCounts`) | **`99.18%` of `STAR` genes + inline `TPM`/`ASE`** |
| **`GEUV_HG00096` (`500k` PE = `1M` reads) Alignment Time** | **`4.045 s`** (**`123,610 frags/s`** = `247.2k reads/s`) | `23.275 s` (`21,045 frags/s`) | `8.337 s` (`59,974 frags/s`) | **`5.75x` vs `STAR`**, **`2.06x` vs `HISAT2`** |
| **`GEUV_HG00096` Mapped Fragments (`Chromosomes Covered`)** | **`497,102 / 500,000` (`99.42%`, `25 / 25` chr)** | `489,832 / 500,000` (`97.97%`, `25 / 25` chr) | `496,112 / 500,000` (`99.22%`, `25 / 25` chr) | **`+1.45%` vs `STAR`**, **`+0.20%` vs `HISAT2`** |
| **`GEUV_HG00096` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`97.77%` / `94.68%` / `94.33%`** | **`97.24%` / `94.61%` / `94.08%`** | High whole-genome concordance |
| **`GEUV_HG00096` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `30,619` junctions (`>= 2` reads) | **`95.88%` $F_1$ (`95.30%` P / `96.47%` R)** | **`92.95%` $F_1$ (`89.12%` P / `97.12%` R)** | **`96.47%`–`97.12%` junction recall** |
| **`GEUV_HG00096` Expressed Genes (`> 0` / `>= 5` fragments)** | **`14,985` / `9,750` (`25 / 25` chr)** | `13,036` / `8,569` (**`99.57%` shared with `PULSAR`**) | N/A (requires external `featureCounts`) | **`87.64%` Jaccard (`>= 5`), `r = 0.8852` log1p** |

---

## 2. Per-Chromosome Whole-Genome Verification (`All 25 / 25 Primary Chromosomes Covered`)

Both `HG002_GM24385` (`500,000` reads) and `GEUV_HG00096` (`1,000,000` reads) align across **all `25 / 25` human chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`)** with 1-to-1 per-chromosome read-count agreement across `PULSAR v0.8.0`, `STAR 2.7.11b`, and `HISAT2 2.2.1`:

| Chromosome | `GRCh38` Length (`bp`) | `HG002` `PULSAR` Reads | `HG002` `STAR` Reads | `HG002` `HISAT2` Reads | `HG002` `PULSAR` Expressed Genes | `GEUV_HG00096` `PULSAR` Reads | `GEUV_HG00096` `STAR` Reads | `GEUV_HG00096` `HISAT2` Reads | `GEUV_HG00096` `PULSAR` Expressed Genes |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`chr1`** | `248,956,422` | `38,563` | `37,134` | `37,313` | `1,285` | `86,541` | `83,532` | `83,324` | `1,505` |
| **`chr2`** | `242,193,529` | `23,678` | `22,904` | `22,778` | `824` | `58,497` | `57,396` | `56,945` | `998` |
| **`chr3`** | `198,295,559` | `18,971` | `18,444` | `18,321` | `679` | `44,352` | `43,324` | `43,001` | `822` |
| **`chr4`** | `190,214,555` | `11,403` | `10,994` | `11,064` | `437` | `26,954` | `26,178` | `25,885` | `492` |
| **`chr5`** | `181,538,259` | `18,210` | `17,628` | `17,584` | `552` | `42,530` | `41,932` | `41,829` | `655` |
| **`chr6`** | `170,805,979` | `26,364` | `25,494` | `24,472` | `693` | `65,972` | `64,550` | `63,399` | `813` |
| **`chr7`** | `159,345,973` | `22,668` | `21,896` | `21,845` | `622` | `50,551` | `50,462` | `50,221` | `746` |
| **`chr8`** | `145,138,636` | `11,515` | `11,208` | `11,094` | `431` | `27,789` | `27,334` | `27,165` | `504` |
| **`chr9`** | `138,394,717` | `14,221` | `13,780` | `13,710` | `495` | `35,281` | `34,498` | `33,764` | `565` |
| **`chr10`** | `133,797,422` | `11,687` | `11,482` | `11,529` | `471` | `28,024` | `28,014` | `28,142` | `535` |
| **`chr11`** | `135,086,622` | `23,025` | `22,228` | `22,335` | `702` | `49,894` | `50,574` | `49,819` | `803` |
| **`chr12`** | `133,275,309` | `25,944` | `25,424` | `25,309` | `687` | `60,127` | `60,836` | `60,219` | `794` |
| **`chr13`** | `114,364,328` | `6,081` | `5,992` | `5,916` | `214` | `15,158` | `15,498` | `15,045` | `260` |
| **`chr14`** | `107,043,718` | `18,436` | `17,910` | `17,821` | `451` | `32,143` | `31,940` | `31,616` | `561` |
| **`chr15`** | `101,991,189` | `14,018` | `13,562` | `13,673` | `421` | `32,806` | `32,898` | `32,846` | `489` |
| **`chr16`** | `90,338,345` | `20,646` | `19,834` | `20,041` | `673` | `36,340` | `35,800` | `35,755` | `718` |
| **`chr17`** | `83,257,441` | `27,941` | `27,256` | `27,126` | `843` | `56,333` | `56,336` | `56,113` | `932` |
| **`chr18`** | `80,373,285` | `4,073` | `3,960` | `4,004` | `180` | `9,398` | `9,458` | `9,326` | `207` |
| **`chr19`** | `58,617,616` | `35,229` | `34,490` | `34,017` | `948` | `62,615` | `62,098` | `61,576` | `1,081` |
| **`chr20`** | `64,444,167` | `9,532` | `9,374` | `9,313` | `335` | `16,985` | `17,134` | `17,192` | `371` |
| **`chr21`** | `46,709,983` | `12,683` | `12,390` | `11,950` | `134` | `44,090` | `44,182` | `44,193` | `172` |
| **`chr22`** | `50,818,468` | `15,293` | `15,266` | `14,480` | `361` | `23,834` | `23,664` | `23,309` | `428` |
| **`chrX`** | `156,040,895` | `14,199` | `13,962` | `13,557` | `401` | `32,847` | `32,762` | `32,485` | `485` |
| **`chrY`** | `57,227,415` | `414` | `404` | `400` | `16` | `819` | `822` | `846` | `20` |
| **`chrM`** | `16,569` | `52,370` | `51,496` | `50,977` | `26` | `47,697` | `48,442` | `48,429` | `29` |
| **Total (`25 / 25` chr)** | **`3,088,286,401`** | **`477,164`** | **`464,512`** | **`460,629`** | **`12,881`** | **`987,577`** | **`979,664`** | **`972,444`** | **`14,985`** |
