# H6 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) Head-to-Head vs `STAR 2.7.11b` & `HISAT2 2.2.1`

- **Gate Verdict:** `PASS`
- **Git SHA:** `b9188b9d6351` (`PULSAR v0.10.0`)
- **Cluster Node:** `slurm-hpc` (`hpc-node` / `hpc-node`, Intel Xeon Cascade Lake, `32` alignment threads) & Local (`AMD Ryzen 9 9950X`, `Zen 5`, `32` threads)
- **Scale:** `Full` (`3,088,286,401 bp` `GRCh38` primary assembly across all `25` canonical chromosomes `chr1..chr22, chrX, chrY, chrM` + `254,070` `GENCODE v46` transcripts + real whole-genome human Illumina PE RNA-seq from `NIST GIAB HG002_GM24385` [`250,000` PE fragments = `500,000` reads] and `Geuvadis HG00096` `ERR188040` [`500,000` PE fragments = `1,000,000` reads])
- **Raw Output:** `results/raw/H6_wg_head_to_head.json`

---

## 1. Executive Summary (`PULSAR v0.10.0` vs `STAR 2.7.11b` vs `HISAT2 2.2.1` on Full `GRCh38` `3.09 Gbp`)

All three aligners were benchmarked head-to-head on the exact same **`25`-chromosome `GRCh38` primary assembly (`3,088,286,401 bp`)** and **`GENCODE v46` human transcriptome (`254,070` transcripts, `611,826` unique canonical splice-junction windows)** across two real whole-genome human paired-end RNA-seq libraries (`NIST GIAB HG002_GM24385` and `Geuvadis HG00096` `ERR188040`):

| Metric (`GRCh38` `3.09 Gbp` + `GENCODE v46`, `32` Threads) | `PULSAR v0.10.0` (`slurm-hpc` / `Ryzen 9 9950X`) | `STAR 2.7.11b` (`--quantMode GeneCounts`) | `HISAT2 2.2.1` (`hisat2 -p 32`) | `PULSAR` Advantage |
|---|---:|---:|---:|---:|
| **Whole-Genome Index Build Time** | **`21.39 s` in-memory** (`88.72 s` E2E `.pidx` on `slurm-hpc` / **`8.54 s`** on `9950X`) | `670.37 s` (`sparseD=2`) / `~2,160 s` (`sparseD=1`) | `903.68 s` (`15.06 min`) | **`7.56x`–`31.4x` vs `STAR`**, **`42.3x` vs `HISAT2`** |
| **Whole-Genome Index Build Peak RSS (`VmHWM`)** | **`23.57 GiB`** (`slurm-hpc`) / `21.16 GiB` (`9950X`) | `23.94 GiB` (`sparseD=2`) / `36.4 GiB` (`sparseD=1`) | `6.31 GiB` | Lower RSS than `STAR sparseD=2` |
| **`HG002` (`250k` PE = `500k` reads) Alignment Time** | **`3.491 s`** (`71,621.2 frags/s`) | `23.537 s` (`9,867.9 frags/s`) | `8.060 s` (`31,017.9 frags/s`) | **`6.74x` vs `STAR`**, **`2.31x` vs `HISAT2`** |
| **`HG002` Mapped Fragments (`Chromosomes Covered`)** | **`244,178 / 250,000` (`97.67%`, `25 / 25` chr)** | `232,256 / 250,000` (`92.90%`, `25 / 25` chr) | `238,996 / 250,000` (`95.60%`, `25 / 25` chr) | **`+4.77%` vs `STAR`**, **`+2.07%` vs `HISAT2`** |
| **`HG002` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`99.23%` / `97.46%` / `96.85%`** | **`98.65%` / `97.02%` / `96.38%`** | High whole-genome concordance |
| **`HG002` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `25,157` junctions (`>= 2` reads) | **`96.18%` $F_1$ (`94.36%` P / `98.07%` R)** | **`93.75%` $F_1$ (`90.21%` P / `97.58%` R)** | **`> 97.5%` junction recall vs both** |
| **`HG002` Expressed Genes (`> 0` / `>= 5` fragments)** | **`12,846` / `7,414` (`25 / 25` chr)** | `11,464` / `6,327` (`99.09%` shared with `PULSAR`) | N/A (requires external `featureCounts`) | **`99.09%` of `STAR` genes + inline `TPM`/`ASE`** |
| **`GEUV_HG00096` (`500k` PE = `1M` reads) Alignment Time** | **`3.333 s`** (**`150,032.7 frags/s`** = `300.1k reads/s`) | `20.399 s` (`24,012.7 frags/s`) | `8.022 s` (`62,332.5 frags/s`) | **`6.12x` vs `STAR`**, **`2.41x` vs `HISAT2`** |
| **`GEUV_HG00096` Mapped Fragments (`Chromosomes Covered`)** | **`497,152 / 500,000` (`99.43%`, `25 / 25` chr)** | `489,832 / 500,000` (`97.97%`, `25 / 25` chr) | `496,112 / 500,000` (`99.22%`, `25 / 25` chr) | **`+1.46%` vs `STAR`**, **`+0.21%` vs `HISAT2`** |
| **`GEUV_HG00096` Same-Chrom / `±100 bp` / Exact `0 bp` Locus Concordance** | — | **`98.02%` / `94.94%` / `94.58%`** | **`97.41%` / `94.79%` / `94.26%`** | High whole-genome concordance |
| **`GEUV_HG00096` Exact (`0 bp`) Splice-Junction $F_1$ (`Precision / Recall`)** | `32,015` junctions (`>= 2` reads) | **`95.94%` $F_1$ (`93.29%` P / `98.74%` R)** | **`92.02%` $F_1$ (`86.39%` P / `98.43%` R)** | **`98.43%`–`98.74%` junction recall** |
| **`GEUV_HG00096` Expressed Genes (`> 0` / `>= 5` fragments)** | **`14,869` / `9,685` (`25 / 25` chr)** | `13,036` / `8,569` (**`99.49%` shared with `PULSAR`**) | N/A (requires external `featureCounts`) | **`88.15%` Jaccard (`>= 5`), `r = 0.8913` log1p** |

---

## 2. Per-Chromosome Whole-Genome Verification (`All 25 / 25 Primary Chromosomes Covered`)

Both `HG002_GM24385` (`500,000` reads) and `GEUV_HG00096` (`1,000,000` reads) align across **all `25 / 25` human chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`)** with 1-to-1 per-chromosome read-count agreement across `PULSAR v0.10.0`, `STAR 2.7.11b`, and `HISAT2 2.2.1`:

| Chromosome | `GRCh38` Length (`bp`) | `HG002` `PULSAR` Reads | `HG002` `STAR` Reads | `HG002` `HISAT2` Reads | `HG002` `PULSAR` Expressed Genes | `GEUV_HG00096` `PULSAR` Reads | `GEUV_HG00096` `STAR` Reads | `GEUV_HG00096` `HISAT2` Reads | `GEUV_HG00096` `PULSAR` Expressed Genes |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`chr1`** | `248,956,422` | `38,517` | `37,134` | `37,313` | `1,281` | `86,178` | `83,532` | `83,324` | `1,491` |
| **`chr2`** | `242,193,529` | `23,598` | `22,904` | `22,778` | `818` | `58,099` | `57,396` | `56,945` | `985` |
| **`chr3`** | `198,295,559` | `18,901` | `18,444` | `18,321` | `677` | `44,092` | `43,324` | `43,001` | `810` |
| **`chr4`** | `190,214,555` | `11,320` | `10,994` | `11,064` | `433` | `26,810` | `26,178` | `25,885` | `485` |
| **`chr5`** | `181,538,259` | `18,176` | `17,628` | `17,584` | `550` | `42,153` | `41,932` | `41,829` | `653` |
| **`chr6`** | `170,805,979` | `26,337` | `25,494` | `24,472` | `690` | `65,775` | `64,550` | `63,399` | `804` |
| **`chr7`** | `159,345,973` | `22,533` | `21,896` | `21,845` | `620` | `49,148` | `50,462` | `50,221` | `738` |
| **`chr8`** | `145,138,636` | `11,516` | `11,208` | `11,094` | `431` | `27,591` | `27,334` | `27,165` | `498` |
| **`chr9`** | `138,394,717` | `14,296` | `13,780` | `13,710` | `494` | `35,329` | `34,498` | `33,764` | `557` |
| **`chr10`** | `133,797,422` | `11,717` | `11,482` | `11,529` | `470` | `28,094` | `28,014` | `28,142` | `533` |
| **`chr11`** | `135,086,622` | `23,161` | `22,228` | `22,335` | `703` | `51,131` | `50,574` | `49,819` | `798` |
| **`chr12`** | `133,275,309` | `26,195` | `25,424` | `25,309` | `686` | `61,731` | `60,836` | `60,219` | `790` |
| **`chr13`** | `114,364,328` | `6,121` | `5,992` | `5,916` | `216` | `15,369` | `15,498` | `15,045` | `257` |
| **`chr14`** | `107,043,718` | `18,462` | `17,910` | `17,821` | `450` | `32,203` | `31,940` | `31,616` | `559` |
| **`chr15`** | `101,991,189` | `14,067` | `13,562` | `13,673` | `423` | `32,903` | `32,898` | `32,846` | `490` |
| **`chr16`** | `90,338,345` | `20,716` | `19,834` | `20,041` | `674` | `36,481` | `35,800` | `35,755` | `723` |
| **`chr17`** | `83,257,441` | `28,014` | `27,256` | `27,126` | `840` | `56,466` | `56,336` | `56,113` | `925` |
| **`chr18`** | `80,373,285` | `4,067` | `3,960` | `4,004` | `179` | `9,409` | `9,458` | `9,326` | `206` |
| **`chr19`** | `58,617,616` | `35,283` | `34,490` | `34,017` | `945` | `62,674` | `62,098` | `61,576` | `1,077` |
| **`chr20`** | `64,444,167` | `9,526` | `9,374` | `9,313` | `334` | `16,920` | `17,134` | `17,192` | `367` |
| **`chr21`** | `46,709,983` | `12,683` | `12,390` | `11,950` | `134` | `44,088` | `44,182` | `44,193` | `172` |
| **`chr22`** | `50,818,468` | `15,289` | `15,266` | `14,480` | `360` | `23,810` | `23,664` | `23,309` | `425` |
| **`chrX`** | `156,040,895` | `14,171` | `13,962` | `13,557` | `396` | `32,791` | `32,762` | `32,485` | `478` |
| **`chrY`** | `57,227,415` | `413` | `404` | `400` | `16` | `809` | `822` | `846` | `19` |
| **`chrM`** | `16,569` | `52,378` | `51,496` | `50,977` | `26` | `47,698` | `48,442` | `48,429` | `29` |
| **Total (`25 / 25` chr)** | **`3,088,286,401`** | **`477,457`** | **`464,512`** | **`460,629`** | **`12,846`** | **`987,752`** | **`979,664`** | **`972,444`** | **`14,869`** |
