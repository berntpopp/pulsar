# v0.27 Wave 0 P0.3 — Stage-Timer & Profile Baseline

**Base commit:** `0370efd3f1bb7ca2b1f8a0fd9a39ba8b6027e54e` (`v0.26.0`)  
**Host:** `AMD Ryzen 9 9950X 16-Core Processor` (16 cores / 32 threads, Linux x86_64, `perf_event_paranoid = 4`)  
**Seed:** `N/A` (real human GRCh38 + GENCODE v46 + GIAB HG002 / Geuvadis inputs; `63/63` golden gate `1T == 4T` verified)  
**Raw JSON:** `results/raw/v027_profile_baseline.json` (gitignored)

## Gate Verdicts

| Gate / Work Item | Threshold | Measured (local 16T) | Verdict |
|---|---|---|---|
| **Wave 1 P1.2 — Zero-thread mid-wave Rayon refill** (`bam_merge.rs`) | Merge-side stall `>= 10.0 s` | **`11.11 s`** net `merge_stall_ms` (`9.15 s` across `77,007` serial `fill_more` calls in `fill_groups`, `39` runs) on `5x`-repeated local 10.0M-pair GRCh38 proxy | **PROVISIONAL GO** (pending cluster `sr_full10m_vcf` confirmation) |
| **Wave 1 P1.4 — `Sha256Writer` 1 MiB chunking** (`sha_writer.rs`) | Confirm `~2 GiB` buffer bloat on `.pidx` | **`max_buf = 2,147,479,612 B` (`2.00 GiB`)** on full `4.89 GiB` GRCh38 `.pidx` write | **CONFIRMED** |
| **I4 step 2 — Optional `sha2` crate** | `tx.send + join` stall `>= 10.0 s` on `.pidx` | **`1.61 s`** (`send_ms = 1,457.8`, `join_ms = 148.4`) on full `4.89 GiB` GRCh38 `.pidx` (`0.046 s` on `330 MB` BAM) | **DROP** |
| **Wave 1 P1.1 — HG002 107.4M PE `perf record -e cycles:u` + extension-length histogram** | Exclusive Cascade Lake node + HG002 107.4M PE | Blocked locally (`perf_event_paranoid = 4`; local HG002 is `250k` PE subset, not `107.4M` PE; `aligner_rescue.rs` is outside P0.3 ownership) | **CLUSTER_PENDING** (exact commands below) |

---

## 1. Stage-Timer Instrumentation (`PULSAR_STAGE_TIMERS=1`)

Added opt-in, stderr-only stage timers gated on `PULSAR_STAGE_TIMERS` (enabled iff set to a non-empty value other than `"0"`):

- `crates/pulsar-io/src/bam_merge.rs`: measures `open_ms`, `pre_refill_ms`, `fill_groups_ms`, serial `fill_more()` time (`serial_refill_ms`) and count (`serial_refill_calls`) inside `RunCursor::advance`, `encode_write_ms`, net `merge_stall_ms = sum_waves max(0, (pre_refill + fill_groups) - encode_write)`, and `total_ms` across `runs` and `waves`.
- `crates/pulsar-io/src/sha_writer.rs`: measures `send_calls`, `max_buf`, `send_ms` (blocking `tx.send`), `join_ms` (`hasher.join`), and `total_stall_ms = send_ms + join_ms`. Private channel/thread/timer fields are boxed in `HasherState` so `Sha256Writer<W>` shrinks and does not trigger `clippy::large_enum_variant` on `TextOutput`.
- **Zero behavior change when unset:** `scripts/golden_gate.sh --bin target/release/pulsar` passes `63/63` artifacts (`1T == 4T`, none empty).

---

## 2. Local Stage-Timer Measurements

### 2.1 Full-Genome `.pidx` Index Write (`GRCh38` + `GENCODE v46`)

Measures `Sha256Writer` `tx.send` + `join` stall on a full human genome `.pidx` (`5,247,785,628 B` / `4.89 GiB`).

| Metric | Value |
|---|---:|
| Output `.pidx` size | `5,247,785,628 B` (`4.89 GiB`) |
| Wall / User / MaxRSS | `1:29.40` (`89.40 s`) / `105.68 s` / `11.46 GiB` (`12,012,880 kB`) |
| `sha_writer.send_calls` | `383` |
| `sha_writer.max_buf` | **`2,147,479,612 B` (`2.00 GiB`)** |
| `sha_writer.send_ms` | `1,457.754 ms` (`1.46 s`) |
| `sha_writer.join_ms` | `148.414 ms` (`0.15 s`) |
| **`sha_writer.total_stall_ms`** | **`1,606.168 ms` (`1.61 s`)** |

**Interpretation:**
- The measured `1.61 s` total stall is far below the `10.0 s` gate (`0.046 s` on the `330 MB` BAM). **Verdict: DROP optional `sha2` crate.**
- `max_buf = 2,147,479,612 B` directly confirms the single-write `2 GiB` copy in `Sha256Writer::write` targeted by Wave 1 P1.4.

### 2.2 Short-Read Alignment & BAM Merge (`16T`, `GRCh38` + `GENCODE v46` + `HG002` VCF)

Because the cluster `B7 CTRL_02` `sr_full10m_vcf` dataset (`$B/sim/sr/sim/CTRL_02`) and `HG002 107.4M PE` are not staged on this local workstation, we ran:
1. **Real `HG002_GM24385` `250k` PE + VCF** (`data/raw/h9_large/HG002_GM24385_Illumina_PE_{1,2}.fastq.gz`, `250,000` pairs) — fits in-memory without spilling runs.
2. **Local `10.0M`-pair full-genome proxy** (`5x` concatenation of the 10 real Geuvadis PE libraries in `data/raw/h9_large/GEUV_*_{1,2}.fastq.gz` = `10,000,000` pairs = `20,000,000` reads) — triggers **`39` spill runs**, matching `sr_full10m_vcf`'s exact run count.

| Run | Pairs | Wall | User | MaxRSS | Spill runs / waves | `bam_merge` `total_ms` | `pre_refill_ms` | `fill_groups_ms` | `serial_refill_ms` (`calls`) | `encode_write_ms` | **`merge_stall_ms`** | `sha_writer` BAM `total_stall_ms` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002 250k PE + VCF` | `250,000` | `18.58 s` | `40.26 s` | `8.91 GiB` | `0 / 0` | — | — | — | — | — | — | `21.118 ms` |
| **`Proxy 10M PE + VCF`** | `10,000,000` | `2:43.70` (`163.70 s`) | `482.56 s` | `9.67 GiB` | **`39 / 78`** | **`15,094.516 ms`** | `1,577.903 ms` | `11,941.300 ms` | **`9,152.497 ms` (`77,007`)** | `3,949.576 ms` | **`11,114.688 ms` (`11.11 s`)** | `46.154 ms` |

**Interpretation:**
- With `RUN_BATCH = 256` across `39` runs and `n_groups = 64` (`4 * 16T`, `262,144` records/wave = `~6,722` records/run/wave), `pre_refill` only tops up cursors to `256` records (`~3.8%` of a wave). The remaining `~96%` of refills execute **serially** inside `fill_groups` (`77,007` calls taking `9.15 s` = `76.6%` of `fill_groups` and `60.6%` of total merge wall time).
- Meanwhile, the parallel BGZF `encode_write` branch finishes in `3.95 s`, leaving 15 cores idle for `11.11 s` (`merge_stall_ms = 11,114.688 ms >= 10.0 s` gate; note that `merge_stall_ms` includes heap/copy work in `fill_groups` alongside the `9.15 s` `serial_refill_ms` on this `5x`-repeated local proxy).
- **Verdict: PROVISIONAL GO for Wave 1 P1.2 zero-thread mid-wave Rayon refill**, pending confirmation on cluster `sr_full10m_vcf`.

---

## 3. Exact Reproducible Commands

### 3.1 Local Commands Run

```bash
# Build release binary and verify 63/63 goldens unchanged
CARGO_BUILD_JOBS=8 cargo build --release --locked -p pulsar-cli
scripts/golden_gate.sh --bin target/release/pulsar

# 1. Full GRCh38 + GENCODE v46 .pidx write with PULSAR_STAGE_TIMERS=1
DATA=$HOME/development/pulsar/data/raw/h9_large
OUT=/tmp/pulsar_p03
mkdir -p "$OUT"
PULSAR_STAGE_TIMERS=1 /usr/bin/time -v ./target/release/pulsar index \
  --fasta "$DATA/GRCh38.fa" --gtf "$DATA/gencode.v46.gtf" \
  --threads 16 -o "$OUT/grch38.pidx" 2> "$OUT/index.stderr"

# 2. Real HG002 250k PE + VCF
mkdir -p "$OUT/hg002_250k"
PULSAR_STAGE_TIMERS=1 /usr/bin/time -v ./target/release/pulsar align --preset sr \
  --fasta "$DATA/GRCh38.fa" --gtf "$DATA/gencode.v46.gtf" \
  --index "$OUT/grch38.pidx" --threads 16 \
  --pair "$DATA/HG002_GM24385_Illumina_PE_1.fastq.gz" "$DATA/HG002_GM24385_Illumina_PE_2.fastq.gz" \
  --vcf "$DATA/HG002_GRCh38_v4.2.1.vcf.gz" \
  -o "$OUT/hg002_250k/x.bam" \
  --out-fraser "$OUT/hg002_250k/f.tsv" --out-counts "$OUT/hg002_250k/c.tsv" \
  --out-ir "$OUT/hg002_250k/ir.tsv" --out-dog "$OUT/hg002_250k/dog.tsv" \
  --out-vcf "$OUT/hg002_250k/v.vcf" --out-qc "$OUT/hg002_250k/qc.json" \
  2> "$OUT/hg002_250k.stderr"

# 3. Local 10.0M-pair full-genome proxy (5x 10 Geuvadis PE samples = 10M pairs, 39 spill runs)
for rep in 1 2 3 4 5; do
  cat "$DATA"/GEUV_*_1.fastq.gz >> "$OUT/geuv_10m_R1.fq.gz"
  cat "$DATA"/GEUV_*_2.fastq.gz >> "$OUT/geuv_10m_R2.fq.gz"
done
mkdir -p "$OUT/proxy_10m"
PULSAR_STAGE_TIMERS=1 /usr/bin/time -v ./target/release/pulsar align --preset sr \
  --fasta "$DATA/GRCh38.fa" --gtf "$DATA/gencode.v46.gtf" \
  --index "$OUT/grch38.pidx" --threads 16 \
  --pair "$OUT/geuv_10m_R1.fq.gz" "$OUT/geuv_10m_R2.fq.gz" \
  --vcf "$DATA/HG002_GRCh38_v4.2.1.vcf.gz" \
  -o "$OUT/proxy_10m/x.bam" \
  --out-fraser "$OUT/proxy_10m/f.tsv" --out-counts "$OUT/proxy_10m/c.tsv" \
  --out-ir "$OUT/proxy_10m/ir.tsv" --out-dog "$OUT/proxy_10m/dog.tsv" \
  --out-vcf "$OUT/proxy_10m/v.vcf" --out-qc "$OUT/proxy_10m/qc.json" \
  2> "$OUT/proxy_10m.stderr"
```

### 3.2 Cluster Commands Required for Missing Datasets / Hardware PMU (`slurm-hpc` Cascade Lake)

Missing locally:
- Cluster `B7 CTRL_02` `sr_full10m_vcf` (`$B/sim/sr/sim/CTRL_02`, `$G/memfix/sub/R{1,2}.fq.gz`, `$I/sr.pidx`)
- Deep `HG002 107.4M PE` FASTQs (not in `data_manifest.toml`; staged on cluster scratch)
- Unprivileged `perf record -e cycles:u` (local workstation has `/proc/sys/kernel/perf_event_paranoid = 4`)

Run on an exclusive Cascade Lake node (`perf_event_paranoid <= 1`):

```bash
# A. Confirm sr_full10m_vcf stage timers on Cascade Lake
PULSAR_STAGE_TIMERS=1 /usr/bin/time -v ./target/release/pulsar align --preset sr \
  --fasta "$B/sim/sr/sim/cohort/reference.fa" --gtf "$B/sim/sr/sim/cohort/aligner.gtf" \
  --index "$I/sr.pidx" --threads 16 \
  --pair "$G/memfix/sub/R1.fq.gz" "$G/memfix/sub/R2.fq.gz" \
  --vcf "$B/sim/sr/sim/CTRL_02/truth_variants.vcf" \
  -o "$OUT/x.bam" --out-fraser "$OUT/f.tsv" --out-counts "$OUT/c.tsv" \
  --out-ir "$OUT/ir.tsv" --out-dog "$OUT/dog.tsv" \
  --out-vcf "$OUT/v.vcf" --out-qc "$OUT/qc.json" 2> "$OUT/sr_full10m_vcf.stderr"

# B. Profile HG002 107.4M PE with symbols (prerequisite baseline for Wave 1 P1.1)
CARGO_BUILD_JOBS=8 cargo build --profile profiling --locked -p pulsar-cli
perf record -e cycles:u -F 997 --call-graph dwarf,16384 -o "$OUT/hg002_107m.perf.data" -- \
  ./target/profiling/pulsar align --preset sr \
  --fasta "$REF/GRCh38.fa" --gtf "$REF/gencode.v46.gtf" \
  --index "$IDX/grch38.pidx" --threads 16 \
  --pair "$HG002_DEEP/R1.fastq.gz" "$HG002_DEEP/R2.fastq.gz" \
  -o "$OUT/hg002.bam" --out-fraser "$OUT/f.tsv" --out-counts "$OUT/c.tsv" \
  --out-vcf "$OUT/v.vcf" --out-qc "$OUT/qc.json"
perf report -i "$OUT/hg002_107m.perf.data" --stdio --no-children --percent-limit 0.5 \
  > "$OUT/hg002_107m.perf.txt"
```

*(Note: For the P1.1 extension-length histogram of `extend_exon_{left,right}` in `crates/pulsar-core/src/aligner_rescue.rs`, collect via a throwaway branch-only atomic histogram counter during the P1.1 cluster A/B run, since `aligner_rescue.rs` is owned by P1.1 and outside P0.3's exclusive file set.)*
