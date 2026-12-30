#!/usr/bin/env bash
# Reproducible 3-BED hap.py evaluation harness for PULSAR v0.27 release validation
# (docs/IDEAS_AND_NEXT_STEPS_v0.27.md §2 I8 step 5 & §5.2 safeguard 4).
#
# Always evaluates and reports a query VCF on three explicit BED denominators:
#   1) per_tool_dpk : per-tool primary MAPQ>=15 DP>=k intersected with GIAB highconf BED
#   2) frozen_v026  : SHA-256-verified frozen v0.26.0 PULSAR DP>=k intersected with GIAB BED
#   3) expr_gtf_giab: aligner-independent expressed-GTF-exon intersected with GIAB BED

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: v027_happy_3bed.sh [OPTIONS]

Required:
  --ref <ref.fa>                  Reference FASTA (indexed with .fai)
  --truth-vcf <truth.vcf.gz>      GIAB truth VCF (bgzipped + indexed)
  --giab-bed <highconf.bed>       GIAB high-confidence BED
  --query-vcf <query.vcf[.gz]>    Query VCF to evaluate
  --query-bam <query.bam>         Query alignment BAM (for BED 1: per-tool DP>=k)
  --frozen-bed <v026_dpk.bed>     Frozen v0.26.0 PULSAR DP>=k BED (BED 2)
  --frozen-bed-sha256 <hex>       Expected SHA-256 of --frozen-bed (enforced)
  --out-dir <dir>                 Output directory for BEDs, hap.py runs, and summary_3bed.tsv

BED 3 (provide either --expressed-bed OR --gtf + --expressed-genes):
  --expressed-bed <bed>           Pre-computed aligner-independent expressed-GTF-exon BED
  --gtf <genes.gtf>               GTF used to extract exons for --expressed-genes
  --expressed-genes <list.txt>    Newline-separated gene_id list (aligner-independent)

Optional:
  --min-dp <int>                  Depth threshold k for BED 1 (default: 4)
  --min-mapq <int>                Minimum MAPQ for samtools depth (default: 15)
  --threads <int>                 Threads for hap.py (default: 16)
  --happy-bin <cmd>               hap.py executable (default: hap.py)
  --engine <vcfeval|xcmp>         hap.py comparison engine (default: vcfeval)
  --sdf <ref.sdf>                 RTG SDF directory (passed to --engine-vcfeval-template)
  --dry-run                       Print planned commands without executing tools
  -h, --help                      Show this help message
EOF
}

REF=""
TRUTH_VCF=""
GIAB_BED=""
QUERY_VCF=""
QUERY_BAM=""
FROZEN_BED=""
FROZEN_SHA256=""
EXPRESSED_BED=""
GTF=""
EXPRESSED_GENES=""
OUT_DIR=""
MIN_DP=4
MIN_MAPQ=15
THREADS=16
HAPPY_BIN="hap.py"
ENGINE="vcfeval"
SDF=""
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref) REF="$2"; shift 2 ;;
    --truth-vcf) TRUTH_VCF="$2"; shift 2 ;;
    --giab-bed) GIAB_BED="$2"; shift 2 ;;
    --query-vcf) QUERY_VCF="$2"; shift 2 ;;
    --query-bam) QUERY_BAM="$2"; shift 2 ;;
    --frozen-bed) FROZEN_BED="$2"; shift 2 ;;
    --frozen-bed-sha256) FROZEN_SHA256="$2"; shift 2 ;;
    --expressed-bed) EXPRESSED_BED="$2"; shift 2 ;;
    --gtf) GTF="$2"; shift 2 ;;
    --expressed-genes) EXPRESSED_GENES="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --min-dp) MIN_DP="$2"; shift 2 ;;
    --min-mapq) MIN_MAPQ="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --happy-bin) HAPPY_BIN="$2"; shift 2 ;;
    --engine) ENGINE="$2"; shift 2 ;;
    --sdf) SDF="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "error: unknown option '$1'" >&2; usage >&2; exit 1 ;;
  esac
done

require_var() {
  local name="$1" val="$2"
  if [[ -z "$val" ]]; then
    echo "error: missing required option $name" >&2
    exit 1
  fi
}

require_var "--ref" "$REF"
require_var "--truth-vcf" "$TRUTH_VCF"
require_var "--giab-bed" "$GIAB_BED"
require_var "--query-vcf" "$QUERY_VCF"
require_var "--query-bam" "$QUERY_BAM"
require_var "--frozen-bed" "$FROZEN_BED"
require_var "--frozen-bed-sha256" "$FROZEN_SHA256"
require_var "--out-dir" "$OUT_DIR"

if [[ -z "$EXPRESSED_BED" && ( -z "$GTF" || -z "$EXPRESSED_GENES" ) ]]; then
  echo "error: provide --expressed-bed OR both --gtf and --expressed-genes for BED 3" >&2
  exit 1
fi

if ! [[ "$MIN_DP" =~ ^[0-9]+$ && "$MIN_DP" -ge 1 ]]; then
  echo "error: --min-dp must be a positive integer (got '$MIN_DP')" >&2
  exit 1
fi

if ! [[ "$ENGINE" == "vcfeval" || "$ENGINE" == "xcmp" ]]; then
  echo "error: --engine must be vcfeval or xcmp (got '$ENGINE')" >&2
  exit 1
fi

run_cmd() {
  if [[ "$DRY_RUN" -eq 1 ]]; then
    printf '[dry-run]'
    printf ' %q' "$@"
    printf '\n'
  else
    "$@"
  fi
}

check_file() {
  local path="$1"
  if [[ "$DRY_RUN" -eq 0 && ! -f "$path" ]]; then
    echo "error: file not found: $path" >&2
    exit 1
  fi
}

check_tool() {
  local bin="$1"
  if [[ "$DRY_RUN" -eq 0 ]] && ! command -v "$bin" >/dev/null 2>&1; then
    echo "error: required executable not found on PATH: $bin" >&2
    exit 1
  fi
}

for f in "$REF" "$TRUTH_VCF" "$GIAB_BED" "$QUERY_VCF" "$QUERY_BAM" "$FROZEN_BED"; do
  check_file "$f"
done
if [[ -n "$EXPRESSED_BED" ]]; then
  check_file "$EXPRESSED_BED"
else
  check_file "$GTF"
  check_file "$EXPRESSED_GENES"
fi

for tool in samtools bedtools sha256sum python3 "$HAPPY_BIN"; do
  check_tool "$tool"
done

BED_DIR="${OUT_DIR}/beds"
HAPPY_DIR="${OUT_DIR}/happy"
run_cmd mkdir -p "$BED_DIR" "$HAPPY_DIR"

# --- Verify SHA-256 of frozen v0.26.0 PULSAR BED (BED 2) ---
if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[dry-run] verify sha256(${FROZEN_BED}) == ${FROZEN_SHA256}"
else
  ACTUAL_SHA="$(sha256sum "$FROZEN_BED" | awk '{print $1}')"
  if [[ "${ACTUAL_SHA,,}" != "${FROZEN_SHA256,,}" ]]; then
    echo "error: SHA-256 mismatch for --frozen-bed (${FROZEN_BED})" >&2
    echo "  expected: ${FROZEN_SHA256,,}" >&2
    echo "  actual  : ${ACTUAL_SHA,,}" >&2
    exit 1
  fi
fi

# --- BED 1: per-tool primary MAPQ>=MIN_MAPQ DP>=MIN_DP ∩ GIAB highconf ---
BED1_RAW="${BED_DIR}/bed1_per_tool_dp${MIN_DP}.raw.bed"
BED1_FINAL="${BED_DIR}/bed1_per_tool_dp${MIN_DP}.giab.bed"
if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[dry-run] samtools depth -G 0x904 -Q ${MIN_MAPQ} ${QUERY_BAM} | awk dp>=${MIN_DP} | bedtools merge | bedtools intersect -a - -b ${GIAB_BED} > ${BED1_FINAL}"
else
  samtools depth -G 0x904 -Q "$MIN_MAPQ" "$QUERY_BAM" \
    | awk -v k="$MIN_DP" 'BEGIN{OFS="\t"} $3 >= k {print $1, $2-1, $2}' \
    | bedtools merge -i - > "$BED1_RAW"
  bedtools intersect -a "$BED1_RAW" -b "$GIAB_BED" | bedtools sort -i - | bedtools merge -i - > "$BED1_FINAL"
fi

# --- BED 2: SHA-256-frozen v0.26.0 PULSAR DP>=k ∩ GIAB highconf ---
BED2_FINAL="${BED_DIR}/bed2_frozen_v026_dp${MIN_DP}.giab.bed"
if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[dry-run] bedtools intersect -a ${FROZEN_BED} -b ${GIAB_BED} | bedtools sort -i - | bedtools merge -i - > ${BED2_FINAL}"
else
  bedtools intersect -a "$FROZEN_BED" -b "$GIAB_BED" | bedtools sort -i - | bedtools merge -i - > "$BED2_FINAL"
fi

# --- BED 3: aligner-independent expressed-GTF-exon ∩ GIAB highconf ---
BED3_FINAL="${BED_DIR}/bed3_expressed_gtf_exon.giab.bed"
if [[ -n "$EXPRESSED_BED" ]]; then
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] bedtools intersect -a ${EXPRESSED_BED} -b ${GIAB_BED} | bedtools sort -i - | bedtools merge -i - > ${BED3_FINAL}"
  else
    bedtools intersect -a "$EXPRESSED_BED" -b "$GIAB_BED" | bedtools sort -i - | bedtools merge -i - > "$BED3_FINAL"
  fi
else
  BED3_RAW="${BED_DIR}/bed3_expressed_gtf_exon.raw.bed"
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] extract exons from ${GTF} for genes in ${EXPRESSED_GENES} -> ${BED3_RAW} -> intersect ${GIAB_BED} -> ${BED3_FINAL}"
  else
    python3 - "$GTF" "$EXPRESSED_GENES" "$BED3_RAW" <<'PY'
import re, sys
gtf_path, genes_path, out_path = sys.argv[1:4]
wanted = {line.strip() for line in open(genes_path) if line.strip() and not line.startswith("#")}
gene_re = re.compile(r'gene_id "([^"]+)"')
with open(gtf_path) as fin, open(out_path, "w") as fout:
    for line in fin:
        if not line or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "exon":
            continue
        m = gene_re.search(cols[8])
        if m and m.group(1) in wanted:
            start0 = max(0, int(cols[3]) - 1)
            end0 = int(cols[4])
            if end0 > start0:
                fout.write(f"{cols[0]}\t{start0}\t{end0}\n")
PY
    bedtools sort -i "$BED3_RAW" | bedtools merge -i - \
      | bedtools intersect -a - -b "$GIAB_BED" | bedtools sort -i - | bedtools merge -i - > "$BED3_FINAL"
  fi
fi

# --- Run hap.py across all 3 BEDs ---
run_happy_one() {
  local label="$1" bed="$2"
  local prefix="${HAPPY_DIR}/${label}"
  local cmd=(
    "$HAPPY_BIN" "$TRUTH_VCF" "$QUERY_VCF"
    -f "$bed"
    -r "$REF"
    -o "$prefix"
    --threads "$THREADS"
    --engine "$ENGINE"
  )
  if [[ -n "$SDF" && "$ENGINE" == "vcfeval" ]]; then
    cmd+=(--engine-vcfeval-template "$SDF")
  fi
  run_cmd "${cmd[@]}"
}

run_happy_one "bed1_per_tool_dp${MIN_DP}" "$BED1_FINAL"
run_happy_one "bed2_frozen_v026_dp${MIN_DP}" "$BED2_FINAL"
run_happy_one "bed3_expressed_gtf_exon" "$BED3_FINAL"

# --- Record SHA-256 manifest and unified 3-BED summary table ---
SUMMARY_TSV="${OUT_DIR}/summary_3bed.tsv"
MANIFEST_SHA="${OUT_DIR}/manifest_3bed.sha256"

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[dry-run] sha256sum ${BED1_FINAL} ${BED2_FINAL} ${BED3_FINAL} ${FROZEN_BED} > ${MANIFEST_SHA}"
  echo "[dry-run] parse ${HAPPY_DIR}/*.summary.csv -> ${SUMMARY_TSV}"
  exit 0
fi

sha256sum "$BED1_FINAL" "$BED2_FINAL" "$BED3_FINAL" "$FROZEN_BED" > "$MANIFEST_SHA"

python3 - "$HAPPY_DIR" "$BED1_FINAL" "$BED2_FINAL" "$BED3_FINAL" "$MIN_DP" "$SUMMARY_TSV" <<'PY'
import csv, pathlib, sys

happy_dir = pathlib.Path(sys.argv[1])
beds = [
    (f"bed1_per_tool_dp{sys.argv[5]}", pathlib.Path(sys.argv[2])),
    (f"bed2_frozen_v026_dp{sys.argv[5]}", pathlib.Path(sys.argv[3])),
    ("bed3_expressed_gtf_exon", pathlib.Path(sys.argv[4])),
]
out_tsv = pathlib.Path(sys.argv[6])

def bed_bp(p: pathlib.Path) -> int:
    total = 0
    with p.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            total += int(cols[2]) - int(cols[1])
    return total

header = [
    "bed_id", "bed_bp", "type", "filter",
    "truth_total", "truth_tp", "truth_fn", "query_total", "query_fp",
    "recall", "precision", "f1",
]
with out_tsv.open("w", newline="") as fout:
    w = csv.writer(fout, delimiter="\t")
    w.writerow(header)
    for label, bed_path in beds:
        bp = bed_bp(bed_path)
        csv_path = happy_dir / f"{label}.summary.csv"
        with csv_path.open() as fin:
            for row in csv.DictReader(fin):
                if row.get("Filter") != "PASS":
                    continue
                w.writerow([
                    label, bp, row["Type"], row["Filter"],
                    row["TRUTH.TOTAL"], row["TRUTH.TP"], row["TRUTH.FN"],
                    row["QUERY.TOTAL"], row["QUERY.FP"],
                    row["METRIC.Recall"], row["METRIC.Precision"], row["METRIC.F1_Score"],
                ])
print(f"Wrote 3-BED summary: {out_tsv}")
PY
