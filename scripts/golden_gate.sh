#!/usr/bin/env bash
# Tier-0 Offline CI Golden Gate for PULSAR (#384).
#
# Runs deterministic short-read, ONT cDNA, PacBio HiFi, and 25-sample cohort
# (`splice-screen --null bb-ae` + `outrider --null nb-ae`) fixtures completely
# offline, asserts exact 1T vs 4T thread determinism, enforces the <150 KiB
# fixture size budget, and checks SHA-256 digests against
# `fixtures/golden/manifest.tsv`.
#
# Usage:
#   scripts/golden_gate.sh                  # verify against committed manifest
#   scripts/golden_gate.sh --update         # regenerate fixtures/golden/manifest.tsv
#   scripts/golden_gate.sh --bin /path/bin  # test a specific pulsar binary
set -euo pipefail
cd "$(dirname "$0")/.."

UPDATE=0
BIN="${PULSAR_BIN:-target/release/pulsar}"
while (($# > 0)); do
  case "$1" in
    --update) UPDATE=1; shift ;;
    --bin) BIN="$2"; shift 2 ;;
    *) echo "usage: $0 [--update] [--bin <pulsar-bin>]" >&2; exit 2 ;;
  esac
done

MANIFEST="fixtures/golden/manifest.tsv"
MAX_FIXTURE_KIB=150

# 1. Enforce committed fixture size budget (< 150 KiB).
size_kib=$(du -sk fixtures/golden | awk '{print $1}')
if ((size_kib > MAX_FIXTURE_KIB)); then
  echo "FAIL: fixtures/golden is ${size_kib} KiB (max ${MAX_FIXTURE_KIB} KiB)" >&2
  exit 1
fi
echo "==> fixtures/golden size: ${size_kib} KiB (limit ${MAX_FIXTURE_KIB} KiB)"

if [[ ! -x "$BIN" ]]; then
  echo "==> building release binary ($BIN not found)"
  cargo build --release --locked -p pulsar-cli
  BIN="target/release/pulsar"
fi

WORK=$(mktemp -d "${TMPDIR:-/tmp}/pulsar-golden.XXXXXX")
trap 'rm -rf "$WORK"' EXIT

hash_file() {
  local kind="$1" path="$2"
  case "$kind" in
    sam) grep -v '^@PG' "$path" | sha256sum | awk '{print $1}' ;;
    vcf) grep -v '^##source=' "$path" | sha256sum | awk '{print $1}' ;;
    *) sha256sum "$path" | awk '{print $1}' ;;
  esac
}

assert_same() {
  local label="$1" kind="$2" a="$3" b="$4"
  local ha hb
  ha=$(hash_file "$kind" "$a")
  hb=$(hash_file "$kind" "$b")
  if [[ "$ha" != "$hb" ]]; then
    echo "FAIL: 1T vs 4T thread-determinism mismatch on ${label} (${ha} != ${hb})" >&2
    exit 1
  fi
}

REF="fixtures/golden/reference.fa"
GTF="fixtures/golden/transcripts.gtf"

# 2. Short-read (Illumina PE) — 1T vs 4T determinism + outputs.
echo "==> golden: sr (1T & 4T)"
for t in 1 4; do
  "$BIN" align --preset sr --fasta "$REF" --gtf "$GTF" \
    --pair fixtures/golden/sr/R1.fq.gz fixtures/golden/sr/R2.fq.gz \
    -o "$WORK/sr_${t}.sam" \
    --out-vcf "$WORK/sr_${t}.vcf" \
    --out-fraser "$WORK/sr_${t}.fraser.tsv" \
    --out-counts "$WORK/sr_${t}.counts.tsv" \
    --out-fusions "$WORK/sr_${t}.fusions.tsv" \
    --threads "$t" >/dev/null
done
assert_same "sr.sam" sam "$WORK/sr_1.sam" "$WORK/sr_4.sam"
assert_same "sr.vcf" vcf "$WORK/sr_1.vcf" "$WORK/sr_4.vcf"
assert_same "sr.fraser.tsv" raw "$WORK/sr_1.fraser.tsv" "$WORK/sr_4.fraser.tsv"
assert_same "sr.counts.tsv" raw "$WORK/sr_1.counts.tsv" "$WORK/sr_4.counts.tsv"
assert_same "sr.fusions.tsv" raw "$WORK/sr_1.fusions.tsv" "$WORK/sr_4.fusions.tsv"

# 3. ONT cDNA — 1T vs 4T determinism + outputs.
echo "==> golden: ont-cdna (1T & 4T)"
for t in 1 4; do
  "$BIN" align --preset ont-cdna --fasta "$REF" --gtf "$GTF" \
    --long fixtures/golden/ont-cdna/R1.fq.gz \
    -o "$WORK/ont_${t}.sam" \
    --out-phased-vcf "$WORK/ont_${t}.vcf" \
    --out-asj "$WORK/ont_${t}.asj.tsv" \
    --out-fusions "$WORK/ont_${t}.fusions.tsv" \
    --threads "$t" >/dev/null
done
assert_same "ont_cdna.sam" sam "$WORK/ont_1.sam" "$WORK/ont_4.sam"
assert_same "ont_cdna.vcf" vcf "$WORK/ont_1.vcf" "$WORK/ont_4.vcf"
assert_same "ont_cdna.asj.tsv" raw "$WORK/ont_1.asj.tsv" "$WORK/ont_4.asj.tsv"
assert_same "ont_cdna.fusions.tsv" raw "$WORK/ont_1.fusions.tsv" "$WORK/ont_4.fusions.tsv"

# 4. PacBio HiFi — 1T vs 4T determinism + outputs.
echo "==> golden: hifi (1T & 4T)"
for t in 1 4; do
  "$BIN" align --preset hifi --fasta "$REF" --gtf "$GTF" \
    --long fixtures/golden/hifi/R1.fq.gz \
    -o "$WORK/hifi_${t}.sam" \
    --out-phased-vcf "$WORK/hifi_${t}.vcf" \
    --out-asj "$WORK/hifi_${t}.asj.tsv" \
    --out-fusions "$WORK/hifi_${t}.fusions.tsv" \
    --threads "$t" >/dev/null
done
assert_same "hifi.sam" sam "$WORK/hifi_1.sam" "$WORK/hifi_4.sam"
assert_same "hifi.vcf" vcf "$WORK/hifi_1.vcf" "$WORK/hifi_4.vcf"
assert_same "hifi.asj.tsv" raw "$WORK/hifi_1.asj.tsv" "$WORK/hifi_4.asj.tsv"
assert_same "hifi.fusions.tsv" raw "$WORK/hifi_1.fusions.tsv" "$WORK/hifi_4.fusions.tsv"

# 5. Deterministic 25-sample cohort (`splice-screen --null bb-ae` + `outrider --null nb-ae`).
echo "==> golden: cohort (splice-screen bb-ae + outrider nb-ae)"
python3 - "$WORK/cohort" <<'PY'
import os, sys
out_dir = sys.argv[1]
os.makedirs(out_dir, exist_ok=True)
n_samples, n_juncs, n_genes = 25, 12, 16
for s in range(n_samples):
    f_rows = ["chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard"]
    for j in range(n_juncs):
        d = 1000 + j * 500
        a = d + 200
        base_k = 40 + ((s * 7 + j * 13) % 15)
        u_d = 10 + ((s * 3 + j * 5) % 6)
        u_a = 10 + ((s * 5 + j * 3) % 6)
        # Plant a strong splicing outlier at (s=0, j=0) and (s=1, j=1)
        if (s, j) in ((0, 0), (1, 1)):
            base_k, u_d, u_a = 3, 45, 45
        jac = base_k / (base_k + u_d + u_a)
        f_rows.append(f"chr1\t{d}\t{a}\t+\t{base_k}\t{u_d}\t{u_a}\t{jac:.6f}")
    with open(f"{out_dir}/S{s:02d}.fraser.tsv", "w") as fh:
        fh.write("\n".join(f_rows) + "\n")

    g_rows = ["gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr"]
    for g in range(n_genes):
        raw = 200 + ((s * 11 + g * 17) % 60)
        if (s, g) == (0, 0):
            raw = 12
        elif (s, g) == (1, 1):
            raw = 1800
        tpm = raw * 2.5
        g_rows.append(f"G{g:02d}\tGENE{g:02d}\tchr1\t+\t{raw}\t{tpm:.2f}\t1.0")
    with open(f"{out_dir}/S{s:02d}.genes.tsv", "w") as fh:
        fh.write("\n".join(g_rows) + "\n")
PY

FRASER_ARGS=()
GENE_ARGS=()
for s in $(seq -w 0 24); do
  FRASER_ARGS+=("S${s}=$WORK/cohort/S${s}.fraser.tsv")
  GENE_ARGS+=("S${s}=$WORK/cohort/S${s}.genes.tsv")
done

"$BIN" splice-screen --null bb-ae --latent-q 2 -o "$WORK/cohort_splice.tsv" "${FRASER_ARGS[@]}" >/dev/null
"$BIN" splice-screen --null bb-ae --latent-q 2 --all -o "$WORK/cohort_splice_all.tsv" "${FRASER_ARGS[@]}" >/dev/null
"$BIN" outrider --null nb-ae --latent-q 2 -o "$WORK/cohort_outrider.tsv" "${GENE_ARGS[@]}" >/dev/null

# 6. Collect canonicalized SHA-256 digests.
ACTUAL="$WORK/actual_manifest.tsv"
{
  printf "artifact\tsha256\n"
  printf "sr.sam\t%s\n" "$(hash_file sam "$WORK/sr_4.sam")"
  printf "sr.vcf\t%s\n" "$(hash_file vcf "$WORK/sr_4.vcf")"
  printf "sr.fraser.tsv\t%s\n" "$(hash_file raw "$WORK/sr_4.fraser.tsv")"
  printf "sr.counts.tsv\t%s\n" "$(hash_file raw "$WORK/sr_4.counts.tsv")"
  printf "sr.fusions.tsv\t%s\n" "$(hash_file raw "$WORK/sr_4.fusions.tsv")"
  printf "ont_cdna.sam\t%s\n" "$(hash_file sam "$WORK/ont_4.sam")"
  printf "ont_cdna.vcf\t%s\n" "$(hash_file vcf "$WORK/ont_4.vcf")"
  printf "ont_cdna.asj.tsv\t%s\n" "$(hash_file raw "$WORK/ont_4.asj.tsv")"
  printf "ont_cdna.fusions.tsv\t%s\n" "$(hash_file raw "$WORK/ont_4.fusions.tsv")"
  printf "hifi.sam\t%s\n" "$(hash_file sam "$WORK/hifi_4.sam")"
  printf "hifi.vcf\t%s\n" "$(hash_file vcf "$WORK/hifi_4.vcf")"
  printf "hifi.asj.tsv\t%s\n" "$(hash_file raw "$WORK/hifi_4.asj.tsv")"
  printf "hifi.fusions.tsv\t%s\n" "$(hash_file raw "$WORK/hifi_4.fusions.tsv")"
  printf "cohort.splice_screen.tsv\t%s\n" "$(hash_file raw "$WORK/cohort_splice.tsv")"
  printf "cohort.splice_screen_all.tsv\t%s\n" "$(hash_file raw "$WORK/cohort_splice_all.tsv")"
  printf "cohort.outrider.tsv\t%s\n" "$(hash_file raw "$WORK/cohort_outrider.tsv")"
} > "$ACTUAL"

if ((UPDATE)); then
  cp "$ACTUAL" "$MANIFEST"
  echo "==> updated $MANIFEST ($(wc -l <"$MANIFEST") lines)"
  exit 0
fi

if [[ ! -f "$MANIFEST" ]]; then
  echo "FAIL: $MANIFEST missing (run scripts/golden_gate.sh --update)" >&2
  exit 1
fi

if ! diff -u "$MANIFEST" "$ACTUAL"; then
  echo "FAIL: Tier-0 golden digest drift detected!" >&2
  echo "If this change is intentional, run 'scripts/golden_gate.sh --update'," >&2
  echo "document the rationale in docs/intended-divergences.md, and mark the PR (OUTPUT-CHANGING)." >&2
  exit 1
fi

echo "==> Tier-0 golden gate PASS (16/16 artifacts match, 1T==4T deterministic)"
