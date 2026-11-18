#!/usr/bin/env bash
# Share of second-opinion decisions skipped because an indexed VCF variant lies in the aligned spans
# (#365 review). Diag build (DIAG_BLIND counters, branch diag/v023-vcfskip, not merged) on one B7 LR
# sample, first 400k reads, with an index built with and without that sample's truth VCF.
#   sbatch vcfskip.sh <cohort> <sample> <diag tag>
#SBATCH -J lr365vcf -p short -c 16 --mem=80G -t 4:00:00 --exclude=hpc-cpu-43
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress
s=$2 bin=$R/bin/pulsar-$3
o=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365/vcfskip/$COH.$s; mkdir -p "$o"; cd "$o"
fq=$SIM/$s/R1.fq.gz; [[ -s $fq ]] || fq=$SIM/$s/R1.fq
[[ -s in.fq ]] || { zcat -f "$fq" || true; } | head -n 1600000 > in.fq
[[ -s vcf.pidx ]] || "$bin" index --fasta "$REF" --gtf "$GTF" --vcf "$SIM/$s/truth_variants.vcf" --threads 16 -o vcf.pidx
grep -vc '^#' "$SIM/$s/truth_variants.vcf" | sed 's/^/truth_variants=/'
for idx in "$B/pulsar_idx/sr_v3_rel21.pidx" vcf.pidx; do
  for nr in 0 1; do
    echo "== index=$(basename "$idx") neutral_rank=$nr"
    PULSAR_JUNCTION_NEUTRAL_RANK=$nr "$bin" align --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" --index "$idx" \
      --threads 16 --long in.fq -o x.sam 2>&1 | grep DIAG_BLIND
    grep -vc '^@' x.sam | sed 's/^/sam_records=/'; rm -f x.sam
  done
done
rm -f vcf.pidx in.fq
