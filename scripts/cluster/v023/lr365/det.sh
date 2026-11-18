#!/usr/bin/env bash
# 16 vs 3 threads, same binary, one sample: SAM (minus @PG), phased VCF, ASJ, fusions must be byte-identical.
#   PBIN=<bin> [NR=1] sbatch det.sh <cohort> <sample> <outdir>
#SBATCH -J lr365det -p short -c 16 --mem=80G -t 4:00:00 --exclude=hpc-cpu-43
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
s=$2 o=$3/$1/$s; mkdir -p "$o" && cd "$o"
export PULSAR_JUNCTION_NEUTRAL_RANK=${NR:-1}
fq=$SIM/$s/R1.fq.gz; [[ -s $fq ]] || fq=$SIM/$s/R1.fq
for t in 16 3; do
  "${PBIN:?}" align --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" --index "$B/pulsar_idx/sr_v3_rel21.pidx" \
    --threads $t --long "$fq" -o t$t.sam --out-phased-vcf t$t.vcf --out-asj t$t.asj.tsv --out-fusions t$t.fus.tsv
  grep -v '^@PG' t$t.sam | sha256sum | cut -c1-64 > t$t.sam.body.sha256 && rm t$t.sam
done
ok=1
for f in sam.body.sha256 vcf asj.tsv fus.tsv; do cmp -s t16.$f t3.$f || { echo "DIFF $f"; ok=0; }; done
echo "$1 $s det16v3 identical=$ok"
