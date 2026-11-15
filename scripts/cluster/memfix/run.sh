#!/usr/bin/env bash
# B7 VCF-free SR align of CTRL_02 under time -v. Usage: sbatch run.sh <pulsar bin> <tag> <full|10M>
#SBATCH -p short -c 16 --mem=128G -t 4:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/run_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
C=$B/sim/sr/sim/cohort S=$B/sim/sr/sim/CTRL_02
bin=$1 tag=$2 depth=$3 out=$M/out/$2-$3
r=$S
[[ $depth == 10M ]] && r=$M/sub
rm -rf "$out"; mkdir -p "$out"
{ hostname; lscpu | grep 'Model name'; } >"$out/time.log"
# peak spill-dir size, sampled every 5 s
(while sleep 5; do du -sb "$out"/x.bam.pulsar-sort.* 2>/dev/null | awk '{s+=$1} END{print s+0}'; done >"$out/spill_du.txt") &
du_pid=$!
/usr/bin/time -v -a -o "$out/time.log" "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" \
  --index "$B/pulsar_idx/sr.pidx" --threads 16 --pair "$r/R1.fq.gz" "$r/R2.fq.gz" -o "$out/x.bam" \
  --out-fraser "$out/f.tsv" --out-counts "$out/c.tsv" --out-ir "$out/ir.tsv" --out-dog "$out/dog.tsv" \
  --out-vcf "$out/v.vcf" --out-qc "$out/qc.json"
kill "$du_pid" || true
ls -A "$out" >"$out/files.txt"
