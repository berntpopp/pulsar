#!/usr/bin/env bash
# Derived inputs (idempotent), usage: sbatch prep.sh
#  - $G/in/pe250/R{1,2}.fq.gz: 400k 2x250 pairs (tiled > 192 bp mates) on the B7 pilot chr21+22 reference,
#    pulsar-sim v0.2.1, seed 42
#  - $G/in/q/<sample>_q<k>/R{1,2}.fq.gz: each of the 8 pilot SR samples split into 4 quarters by pair index
#    (pair i -> quarter i mod 4), 32 samples, because splice-screen needs >= 25 samples
#SBATCH -p short -c 8 --mem=16G -t 2:00:00 --exclude=hpc-cpu-43,hpc-cpu-3
set -euo pipefail
G=${PULSAR_GATE:-/data/cephfs-2/unmirrored/groups/scholl/users/poppb_c/pulsar-gate} # inputs (stage.sh), unpurged
P=$G/b7/pilot/sr/sim C=$G/b7/pilot/sr/sim/cohort
if [[ ! -s $G/in/pe250/R2.fq.gz ]]; then
  "$G/b7/bin/pulsar-sim" simulate --mode sr --read-len 250 --frag-mean 450 --frag-sd 80 --reads 400000 \
    --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --gzip --no-sam --seed 42 --threads 8 --sample-id PE250 \
    --out-dir "$G/in/pe250"
  rm -f "$G/in/pe250/truth.bam"
fi
quarter() { # quarter <sample> <R1|R2>
  local q=$G/in/q/$1
  zcat "$P/$1/$2.fq.gz" | awk -v o="$q" -v m="$2" '{ k = int((NR - 1) / 4) % 4; print | ("gzip -1 > " o "_q" k "/" m ".fq.gz.tmp") }'
  for k in 0 1 2 3; do mv "${q}_q$k/$2.fq.gz.tmp" "${q}_q$k/$2.fq.gz"; done
}
for s in CTRL_01 CTRL_02 CTRL_03 CTRL_04 CASE_01 CASE_02 CASE_03 CASE_04; do
  [[ -s $G/in/q/${s}_q3/R2.fq.gz ]] && continue
  mkdir -p "$G/in/q/${s}_q"{0,1,2,3}
  quarter "$s" R1 & p1=$!
  quarter "$s" R2 & p2=$!
  wait "$p1" && wait "$p2"
done
