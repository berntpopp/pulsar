#!/usr/bin/env bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=64G -t 6:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# h10_long.sh <tag> <pulsar bin> <ont_drna|ont_cdna|hifi>: H10 long-read align (competitor_bench.sh align_cmd,
# pulsar_main.pidx) under GNU time, SAM body md5 (byte-identity check), BAM, pulsar-sim 1cb14ac score.
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; C=$SCR/competitor_bench; L=$SCR/v020/lr
tag=$1 bin=$2 ds=$3
D=$HOME/work/PULSAR/data/raw/h9_large T=${SLURM_CPUS_PER_TASK:-16}
ST=$L/shim/bin/samtools SIM=$SCR/h7c/target_sim/release/pulsar-sim
O=$L/h10/$ds/$tag && mkdir -p "$L/h10/$ds"
{ hostname; lscpu | grep 'Model name'; md5sum "$bin"; } >"$O.time"
/usr/bin/time -v -a -o "$O.time" "$bin" align --preset "${ds//_/-}" --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
  --index "$C/index/pulsar_main.pidx" --long "$C/sim/$ds/R1.fq" --threads "$T" -o "$O.sam"
grep -v '^@' "$O.sam" | md5sum >"$O.body.md5"
grep '^@' "$O.sam" >"$O.header.sam"
"$ST" view -@4 -b -o "$O.bam" "$O.sam" && rm "$O.sam"
"$SIM" score --truth-dir "$C/sim/$ds" --sam "$O.bam" --out "$O.alignment.json" >/dev/null
echo "done $O"
