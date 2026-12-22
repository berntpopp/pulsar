#!/usr/bin/env bash
# Deep-input variant of run.sh: one align over 4 B7 SR samples at once (CTRL_02..CTRL_05, ~120M pairs) under time -v,
# sampling VmRSS and the size of the unlinked spill files every 2 s. Usage: sbatch run_deep.sh <pulsar bin> <tag>
#SBATCH -p medium -c 16 --mem=200G -t 12:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/deep_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
C=$B/sim/sr/sim/cohort
bin=$1 out=$M/out/$2-deep
pairs=()
for s in CTRL_02 CTRL_03 CTRL_04 CTRL_05; do pairs+=(--pair "$B/sim/sr/sim/$s/R1.fq.gz" "$B/sim/sr/sim/$s/R2.fq.gz"); done
rm -rf "$out"; mkdir -p "$out"
{ hostname; lscpu | grep 'Model name'; } >"$out/time.log"
/usr/bin/time -v -a -o "$out/time.log" "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" \
  --index "$B/pulsar_idx/sr.pidx" --threads 16 "${pairs[@]}" -o "$out/x.bam" \
  --out-fraser "$out/f.tsv" --out-counts "$out/c.tsv" --out-ir "$out/ir.tsv" --out-dog "$out/dog.tsv" \
  --out-vcf "$out/v.vcf" --out-qc "$out/qc.json" &
tpid=$!
t0=$(date +%s)
while kill -0 "$tpid" 2>/dev/null; do
  p=$(pgrep -P "$tpid" -n || true)
  rss=$([[ -n $p ]] && awk '/^VmRSS/{print $2}' "/proc/$p/status" 2>/dev/null || echo 0)
  # sorted runs are unlinked files: only the open handles show them
  spill=$({ [[ -n $p ]] && find -L "/proc/$p/fd" -maxdepth 1 -type f -links 0 -printf '%s\n' 2>/dev/null || true; } | awk '{s+=$1} END{print s+0}')
  echo "$(($(date +%s) - t0)) ${rss:-0} $spill" >>"$out/rss.txt"
  sleep 2
done
wait "$tpid"
ls -A "$out" >"$out/files.txt"
