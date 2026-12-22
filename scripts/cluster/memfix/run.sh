#!/usr/bin/env bash
# B7 VCF-free SR align of CTRL_02 under time -v, sampling VmRSS and the size of the unlinked spill files every 2 s.
# Usage: sbatch run.sh <pulsar bin> <tag> <full|10M>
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
/usr/bin/time -v -a -o "$out/time.log" "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" \
  --index "$B/pulsar_idx/sr.pidx" --threads 16 --pair "$r/R1.fq.gz" "$r/R2.fq.gz" -o "$out/x.bam" \
  --out-fraser "$out/f.tsv" --out-counts "$out/c.tsv" --out-ir "$out/ir.tsv" --out-dog "$out/dog.tsv" \
  --out-vcf "$out/v.vcf" --out-qc "$out/qc.json" &
tpid=$!
t0=$(date +%s)
# seconds  VmRSS_kB  spill_bytes, every 2 s while pulsar runs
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
