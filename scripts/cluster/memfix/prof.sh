#!/usr/bin/env bash
# run.sh plus a per-thread CPU sampler: every 1 s, `t tid utime+stime(ticks)` for each thread of pulsar
# into threads.txt (main thread tid == pid), to find serial phases. Usage: sbatch prof.sh <pulsar bin> <tag> <full|10M|1M> (THREADS=n overrides 16, PIDX=<file> the index)
#SBATCH -p short -c 16 --mem=128G -t 4:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/prof_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
C=$B/sim/sr/sim/cohort S=$B/sim/sr/sim/CTRL_02
bin=$1 tag=$2 depth=$3 out=$M/out/$2-$3
r=$S
[[ $depth == 10M ]] && r=$M/sub
[[ $depth == 1M ]] && r=$M/sub1 # head -n 4000000 of sub/R{1,2}.fq.gz
rm -rf "$out"; mkdir -p "$out"
{ hostname; lscpu | grep 'Model name'; } >"$out/time.log"
/usr/bin/time -v -a -o "$out/time.log" "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" \
  --index "${PIDX:-$B/pulsar_idx/sr.pidx}" --threads "${THREADS:-16}" --pair "$r/R1.fq.gz" "$r/R2.fq.gz" -o "$out/x.bam" \
  --out-fraser "$out/f.tsv" --out-counts "$out/c.tsv" --out-ir "$out/ir.tsv" --out-dog "$out/dog.tsv" \
  --out-vcf "$out/v.vcf" --out-qc "$out/qc.json" 2>"$out/stderr.txt" &
tpid=$!
t0=$(date +%s.%N)
p=
while kill -0 "$tpid" 2>/dev/null; do
  [[ -z $p ]] && p=$(pgrep -P "$tpid" -n || true)
  if [[ -n $p ]]; then
    t=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b - a}')
    awk -v t="$t" '{print t, $1, $14 + $15}' /proc/"$p"/task/*/stat 2>/dev/null >>"$out/threads.txt" || true
    awk -v t="$t" '/^VmRSS/{print t, $2}' /proc/"$p"/status 2>/dev/null >>"$out/rss.txt" || true
  fi
  sleep 1
done
wait "$tpid"
echo "pid $p" >>"$out/time.log"
ls -A --full-time "$out" >"$out/files.txt"
