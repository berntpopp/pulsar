#!/usr/bin/env bash
# run.sh plus /proc/<pid>/smaps_rollup every 5 s (anon vs file-backed vs THP RSS) and stderr capture
# (PULSAR_MEM_REPORT=1 prints index component sizes there).
# Usage: sbatch probe.sh <pulsar bin> <tag> <full|10M> [VAR=value ...]   (extra args go to `env` for pulsar only,
# e.g. MALLOC_ARENA_MAX=4 or LD_PRELOAD=/usr/lib64/libjemalloc.so.2). DROP="--out-vcf ..." (sbatch env) omits
# those output flags, to attribute memory to the accumulator behind each output.
#SBATCH -p short -c 16 --mem=128G -t 4:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/probe_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
C=$B/sim/sr/sim/cohort S=$B/sim/sr/sim/CTRL_02
bin=$1 tag=$2 depth=$3 out=$M/out/$2-$3
shift 3
r=$S
[[ $depth == 10M ]] && r=$M/sub
rm -rf "$out"; mkdir -p "$out"
outs=()
for kv in -o:x.bam --out-fraser:f.tsv --out-counts:c.tsv --out-ir:ir.tsv --out-dog:dog.tsv --out-vcf:v.vcf \
  --out-qc:qc.json; do
  [[ " ${DROP:-} " == *" ${kv%%:*} "* ]] || outs+=("${kv%%:*}" "$out/${kv#*:}")
done
{ hostname; lscpu | grep 'Model name'; echo "env: $* drop: ${DROP:-}"; } >"$out/time.log"
/usr/bin/time -v -a -o "$out/time.log" env PULSAR_MEM_REPORT=1 "$@" "$bin" align --preset sr --fasta "$C/reference.fa" \
  --gtf "$C/aligner.gtf" --index "$B/pulsar_idx/sr.pidx" --threads 16 --pair "$r/R1.fq.gz" "$r/R2.fq.gz" \
  "${outs[@]}" 2>"$out/stderr.txt" &
tpid=$!
t0=$(date +%s)
p=
# rss.txt: seconds VmRSS_kB spill_bytes (summary.sh format); smaps.txt: seconds Rss Anonymous AnonHugePages file-backed (kB)
while kill -0 "$tpid" 2>/dev/null; do
  [[ -z $p ]] && p=$(pgrep -P "$tpid" -n || true)
  t=$(($(date +%s) - t0))
  if [[ -n $p ]]; then
    awk -v t="$t" '/^VmRSS/{print t, $2, 0}' "/proc/$p/status" 2>/dev/null >>"$out/rss.txt" || true
    awk -v t="$t" '/^Rss:/{r=$2} /^Anonymous:/{a=$2} /^AnonHugePages:/{h=$2} END{if (r) print t, r, a, h, r - a}' \
      "/proc/$p/smaps_rollup" 2>/dev/null >>"$out/smaps.txt" || true
  fi
  sleep 5
done
wait "$tpid"
ls -A "$out" >"$out/files.txt"
