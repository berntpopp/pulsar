#!/usr/bin/env bash
# Timing job (v0.19.1 protocol): exclusive E5-2667 v4 node, builds alternate on the same node,
# page cache warmed before each run, /usr/bin/time -v + 0.5 s per-thread sampler.
# Usage: [RUNS=<dir>] sbatch -J t_<ds> tjob.sh <ctrl|pe250|ont_cdna> <tag>:<threads>:<rep> ...   (tag: base|i020 -> target-<tag>-plain)
#SBATCH -p short --exclusive --constraint=broadwell --mem=0 -t 3:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/perf/logs/%x_%j.log
set -uo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; V=$SCR/v020; P=$V/perf
W=/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large   # the index was built from these (read-only)
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
IDX=$SCR/competitor_bench/index/pulsar_main.pidx
FA=$W/GRCh38.fa; GTF=$W/gencode.v46.gtf
grep -q 'E5-2667 v4' /proc/cpuinfo || { echo "not E5-2667 v4: $(hostname) $(grep -m1 'model name' /proc/cpuinfo)"; exit 3; }
ds=$1; shift
case $ds in
  ctrl)     D=$SCR/h7_cohort/sim/CTRL_01; IN=(--pair "$D/R1.fq.gz" "$D/R2.fq.gz"); WARM=("$D/R1.fq.gz" "$D/R2.fq.gz") ;;
  pe250)    D=$SCR/competitor_bench/sim/sr_pe250; IN=(--pair "$D/R1.fq" "$D/R2.fq"); WARM=("$D/R1.fq" "$D/R2.fq") ;;
  ont_cdna) D=$SCR/competitor_bench/sim/ont_cdna; IN=(--preset ont-cdna --long "$D/R1.fq"); WARM=("$D/R1.fq") ;;
  *) echo "unknown dataset $ds"; exit 2 ;;
esac
OUT=${RUNS:-$P/timing/runs}/$ds; mkdir -p "$OUT"   # RUNS: separate dir for bisect repeats
for spec in "$@"; do
  IFS=: read -r tag T rep <<< "$spec"
  BIN=$V/target-$tag-plain/release/pulsar; o=$OUT/$tag.t$T.r$rep
  if [[ $ds == ont_cdna ]]; then OUTS=(-o "$o.sam" --out-asj "$o.asj.tsv")
  else OUTS=(-o "$o.bam" --out-counts "$o.genes.tsv" --out-fraser "$o.fraser.tsv" --out-qc "$o.qc.json"); fi
  rm -f "$o".*
  cat "$IDX" "$FA" "$GTF" "${WARM[@]}" "$BIN" > /dev/null   # warm the page cache
  { hostname; grep -m1 'model name' /proc/cpuinfo; md5sum "$BIN"; date -Is; } > "$o.host"
  RAYON_NUM_THREADS=$T /usr/bin/time -v -o "$o.time" "$BIN" align --threads "$T" --index "$IDX" --fasta "$FA" --gtf "$GTF" \
    "${IN[@]}" "${OUTS[@]}" > "$o.stdout" 2> "$o.stderr" &
  tpid=$!; sleep 0.2
  "$PY" -I "$P/sampler.py" "$(pgrep -P $tpid | head -1)" "$o.tl.tsv" &
  wait $tpid; echo "rc=$?" >> "$o.host"; wait
done
