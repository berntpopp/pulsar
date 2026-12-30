#!/bin/bash
# One watcher: every 5 min one sacct through the ControlMaster; exit when no job of $W/ids_<tag>.txt is pending/running.
S=${SCRATCH:-/tmp/pulsar-scratch}/lr365/s
t=${1:?tag}
for i in $(seq 1 96); do
  out=$(timeout 60 $S "sacct -X -n -j \$(cat ${SCRATCH:-/tmp/pulsar-scratch}/lr365/ids_$t.txt) -o JobName%14,State%12 | sort | uniq -c")
  if [ -n "$out" ] && ! grep -qE " (PENDING|RUNNING|REQUEUED)" <<<"$out"; then
    echo "$out"
    timeout 300 $S "B=${SCRATCH:-/tmp/pulsar-scratch}/b7; W=${SCRATCH:-/tmp/pulsar-scratch}/lr365
      PY=${WORK_ROOT:-$HOME}/miniforge/envs/annotation/bin/python3
      for c in hifi ont_drna ont_cdna; do echo \"== \$c\"; grep -E '^\| (pulsar|minimap2|ctatlrfusion|fusions) ' \$B/scores/${t}_\$c/tables.md | head -8; done
      grep -h det16v3 \$W/logs/lr365det_*.log | tail -6; grep -h DIFF \$W/logs/lr365det_*.log
      grep -H -E 'User time|Elapsed|Maximum res' \$W/cpu/*/{v023final,$t}.*.time
      for p in hifi ont_drna ont_cdna; do \$PY -I \$W/cmp2.py \$p \$W/abl/abl1 \$W/abl/$t 1; done
      ls \$B/runs/$t/*/*/*.bam | wc -l
      for p in hifi ont_drna ont_cdna; do for x in truth ctrl; do for nr in 1 0; do \$PY -I \$W/sam_ident.py \$W/abl/v023final/\$p.\$x.nr\$nr.base.sam \$W/abl/$t/\$p.\$x.nr\$nr.base.sam; done; done; done
      R=${SCRATCH:-/tmp/pulsar-scratch}/regress; [ -s \$R/out/lrseed365/verdict.tsv ] && cat \$R/out/lrseed365/verdict.tsv
      grep -A3 '^| fusions' \$B/scores/lr365e_ont_cdna/tables.md 2>/dev/null | head -4"
    exit 0
  fi
  sleep 300
done
echo "timeout; last: $out"
