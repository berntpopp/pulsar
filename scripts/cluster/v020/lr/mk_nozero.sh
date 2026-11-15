#!/usr/bin/env bash
# mk_nozero.sh <setup_dir> <tag> <newtag>: align_<newtag> = align_<tag> with --out-fraser rows n_split == 0 dropped
# (the #359 zero-split retention rows), everything else symlinked. Scores the pinned pulsar-sim on the
# same junction set as before #359 (its score-junction-counts treats every fraser row as a called junction).
set -euo pipefail
S=$1 t=$2 n=$3; A=$S/align_$t N=$S/align_$n
mkdir -p "$N"
for f in "$A"/*; do
  b=$(basename "$f")
  if [[ $b == *.fraser.tsv ]]; then
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="n_split") c=i; if(!c) exit 3; print; next} $c+0>0' "$f" >"$N/$b"
  else
    ln -sfn "$f" "$N/$b"
  fi
done
echo "$N: $(ls "$N"/*.fraser.tsv | wc -l) fraser tables filtered"
