#!/usr/bin/env bash
# Copy every input the gate reads from its purgeable scratch origin into $G (cephfs-2 unmirrored: no purge,
# no backup; everything here is regenerable). Fresh mtimes (cp --no-preserve=all) so nothing looks old.
# Existing files are skipped, so a rerun only fills gaps. Usage: sbatch stage.sh   -> du of $G at the end
#SBATCH -p short -c 2 --mem=4G -t 4:00:00 --exclude=hpc-cpu-43
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c
G=${PULSAR_GATE:-/data/cephfs-2/unmirrored/groups/scholl/users/poppb_c/pulsar-gate}
put() { # put <src> <dst under $G>
  [[ -s $G/$2 ]] && return
  mkdir -p "$(dirname "$G/$2")"
  cp --no-preserve=all "$1" "$G/$2.tmp" && mv "$G/$2.tmp" "$G/$2"
}
same() { put "$SCR/$1" "$1"; } # same relative path as on scratch
for m in sr ont_drna ont_cdna hifi; do
  for f in reference.fa aligner.gtf; do same "b7/pilot/$m/sim/cohort/$f"; done
  same "b7/pulsar_idx/pilot_$m.pidx"
done
for s in CTRL_01 CTRL_02 CTRL_03 CTRL_04 CASE_01 CASE_02 CASE_03 CASE_04; do
  for r in R1 R2; do same "b7/pilot/sr/sim/$s/$r.fq.gz"; done
done
for s in CTRL_01 CASE_01; do same "b7/pilot/sr/sim/$s/truth_variants.vcf"; done
for m in ont_drna ont_cdna hifi; do same "b7/pilot/$m/sim/CTRL_01/R1.fq.gz"; done
same b7/geno/panel_pilot.vcf.gz
same b7/bin/pulsar-sim
for m in sr ont_cdna; do
  for f in reference.fa aligner.gtf; do same "b7/sim/$m/sim/cohort/$f"; done
  same "b7/pulsar_idx/$m.pidx"
done
same b7/sim/sr/sim/CTRL_02/truth_variants.vcf
same b7/sim/ont_cdna/sim/CTRL_01/R1.fq.gz
for r in R1 R2; do same "memfix/sub/$r.fq.gz" && same "v020/h13b/sim/pulsar/$r.fq.gz"; done
same v020/h13b/reduced.gtf
same v020/h13b/pulsar_reduced.pidx
put "$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa" ref/GRCh38.fa # a symlink into work/shared; cp follows it
chmod +x "$G/b7/bin/pulsar-sim"
# prep.sh outputs: copied when they exist on scratch from an earlier run, otherwise prep.sh makes them in $G/in
if [[ -d $SCR/regress/in ]]; then
  (cd "$SCR/regress" && find in -name '*.fq.gz') | while read -r f; do put "$SCR/regress/$f" "$f"; done
fi
du -sh "$G"
