#!/usr/bin/env bash
# Exact comparison of every output of a run.sh label (cmp_exact.sh logic, generalised to all files):
# side a vs side b per cell, plus 16 vs 3 threads within each side. Whitelisted (and nothing else):
# *.prov.json; @PG VN/DS/CL in BAM/SAM/PCRM headers; smoke JSON timing fields (smoke_norm.py);
# and, for the 16-vs-3-thread pairs only, *.config.toml (it records `threads = N`).
# BAM/SAM: header (minus @PG VN/DS/CL) + records in file order; PCRM (.cram): header the same way + every
# byte after it (pcrm_norm.py); every other file byte for byte.
# Fails closed (cmp_lib.sh): missing tools, a failing samtools/python, empty files and 0-record alignments are FAIL.
# Usage: sbatch cmp.sh <label>   -> $R/out/<label>/verdict.tsv (cell, PASS|FAIL, details); exit 1 on any FAIL
#        ./selftest.sh           -> checks the verdicts of this script and idx_align.sh with stub tools
#SBATCH -p short -c 4 --mem=8G -t 2:00:00 --exclude=hpc-cpu-43,hpc-cpu-3
set -uo pipefail
shopt -s extglob
R=${PULSAR_REGRESS_OUT:-/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress}
export PATH=${PULSAR_REGRESS_BIN:-/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin}:$PATH
here=${RG_SCRIPTS:?set by run.sh} # sbatch runs a spooled copy of this script, so not dirname $0
# shellcheck source=cmp_lib.sh
source "$here/cmp_lib.sh" || exit 127
need_tools samtools python3 sha256sum || exit 127
L=$R/out/${1:?label}
[[ -s $L/cells ]] || { echo "no cell list: $L/cells" >&2; exit 1; }
cmpdir() { # cmpdir <dir a> <dir b> <name> [extra skip glob]: one verdict line
  local a=$1 b=$2 skip=${4:-*.prov.json} f rc diffs=() keys=() n=0
  [[ -f $a.rc && -f $b.rc ]] || { printf '%s\tFAIL\tnot run\n' "$3"; return; }
  [[ $(cat "$a.rc") == 0 && $(cat "$b.rc") == 0 ]] || diffs+=("exit $(cat "$a.rc")/$(cat "$b.rc")")
  while read -r f; do
    # shellcheck disable=SC2053 # $skip is a glob
    [[ $f == *.prov.json || $f == $skip ]] && continue
    n=$((n + 1))
    if [[ ! -e $a/$f || ! -e $b/$f ]]; then diffs+=("only-one:$f"); continue; fi
    same "$a/$f" "$b/$f"; rc=$?
    case $rc in
      0) [[ $f == *.@(bam|sam|cram|pcrm) ]] && keys+=("$f[$KEY]") ;;
      1) diffs+=("$f") ;;
      *) diffs+=("not-comparable:$f") ;;
    esac
  done < <({ (cd "$a" && find . -type f); (cd "$b" && find . -type f); } | sed 's|^\./||' | sort -u)
  ((n > 0)) || diffs+=("no outputs")
  if ((${#diffs[@]})); then printf '%s\tFAIL\t%s\n' "$3" "${diffs[*]}"; else printf '%s\tPASS\t%d files %s\n' "$3" "$n" "${keys[*]}"; fi
}
rm -f "$L/verdict.tsv"
{
  while read -r c; do cmpdir "$L/a/$c" "$L/b/$c" "$c"; done <"$L/cells"
  for s in a b; do
    for c in sr_pe lr_hifi; do
      grep -qx "${c}_t3" "$L/cells" || continue
      cmpdir "$L/$s/$c" "$L/$s/${c}_t3" "$s:${c}_t16_vs_t3" '*.config.toml' # config.toml records --threads
    done
  done
} | tee "$L/verdict.tsv" || exit 1
# Every cell needs a verdict line, and none may be FAIL.
(($(wc -l <"$L/verdict.tsv") >= $(wc -l <"$L/cells"))) || { echo "verdict.tsv is incomplete" >&2; exit 1; }
! grep -q $'\tFAIL\t' "$L/verdict.tsv"
