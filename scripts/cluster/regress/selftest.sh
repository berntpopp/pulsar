#!/usr/bin/env bash
# Offline selftest of cmp.sh and idx_align.sh with stub `samtools` and `pulsar`: equal inputs PASS, and every
# way a comparison can be vacuous (missing or failing tool, empty output, missing cell) must FAIL.
# Usage: scripts/cluster/regress/selftest.sh   (no cluster, samtools or data needed)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
T=$(mktemp -d) || exit 1
trap 'rm -rf "$T"' EXIT
export RG_SCRIPTS=$here PULSAR_REGRESS_OUT=$T/r PULSAR_REGRESS_BIN=$T/bin PULSAR_GATE=$T/gate
mkdir -p "$T/bin" "$T/nobin" "$T/gate"
cat >"$T/bin/samtools" <<'STUB'
#!/usr/bin/env bash
[[ -z ${STUB_FAIL:-} ]] || exit 1
for f; do :; done # last argument = file
if [[ " $* " == *" -H "* ]]; then grep '^@' "$f"; else grep -v '^@' "$f"; fi
STUB
cat >"$T/bin/pulsar" <<'STUB'
#!/usr/bin/env bash
[[ -z ${STUB_PULSAR_FAIL:-} ]] || exit 1
while (($#)); do
  case $1 in
    -o) printf '@HD\tVN:1.6\n%s' "${STUB_SAM-r1
}" >"$2"; shift ;;
    --out-*) echo "$1" >"$2"; shift ;;
  esac
  shift
done
STUB
chmod +x "$T/bin/"*
bad=0
check() { # check <name> <expected exit: 0|fail> <command...>
  local name=$1 want=$2 rc; shift 2
  "$@" >"$T/log" 2>&1; rc=$?
  if [[ $want == 0 && $rc == 0 ]] || [[ $want == fail && $rc != 0 ]]; then return; fi
  echo "FAIL selftest: $name (exit $rc, expected $want)" >&2; sed 's/^/    /' "$T/log" >&2; bad=1
}
fresh() { # fresh <file name> <content a> <content b>: one-cell label `l`
  rm -rf "$T/r"; mkdir -p "$T/r/out/l/a/c" "$T/r/out/l/b/c"
  echo c >"$T/r/out/l/cells"
  echo 0 | tee "$T/r/out/l/a/c.rc" >"$T/r/out/l/b/c.rc"
  printf '%b' "$2" >"$T/r/out/l/a/c/$1"; printf '%b' "$3" >"$T/r/out/l/b/c/$1"
}
pcrm() { # pcrm <CL value> <body>: a minimal PCRM container on stdout
  python3 -I -c 'import sys, zlib
c = zlib.compressobj(wbits=-15); h = c.compress(f"@HD\tVN:1.6\n@PG\tID:p\tCL:{sys.argv[1]}\n".encode()) + c.flush()
sys.stdout.buffer.write(b"PCRM\x01\x00PULSAR_CRAM_CONTAINER" + len(h).to_bytes(4, "little") + h + sys.argv[2].encode())' "$@"
}
cmp=("$here/cmp.sh" l)
fresh x.bam '@HD\n@PG\tID:p\tVN:1\nr1\n' '@HD\n@PG\tID:p\tVN:2\nr1\n'
check "equal BAMs bar @PG VN pass" 0 "${cmp[@]}"
grep -q 'x.bam\[.*rec:n=1,' "$T/r/out/l/verdict.tsv" || { echo "FAIL selftest: verdict lacks the record count" >&2; bad=1; }
check "failing samtools" fail env STUB_FAIL=1 "${cmp[@]}"
mv "$T/bin/samtools" "$T/samtools"
check "missing samtools" fail env PATH=/usr/bin:/bin "${cmp[@]}"
mv "$T/samtools" "$T/bin/samtools"
rm "$T/r/out/l/cells"; check "missing cell list" fail "${cmp[@]}"
fresh x.bam '@HD\nAAA\n' '@HD\nBBB\n'; check "different records" fail "${cmp[@]}"
fresh x.bam '@HD\n' '@HD\n'; check "0-record BAMs" fail "${cmp[@]}"
fresh f.tsv 'a\n' 'a\n'; check "equal TSV" 0 "${cmp[@]}"
fresh f.tsv 'a\n' 'b\n'; check "different TSV" fail "${cmp[@]}"
fresh f.tsv '' ''; check "empty TSV" fail "${cmp[@]}"
fresh x.cram 'AAA' 'BBB'; check "unreadable PCRM containers" fail "${cmp[@]}"
fresh x.cram '' ''; for s in a b; do pcrm "cmd-$s" slicebytes >"$T/r/out/l/$s/c/x.cram"; done
check "equal PCRM bar @PG CL pass" 0 "${cmp[@]}"
pcrm cmd-b otherbytes >"$T/r/out/l/b/c/x.cram"; check "different PCRM" fail "${cmp[@]}"
fresh f.tsv 'a\n' 'a\n'; echo 1 >"$T/r/out/l/b/c.rc"; check "non-zero cell exit" fail "${cmp[@]}"
fresh f.tsv 'a\n' 'a\n'; rm "$T/r/out/l/b/c.rc"; check "cell not run" fail "${cmp[@]}"

for c in idx idx_lowmem idx_vcf; do for s in a b; do mkdir -p "$T/r/out/l/$s/$c"; echo i >"$T/r/out/l/$s/$c/x.pidx"; done; done
printf 'a %s x\nb %s x\n' "$T/bin/pulsar" "$T/bin/pulsar" >"$T/r/out/l/bins"
idx=("$here/idx_align.sh" l)
check "idx_align equal" 0 "${idx[@]}"
check "idx_align failing samtools" fail env STUB_FAIL=1 "${idx[@]}"
check "idx_align failing pulsar" fail env STUB_PULSAR_FAIL=1 "${idx[@]}"
check "idx_align 0 records" fail env STUB_SAM= "${idx[@]}"
((bad == 0)) && echo "regress selftest: PASS"
exit "$bad"
