#!/usr/bin/env bash
# Shared comparison helpers of cmp.sh and idx_align.sh (sourced, never run). Every helper fails closed: a missing
# or failing tool, an unreadable file and an empty file or alignment are errors, never "equal".

# need_tools <tool>...: 127 with a message unless every tool is on PATH.
need_tools() {
  local t bad=0
  for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "missing tool '$t' (PATH=$PATH)" >&2; bad=1; }; done
  ((bad == 0)) || return 127
}

# count_sha: lines and SHA-256 of stdin, as "n=<lines>,sha=<16 hex>"; fails on zero lines.
count_sha() {
  python3 -I -c '
import hashlib, sys
h, n = hashlib.sha256(), 0
for b in iter(lambda: sys.stdin.buffer.read(1 << 20), b""):
    h.update(b); n += b.count(b"\n")
if n == 0: sys.exit("0 records")
print(f"n={n},sha={h.hexdigest()[:16]}")'
}

# aln_key <bam|sam>: "<header key> <record key>" with @PG VN/DS/CL removed. Needs `pipefail` (set by both callers).
aln_key() {
  local h r
  h=$(samtools view --no-PG -H "$1" | sed '/^@PG/{s/\tVN:[^\t]*//; s/\tDS:[^\t]*//; s/\tCL:.*//}' | count_sha) || return 1
  r=$(samtools view -@ 2 "$1" | count_sha) || return 1
  echo "hdr:$h rec:$r"
}

# file_key <file>: what must be equal between two sides; non-zero when it cannot be computed.
file_key() {
  [[ -s $1 ]] || { echo "missing or empty: $1" >&2; return 1; }
  case $1 in
    *.bam | *.sam) aln_key "$1" ;;
    *.cram | *.pcrm) python3 -I "$here/pcrm_norm.py" "$1" | count_sha ;;
    */smoke_*.json) python3 -I "$here/smoke_norm.py" "$1" | count_sha ;;
    *) local s; s=$(sha256sum <"$1") || return 1; echo "sha=${s:0:16}" ;;
  esac
}

# same <file a> <file b>: 0 equal, 1 different, 2 not comparable. Sets KEY to side a's key.
same() {
  local kb
  KEY=$(file_key "$1") || return 2
  kb=$(file_key "$2") || return 2
  [[ -n $KEY && $KEY == "$kb" ]]
}
