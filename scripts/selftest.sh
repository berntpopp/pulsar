#!/usr/bin/env bash
# Offline selftests of every gate, runner and renderer script: each must fail on broken input, not pass.
# Uses stub tools and temporary directories only. Run by `scripts/check.sh selftest` (part of `full`).
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
bad=0
run() { "$@" || { echo "FAIL: $*" >&2; bad=1; }; }

# check.sh loc: no git checkout, no .rs files and an 800-line file must fail; a short file passes.
loc_selftest() {
  local t rc=0
  t=$(mktemp -d) || return 1
  mkdir -p "$t/scripts" && cp scripts/check.sh "$t/scripts/"
  yes '//' | head -n 800 >"$t/long.rs"
  # GIT_CEILING_DIRECTORIES: do not find a repository above the temporary directory.
  export GIT_CEILING_DIRECTORIES=${t%/*}
  "$t/scripts/check.sh" loc >/dev/null 2>&1 && { echo "loc passed outside a git checkout" >&2; rc=1; }
  git -C "$t" init -q
  "$t/scripts/check.sh" loc >/dev/null 2>&1 && { echo "loc passed an 800-line file" >&2; rc=1; }
  rm "$t/long.rs"
  "$t/scripts/check.sh" loc >/dev/null 2>&1 && { echo "loc passed without any .rs file" >&2; rc=1; }
  echo '//' >"$t/short.rs"
  "$t/scripts/check.sh" loc >/dev/null 2>&1 || { echo "loc failed a 1-line file" >&2; rc=1; }
  rm -rf "$t"
  ((rc == 0)) && echo "check.sh loc selftest: PASS"
  return "$rc"
}

run loc_selftest
run scripts/cluster/regress/selftest.sh
run python3 scripts/fetch_data.py --selftest
run python3 scripts/cluster/bench_comparators.py --selftest
run python3 scripts/render_comparator_report.py --selftest
exit "$bad"
