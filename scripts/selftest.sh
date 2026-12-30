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

# check.sh test: skipped tests are listed, and the exit code is the one of nextest.
skip_selftest() {
  local t out rc=0
  t=$(mktemp -d) || return 1
  mkdir -p "$t/scripts" && cp scripts/check.sh "$t/scripts/"
  # shellcheck disable=SC2016
  printf '%s\n' '#!/bin/sh' '[ "$1" = nextest ] && exit 0' 'echo "SKIPPED x: no y" >>"$PULSAR_SKIP_LOG"' \
    'exit "$STUB_RC"' >"$t/cargo"
  chmod +x "$t/cargo"
  out=$(PATH="$t:$PATH" STUB_RC=0 "$t/scripts/check.sh" test 2>&1) || { echo "test failed: $out" >&2; rc=1; }
  [[ $out == *"1 test parts skipped"*"SKIPPED x: no y"* ]] || { echo "no skip report: $out" >&2; rc=1; }
  PATH="$t:$PATH" STUB_RC=1 "$t/scripts/check.sh" test >/dev/null 2>&1 && { echo "failed tests passed" >&2; rc=1; }
  rm -rf "$t"
  ((rc == 0)) && echo "check.sh test selftest: PASS"
  return "$rc"
}

# admission.sh: a manifest change needs the marker and the divergence entry; an unknown commit is an error.
admission_selftest() {
  local t rc=0 base script=$PWD/scripts/admission.sh
  t=$(mktemp -d) || return 1
  (
    cd "$t" || exit 1
    export GIT_CONFIG_GLOBAL=/dev/null GIT_AUTHOR_NAME=t GIT_AUTHOR_EMAIL=t@t GIT_COMMITTER_NAME=t GIT_COMMITTER_EMAIL=t@t
    commit() { git add -A && git commit -qm "$1"; }
    admit() { "$script" "$base" HEAD "$@" >/dev/null 2>&1; }
    git init -q && mkdir -p fixtures/golden docs && touch a && commit base
    base=$(git rev-parse HEAD)
    echo 1 >a && commit "other change"
    admit "title" || { echo "rejected an unrelated change"; exit 1; }
    echo 1 >fixtures/golden/manifest.tsv && commit "(OUTPUT-CHANGING) manifest"
    admit "x (OUTPUT-CHANGING)" && { echo "passed without a divergence entry"; exit 1; }
    echo 1 >docs/intended-divergences.md && commit "docs"
    admit "x" && { echo "passed without the marker"; exit 1; }
    admit "x (OUTPUT-CHANGING)" || { echo "rejected a declared change"; exit 1; }
    admit || { echo "commit subject not used on a push"; exit 1; }
    base=$(git rev-parse HEAD)
    git mv fixtures/golden/manifest.tsv fixtures/golden/old.tsv && commit "rename"
    admit "x" && { echo "passed a renamed manifest"; exit 1; }
    "$script" 0000000000000000000000000000000000000000 HEAD x >/dev/null 2>&1 && { echo "passed an unknown base"; exit 1; }
    exit 0
  ) >&2 || rc=1
  rm -rf "$t"
  ((rc == 0)) && echo "admission.sh selftest: PASS"
  return "$rc"
}

run loc_selftest
run skip_selftest
run admission_selftest
run scripts/cluster/regress/selftest.sh
run python3 scripts/fetch_data.py --selftest
run python3 scripts/cluster/bench_comparators.py --selftest
run python3 scripts/render_comparator_report.py --selftest
run python3 scripts/render_results.py --selftest
run python3 scripts/render_readme_benchmarks.py --selftest --check
run python3 scripts/cluster/bench_common.py --selftest
run scripts/golden_gate.sh --selftest
exit "$bad"
