#!/usr/bin/env bash
# Output-change contract: a change of fixtures/golden/manifest.tsv needs a changed
# docs/intended-divergences.md and "(OUTPUT-CHANGING)" in the PR title (or, on a push, in a commit subject).
#
#   scripts/admission.sh <base-sha> <head-sha> [title]   # without a title: the commit subjects in between
set -euo pipefail
base=${1:?base sha} head=${2:?head sha}
marker='(OUTPUT-CHANGING)'
#: moving the manifest away lists its old path too
changed=$(git diff --no-renames --name-only "$base...$head")
title=${3-$(git log --format=%s "$base..$head")}

if ! grep -qx 'fixtures/golden/manifest.tsv' <<<"$changed"; then
  echo "PASS: Tier-0 golden manifest unchanged"
  exit 0
fi
bad=0
if [[ $title != *"$marker"* ]]; then
  echo "::error::fixtures/golden/manifest.tsv changed, but the title or commit subject lacks '$marker'."
  bad=1
fi
if ! grep -qx 'docs/intended-divergences.md' <<<"$changed"; then
  echo "::error::fixtures/golden/manifest.tsv changed, but docs/intended-divergences.md did not."
  bad=1
fi
((bad == 0)) && echo "PASS: output change is declared and documented"
exit "$bad"
