#!/usr/bin/env bash
# Tier-0 offline golden gate (#384): digests of every PULSAR output on deterministic fixtures.
#
# Builds the binary and hands over to scripts/golden_gate.py, which runs `index`, `align` (all presets and
# outputs), `splice-screen` and `outrider` at 1 and 4 threads and fails if a command fails, an artifact holds
# no records, 1T and 4T differ, or a digest differs from fixtures/golden/manifest.tsv.
#
#   scripts/golden_gate.sh                  # build, then verify against the committed manifest
#   scripts/golden_gate.sh --update         # build, then rewrite the manifest (all other checks still apply)
#   scripts/golden_gate.sh --bin /path/bin  # test this binary (also PULSAR_BIN); nothing is built
#   scripts/golden_gate.sh --selftest       # broken binaries and outputs must fail the gate; no build
set -euo pipefail
cd "$(dirname "$0")/.."

bin="${PULSAR_BIN:-}"
args=()
while (($# > 0)); do
  case "$1" in
    --update) args+=("$1"); shift ;;
    --selftest) exec python3 scripts/golden_gate.py --selftest ;;
    --bin) bin="${2:?--bin needs a path}"; shift 2 ;;
    *) echo "usage: $0 [--update] [--bin <pulsar-bin>] | --selftest" >&2; exit 2 ;;
  esac
done

if [[ -z "$bin" ]]; then
  # Always build: an existing target/release/pulsar may be older than the sources.
  cargo build --release --locked -p pulsar-cli
  bin="${CARGO_TARGET_DIR:-target}/release/pulsar"
fi
exec python3 scripts/golden_gate.py --bin "$bin" "${args[@]}"
