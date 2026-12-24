#!/usr/bin/env bash
# Replace both legacy full outgoing projections; never add low-order outgoing twice.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
out=${1:-out}
g="$out/g5-color-fixed-gauge-summary.json"
r="$out/g5-color-fixed-rigid-summary.json"
base="$out/g5-ordinary-complete-ward.json"
one="$out/g5-color-fixed-rigid-only-ward.json"
all="$out/g5-color-fixed-ordinary-complete-ward.json"
p="$out/g5-color-fixed-physical-pole-ledger.json"
python replace-open-derivative-g5-outgoing-in-ward.py "$base" \
  "$out/g5-outgoing-rigid-full-summary.json" "$r" "$one" --same-census
python replace-open-derivative-g5-outgoing-in-ward.py "$one" \
  "$out/g5-outgoing-gauge-full-summary.json" "$g" "$all" --same-census
python check-open-derivative-g5-physical-pole-ledger.py "$out" "$all" \
  "$out/g5-projected-action-counterterm.json" "$p" \
  --full-rigid "$r" --full-gauge "$g" --bulk4-packet-summary "$out/g5-bulk-upper-spectator-four-check.json"
python check-open-derivative-g5-local-ward-matching.py \
  "$all" "$p" "$out/open-relative-g5-complete-marked-verified.json" \
  "$out/g5-color-fixed-ordinary-complete-local-matching.json"
