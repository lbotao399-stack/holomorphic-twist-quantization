#!/usr/bin/env bash
# Assemble the original projection without using its primitive value as an input.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
out=${1:-out}
a="$out/g5-outgoing-gauge-full-summary.json"
u="$out/g5-outgoing-gauge-uv-guarded.json"
python - "$a" "$u" <<'PY'
import json
import sys
from sympy import sympify
full,angular=[json.load(open(p)) for p in sys.argv[1:]]
assert angular["angular_journal_fragments"]==160
for f,k in [("pole","literal_full_pole"),("explicit_hat_finite","literal_full_explicit_hat_finite")]:
    assert sympify(full[f])==sympify(angular[k]),(f,full[f],angular[k])
PY
python replace-open-derivative-g5-outgoing-in-ward.py \
  "$out/g5-verified-partial-full-rigid-all-pairs-all-bulk-ward.json" \
  "$out/g5-outgoing-gauge-low-summary.json" "$a" "$out/g5-ordinary-complete-ward.json"
python check-open-derivative-g5-physical-pole-ledger.py "$out" \
  "$out/g5-ordinary-complete-ward.json" "$out/g5-projected-action-counterterm.json" \
  "$out/g5-ordinary-complete-physical-pole-ledger.json" \
  --full-gauge "$a" --bulk4-packet-summary "$out/g5-bulk-upper-spectator-four-check.json"
python check-open-derivative-g5-local-ward-matching.py \
  "$out/g5-ordinary-complete-ward.json" "$out/g5-ordinary-complete-physical-pole-ledger.json" \
  "$out/open-relative-g5-complete-marked-verified.json" "$out/g5-ordinary-complete-local-matching.json"
