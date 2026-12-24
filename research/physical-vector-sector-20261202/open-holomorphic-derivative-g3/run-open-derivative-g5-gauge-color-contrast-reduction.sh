#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
raw=out/g5-ordinary-outgoing-gauge-color-contrast.json
finite=out/g5-ordinary-outgoing-gauge-color-contrast-finite.json
if [ ! -s "$raw" ]; then exit 72; fi
python verify-open-derivative-g5-outgoing-selected-color-uv.py \
    "$raw" out/g5-outgoing-su2-uv-full.json \
    out/g5-ordinary-outgoing-gauge-color-contrast-uv.json --family gauge --colors 2 3 1 1 1 2 2
python audit-open-derivative-g5-gauge-word-reflection.py \
    out/g5-ordinary-outgoing-gauge-color-contrast.jsonl out/g5-ordinary-outgoing-census.json \
    out/g5-ordinary-outgoing-gauge-color-contrast-reflection.json
python - <<'PYCHECK'
import json
d=json.load(open('out/g5-ordinary-outgoing-gauge-color-contrast-reflection.json'))
assert d['word_pairs']==25, d['word_pairs']
PYCHECK
python -u integrate-open-derivative-g5-ordinary-outgoing.py "$raw" --out "$finite" \
    --workers "${1:-8}" --journal out/g5-ordinary-outgoing-gauge-color-contrast-finite.jsonl
python - <<'PY'
from pathlib import Path
import json
import sympy as S
pre='out/g5-ordinary-outgoing-gauge-color-contrast'
uv=json.loads(Path(pre+'-uv.json').read_text())
finite=json.loads(Path(pre+'-finite.json').read_text())
assert uv['complete'] and uv['exact_word_coordinate_comparisons']==100
pole,hat=map(S.sympify,uv['literal_sum_of_checked_word_pole_then_hat'])
assert pole==S.sympify(finite['literal_pole']) and hat==S.sympify(finite['literal_explicit_hat_finite'])
print('Finite reduction leaves the independent pole and hat unchanged:',pole,hat)
PY
python -u summarize-open-derivative-g5-outgoing-packet.py "$finite" \
    out/g5-ordinary-outgoing-gauge-color-contrast-summary.json
