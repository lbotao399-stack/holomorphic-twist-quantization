#!/bin/bash
set -e
export OPENBLAS_NUM_THREADS=1
f=out/g5-antifield-power-one-five
j=out/g5-gaugino-antifield-lower.jsonl
test -s "$f-grouped.json" || python -u prepare-open-derivative-g5-antifield-power-zero-five.py "$j" "$f-grouped.json" "$f-metadata.json" --denominators 5 --source-power 1 --unpinched "$f-unpinched.json"
test -s "$f-uv.json" || python -u check-open-derivative-g5-mixed-grouped-uv.py "$f-grouped.json" "$f-uv.json"
test -s "$f-masters.json" || python -u integrate-open-derivative-g5-mixed-upper-grouped.py "$f-grouped.json" "$f-masters.json" "$f-masters.jsonl" --workers 2
test -s "$f-final-audit.json" || python -u audit-open-derivative-g5-mixed-upper-grouped-journal.py "$f-grouped.json" "$f-uv.json" "$f-masters.jsonl" "$f-final-audit.json"
python -u summarize-open-derivative-g5-finite-ordinary-channels.py "$f-masters.json" "$f-final-audit.json" "$f-analytic.json" "$f-numeric.json" --workers 1
