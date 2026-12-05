#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 1 ]]; then echo "usage: $0 OUTPUT_DIRECTORY" >&2; exit 2; fi
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$1"
OUT="$(cd "$1" && pwd)"
export DIR OUT OPENBLAS_NUM_THREADS=1
for m in rigid gauge; do
  for method in taylor simplex; do
    python "$DIR/replay-open-derivative-outgoing-pole.py" "$m" "$method" \
      "$OUT/$m-$method.json" --checkpoint "$OUT/checkpoints"
  done
  python "$DIR/check-open-derivative-outgoing-pole.py" \
    "$OUT/$m-taylor.json" "$OUT/$m-simplex.json" --mode "$m"
done
python - <<'PY'
from pathlib import Path
import json,os
d=Path(os.environ["OUT"])
for m in ("taylor","simplex"):
    a,b=(json.loads((d/f"{mode}-{m}.json").read_text()) for mode in ("rigid","gauge"))
    assert not (a.keys() & b.keys())
    (d/f"sum-{m}.json").write_text(json.dumps(a|b,indent=0)+"\n")
PY
python "$DIR/check-open-derivative-outgoing-pole.py" "$OUT/sum-taylor.json" "$OUT/sum-simplex.json" \
  --mode sum --export "$OUT/sum-color-polynomial.json"
