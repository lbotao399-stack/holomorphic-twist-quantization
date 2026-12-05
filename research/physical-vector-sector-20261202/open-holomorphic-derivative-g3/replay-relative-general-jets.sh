#!/usr/bin/env bash
# Parallelize the costly box families; let the final run cover every sequence.
set -euo pipefail
if [[ $# -ne 1 ]]; then
  echo "usage: $0 OUTPUT_DIRECTORY" >&2
  exit 2
fi
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$1"
OUT="$(cd "$1" && pwd)"
export DIR OUT
export OPENBLAS_NUM_THREADS=1
mkdir -p "$OUT/checkpoints"
for seq in 'gg|gg|gg' 'gg|gg|3g' '3g|gg|gg' 'gg|3g|3g' '3g|3g|gg'; do
  for engine in simplex taylor; do
    printf '%s %s\n' "$engine" "$seq"
  done
done | xargs -n2 -P "${JOBS:-4}" bash -c '
  set -euo pipefail
  engine="$1"; seq="$2"; key="${seq//|/_}"
  python -u "$DIR/reintegrate-relative-general-jets.py" partial "$OUT/box-$engine-$key.json" \
    --engine "$engine" --sequence "$seq" --checkpoint "$OUT/checkpoints" \
    >"$OUT/log-$engine-$key.txt" 2>&1
' _
for engine in simplex taylor; do
  python -u "$DIR/reintegrate-relative-general-jets.py" partial "$OUT/relative-partial-A-$engine.json" \
    --engine "$engine" --checkpoint "$OUT/checkpoints"
done
