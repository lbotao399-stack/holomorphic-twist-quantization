#!/bin/bash
# one engine process at a time; each run measured with /usr/bin/time -l
cd "$(dirname "$0")"
for spec in "$@"; do
  IFS=',' read -r X Y DX DY TH CFG <<< "$spec"
  tag="${X}${DX}_${Y}${DY}_${TH}_${CFG}"
  if [ -s "out/pg_${tag}.json" ]; then echo "skip $tag"; continue; fi
  /usr/bin/time -l python3 pergraph.py "$X" "$Y" ${DX:+--dX "$DX"} ${DY:+--dY "$DY"} --cfg "$CFG" --theory "$TH" > "out/pg_${tag}.log" 2> "out/pg_${tag}.time"
  echo "done $tag $(grep 'maximum resident' out/pg_${tag}.time)"
done
