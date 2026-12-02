#!/bin/sh
# Remaining runs: gl(2) configs c5, c6, c8 on the letter pairs with a nonzero printed kernel (G0 and GS), then the gl(3) list
# (G0 only).  One engine process at a time; waits while free memory < 25 %.
cd "$(dirname "$0")"
NZ="g,be be,g c,b b,c g,b b,g be,b b,be be,be b,b"
LIST=""
for cfg in c5 c6 c8; do for p in $NZ; do LIST="$LIST $p,$cfg,G0,GS"; done; done
for spec in g,be,d1 g,be,d2 be,g,d1 be,g,d2 be,be,d1 be,be,d2 g,g,d1 g,g,d2 \
            c,b,d3 c,b,d4 b,c,d3 b,c,d4 b,b,d3 b,b,d4 c,c,d3 c,c,d4 \
            g,b,d6 g,b,d8 be,b,d6 be,b,d8 b,g,d5 b,g,d7 b,be,d5 b,be,d7 \
            c,g,d3 g,c,d3 c,be,d3 be,c,d3; do LIST="$LIST $spec,G0"; done
for spec in $LIST; do
  set -- $(echo "$spec" | tr ',' ' ')
  X=$1; Y=$2; cfg=$3; shift 3; G=$(echo "$@" | tr ' ' ',')
  tag="kern_${X}_${Y}_${cfg}"
  [ -s "out/$tag.json" ] && continue
  while [ "$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')" -lt 25 ]; do sleep 30; done
  /usr/bin/time -l python3 ab_kernels.py "$X" "$Y" "$cfg" "$G" > "out/$tag.log" 2> "out/$tag.time"
  echo "$tag $(tail -1 out/$tag.log | cut -c1-160) | $(grep 'maximum resident' out/$tag.time)"
done
echo ALLDONE
