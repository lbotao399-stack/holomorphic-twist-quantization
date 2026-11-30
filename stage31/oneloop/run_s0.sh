#!/bin/bash
# two lanes of step13_s0ct.py runs ((s_0 O)^CT bubbles); usage: bash run_s0.sh A|B
cd "$(dirname "$0")"
if [ "$1" = "A" ]; then
  LIST="b,-,b,-,pure g,-,be,-,gauge b,-,be,-,matter c,-,c,-,matter g,-,g,-,matter c,-,c,-,pure"
else
  LIST="b,-,b,-,matter g,-,be,-,matter c,-,b,-,pure b,-,g,-,matter c,-,g,-,matter c,-,be,-,matter be,-,be,-,matter"
fi
for item in $LIST; do
  IFS=',' read X dX Y dY T <<< "$item"
  tag="${X}${dX/-/}_${Y}${dY/-/}_${T}"
  /usr/bin/time -l python3 -u step13_s0ct.py $X $dX $Y $dY $T > out/s0ct_${tag}.log 2> out/s0ct_${tag}.time
done
