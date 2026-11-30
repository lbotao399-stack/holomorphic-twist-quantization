#!/bin/bash
# two sequential lanes of step13_operator.py runs (memory: ~0.1-0.3 GB each); usage: bash run_ops.sh lane
cd "$(dirname "$0")"
if [ "$1" = "A" ]; then
  LIST="b,-,b,-,pure c,-,b,-,pure c,-,c,-,pure b,-,b,-,matter g,-,g,-,matter be,-,be,-,matter"
else
  LIST="c,-,b,-,matter g,-,be,-,matter c,-,g,-,matter c,-,be,-,matter b,-,g,-,matter b,-,be,-,matter c,-,c,-,matter"
fi
for item in $LIST; do
  IFS=',' read X dX Y dY T <<< "$item"
  tag="${X}${dX/-/}_${Y}${dY/-/}_${T}"
  /usr/bin/time -l python3 -u step13_operator.py $X $dX $Y $dY $T > out/op_${tag}.log 2> out/op_${tag}.time
done
