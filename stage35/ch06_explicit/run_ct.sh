#!/bin/bash
# split-gauge counterterm runs, one process at a time, after the per-graph lane has finished
cd "$(dirname "$0")"
# (no wait)
export GKEY=GS
mkdir -p out/ct_GS
# transport done separately
for item in g,-,be,-,gauge c,-,b,-,matter g,-,be,-,matter c,-,g,-,matter c,-,be,-,matter b,-,g,-,matter b,-,be,-,matter c,-,c,-,matter g,-,g,-,matter be,-,be,-,matter b,-,b,-,matter; do
  IFS=',' read X dX Y dY T <<< "$item"; tag="${X}${dX/-/}_${Y}${dY/-/}_${T}"
  /usr/bin/time -l python3 -u ct_step13_operator.py $X $dX $Y $dY $T --no-triangle-cut > out/ct_GS/op_${tag}.log 2> out/ct_GS/op_${tag}.time
  echo "op $tag $(grep 'maximum resident' out/ct_GS/op_${tag}.time)"
done
for item in g,-,be,-,gauge c,-,b,-,matter g,-,be,-,matter c,-,g,-,matter c,-,be,-,matter b,-,g,-,matter b,-,be,-,matter c,-,c,-,matter g,-,g,-,matter be,-,be,-,matter b,-,b,-,pure; do
  IFS=',' read X dX Y dY T <<< "$item"; tag="${X}${dX/-/}_${Y}${dY/-/}_${T}"
  /usr/bin/time -l python3 -u ct_step13_s0ct.py $X $dX $Y $dY $T > out/ct_GS/s0ct_${tag}.log 2> out/ct_GS/s0ct_${tag}.time
  echo "s0ct $tag $(grep 'maximum resident' out/ct_GS/s0ct_${tag}.time)"
done
/usr/bin/time -l python3 -u ct_step0_bubbles.py gauge > out/ct_GS/bubbles_gauge.log 2> out/ct_GS/bubbles_gauge.time
echo "bubbles gauge $(grep 'maximum resident' out/ct_GS/bubbles_gauge.time)"
