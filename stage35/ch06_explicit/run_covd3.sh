#!/bin/bash
# one pair per class in the split gauge, Konishi in the standard gauge, then split-gauge (s_0 O)^CT where Q_std has A_P != 0
cd "$(dirname "$0")"
for spec in "g be GS" "c b GS" "be b GS" "be be GS" "b b GS" "g be G0"; do
  set -- $spec
  tag="${1}_${2}_A_${3}"
  [ -s "out/covd_${tag}.json" ] && continue
  LX=$1 LY=$2 /usr/bin/time -l python3 -u covd_pairs.py A $3 > out/covd_${tag}.log 2> out/covd_${tag}.time
  echo "covd $tag $(grep 'maximum resident' out/covd_${tag}.time) $(grep -c Traceback out/covd_${tag}.time)"
done
export GKEY=GS
for item in b,-,g,-,matter b,-,be,-,matter g,-,be,-,matter; do
  IFS=',' read X dX Y dY T <<< "$item"; tag="${X}${dX/-/}_${Y}${dY/-/}_${T}"
  [ -s "out/ct_GS/s0ct_${tag}.json" ] && continue
  /usr/bin/time -l python3 -u ct_step13_s0ct.py $X $dX $Y $dY $T > out/ct_GS/s0ct_${tag}.log 2> out/ct_GS/s0ct_${tag}.time
  echo "s0ct $tag $(grep 'maximum resident' out/ct_GS/s0ct_${tag}.time)"
done
