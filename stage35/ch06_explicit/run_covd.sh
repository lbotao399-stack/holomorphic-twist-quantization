#!/bin/bash
# order-g^3 graphs with an external gauge field, per letter pair, both gauges; one process at a time
cd "$(dirname "$0")"
while pgrep -f "run_ct.sh" > /dev/null; do sleep 15; done
for pair in "g b" "b g" "g be" "be g" "c b" "b c" "be b" "b be" "be be" "b b"; do
  set -- $pair
  for key in GS G0; do
    tag="${1}_${2}_A_${key}"
    [ -s "out/covd_${tag}.json" ] && continue
    LX=$1 LY=$2 /usr/bin/time -l python3 -u covd_pairs.py A $key > out/covd_${tag}.log 2> out/covd_${tag}.time
    echo "covd $tag $(grep 'maximum resident' out/covd_${tag}.time) $(grep -c Traceback out/covd_${tag}.time)"
  done
done
