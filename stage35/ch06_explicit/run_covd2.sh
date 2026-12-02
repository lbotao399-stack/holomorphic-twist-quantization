#!/bin/bash
# order-g^3 graphs with an external gauge field: split gauge for every pair, then the standard gauge for two pairs
cd "$(dirname "$0")"
for spec in "b g GS" "g be GS" "be g GS" "c b GS" "b c GS" "be b GS" "b be GS" "be be GS" "b b GS" "g be G0" "c b G0"; do
  set -- $spec
  tag="${1}_${2}_A_${3}"
  [ -s "out/covd_${tag}.json" ] && continue
  LX=$1 LY=$2 /usr/bin/time -l python3 -u covd_pairs.py A $3 > out/covd_${tag}.log 2> out/covd_${tag}.time
  echo "covd $tag $(grep 'maximum resident' out/covd_${tag}.time) $(grep -c Traceback out/covd_${tag}.time)"
done
