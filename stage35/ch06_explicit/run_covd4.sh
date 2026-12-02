#!/bin/bash
cd "$(dirname "$0")"
while pgrep -f "run_covd3.sh" > /dev/null; do sleep 15; done
for spec in "g be GS" "c b GS" "be b GS"; do
  set -- $spec
  tag="${1}_${2}_A_${3}"
  [ -s "out/covd_${tag}.json" ] && continue
  LX=$1 LY=$2 /usr/bin/time -l python3 -u covd_pairs.py A $3 > out/covd_${tag}.log 2> out/covd_${tag}.time
  echo "covd $tag $(grep 'maximum resident' out/covd_${tag}.time) $(grep -c Traceback out/covd_${tag}.time)"
done
