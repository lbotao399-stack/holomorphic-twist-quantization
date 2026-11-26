#!/bin/zsh
# lane W2 session 2: after queue 9: (eta,eta') engine smoke test (regression + timing)
cd ~/N4_BV_HK2/engine_a/src.nosync
gate() {
  while true; do
    f=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    s=$(sysctl vm.swapusage | awk '{gsub("M","",$10); print int($10)}')
    if [ "$f" -ge 25 ] && [ "$s" -ge 512 ]; then break; fi
    echo "$(date '+%H:%M:%S') gate wait free=$f swapfree=$s"; sleep 60
  done
}
while [ ! -f ../out.nosync/w2_queue9.done ]; do sleep 30; done
gate; nice -n 10 python3 -u t_w2eng6_smoke.py > ../out.nosync/w2_eng6_smoke.log 2>&1
date > ../out.nosync/w2_queue10.done
