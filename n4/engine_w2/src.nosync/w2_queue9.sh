#!/bin/zsh
# lane W2 session 2: after queue 8: (eta,eta') classical master equation (tree, two-position bracket)
cd ~/N4_BV_HK2/engine_a/src.nosync
gate() {
  while true; do
    f=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    s=$(sysctl vm.swapusage | awk '{gsub("M","",$10); print int($10)}')
    if [ "$f" -ge 25 ] && [ "$s" -ge 512 ]; then break; fi
    echo "$(date '+%H:%M:%S') gate wait free=$f swapfree=$s"; sleep 60
  done
}
while [ ! -f ../out.nosync/w2_queue8.done ]; do sleep 30; done
gate; nice -n 10 python3 -u w2_ee_mme.py > ../out.nosync/w2/A_ee_mme.log 2>&1
date > ../out.nosync/w2_queue9.done
