#!/bin/zsh
# lane W2 session 2: memory gate, then (K,P) at b = b' = e_0 (engine), then the (eta,eta') smoke test
cd ~/N4_BV_HK2/engine_a/src.nosync
gate() {
  while true; do
    f=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    s=$(sysctl vm.swapusage | awk '{gsub("M","",$7); print int($7)}')
    if [ "$f" -ge 25 ] && [ "$s" -ge 512 ]; then break; fi
    echo "$(date '+%H:%M:%S') gate wait free=$f swapfree=$s"; sleep 60
  done
}
gate; nice -n 10 python3 -u w2_run_eng5e.py 1,1,1 > ../out.nosync/w2_eng5e.log 2>&1
gate; nice -n 10 python3 -u t_w2eng6_smoke.py > ../out.nosync/w2_eng6_smoke.log 2>&1
date > ../out.nosync/w2_queue6.done
