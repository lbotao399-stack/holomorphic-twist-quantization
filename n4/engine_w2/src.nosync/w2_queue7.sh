#!/bin/zsh
# lane W2 session 2: after queue 6: (K,P) e_0 analysis, item (d) Konishi weight 3, item (c) su(1|1), item (e) profiles
cd ~/N4_BV_HK2/engine_a/src.nosync
gate() {
  while true; do
    f=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    s=$(sysctl vm.swapusage | awk '{gsub("M","",$10); print int($10)}')
    if [ "$f" -ge 25 ] && [ "$s" -ge 512 ]; then break; fi
    echo "$(date '+%H:%M:%S') gate wait free=$f swapfree=$s"; sleep 60
  done
}
while [ ! -f ../out.nosync/w2_queue6.done ]; do sleep 30; done
gate; nice -n 10 python3 -u w2_KP2.py 0 KP_e0 > ../out.nosync/w2/A1_KP_e02.log 2>&1
gate; nice -n 10 python3 -u w2_konishi3.py > ../out.nosync/w2/O_konishi3.log 2>&1
gate; nice -n 10 python3 -u w2_su11QS.py > ../out.nosync/w2/O_su11QS.log 2>&1
gate; nice -n 10 python3 -u w2_profile_run.py hk,1,2,3 > ../out.nosync/w2/E_profiles.log 2>&1
date > ../out.nosync/w2_queue7.done
