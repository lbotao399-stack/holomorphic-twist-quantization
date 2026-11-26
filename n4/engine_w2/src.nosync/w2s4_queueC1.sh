#!/bin/zsh
# slot C: tests after the KXe extra configurations
cd ~/N4_BV_HK2/engine_a/src.nosync
while pgrep -f "w2s4_KXe.py run" > /dev/null; do sleep 10; done
./w2s4_guard.sh ../out.nosync/t_w2s4_wt.log python3 -u t_w2s4_wt.py
./w2s4_guard.sh ../out.nosync/t_w2s4_su11pp.log python3 -u t_w2s4_su11pp.py
./w2s4_guard.sh ../out.nosync/t_w2s4_KE.log python3 -u t_w2s4_KE.py
echo "$(date '+%F %T') queueC1 done" >> ../out.nosync/w2s4_queueC1.log
