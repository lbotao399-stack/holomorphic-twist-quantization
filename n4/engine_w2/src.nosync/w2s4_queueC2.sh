#!/bin/zsh
# slot C, second batch: su(1|1) chain tests, (K_e0, eta_w) engine part 0 of 3, EE saturation, DE solve, KE analysis
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while pgrep -f "t_w2s4_KE4.py" > /dev/null; do sleep 10; done
echo "$(date '+%F %T') start su11rel" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/t_w2s4_su11rel.log python3 -u t_w2s4_su11rel.py
echo "$(date '+%F %T') start KE part 0/3" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/w2s4_KE_engine_p0.log python3 -u w2s4_KE.py run 0 3 1,1,1
echo "$(date '+%F %T') start EE sat" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/w2s4_EE_sat.log python3 -u w2s4_EE.py sat EE_PM
while ! grep -q "DE exit" $OUT/w2s4_queueB.log 2>/dev/null; do sleep 30; done
echo "$(date '+%F %T') start DE solve" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/w2s4_DE_solve.log python3 -u w2s4_DE.py solve
echo "$(date '+%F %T') start KEa solve (part 0 data)" >> $OUT/w2s4_queueC2.log
NPARTS=3 ./w2s4_guard.sh $OUT/w2s4_KEa_solve.log python3 -u w2s4_KEa.py solve
echo "$(date '+%F %T') queueC2 done" >> $OUT/w2s4_queueC2.log
