#!/bin/zsh
# slot A: after the full KX solve: KE part 2/3, then the KEa solve with all parts
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while ! grep -q "KX solve done" $OUT/w2s4_queueA.log 2>/dev/null; do sleep 60; done
echo "$(date '+%F %T') start KE part 2/3" >> $OUT/w2s4_queueA2.log
./w2s4_guard.sh $OUT/w2s4_KE_engine_p2.log python3 -u w2s4_KE.py run 2 3 1,1,1
while ! grep -q "KE part 1 done" $OUT/w2s4_queueC4.log 2>/dev/null; do sleep 60; done
echo "$(date '+%F %T') start KEa solve (all parts)" >> $OUT/w2s4_queueA2.log
NPARTS=3 ./w2s4_guard.sh $OUT/w2s4_KEa_solve_all.log python3 -u w2s4_KEa.py solve
echo "$(date '+%F %T') queueA2 done" >> $OUT/w2s4_queueA2.log
