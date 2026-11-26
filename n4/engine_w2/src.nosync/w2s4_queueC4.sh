#!/bin/zsh
# slot C: after the partial KX solve: KE part 1/3, KE psi-only saturation, K_1 on twist two
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while pgrep -f "w2s4_KX.py solve" > /dev/null; do sleep 15; done
cp $OUT/w2/S4_KX_solve.json $OUT/w2/S4_KX_solve_partial.json 2>/dev/null
echo "$(date '+%F %T') start KE part 1/3" >> $OUT/w2s4_queueC4.log
./w2s4_guard.sh $OUT/w2s4_KE_engine_p1.log python3 -u w2s4_KE.py run 1 3 1,1,1
echo "$(date '+%F %T') KE part 1 done" >> $OUT/w2s4_queueC4.log
./w2s4_guard.sh $OUT/w2s4_KE_sat0.log python3 -u w2s4_KEa.py sat0
echo "$(date '+%F %T') start K1 twist two" >> $OUT/w2s4_queueC4.log
./w2s4_guard.sh $OUT/w2s4_K1tw.log python3 -u w2s4_K1tw.py 3
echo "$(date '+%F %T') queueC4 done" >> $OUT/w2s4_queueC4.log
