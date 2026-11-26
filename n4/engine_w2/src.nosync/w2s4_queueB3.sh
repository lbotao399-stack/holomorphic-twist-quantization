#!/bin/zsh
# EE_PM in two parallel parts (slots B and C), then the (eta+, eta-) solve with NPARTS=2
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
echo "$(date '+%F %T') start EE_PM parts 0/2, 1/2" >> $OUT/w2s4_queueB3.log
./w2s4_guard.sh $OUT/w2s4_EE_PM_engine_p0of2.log python3 -u w2s4_run.py EE_PM 0 2 &
./w2s4_guard.sh $OUT/w2s4_EE_PM_engine_p1of2.log python3 -u w2s4_run.py EE_PM 1 2 &
wait
echo "$(date '+%F %T') EE_PM parts done" >> $OUT/w2s4_queueB3.log
NPARTS=2 ./w2s4_guard.sh $OUT/w2s4_EE_solve.log python3 -u w2s4_EE.py solve EE_PM
echo "$(date '+%F %T') EE solve done" >> $OUT/w2s4_queueB3.log
