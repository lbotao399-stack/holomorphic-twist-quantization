#!/bin/zsh
# session 5, item (d): EE_PP ((eta_+, eta_+') arity two) in two parallel parts with the (7,2,1) configuration set, then the solve
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
echo "$(date '+%F %T') start EE_PP parts 0/2, 1/2 (7,2,1)" >> $OUT/w2s5_queueD.log
./w2s4_guard.sh $OUT/w2s5_EE_PP_engine_p0of2.log python3 -u w2s4_run.py EE_PP 0 2 7,2,1 &
sleep 30
./w2s4_guard.sh $OUT/w2s5_EE_PP_engine_p1of2.log python3 -u w2s4_run.py EE_PP 1 2 7,2,1 &
wait
echo "$(date '+%F %T') EE_PP parts done" >> $OUT/w2s5_queueD.log
NPARTS=2 ./w2s4_guard.sh $OUT/w2s5_EE_PP_solve.log python3 -u w2s4_EE.py solve EE_PP
echo "$(date '+%F %T') EE_PP solve done" >> $OUT/w2s5_queueD.log
