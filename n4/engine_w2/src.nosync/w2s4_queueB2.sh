#!/bin/zsh
# slot B: after the EE_PM engine: the (eta+, eta-) solve
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while ! grep -q "EE_PM exit" $OUT/w2s4_queueB.log 2>/dev/null; do sleep 60; done
echo "$(date '+%F %T') start EE solve" >> $OUT/w2s4_queueB2.log
./w2s4_guard.sh $OUT/w2s4_EE_solve.log python3 -u w2s4_EE.py solve EE_PM
echo "$(date '+%F %T') EE solve done" >> $OUT/w2s4_queueB2.log
