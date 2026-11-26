#!/bin/zsh
# slot C (replaces the rest of queue C2): DE extension, DE solve (DE + DEx), KEa solve (part-0 data)
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
echo "$(date '+%F %T') start DEx" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/w2s4_DEx_engine.log python3 -u w2s4_DEx.py
while ! grep -q "DE exit" $OUT/w2s4_queueB.log 2>/dev/null; do sleep 30; done
echo "$(date '+%F %T') start DE solve" >> $OUT/w2s4_queueC2.log
./w2s4_guard.sh $OUT/w2s4_DE_solve.log python3 -u w2s4_DE.py solve
echo "$(date '+%F %T') start KEa solve (part 0 data)" >> $OUT/w2s4_queueC2.log
NPARTS=3 ./w2s4_guard.sh $OUT/w2s4_KEa_solve.log python3 -u w2s4_KEa.py solve
echo "$(date '+%F %T') queueC2 done" >> $OUT/w2s4_queueC2.log
