#!/bin/zsh
# after the KX queue (w2s3_queue1.sh) ends: the (K_b, xi) solve with KX + KXe data
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while ! grep -q "KX engine exit" $OUT/w2s3_queue1.log 2>/dev/null; do sleep 60; done
echo "$(date '+%F %T') start KX solve" >> $OUT/w2s4_queueA.log
./w2s4_guard.sh $OUT/w2s4_KX_solve.log python3 -u w2s4_KX.py solve KX
echo "$(date '+%F %T') KX solve done" >> $OUT/w2s4_queueA.log
