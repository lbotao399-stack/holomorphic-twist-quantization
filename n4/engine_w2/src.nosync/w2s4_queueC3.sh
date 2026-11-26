#!/bin/zsh
# slot C, third batch (after queue C2): KX solve on the partial data (code-path test; the full solve runs in queue A), K_1 on twist two
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while ! grep -q "queueC2 done" $OUT/w2s4_queueC2.log 2>/dev/null; do sleep 30; done
if ! grep -q "KX engine exit" $OUT/w2s3_queue1.log 2>/dev/null; then
  echo "$(date '+%F %T') start KX partial solve" >> $OUT/w2s4_queueC3.log
  ./w2s4_guard.sh $OUT/w2s4_KX_partial_solve.log python3 -u w2s4_KX.py solve KX
  cp ../out.nosync/w2/S4_KX_solve.json ../out.nosync/w2/S4_KX_solve_partial.json 2>/dev/null
fi
echo "$(date '+%F %T') start K1 twist two" >> $OUT/w2s4_queueC3.log
./w2s4_guard.sh $OUT/w2s4_K1tw.log python3 -u w2s4_K1tw.py 3
echo "$(date '+%F %T') queueC3 done" >> $OUT/w2s4_queueC3.log
