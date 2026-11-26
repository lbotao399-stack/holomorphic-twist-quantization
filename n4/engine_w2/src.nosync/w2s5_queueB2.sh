#!/bin/zsh
# session 5 (b): N = 3 extension after queue B: D_1 on V_N (own covariant ops), kernels N <= 3, relation N <= 3
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
while [ ! -f $OUT/w2s5_queueB.log ]; do sleep 20; done
./w2s4_guard.sh $OUT/w2s5_tw2_d1v.log python3 -u w2s5_tw2.py d1v 3
./w2s4_guard.sh $OUT/w2s5_tw2_kern3.log python3 -u w2s5_tw2.py kern 3
./w2s4_guard.sh $OUT/w2s5_tw2_rel3.log python3 -u w2s5_tw2.py rel 3
echo "$(date '+%F %T') queue B2 done" >> $OUT/w2s5_queueB2.log
