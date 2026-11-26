#!/bin/zsh
# session 5 (b): twist two with the aligned null direction n = (1,-i,0,0): tree, kernels N <= 2, D_1 on W_N, relation
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
./w2s4_guard.sh $OUT/w2s5_tw2_tree.log python3 -u w2s5_tw2.py tree
./w2s4_guard.sh $OUT/w2s5_tw2_kern.log python3 -u w2s5_tw2.py kern 2
./w2s4_guard.sh $OUT/w2s5_tw2_d1w.log python3 -u w2s5_tw2.py d1w 2
./w2s4_guard.sh $OUT/w2s5_tw2_rel.log python3 -u w2s5_tw2.py rel 2
echo "$(date '+%F %T') queue B done" >> $OUT/w2s5_queueB.log
