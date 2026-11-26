#!/bin/zsh
cd ~/N4_BV_HK2/engine_a/src.nosync
until ! pgrep -f "w2_run_eng5.py" > /dev/null; do sleep 20; done
nice -n 10 python3 -u w2_run_eng3.py xe_PP2 6,2,1 > ../out.nosync/w2_eng3b.log 2>&1
nice -n 10 python3 -u w2_run_xe.py xe_PP2 > ../out.nosync/w2/A1_xe_PP2.log 2>&1
echo QUEUE3 DONE > ../out.nosync/w2_queue3.done
