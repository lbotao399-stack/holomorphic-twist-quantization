#!/bin/zsh
cd ~/N4_BV_HK2/engine_a/src.nosync
until [ -f ../out.nosync/w2_queue1.done ]; do sleep 15; done
nice -n 10 python3 -u w2_run_eng5.py 5,2,1 > ../out.nosync/w2_eng5.log 2>&1
echo QUEUE2 DONE > ../out.nosync/w2_queue2.done
