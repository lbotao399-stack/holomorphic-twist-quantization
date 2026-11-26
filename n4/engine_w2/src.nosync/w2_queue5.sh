#!/bin/zsh
cd ~/N4_BV_HK2/engine_a/src.nosync
until ! pgrep -f "w2_run_eng5.py" > /dev/null; do sleep 20; done
nice -n 10 python3 -u w2_KP.py > ../out.nosync/w2/A1_KP.log 2>&1
echo QUEUE5 DONE > ../out.nosync/w2_queue5.done
