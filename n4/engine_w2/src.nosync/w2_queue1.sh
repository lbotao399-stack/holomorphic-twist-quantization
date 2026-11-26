#!/bin/zsh
cd ~/N4_BV_HK2/engine_a/src.nosync
until ! pgrep -f "w2_run_eng1.py" > /dev/null; do sleep 10; done
nice -n 10 python3 -u w2_run_eng2.py new ob1xiP,ob1xiM,ob1etaP,ob1etaM > ../out.nosync/w2_eng2.log 2>&1
nice -n 10 python3 -u w2_run_eng2.py old ob1xiP,ob1etaP > ../out.nosync/w2_eng2old.log 2>&1
nice -n 10 python3 -u w2_run_eng4.py 2 > ../out.nosync/w2_eng4.log 2>&1
nice -n 10 python3 -u w2_run_eng3.py xe_PM,xe_PP 6,2,1 > ../out.nosync/w2_eng3.log 2>&1
echo QUEUE1 DONE > ../out.nosync/w2_queue1.done
