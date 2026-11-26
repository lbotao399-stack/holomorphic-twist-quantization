#!/bin/zsh
cd ~/N4_BV_HK2/engine_a/src.nosync
until [ -f ../out.nosync/w2_queue3.done ]; do sleep 20; done
nice -n 10 python3 -u w2_dxi.py engine 6,4,1 > ../out.nosync/w2_engDX.log 2>&1
nice -n 10 python3 -u w2_dxi.py analyse > ../out.nosync/w2/A1_DX.log 2>&1
echo QUEUE4 DONE > ../out.nosync/w2_queue4.done
