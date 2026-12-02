#!/bin/bash
# Stage 36 / Ch6-4 queue, after the Ch6-2 queue (one heavy process at a time, guard cap 1450 MB)
cd "$(dirname "$0")"
while pgrep -f run_ch62.sh > /dev/null; do sleep 20; done
CAP=1450
g() { local log=$1; shift; [ -s "out/$log.json" ] && { echo skip $log; return; }; python3 guard.py out/$log.log $CAP -- "$@"; }
g ch64_b_g_A python3 -u ch64_gauge3.py b g A --gauges G0,GS
g ch64_be_g_A python3 -u ch64_gauge3.py be g A --gauges G0,GS
g ch64_g_be_A python3 -u ch64_gauge3.py g be A --gauges G0,GS
g ch64_g_b_A python3 -u ch64_gauge3.py g b A --gauges G0,GS
g ch64_c_b_A python3 -u ch64_gauge3.py c b A --gauges G0,GS
g ch64_b_c_A python3 -u ch64_gauge3.py b c A --gauges G0,GS
for pos in left middle right; do
  g ch64_b_b_A_${pos}_pure python3 -u ch64_gauge3.py b b A --gauges G0,GS --positions $pos --pure
done
echo CH64 DONE
