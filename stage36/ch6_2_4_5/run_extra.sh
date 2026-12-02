#!/bin/bash
# Stage 36 extras after all queues: Konishi with W, Wbar at derivative order (1,0) and (1,1)
cd "$(dirname "$0")"
while pgrep -f "run_ch62.sh|run_ch64.sh|run_ch65.sh" > /dev/null; do sleep 20; done
CAP=1450
for spec in "g 1 be -" "g 1 be 2"; do
  set -- $spec; X=$1; DX=$2; Y=$3; DY=$4; t="${X}${DX/-/}_${Y}${DY/-/}_matter"
  [ -s out/op_G0_$t.json ] || python3 guard.py out/op_G0_$t.log $CAP -- python3 -u ch62_op.py $X $DX $Y $DY matter --gauge G0
  [ -s out/s0ct_G0_$t.json ] || GKEY=G0 python3 guard.py out/s0ct_G0_$t.log $CAP -- python3 -u ch62_s0ct.py $X $DX $Y $DY matter
done
echo EXTRA DONE
