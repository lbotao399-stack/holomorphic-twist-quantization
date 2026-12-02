#!/bin/bash
# Stage 36 / Ch6-2 engine queue: one process at a time under guard.py (cap 1450 MB).
cd "$(dirname "$0")"
CAP=1450
run() { local tag=$1; shift; if [ -s "out/$tag.json" ]; then echo "skip $tag"; return; fi
        python3 guard.py "out/$tag.log" $CAP -- "$@"; }
for spec in "g 1 be - " "g - be 1" "g 1 be 2" "c 1 b -" "c - b 1" "c 1 b 2" "g 1 b -" "g - b 1" "g 1 b 2"; do
  set -- $spec; X=$1; DX=$2; Y=$3; DY=$4; t="${X}${DX/-/}_${Y}${DY/-/}_gauge"
  run "op_G0_$t" python3 -u ch62_op.py $X $DX $Y $DY gauge --gauge G0
  run "op_GS_$t" python3 -u ch62_op.py $X $DX $Y $DY gauge --gauge GS --cut-only
  GKEY=G0 run "s0ct_G0_$t" python3 -u ch62_s0ct.py $X $DX $Y $DY gauge
done
for spec in "g - be -" "c - b -" "g - b -"; do
  set -- $spec; X=$1; DX=$2; Y=$3; DY=$4; t="${X}${DX/-/}_${Y}${DY/-/}_gauge"
  run "op_GS_$t" python3 -u ch62_op.py $X $DX $Y $DY gauge --gauge GS --cut-only
  run "op_G0_$t" python3 -u ch62_op.py $X $DX $Y $DY gauge --gauge G0
done
echo ALL DONE
