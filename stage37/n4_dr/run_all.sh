#!/bin/bash
# Recompute every output of stage37/n4_dr in sequence (one process at a time); peak memory ~0.5 GB (su2_density).
set -e
cd "$(dirname "$0")"
for s in cliff10 q1_fierz lift_check ob_xi ob_eta s1_qs su2_density d1_weight52 d1_scalar; do
  echo "== $s"; /usr/bin/time -l python3 $s.py > "out/${s// /_}.log" 2>&1 || { echo "FAILED $s"; exit 1; }
  grep "maximum resident" "out/${s// /_}.log"
done
python3 twist2.py > out/twist2_methodA.log 2>&1
echo "== twist2_cov (engine, S = 0..2 and 3,4; slow)"
/usr/bin/time -l python3 twist2_cov.py 2 > out/twist2_cov_S2.log 2>&1
/usr/bin/time -l python3 twist2_cov.py 4 3,4 > out/twist2_cov_S34.log 2>&1
echo done
