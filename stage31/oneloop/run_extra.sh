#!/bin/bash
# after lane A of run_s0.sh: s_1(s_0 O) cut bubbles for tr(c f) and Konishi counterterms at derivative order 1
cd "$(dirname "$0")"
while pgrep -f "run_s0.sh A" > /dev/null; do sleep 20; done
/usr/bin/time -l python3 -u step13_s0ct.py c - b - matter --cut > out/s0ct_c_b_matter_cut.log 2> out/s0ct_c_b_matter_cut.time
/usr/bin/time -l python3 -u step13_operator.py g - be 1 gauge > out/op_g_be1_gauge.log 2> out/op_g_be1_gauge.time
/usr/bin/time -l python3 -u step13_operator.py g 1 be - gauge > out/op_g1_be_gauge.log 2> out/op_g1_be_gauge.time
/usr/bin/time -l python3 -u step13_s0ct.py g - be 1 gauge > out/s0ct_g_be1_gauge.log 2> out/s0ct_g_be1_gauge.time
