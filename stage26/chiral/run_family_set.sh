#!/bin/bash
# usage: ./run_family_set.sh MODEL   (species P1, and P2 if present)
M=$1; shift
SPS=${@:-P1}
cd "$(dirname "$0")"
for P in $SPS; do
  python3 crun.py $M f phib:$P Sb$P.L
  python3 crun.py $M phib:$P f Sb$P.L
  python3 crun.py $M f Psi:$P L$P.L
  python3 crun.py $M Psi:$P f L$P.L
  python3 crun.py $M phib:$P Psi:$P L.L
  python3 crun.py $M Psi:$P phib:$P L.L
done
python3 crun.py $M f f L.V $(for P in $SPS; do echo Sb$P.L$P; done)
echo done
