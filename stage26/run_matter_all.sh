#!/bin/bash
# all matter families of mcompare.ROWS
set -e
cd "$(dirname "$0")"
python3 run_mfp.py phib f g2 Sb.L
python3 run_mfp.py f Psi g2 LP.L
python3 run_mfp.py f Psi gyb Sb.Sb
python3 run_mfp.py Psi f g2 LP.L
python3 run_mfp.py Psi f gyb Sb.Sb
python3 run_mfp.py Psi Psi gyb Sb.L
python3 run_mfp.py Psi phib g2 L.L
python3 run_mfp.py phib Psi g2 L.L
python3 run_mfp.py f f g2 Sb.LP L.V
python3 run_mfp.py f lb0 g2 L.L
python3 run_mfp.py phib phib g2 L.L Sb.L
python3 mcompare.py
