#!/usr/bin/env python3
"""Exact local check of the one-vertex hatted bubble at the open derivative source."""
from pathlib import Path
import json
import sys
import sympy as S

f, base=map(Path,sys.argv[1:3])
raw=json.loads(f.read_text())
ref=json.loads(base.read_text())
ref=ref.get("g3_LVV", ref)
L1,L2,U1,U2,W1,W2,q1,q2,p1,p2=S.symbols(
    "Lb0_0 Lb0_1 Vp1_0 Vp1_1 Vp2_0 Vp2_1 pp0_0 pp0_1 pp1_0 pp2_0")
factor=(U1*W2-U2*W1)*(L1*q2-L2*q1)/2
colors=[
    [["A","x0","x1"],["B","D","E"],["C","x0","x1"]],
    [["A","D","E"],["B","x0","x1"],["C","x0","x1"]],
]
assert len(raw)==2
for name,ftors,mom in zip(["Ef_nl*f_nl","f_nl*Ef_nl"],colors,[q1,p1+p2]):
    label=name+",gg_hat :: (('L0', 1), ('V1', 0), ('V2', 0))"
    key=json.dumps([ftors,[]])
    line=raw[label]
    assert set(line)=={key}
    assert line[key]["pole"]=="0"
    amp=S.sympify(line[key]["fin"])
    assert S.expand(amp-factor*mom)==0
    base_amp=S.sympify(ref["gg :: "+label][key]["fin"])
    assert S.expand(amp-S.I*mom*base_amp)==0
print("Two exact signs, color factors, no ordinary pole, and complete bubble jets checked.")
