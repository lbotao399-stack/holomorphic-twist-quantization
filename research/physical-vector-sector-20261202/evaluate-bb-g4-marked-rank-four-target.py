#!/usr/bin/env python3
"""Independent marked targets for the next off-shell physical g4 probe."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
Q=SourceFileLoader("fixed_probe",str(d/"check-bb-g4-ordinary-full-ward-probe.py")).load_module()
M=Q.U.M
mom=((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2))
pol=((0,0,1,0),(1,0,0,1),(0,1,1,-1),(0,0,1,1))
nx=S.Matrix(mom)
assert nx.det()!=0
euler=(1j*np.einsum("m,mab->ab",mom[0],np.array([M.C4@t for t in M.GAM]))@np.array(pol[0]))
assert euler[0] and euler[1]
marked=[]
for cs in ((1,1,2,2),(1,2,1,2),(1,2,2,1)):
    raw=Q.marked(d/"out/bb-g4-independent-hat.json",pol,cs)
    marked.append({"colors":cs,"literal_bb":str(S.expand(-S.sympify(raw["total"])/4)),
                   "source_engine":raw["total"]})
out={"momenta":mom,"polarizations":pol,"determinant":str(nx.det()),
     "euler_components":[str(Q.L.num(x)) for x in euler[:2]],"marked_targets":marked,
     "ordinary_checks_here":False}
(d/"out/bb-g4-marked-rank-four-targets.json").write_text(json.dumps(out,indent=1)+"\n")
print(json.dumps(out,indent=1))
