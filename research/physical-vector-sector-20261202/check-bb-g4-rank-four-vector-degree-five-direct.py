#!/usr/bin/env python3
"""Check UV-convergent parts of actual five-route vector numerators."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S
from rank_four_cartesian_simplex import evaluate

HERE=Path(__file__).resolve().parent
Q=SourceFileLoader("rank_four_primitive_data",str(HERE/"replay-bb-g4-ordinary-rank-four-upper.py")).load_module()
F=Q.F
mom,pol=np.array(Q.MOM),np.array(Q.POL)
pol,_=Q.U.sewn("vector",mom,pol)
color=Q.U.C.PROBES[4][0]
arr=Q.U.O.internal(mom,pol,color)
assert len(arr)==16
targets={(0,1,2,3),(0,2,3,1)}
results=[]
master={}
for order,rt,poly in arr:
    if order not in targets:continue
    entries=[(k,z) for k,z in poly if sum(k)<=5]
    assert entries and all(sum(k)==6 for k,z in poly if (k,z) not in entries)
    assert len(set(rt))==5 and not F.affine_pinches(rt)
    a,b=F.reduce(rt,entries)
    assert a==0
    for u in b.free_symbols-master.keys():
        master[u]=F.integrate_direct(F.MASTER[u],[((0,0,0,0),"1")],40)
    exact=complex(b.xreplace(master))
    direct=evaluate(rt,entries,(15,23,32))
    delta=abs(exact-direct[-1])
    print(order,len(entries),exact,direct,delta,flush=True)
    results.append({"order":order,"routes":rt,"monomials":len(entries),"pole":str(a),
                    "reduced":[exact.real,exact.imag],
                    "direct":[[c.real,c.imag] for c in direct],"difference":delta})
    assert delta<1e-6,(order,delta)
assert len(results)==len(targets)
(HERE/"out/rank-four-separated/vector-degree-five-direct-quadrature.json").write_text(json.dumps(results,indent=1)+"\n")
