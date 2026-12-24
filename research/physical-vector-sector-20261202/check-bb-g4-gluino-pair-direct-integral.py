#!/usr/bin/env python3
"""Direct parameter quadrature of actual routed two-gluino source numerators."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent
F=SourceFileLoader("five_route",str(d/"bmhv-five-route-master-probe.py")).load_module()
z=(0,0,0,0)
evidence=[]
for i in (1,2,3):
    raw=json.loads((d/"out"/f"bb-g4-gluino-pair-{i}-0.raw.json").read_text())
    rows=[(tuple(map(tuple,r)),[(tuple(k),v) for k,v in p]) for r,p in raw]
    for rt,p in sorted(rows,key=lambda x:(len(x[0]),len(x[1]))):
        pole,fin=F.reduce(rt,p)
        if not fin:continue
        assert pole==0 and F.LOG not in fin.free_symbols
        if len(rt)>4:continue
        vals={x:F.integrate_direct(F.MASTER[x],[(z,"1")],42) for x in fin.free_symbols}
        direct=F.integrate_direct(rt,p,36)
        calc=complex(fin.xreplace(vals))
        err=float(abs(calc-direct))
        assert err<2e-7*max(1,abs(calc)),(i,rt,calc,direct,err)
        evidence.append({"slot":i,"routes":rt,"numerator_monomials":len(p),"absolute_difference":err})
        break
    else:raise AssertionError(("missing nonzero box or triangle check",i))
print(json.dumps(evidence,indent=1))
(d/"out/bb-g4-gluino-pair-direct-integral.json").write_text(json.dumps(evidence,indent=1)+"\n")
