#!/usr/bin/env python3
"""Check actual minus-source graphs by unpinched simplex quadrature."""
from importlib.machinery import SourceFileLoader
import hashlib
import json
from pathlib import Path
import sympy as S

HERE=Path(__file__).resolve().parent
M=SourceFileLoader("direct_masters",str(HERE/"bmhv-five-route-master-probe.py")).load_module()
Z=(0,0,0,0)
D=HERE/"out/rank-four-separated"
raw=D/"upper-source-minus-0.raw.json"
info=json.loads((D/"upper-source-minus-0.wick.json").read_text())
assert hashlib.sha256(raw.read_bytes()).hexdigest()==info["sha256"]
rows=json.loads(raw.read_text())
assert len(rows)==10
values={}
results=[]
for i,(r,coeffs) in enumerate(rows):
    rt=tuple(map(tuple,r))
    entries=[(tuple(k),S.expand(S.sympify(x))) for k,x in coeffs]
    uv=4+max(sum(k) for k,_ in entries)-2*len(rt)
    assert uv==-1 and len(set(rt))==len(rt)
    pole,finite=M.reduce(rt,entries)
    assert pole==0
    new=finite.free_symbols-values.keys()
    for z in new:
        values[z]=M.integrate_direct(M.MASTER[z],[(Z,"1")],42)
    reduced=complex(finite.xreplace(values))
    a,b=(M.integrate_direct(rt,entries,n) for n in (28,42))
    err=abs(reduced-b)
    assert err<3e-7,(i,err,reduced,b)
    assert abs(a-b)<3e-6,(i,abs(a-b),a,b)
    result={"routes":rt,"reduced":[reduced.real,reduced.imag],"unpinched":[b.real,b.imag],
            "agreement_error":err,"quadrature_change":abs(a-b)}
    results.append(result)
    print(i+1,uv,err,abs(a-b),flush=True)
out={"barred_numerator_sha256":info["sha256"],"raw_routes":len(rows),
     "max_absolute_difference":max(r["agreement_error"] for r in results),"routes":results}
(D/"source-minus-direct-quadrature.json").write_text(json.dumps(out,indent=1)+"\n")
