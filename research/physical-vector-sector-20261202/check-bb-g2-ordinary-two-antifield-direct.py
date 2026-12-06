#!/usr/bin/env python3
"""Independent unpinched parameter check of the two-antifield triangles."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
Q=SourceFileLoader("aux_direct_library",str(H/"check-bb-g2-ordinary-auxiliary-source-direct.py")).load_module()
base=H/"out/bb-g2-ordinary-two-antifield-euler-sewing.json"
r=json.loads(base.read_text())
cases=[(z["gluino_momentum"],z["plus_antifield_momentum"],p)
       for z in r["physical_projections"] for p in z["ordinary"]]
control=r["equal_scale_incoming_calibration"]
cases.append((control["momenta"][1],control["momenta"][0],control["result"]))
vals=[]
x=S.symbols("x:4")
for p,q,row in cases:
    assert row["pole"]==row["explicit_hat_finite"]=="0"
    for z in row["cycles"]:
        assert z["pole"]==z["explicit_hat_finite"]=="0"
        if not z["numerators"]:continue
        assert len(z["numerators"])==1
        rt=tuple(map(tuple,z["numerators"][0]["route"]))
        pol=S.expand(sum(S.sympify(v)*S.prod(u**i for u,i in zip(x,k)) for k,v in z["numerators"][0]["polynomial"]))
        assert S.Poly(pol,*x).total_degree()<=2 and S.expand(sum(S.diff(pol,u,2) for u in x))==0
        target=S.sympify(z["barred_finite"])
        t={s:Q.F.integrate_direct(rt,[((0,0,0,0),"1")],46) for s in target.free_symbols}
        expected=complex(target.xreplace(t))
        actual=Q.direct(rt,pol,46)
        diff=abs(expected-actual)
        assert diff<3e-10,(p,q,diff,expected,actual)
        vals.append({"converted_antifield_momentum":p,"plus_antifield_momentum":q,
                     "reduced":[expected.real,expected.imag],"direct":[actual.real,actual.imag],"difference":diff})
assert len(vals)==6
(H/"out/bb-g2-ordinary-two-antifield-direct.json").write_text(json.dumps(vals,indent=1)+"\n")
print("Six finite triangles",max(v["difference"] for v in vals))
