#!/usr/bin/env python3
"""Assemble the complete ordinary barred upper source at the rank-three probe."""
from pathlib import Path
import argparse,json
import sympy as S
d=Path(__file__).resolve().parent/"out"
pp=argparse.ArgumentParser()
pp.add_argument("--barred-only",action="store_true")
a0=pp.parse_args()
def read(n):return json.loads((d/n).read_text())
a=read("bb-g4-ordinary-gluino-pair-combined-0.json")
b=read("bb-g4-transverse-anti-combined-0.json")
p=read("bb-g4-upper-bulk-plus-0.json")
v=read("bb-g4-upper-vector-0.json")
hh=[] if a0.barred_only else [read("bb-g4-upper-"+x+"-0.hat.json") for x in ("bulk-plus","vector")]
for y,h in zip((p,v),hh):assert S.sympify(y["pole"])==S.sympify(h["pole"])
ex={x:read("bb-g4-upper-"+x+"-0.wick.json") for x in ("source-minus","bulk-minus")}
assert all(y["zero_from_exterior_euler_projection"] and y["routes"]==0 for y in ex.values())
pole=S.expand(sum(S.sympify(x["pole"]) for x in (p,v)))
barred=S.expand(sum(S.sympify(x["finite"]) for x in (a,b,p,v)))
hat=S.expand(sum(S.sympify(x["explicit_hat_finite"]) for x in hh))
assert S.expand(barred.coeff(S.Symbol("log_mu2"))-pole)==0
q=read("bb-g4-upper-endpoint-targets.json")
r=read("bb-g4-upper-full-transfer-targets.json")
E=q["full_upper_residual"]
I=r["full_upper_residual"]
assert len(E)==10 and len(I)==18 and not E.keys()&I.keys()
for k,c in (E|I).items():
    assert S.expand(barred.coeff(S.Symbol(k))-S.sympify(c))==0,k
assert not any(z.name.startswith("box_") and z.name not in E|I for z in barred.free_symbols)
res={"pole":str(pole),"barred_finite":str(barred),
     "surviving_scalar_box_classes":sum(z.name.startswith("box_") for z in barred.free_symbols),
     "scalar_triangle_classes":sum(z.name.startswith("triangle_") for z in barred.free_symbols),
     "full_transfer_box_ledger_agrees":True,"endpoint_box_ledger_agrees":True}
if hh:res.update({"explicit_hat_finite":str(hat),"finite_with_explicit_hat":str(S.expand(barred+hat))})
(d/("bb-g4-ordinary-upper-barred-combined.json" if a0.barred_only else "bb-g4-ordinary-upper-finite-combined.json")).write_text(json.dumps(res,indent=1)+"\n")
print(json.dumps({k:v for k,v in res.items() if k not in ("barred_finite","finite_with_explicit_hat")},indent=1))
