#!/usr/bin/env python3
"""Check, count and fingerprint the first transverse finite amplitude."""
import hashlib,json
from pathlib import Path
import sympy as S
d=Path(__file__).resolve().parent/"out"
p=d/"bb-g4-transverse-anti-1-0"
x=json.loads(p.with_suffix(".json").read_text())
y=json.loads(p.with_suffix(".hats.json").read_text())
assert x["pole"]==y["pole"]=="0"
assert y["explicit_hat_finite"]=="0"
f=S.expand(S.sympify(x["finite"]))
data={"distinct_routes":x["routes"],"wick_assignments":x["wick_assignments"],
      "barred_pole":x["pole"],"explicit_hat_finite":y["explicit_hat_finite"],
      "boxes":sum(t.name.startswith("box_") for t in f.free_symbols),
      "triangles":sum(t.name.startswith("triangle_") for t in f.free_symbols),
      "pentagons":sum(t.name.startswith("pentagon_") for t in f.free_symbols),
      "subtraction_scale_coefficient":str(f.coeff(S.Symbol("log_mu2"))),
      "sha256":hashlib.sha256(p.with_suffix(".json").read_bytes()).hexdigest()}
for lab in ["grouped","normalized"]:
    b=p.with_suffix("."+lab+".json")
    if b.exists():
        g=S.sympify(json.loads(b.read_text())["finite"])
        assert S.expand(f-g)==0,lab
        data[lab+"_match"]=True
print(json.dumps(data,indent=1))
