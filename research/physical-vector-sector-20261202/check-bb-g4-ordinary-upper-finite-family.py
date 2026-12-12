#!/usr/bin/env python3
"""Audit one remaining ordinary upper family against its independent box and pole checks."""
from pathlib import Path
import argparse,json,hashlib
import sympy as S
d=Path(__file__).resolve().parent/"out"
def get(s):return json.loads((d/s).read_text())
p=argparse.ArgumentParser()
p.add_argument("family",choices=("bulk-plus","vector"))
a=p.parse_args()
f=a.family
path=d/f"bb-g4-upper-{f}-0.json"
r=json.loads(path.read_text())
v=S.expand(S.sympify(r["finite"]))
pole=S.sympify(r["pole"])
assert v.coeff(S.Symbol("log_mu2"))==pole
bk=get("bb-g4-upper-endpoint-targets.json")["remaining_upper"][f]
bi=get("bb-g4-upper-full-transfer-targets.json")["remaining_upper"][f]
assert len(bk)==10 and len(bi)==18
for k,x in (bk|bi).items():
    assert S.expand(v.coeff(S.Symbol(k))-S.sympify(x))==0,(f,k)
assert not any(z.name.startswith("box_") and z.name not in bk|bi for z in v.free_symbols)
summary={"family":f,"pole":str(pole),"matched_scalar_box_keys":len(bk)+len(bi),
         "nonzero_box_classes":sum(z.name.startswith("box_") for z in v.free_symbols),
         "triangle_classes":sum(z.name.startswith("triangle_") for z in v.free_symbols),
         "finite_file_sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
hat=d/f"bb-g4-upper-{f}-0.hat.json"
if hat.exists():
 h=json.loads(hat.read_text())
 assert S.sympify(h["pole"])==pole
 summary["explicit_hat_finite"]=h["explicit_hat_finite"]
 summary["independent_local_pole_replay"]=True
(d/f"bb-g4-upper-{f}-0-finite-check.json").write_text(json.dumps(summary,indent=1)+"\n")
print(json.dumps(summary,indent=1))
