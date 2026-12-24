#!/usr/bin/env python3
"""Assemble all three rigid sewings of the ordinary two-gluino source family."""
import argparse,hashlib,json
from pathlib import Path
import sympy as S
d=Path(__file__).resolve().parent/"out"
p=argparse.ArgumentParser()
p.add_argument("--probe",type=int,choices=(0,1,2),default=0)
a=p.parse_args()
rows=[]
total=0
def count(p,k):
    return sum(t.name.startswith(k+"_") for t in p.free_symbols)
for slot in (1,2,3):
    r=d/f"bb-g4-gluino-pair-{slot}-{a.probe}"
    v=json.loads(r.with_suffix(".json").read_text())
    w=json.loads(r.with_suffix(".wick.json").read_text())
    h=json.loads(r.with_suffix(".hat.json").read_text())
    assert v["slot"]==slot and v["probe"]==a.probe
    assert S.sympify(v["pole"])==S.sympify(h["pole"])==S.sympify(h["explicit_hat_finite"])==0
    f=S.sympify(v["finite"])
    assert f.coeff(S.Symbol("log_mu2"))==count(f,"pentagon")==0
    total+=f
    rows.append({"slot":slot,"barred_wick_assignments":w["wick_assignments"],
                 "hat_wick_assignments":h["wick_assignments"],
                 "full_tensor_barred_replays":w["full_tensor_replays"],
                 "routes":w["routes"],"nonzero_numerator_monomials":w["monomials"],
                 "box_classes":count(f,"box"),"triangle_classes":count(f,"triangle"),
                 "sha256":hashlib.sha256(r.with_suffix(".json").read_bytes()).hexdigest()})
s=S.expand(total)
ans={"probe":a.probe,"slots":rows,"finite":str(s),"barred_pole":"0","explicit_hat_finite":"0",
     "box_classes":count(s,"box"),"triangle_classes":count(s,"triangle")}
(d/f"bb-g4-ordinary-gluino-pair-combined-{a.probe}.json").write_text(json.dumps(ans,indent=1)+"\n")
print(json.dumps({k:v for k,v in ans.items() if k!="finite"},indent=1))
