#!/usr/bin/env python3
"""Exact sum of the three sewn transverse vector-antifield slots at one probe."""
from pathlib import Path
import argparse,hashlib,json
import sympy as S
d=Path(__file__).resolve().parent/"out"
p=argparse.ArgumentParser()
p.add_argument("--probe",type=int,default=0,choices=(0,1,2))
a=p.parse_args()
out={"probe":a.probe,"slots":[]}
total=0
for i in (1,2,3):
    base=d/f"bb-g4-transverse-anti-{i}-{a.probe}"
    fpath=base.with_suffix(".json")
    j=json.loads(fpath.read_text())
    h=json.loads(base.with_suffix(".hats.json").read_text())
    soft=json.loads(base.with_suffix(".soft.json").read_text())
    assert (j["slot"],h["slot"])==(i,i)
    assert (j["probe"],h["probe"])==(a.probe,a.probe)
    assert S.sympify(j["pole"])==S.sympify(h["pole"])==S.sympify(h["explicit_hat_finite"])==0
    assert soft["routed_numerators"]==soft["double_route_numerators"]==j["routes"]
    assert soft["verified_soft_degree_at_least"]>=2
    part=S.expand(S.sympify(j["finite"]))
    assert part.coeff(S.Symbol("log_mu2"))==0
    total+=part
    out["slots"].append({"slot":i,"barred_wick_assignments":j["wick_assignments"],
                         "routes":j["routes"],"hat_wick_assignments":h["wick_assignments"],
                         "box_count":sum(z.name.startswith("box_") for z in part.free_symbols),
                         "triangle_count":sum(z.name.startswith("triangle_") for z in part.free_symbols),
                         "sha256":hashlib.sha256(fpath.read_bytes()).hexdigest()})
total=S.expand(total)
assert total.coeff(S.Symbol("log_mu2"))==0
assert not any(z.name.startswith("pentagon_") for z in total.free_symbols)
out.update({"pole":"0","explicit_hat_finite":"0",
            "box_count":sum(z.name.startswith("box_") for z in total.free_symbols),
            "triangle_count":sum(z.name.startswith("triangle_") for z in total.free_symbols),
            "finite":str(total)})
(d/f"bb-g4-transverse-anti-combined-{a.probe}.json").write_text(json.dumps(out,indent=1)+"\n")
print(json.dumps({k:v for k,v in out.items() if k!="finite"},indent=1))
