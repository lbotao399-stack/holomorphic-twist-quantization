#!/usr/bin/env python3
"""Assemble ordinary lower source and test both the box and triangle ledgers."""
from itertools import combinations
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent/"out"
def read(n):return json.loads((d/n).read_text())
labels=[str(i)+str(j) for i,j in combinations(range(4),2)]+["123"]
q={k:read(f"bb-g4-lower-finite-{k}.json") for k in labels}
t={label:tuple(S.expand(sum(S.sympify(x[k]) for x in grp.values()))
               for k in ("pole","barred_finite","hat_finite"))
   for label,grp in q.items()}
p,b,h=map(S.expand,map(sum,zip(*t.values())))
assert b.coeff(S.Symbol("log_mu2"))==p
cut=read("bb-g4-full-transfer-lower-sewings.json")["lower_coefficients"]
tri=read("bb-g4-triangle-support.json")["triangles"]
assert all(S.expand(b.coeff(S.Symbol(k))-S.sympify(v))==0 for k,v in cut.items())
observed={z.name for z in b.free_symbols if z.name.startswith("box_")}
assert observed==set(cut),sorted(observed-set(cut))
checks={}
for k,x in tri.items():
    u=S.sympify(x["upper"])
    contributions={label:str(term[1].coeff(S.Symbol(k))) for label,term in t.items() if term[1].coeff(S.Symbol(k))}
    z=S.expand(sum(map(S.sympify,contributions.values())))
    support={"".join(map(str,r)) for r in x["lower"]}
    assert set(contributions)<=support,(k,contributions,support)
    checks[k]={"lower_coefficients":contributions,"upper_plus_lower":str(S.expand(u+z)),
               "available_bulk_spectators":x["bulk"]}
only=[k for k,x in tri.items() if not x["bulk"]]
assert len(only)==10
fail={k:checks[k]["upper_plus_lower"] for k in only if checks[k]["upper_plus_lower"]!="0"}
out={"pole":str(p),"explicit_hat_finite":str(h),"barred_finite":str(b),"finite_with_explicit_hat":str(S.expand(b+h)),
     "triangle_ledger":checks,"lower_only_or_upper_only_triangle_keys":only,"nonbulk_triangle_failures":fail,
     "lower_scalar_box_keys_checked":len(cut)}
(d/"bb-g4-ordinary-lower-finite-combined.json").write_text(json.dumps(out,indent=1)+"\n")
print("Lower pole + explicit hat",p,h,flush=True)
print("Triangular residuals on nonbulk support",fail,flush=True)
assert not fail
