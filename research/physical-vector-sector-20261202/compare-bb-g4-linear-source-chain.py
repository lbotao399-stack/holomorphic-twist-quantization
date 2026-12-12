#!/usr/bin/env python3
"""Compare complete Wick and independent matrix chains before any box integration."""
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent/"out"
def parse(p):
    return {tuple(map(tuple,r)): {tuple(k):S.sympify(z) for k,z in v}
            for r,v in json.loads(p.read_text()) if (2,3,4,0) in map(tuple,r) and len(r)>=4}
out={}
for fam in ("bulk-plus","vector"):
    p=d/f"bb-g4-upper-{fam}-0.raw.json"
    if not p.exists():p=d/f"bb-g4-upper-{fam}-0-interior.raw.json"
    a,b=map(parse,(p,d/f"bb-g4-upper-{fam}-0-chain.raw.json"))
    assert a and a==b,(fam,len(a),len(b))
    out[fam]={"four_or_five_route_rows":len(a),"matched_numerator_coefficients":sum(len(x) for x in a.values())}
print(json.dumps(out,indent=1))
(d/"bb-g4-upper-linear-source-chain-check.json").write_text(json.dumps(out,indent=1)+"\n")
