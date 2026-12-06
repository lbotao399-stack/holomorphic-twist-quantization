#!/usr/bin/env python3
"""Exact soft convergence check at the repeated route of the transverse pair."""
from collections import Counter
from math import prod
from pathlib import Path
import argparse,json
import sympy as S
d=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument("--slot",type=int,default=1)
a.add_argument("--probe",type=int,default=0)
x=a.parse_args()
p=d/"out"/f"bb-g4-transverse-anti-{x.slot}-{x.probe}"
raw=json.loads(p.with_suffix(".raw.json").read_text())
count=0
for rt,poly in raw:
    counts=Counter(tuple(k) for k in rt)
    repeated=[r for r,m in counts.items() if m!=1]
    if not repeated:continue
    assert len(repeated)==1 and counts[repeated[0]]==2
    c=tuple(-x for x in repeated[0])
    shifted=[0]*5
    for k,z in poly:
        u=S.sympify(z)
        shifted[0]+=u*prod(x**a for x,a in zip(c,k))
        for j,n in enumerate(k):
            if not n:continue
            powers=[i-int(i1==j) for i1,i in enumerate(k)]
            shifted[j+1]+=u*n*prod(x**a for x,a in zip(c,powers))
    assert all(S.expand(t)==0 for t in shifted),(rt,shifted)
    count+=1
out={"routed_numerators":len(raw),"double_route_numerators":count,"verified_soft_degree_at_least":2}
p.with_suffix(".soft.json").write_text(json.dumps(out,indent=1)+"\n")
print(out)
