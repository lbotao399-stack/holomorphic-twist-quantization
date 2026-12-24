#!/usr/bin/env python3
"""Combine independently computed ordinary incoming five-route amplitudes."""
from collections import defaultdict
import json
from pathlib import Path
import sys
import sympy as S

p=Path(sys.argv[1])
name="open-relative-g4-"
def read(k):
    return json.loads((p/(name+k+".json")).read_text())

v=read("ordinary-vector-finite-for-assembly")
af=read("rigid-antifield-pentagon-finite")
ll=read("upper-gluino-pair-primitive-amplitudes")
mix=read("mixed-pentagons-finite-sums")
assert mix["verified_routes"]==90

data=defaultdict(lambda:[S.S.Zero]*3)
def add(fam,pole,barred,hat):
    for i,n in enumerate((pole,barred,hat)):
        z=S.sympify(n)
        data[fam][i]+=z

add("vector",v["pole"],v["barred_finite"],"11/80-23*I/240")
for j,k in (("0","rigid-antifield-plus"),("1","rigid-antifield-minus")):
    row=af[j];add(k,row["pole"],row["barred_finite"],0)
for row in ll.values():
    add("gluino-pair",row["barred_pole"],row["barred_finite"],row["hat_finite"])
for ch,slot,pole,barred,hat,_ in mix["sums"]:
    add(ch,pole,barred,hat)
assert len(data)==6
log=S.Symbol("log_mu2")
tot=[S.expand(sum(x)) for x in zip(*data.values())]
assert S.expand(tot[1].coeff(log)-tot[0])==0
assert all(S.expand(f.coeff(log)-p)==0 for p,f,h in data.values())
boxes=sorted((z for z in tot[1].free_symbols if z.name.startswith("box_")),key=str)
tris=sorted((z for z in tot[1].free_symbols if z.name.startswith("triangle_")),key=str)
def brief(v):
    p,f,h=map(S.expand,v)
    return {"pole":str(p),"explicit_hat_finite":str(h),
            "barred_finite":str(f),
            "boxes":sum(z.name.startswith("box_") for z in f.free_symbols),
            "triangles":sum(z.name.startswith("triangle_") for z in f.free_symbols)}
out={"families":{k:brief(v) for k,v in sorted(data.items())},"partial_upper_sum":brief(tot)}
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+"\n")
print(len(boxes),"box and",len(tris),"triangle coefficients remain")
print("Pole",tot[0],"and explicit hat",tot[2])
