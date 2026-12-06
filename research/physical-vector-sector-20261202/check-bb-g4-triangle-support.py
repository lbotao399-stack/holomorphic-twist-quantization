#!/usr/bin/env python3
"""Check the possible lower and bulk support of the ordinary g4 triangle keys."""
from itertools import combinations,permutations
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent/"out"
P=((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,2,3,0))
Z=(0,0,0,0)
C=(1,1,2,2)

def add(z,w):return tuple(a+b for a,b in zip(z,w))
def neg(z):return tuple(-x for x in z)
def dist(z,w):return sum((a-b)**2 for a,b in zip(z,w))
def tot(pp):
    v=Z
    for p in pp:v=add(v,p)
    return v
def keys(mom):
    out=set()
    for pp in permutations(mom):
        rt=[Z]
        for p in pp:rt.append(add(rt[-1],p))
        for r in combinations(set(rt),3):
            q=sorted(dist(a,b) for a,b in combinations(r,2))
            out.add("triangle_"+"_".join(map(str,q)))
    return out

def main():
    allk=keys(P)
    lower={k:[] for k in allk}
    bulk={k:[] for k in allk}
    for n in (2,3):
        for a in combinations(range(4),n):
            if len({C[i] for i in a})==1:continue
            p=(tot(P[i] for i in a),)+tuple(P[j] for j in range(4) if j not in a)
            t=keys(p)
            assert t<=allk,t-allk
            for k in t:lower[k].append(a)
    for n in (1,2):
        for a in combinations((1,2,3),n):
            p=tuple(P[j] for j in range(4) if j not in a)
            t=keys((neg(tot(p)),*p))
            assert t<=allk,t-allk
            for k in t:bulk[k].append(a)
    upper=json.loads((d/"bb-g4-ordinary-upper-finite-combined.json").read_text())
    f=S.sympify(upper["finite_with_explicit_hat"])
    assert all(not z.name.startswith("triangle_") or z.name in allk for z in f.free_symbols)
    rows={}
    for k in sorted(allk):
        x=f.coeff(S.Symbol(k))
        rows[k]={"lower":lower[k],"bulk":bulk[k],"upper":str(x)}
        if not lower[k] and not bulk[k]:assert x==0,k
    count={}
    for l,b in ((False,False),(True,False),(False,True),(True,True)):
        count[str(int(l))+str(int(b))]=sum(bool(x["lower"])==l and bool(x["bulk"])==b for x in rows.values())
    assert count=={"00":2,"10":8,"01":3,"11":8},count
    out={"support_counts_lower_bulk":count,"triangles":rows}
    (d/"bb-g4-triangle-support.json").write_text(json.dumps(out,indent=1)+"\n")
    print("Triangle candidates",count,flush=True)
    for k,x in rows.items():
        if not x["lower"] or not x["bulk"]:print(k,x,flush=True)

if __name__=="__main__":main()
