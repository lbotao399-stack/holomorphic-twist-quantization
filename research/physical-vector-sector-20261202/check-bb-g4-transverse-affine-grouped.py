#!/usr/bin/env python3
"""Compare a grouped affine reduction to routewise integration for the transverse pair."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb,prod
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import sympy as S
d=Path(__file__).resolve().parent
F=SourceFileLoader("five_masters",str(d/"bmhv-five-route-master-probe.py")).load_module()

@lru_cache(None)
def pinches(r):
    keep=tuple(dict.fromkeys(r))
    if len(keep)<5:return {r:S.Integer(1)}
    c=F.affine_pinches(keep)
    assert c,("not the affine probe",r)
    res=defaultdict(lambda:S.Integer(0))
    for q,w in zip(keep,c):
        i=r.index(q)
        for v,z in pinches(r[:i]+r[i+1:]).items():
            res[v]+=w*z
    return {r:w for r,w in res.items() if w}

@lru_cache(None)
def canonical(r):
    # Choose a common loop translation and orientation. If r'=sign*r-origin,
    # the original loop vector is sign*(ell'-origin).
    candidates=[]
    for sign in (1,-1):
        rr=tuple(sorted(tuple(sign*x for x in q) for q in r))
        origin=rr[0]
        rr=tuple(tuple(x-y for x,y in zip(q,origin)) for q in rr)
        candidates.append((rr,sign,origin))
    return min(candidates,key=lambda c:c[0])

@lru_cache(None)
def translate(k,sign,origin):
    return [(e,sign**sum(k)*prod(comb(n,j)*(-x)**(n-j) for n,j,x in zip(k,e,origin)))
            for e in product(*(range(t+1) if x else (t,) for t,x in zip(k,origin)))]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--slot",type=int,default=1)
    p.add_argument("--probe",type=int,default=0)
    p.add_argument("--canonical",action="store_true")
    a=p.parse_args()
    prefix=d/"out"/f"bb-g4-transverse-anti-{a.slot}-{a.probe}"
    raw=json.loads(prefix.with_suffix(".raw.json").read_text())
    combined=defaultdict(lambda:defaultdict(lambda:S.Integer(0)))
    for rt,row in raw:
        routes=tuple(map(tuple,rt))
        parsed=[(tuple(k),S.sympify(z)) for k,z in row]
        for rp,c in pinches(routes).items():
            if not a.canonical:
                for k,z in parsed:combined[rp][k]+=c*z
                continue
            rr,sg,orig=canonical(rp)
            for k,z in parsed:
                for exp,n in translate(k,sg,orig):
                    combined[rr][exp]+=c*z*n
    terms=[(rt,[(k,str(z)) for k,z in sorted(poly.items()) if z!=0])
           for rt,poly in sorted(combined.items())]
    print("Group counts",len(raw),len(terms),flush=True)
    pole,finite=0,0
    for rt,poly in terms:
        if not poly:continue
        p,f=F.reduce(rt,poly)
        pole+=p
        finite+=f
    pole,finite=map(S.expand,(pole,finite))
    assert pole==0
    assert finite.coeff(F.LOG)==0
    assert not any(x.name.startswith("pentagon_") for x in finite.free_symbols)
    out={"slot":a.slot,"probe":a.probe,"input_routes":len(raw),"grouped_routes":len(terms),
         "pole":str(pole),"finite":str(finite)}
    prefix.with_suffix(".normalized.json" if a.canonical else ".grouped.json").write_text(json.dumps(out,indent=1)+"\n")
    if prefix.with_suffix(".json").exists():
        routewise=json.loads(prefix.with_suffix(".json").read_text())
        assert S.expand(finite-S.sympify(routewise["finite"]))==0
        print("All master coefficients match routewise reduction.",flush=True)
    print("Box masters:",sum(k.name.startswith("box_") for k in finite.free_symbols),
          "triangle masters:",sum(k.name.startswith("triangle_") for k in finite.free_symbols),flush=True)
if __name__=="__main__":main()
