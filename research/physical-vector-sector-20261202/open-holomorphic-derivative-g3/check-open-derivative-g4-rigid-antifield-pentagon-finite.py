#!/usr/bin/env python3
"""Finite master expansion and exact maximal cuts for rigid-antifield pentagons."""
import argparse
import hashlib
from importlib.machinery import SourceFileLoader
import json
from multiprocessing import Pool
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
A=load("replay-open-derivative-g4-rigid-antifield-pentagons")
K=load("check-open-derivative-g4-ordinary-vector-pentagon-cuts")
C,R=A.C,A.R

def work(task):
    j,r,n=task
    return (j,*C.contract((r,n)))

def main():
    a=argparse.ArgumentParser()
    a.add_argument("dest",type=Path)
    a.add_argument("--journal",type=Path,required=True)
    a.add_argument("--workers",default=6,type=int)
    b=a.parse_args()
    data=[A.raw_spin(4,j)[0] for j in (0,1)]
    jobs=[(j,r,n) for j,d in enumerate(data) for r,n in d.items() if r<=C.reflected(r)]
    sig=hashlib.sha256(repr(jobs).encode()).hexdigest()
    cached={}
    if b.journal.exists():
        for line in b.journal.read_text().splitlines():
            s,j,r,p,f,masters=json.loads(line)
            assert s==sig
            key=j,tuple(map(tuple,r))
            assert key not in cached
            cached[key]=p,f,masters
    todo=[t for t in jobs if (t[0],t[1]) not in cached]
    if todo:
        with Pool(b.workers) as pool:
            for j,r,p,f,masters in pool.imap_unordered(work,todo):
                with b.journal.open("a") as fp:fp.write(json.dumps([sig,j,r,p,f,masters])+"\n")
                cached[j,r]=p,f,masters
                print("finished",j,r,p,flush=True)
    out={}
    for j,d in enumerate(data):
        p,f=S.S.Zero,S.S.Zero
        ms={}
        for r in d:
            pp,ff,ss=cached[j,min(r,C.reflected(r))]
            p+=S.sympify(pp);f+=S.sympify(ff);ms.update(ss)
        p,f=map(S.expand,(p,f))
        boxes,cut_rows=K.direct(d)
        assert boxes=={str(k):str(f.coeff(k)) for k in sorted(f.free_symbols,key=str) if k.name.startswith("box_")}
        assert p==S.sympify(R.ordinary_poles(d)["total"])
        assert f.coeff(R.F.LOG)==p
        out[str(j)]={"pole":str(p),"barred_finite":str(f),"box_coefficients":boxes,
            "scalar_masters":{z:r for z,r in sorted(ms.items()) if S.Symbol(z) in f.free_symbols},
            "cut_rows_checked":sum(len(r) for _,r in cut_rows)}
        print("spin",j,p,len(boxes),sum(z.name.startswith("triangle_") for z in f.free_symbols),flush=True)
    b.dest.write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":
    main()
