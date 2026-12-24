#!/usr/bin/env python3
"""Reduce ordinary mixed incoming six-shift cycles without removing their doubled line."""
import argparse
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
import json
from multiprocessing import Pool
from pathlib import Path
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
C=load("check-open-derivative-g5-ordinary-mixed-upper")
A=load("check-open-derivative-g5-hexagon-fast-pentagon")
F=A.F
F.angular=A.fast_angular
Z=S.S.Zero

@lru_cache(None)
def affine(r):
    # Use the unique shifts for the affine identity. Repeated propagators
    # are kept in the full product until one power is explicitly pinched.
    u=tuple(dict.fromkeys(r))
    m=S.Matrix([[1]*len(u),*map(list,zip(*u))])
    w=m.nullspace()
    if not w:
        return ()
    squares=S.Matrix([sum(x*x for x in t) for t in u])
    for v in w:
        k=v.dot(squares)
        if k:
            result=tuple((r.index(t),c/k) for t,c in zip(u,v) if c)
            assert sum(a for _,a in result)==0
            assert all(sum(a*r[i][d] for i,a in result)==0 for d in range(4))
            assert sum(a*sum(x*x for x in r[i]) for i,a in result)==1
            return result
    raise ValueError(("homogeneous routes require separate reduction",r))

@lru_cache(None)
def pinches(r):
    a=affine(r)
    if not a:return ((r,S.S.One),)
    out=defaultdict(lambda:Z)
    for j,c in a:
        for u,w in pinches(r[:j]+r[j+1:]):
            out[u]+=c*w
    return tuple((u,c) for u,c in sorted(out.items()) if c)

def canonical_reflection(r,num):
    p=r[-1]
    q=tuple(tuple(x-y for x,y in zip(p,u)) for u in reversed(r))
    if q<r:
        q,n=C.reflection(r,num)
        return q,tuple(sorted(n.items()))
    return r,tuple(num)

def grouped(raw):
    data,local,_=C.G.assemble(raw)
    accum={}
    repeats=0
    for (channel,slot,route),terms in sorted(data.items()):
        r,num=canonical_reflection(route,tuple((e,S.sympify(z)) for e,z in terms))
        key=channel,slot,r
        pp,hh=local[channel,slot,route]
        if key in accum:
            old,oldp,oldh,n=accum[key]
            assert (old,oldp,oldh)==(num,pp,hh),(key,"grouped reflection mismatch")
            repeats+=1
        else:
            n=0
        accum[key]=(num,pp,hh,n+1)
    return accum,repeats

def work(k,out):
    ch,j,r=k
    num,p0,_,_=out
    po=fi=Z
    pieces=pinches(r)
    for q,c in pieces:
        p,f=F.reduce(q,num)
        po+=c*p
        fi+=c*f
    po,fi=map(S.expand,(po,fi))
    assert po==p0 and fi.coeff(F.LOG)==po,(k,po,p0,fi.coeff(F.LOG))
    return [ch,j,r,str(po),str(fi),{s.name:F.MASTER[s] for s in fi.free_symbols if s in F.MASTER},len(pieces)]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("raw",type=Path);ap.add_argument("dest",type=Path)
    ap.add_argument("--journal",required=True,type=Path);ap.add_argument("--workers",type=int,default=6)
    ap.add_argument("--limit",type=int);ap.add_argument("--geometry-only",action="store_true")
    a=ap.parse_args()
    sig=sha256(a.raw.read_bytes()).hexdigest()
    allroutes,nrev=grouped(a.raw)
    print("distinct reflection orbits",len(allroutes),"matched partners",nrev,flush=True)
    sizes=Counter()
    for (ch,j,r) in allroutes:
        for q,c in pinches(r):
            sizes[len(set(q)),len(q)]+=1
    print("finite reduction geometry",sorted(sizes.items()),flush=True)
    if a.geometry_only:return
    seen={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,row=json.loads(line)
            assert h==sig
            k=(row[0],row[1],tuple(map(tuple,row[2])))
            assert k in allroutes and k not in seen
            seen[k]=row
    remain=[(k,v) for k,v in allroutes.items() if k not in seen]
    print("remaining",len(remain),flush=True)
    if remain:
        with Pool(a.workers) as pool,a.journal.open("a",buffering=1) as fp:
            for row in pool.imap_unordered(_work,remain[:a.limit],chunksize=1):
                fp.write(json.dumps([sig,row],separators=(",",":"))+"\n")
                k=(row[0],row[1],tuple(map(tuple,row[2])))
                seen[k]=row
                print(len(seen),row[0],row[1],row[3],row[-1],flush=True)
    if len(seen)!=len(allroutes):return
    s=defaultdict(lambda:[0,Z,Z,Z,{}])
    for k,v in sorted(seen.items()):
        m=allroutes[k][-1]
        _,_,hh,_=allroutes[k]
        r=s[k[:2]]
        r[0]+=m
        r[1]+=m*S.sympify(v[3])
        r[2]+=m*S.sympify(v[4])
        r[3]+=m*hh
        r[4].update(v[5])
    meta={"raw_sha256":sig,"independent_integrals":len(allroutes),"matched_reflections":nrev,
          "finite_reduction_geometry":[[*k,v] for k,v in sorted(sizes.items())],
          "placements":[]}
    for (ch,j),(nr,p,f,h,reps) in sorted(s.items()):
        f=S.expand(f)
        meta["placements"].append({"channel":ch,"slot":j,"routes":nr,"pole":str(S.expand(p)),
            "barred_finite":str(f),"explicit_hat_finite":str(S.expand(h)),
            "scalar_masters":{k:v for k,v in sorted(reps.items()) if S.Symbol(k) in f.free_symbols}})
    a.dest.write_text(json.dumps(meta,separators=(",",":"))+"\n")

def _work(args):
    return work(*args)

if __name__=="__main__":main()
