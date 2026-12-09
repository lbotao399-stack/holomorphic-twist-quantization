#!/usr/bin/env python3
"""Exact two-root four-cuts, before and after the full-dimensional affine pinch."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from multiprocessing import Pool
from pathlib import Path
import argparse
import json
import sympy as S

Q = S.QQ
G = S.QQ_I
Z = Q.zero

def q(x):
    return Q.from_sympy(x)

def product(a, b, t2):
    return (a[0]*b[0]+a[1]*b[1]*t2, a[0]*b[1]+a[1]*b[0])

@lru_cache(None)
def key4(rows):
    pairs = {(u,v):sum((x-y)**2 for x,y in zip(u,v)) for u in rows for v in rows}
    return "box_"+"_".join(map(str,min(tuple(pairs[u,v] for u,v in combinations(p,2))
                                      for p in permutations(rows))))

@lru_cache(None)
def chart(kept):
    start = S.Matrix(kept[0])
    U = S.Matrix.hstack(*(S.Matrix(r)-start for r in kept[1:]))
    g = U.T*U
    centroid = -U*g.inv()*S.Matrix([u.dot(u) for u in (U[:,i] for i in range(3))])/2
    w, = U.T.nullspace()
    t2 = -centroid.dot(centroid)/w.dot(w)
    assert t2 < 0 and U.T*w == S.zeros(3,1)
    return start, centroid, w, q(t2)

def numerator(terms, base, w, t2, exponents):
    pows = []
    for j,(c,d) in enumerate(zip(base,w)):
        p = [(Q.one,Q.zero)]
        for _ in range(exponents[j]):
            p.append(product(p[-1],(q(c),q(d)),t2))
        pows.append(p)
    a,b = G.zero,G.zero
    for k,z in terms:
        x,y = product(pows[0][k[0]],pows[1][k[1]],t2)
        x,y = product((x,y),pows[2][k[2]],t2)
        x,y = product((x,y),pows[3][k[3]],t2)
        a+=z*x
        b+=z*y
    return a,b

def route_cuts(rows, terms):
    powers = [max(k[j] for k,z in terms) for j in range(4)]
    for kept in combinations(rows,4):
        start,u,w,t2 = chart(kept)
        if any(sum((x-y)**2 for x,y in zip(a,b)) == 0 for a,b in combinations(kept,2)):
            raise ValueError(("exceptional invariant",kept))
        den = (Q.one,Q.zero)
        for r in rows:
            if r in kept:
                continue
            d = S.Matrix(r)-start
            den = product(den,(q(d.dot(d)+2*u.dot(d)),q(2*w.dot(d))),t2)
        a,b = den
        norm = a*a-t2*b*b
        assert norm, (rows,kept)
        x,y = numerator(terms,u-start,w,t2,powers)
        # Average of the two quadratic roots: the constant part of N/D.
        ans = (x*a-y*b*t2)/norm
        yield kept,key4(kept),ans

def task(x):
    tag, rows, raw = x
    terms = [(tuple(k),G.from_sympy(S.sympify(z))) for k,z in raw]
    cut = [[kept,key,str(G.to_sympy(v))] for kept,key,v in route_cuts(rows,terms)]
    return tag,rows,cut

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("raw",type=Path)
    parser.add_argument("dest",type=Path)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--master-journal",type=Path,required=True)
    args=parser.parse_args()
    data=args.raw.read_bytes()
    sig=sha256(data).hexdigest()
    doc=json.loads(data)
    tasks=[("direct",tuple(map(tuple,r)),raw) for _,r,raw,_,_ in doc["rows"]]
    tasks += [("pinched",tuple(map(tuple,r)),raw) for r,raw,_ in doc["pinched_rows"]]
    check=args.dest.with_suffix(".journal.jsonl")
    seen={}
    if check.exists():
        for line in check.read_text().splitlines():
            h,tag,rt,rr=json.loads(line)
            assert h==sig
            seen[tag,tuple(map(tuple,rt))]=rr
    todo=[x for x in tasks if (x[0],x[1]) not in seen]
    if todo:
        with Pool(args.workers) as pool, check.open("a",buffering=1) as journal:
            for tag,rt,rr in pool.imap_unordered(task,todo,chunksize=1):
                journal.write(json.dumps([sig,tag,rt,rr],separators=(",",":"))+"\n")
                seen[tag,rt]=rr
                if len(seen)%20==0:
                    print("cut routes",len(seen),"of",len(tasks),flush=True)
    acc={k:defaultdict(lambda:G.zero) for k in ("direct","pinched")}
    for (tag,rows),cuts in seen.items():
        for kept,key,z in cuts:
            acc[tag][key]+=G.from_sympy(S.sympify(z))
    a,b=({k:v for k,v in m.items() if v} for m in acc.values())
    assert a==b, {z:(a.get(z),b.get(z)) for z in a.keys()|b.keys() if a.get(z)!=b.get(z)}
    count=0
    # The third implementation reduces the whole dimensionally regulated
    # tensor integral to scalar masters for the journaled pentagon routes.
    for line in args.master_journal.read_text().splitlines():
        h,rt,pole,finite,masters=json.loads(line)
        assert h==sig
        rt=tuple(map(tuple,rt))
        want={}
        for _,z,c in seen["pinched",rt]:
            want[z]=want.get(z,S.S.Zero)+S.sympify(c)
        f=S.sympify(finite)
        keys=set(want)|{str(z) for z in f.free_symbols if z.name.startswith("box_")}
        assert all(S.expand(f.coeff(S.Symbol(z))-want.get(z,0))==0 for z in keys)
        count+=len(keys)
    assert count
    payload={"raw_sha256":sig,
             "direct_cuts":sum(len(v) for (tag,_),v in seen.items() if tag=="direct"),
             "pinched_cuts":sum(len(v) for (tag,_),v in seen.items() if tag=="pinched"),
             "independent_full_master_box_checks":count,
             "box_coefficients":{k:str(G.to_sympy(v)) for k,v in sorted(a.items())}}
    args.dest.write_text(json.dumps(payload,indent=1)+"\n")
    print("box summary",{k:v for k,v in payload.items() if k!="box_coefficients"},len(a),flush=True)
if __name__=="__main__":
    main()
