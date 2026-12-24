#!/usr/bin/env python3
"""Audit the massless denominator geometries of the outgoing species census."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import json

def dot(u,v):return sum(x*y for x,y in zip(u,v))
def minus(u,v):return tuple(x-y for x,y in zip(u,v))

def det(m):
    rows=[list(r) for r in m]
    sign=prev=1
    for k in range(len(rows)-1):
        r=next((j for j in range(k,len(rows)) if rows[j][k]),None)
        if r is None:return 0
        if r!=k:
            rows[k],rows[r]=rows[r],rows[k]
            sign=-sign
        p=rows[k][k]
        for j in range(k+1,len(rows)):
            for i in range(k+1,len(rows)):
                x=rows[j][i]*p-rows[j][k]*rows[k][i]
                assert x%prev==0
                rows[j][i]=x//prev
        prev=p
    return sign*rows[-1][-1]

def canon(r):
    u=sorted(r);v=sorted(tuple(-x for x in p) for p in r)
    return min(tuple(minus(x,p[0]) for x in p) for p in (u,v))

def packets(point,profiles):
    for profile in profiles:
        orig=len(profile)
        for w in permutations(point):
            p=[(0,0,0,0)]
            start=profile[0]
            for n in profile[1:]:
                p.append(tuple(p[-1][k]+sum(v[k] for v in w[start:start+n]) for k in range(4)))
                start+=n
            assert start==len(w)
            n=len(set(p))
            assert orig-n==profile[1:].count(0)
            assert orig-n in (0,1)
            yield canon(p)

def audit(packets):
    sets={canon(r) for p in packets for n in range(2,len(set(p))+1) for r in combinations(set(p),n)}
    c=Counter()
    dependent=[]
    for p in sorted(sets):
        n=len(p)
        g=det([[dot(u,v) for v in p[1:]] for u in p[1:]])
        assert g>=0
        y=det([[dot(minus(u,v),minus(u,v)) for v in p] for u in p])
        assert y,(n,p)
        if not g:
            assert n==5
            # Signed maximal minors of the matrix of 1 and three independent
            # directions are a null vector of all four directions plus 1.
            M=((1,)*n,*zip(*p))
            test=lambda i: tuple(tuple(x for j,x in enumerate(M[h]) if j!=i) for h in s)
            for s in combinations(range(5),4):
                cof=tuple((-1)**i*det(test(i)) for i in range(5))
                if any(cof):break
            assert all(cof) and all(dot(row,cof)==0 for row in M),(n,p,cof)
            d=sum(q*dot(x,x) for x,q in zip(p,cof))
            assert d,(p,cof)
            dependent.append([p,cof,d])
        c[n,"full" if g else "constant_affine_pinch"]+=1
    return [[n,label,c[n,label]] for n,label in sorted(c)],dependent

def main():
    ap=ArgumentParser()
    ap.add_argument("census",type=Path)
    ap.add_argument("dest",type=Path)
    a=ap.parse_args()
    data=json.loads(a.census.read_text())
    point=data["external_momenta"]
    second=[p[:] for p in point]
    second[2][-1]+=1
    out={}
    for label,pts in (("primary",point),("second",second)):
        transfer=tuple(sum(q[k] for q in pts) for k in range(4))
        tn=dot(transfer,transfer)
        aliases=[]
        for n in range(1,5):
            for ix in combinations(range(5),n):
                q=tuple(sum(pts[j][k] for j in ix) for k in range(4))
                if dot(q,q)==tn:aliases.append(ix)
        assert tn==(30 if label=="primary" else 39)
        assert aliases==([(1,3,4)] if label=="primary" else [])
        out[label]={"full_transfer_squared_norm":tn,"proper_subset_norm_aliases":aliases}
        for family,v in data["census"].items():
            profiles={tuple(k) for x in v["rows"] for k in x[3]}
            p=set(packets(pts,profiles))
            by_count=Counter((len(r),len(set(r))) for r in p)
            sub,dependent=audit(p)
            out[label][family]={"geometries":[[n,m,c] for (n,m),c in sorted(by_count.items())],
                                "unique_subgeometries":sub,"affine_pentagons":dependent}
            print(label,family,sorted(by_count.items()),sub,flush=True)
    a.dest.write_text(json.dumps(out,indent=1)+"\n")

if __name__=="__main__":main()
