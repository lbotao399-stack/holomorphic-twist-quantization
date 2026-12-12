#!/usr/bin/env python3
"""Identify the scalar-triangle content of the ordinary BMHV Ward contrast."""
from collections import Counter, defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from pathlib import Path
import itertools
import math
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
A=SourceFileLoader("active",str(d/"check-open-derivative-active-shape.py")).load_module()
V=SourceFileLoader("bulk",str(d/"check-bmhv-ordinary-cubic-bulk-projection.py")).load_module()
I=V.I
x=S.symbols("D0:3")

def polynomial(routes,terms):
    counts=Counter(routes)
    unique=list(counts)
    assert len(unique)==3 and unique[0]==(0,0,0,0)
    a,b=(S.Matrix(p) for p in unique[1:])
    basis=a.row_join(b)
    inv=(basis.T*basis).inv()
    projector=S.eye(4)-basis*inv*basis.T
    mu=basis*inv*S.Matrix([(x[1]-x[0]-a.dot(a))/2,(x[2]-x[0]-b.dot(b))/2])
    norm=x[0]-mu.dot(mu)
    @lru_cache(None)
    def wick(indices):
        if not indices:
            return S.Integer(1)
        v,*r=indices
        return sum(projector[v,w]*wick(tuple(r[:j]+r[j+1:])) for j,w in enumerate(r))
    poly=0
    for powers,z in terms:
        for n in itertools.product(*(range(y+1) for y in powers)):
            k=sum(n)
            if k%2:
                continue
            ids=tuple(j for j,u in enumerate(n) for _ in range(u))
            angular=wick(ids)/math.prod(range(2,2+k,2))
            if angular:
                poly+=S.sympify(z)*angular*norm**(k//2)*math.prod(
                    S.binomial(p,m)*v**(p-m) for p,m,v in zip(powers,n,mu))
    return S.Poly(poly,*x),tuple(counts.values()),unique

def triangle(routes,terms):
    if len(set(routes))<3:
        return None,None
    poly,alpha,unique=polynomial(routes,terms)
    c=poly.coeff_monomial(tuple(a-1 for a in alpha))
    sig=tuple(sorted(sum((p-q)**2 for p,q in zip(r,s)) for r,s in itertools.combinations(unique,2)))
    return sig,S.expand(c)

def source(root,s,k):
    acc=defaultdict(lambda:S.Integer(0))
    for part,tab in A.numerator_shards(root,s,k):
        sign=-1 if part in ("rigid","gauge") else 1
        for rt,_,_,terms in tab:
            routes=tuple(tuple(map(int,x)) for x in np.array(rt)@k)
            key,c=triangle(routes,terms)
            if key is not None:
                acc[part,key]+=sign*c
    return acc

def bulk(k):
    q,p1,p2=k
    mom=np.array((-q-p1,q,p1))
    acc=defaultdict(lambda:S.Integer(0))
    for which in ("Euler","rigid"):
        ext=[(x,j,"ABC"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
        first=np.array((0,1,0,0)) if which=="Euler" else V.F.MD.f_part()[0].tensor@(-mom[0])
        pols=[first,np.array((0,0,1,0)),p1]
        qh,ph,b,v=map(V.L.A4.__matmul__,(q,p1,p2,np.array((1,0,0,1))))
        Q=V.L.num((qh[0]+ph[0]-b[0])*(b[1]*v[0]-b[0]*v[1])/2)
        sewing=Q*S.I if which=="Euler" else -Q*S.I
        for fam,variants,weight in V.configs(which):
            for src,seq in variants:
                ring=V.BulkRing(mom,pols)
                ring.run(src,seq,ext,order=sum(v.order for v in seq))
                for rt,poly in ring.rows.items():
                    terms=[(k,str(V.L.num(v))) for k,v in poly.items() if abs(v)>1e-12]
                    if terms:
                        routes=tuple(tuple(map(int,x)) for x in np.array(rt)@mom)
                        key,c=triangle(routes,terms)
                        if key is not None:
                            acc[which+"-"+fam,key]+=sewing*weight*c
    return acc

def main():
    all_tri=[]
    for s in (-1,0,1,2):
        k=np.array(((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
        data=source(d/"out/open-relative-active-shape",s,k)|bulk(k)
        inv=tuple(sorted([5,5*(1+s*s),5*(1+(s+1)**2)]))
        assert all(key==inv or c==0 for (_,key),c in data.items()),data
        coeff=S.expand(sum(data.values()))
        print("node",s,"triangle family coefficients",{a:str(c) for (a,key),c in data.items() if c},flush=True)
        print("total triangle coefficient",coeff,flush=True)
        q,p1,_=k
        routes=((0,0,0,0),tuple(map(int,q)),tuple(map(int,q+p1)))
        Z=I.moments([([0,0,0,0],"1")],3)
        t=I.integrate(routes,Z,42,1)[1][-1]
        td=I.duffy(routes,Z,240,1)[-1]
        assert abs(t-td)<1e-7
        print("scalar triangle",t,"weighted",complex(coeff)*t,flush=True)
        all_tri.append(complex(coeff)*t)
    a,b,c,d0=all_tri
    print("scalar-triangle contrast",d0-3*c+3*b-a,flush=True)

if __name__=="__main__":
    main()
