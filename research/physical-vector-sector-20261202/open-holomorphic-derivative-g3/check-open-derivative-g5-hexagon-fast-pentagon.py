#!/usr/bin/env python3
"""Specialize the fully spanning barred pentagon numerator substitution."""
from functools import lru_cache
from itertools import product
from math import comb,prod
from importlib.machinery import SourceFileLoader
from pathlib import Path
from time import monotonic
import argparse
import json
import sympy as S
from sympy.polys.rings import ring
H=Path(__file__).resolve().parent
M=SourceFileLoader("masters",str(H/"replay-open-derivative-g5-ordinary-vector-hexagon-masters.py")).load_module()
F=M.F
OLD=F.angular
G=S.QQ_I

def fast_angular(routes,terms,linear,dot):
    # With five affinely independent barred shifts the entire barred
    # loop vector is fixed by the propagator differences. There are no
    # barred components of the transverse metric, even in d dimensions.
    if len(routes)!=5:
        return sparse_transverse(routes,terms,linear,dot)
    assert not any(dot)
    d,*_=F.setup(routes)
    R,*gens=ring(d,G)
    Lin=tuple(R.from_expr(x) for x in linear)
    def horner(depth,block):
        if depth==4:
            return R.ground_new(G.from_sympy(block[0][1]))
        groups={}
        for k,v in block:
            groups.setdefault(k[depth],[]).append((k,v))
        result=R.zero
        hi=max(groups)
        for j in range(hi,-1,-1):
            result=result*Lin[depth]
            if j in groups:
                result+=horner(depth+1,groups[j])
        return result
    ans=horner(0,list(terms))
    return [S.Poly.from_dict(ans,d,domain=G),S.Poly(0,*d,domain=G)]

def sparse_transverse(routes,terms,linear,dot):
    d,_,_,_,norm=F.setup(routes)
    dim=5-len(routes)
    R,*_=ring(d,G)
    pol=[R.from_expr(x) for x in linear]
    radial=R.from_expr(norm)
    terms=tuple(terms)
    power=[tuple(R.one if not j else v**j for j in range(1+max(k[i] for k,c in terms)))
           for i,v in enumerate(pol)]
    @lru_cache(None)
    def wick(indices):
        if not indices:return S.S.One
        i,*rest=indices
        return sum(dot[i,j]*wick(tuple(rest[:k]+rest[k+1:])) for k,j in enumerate(rest))
    levels={}
    for k,z in terms:
        for n in product(*(range(r+1) for r in k)):
            m=sum(n)
            if m%2:
                continue
            indices=tuple(i for i,r in enumerate(n) for _ in range(r))
            a=wick(indices)
            if not a:
                continue
            gauss=G.from_sympy(z*a*prod(comb(r,j) for r,j in zip(k,n))/prod(range(dim,dim+m,2)))
            p=prod((power[i][r-j] for i,(r,j) in enumerate(zip(k,n)) if r!=j),start=R.one)
            levels[m]=levels.get(m,R.zero)+p.mul_ground(gauss)
    res=[]
    for g in (lambda m:S.S.One,lambda m:2*sum(S.Rational(1,j) for j in range(dim,dim+m,2))):
        p=sum((((R.one if not m else radial**(m//2))*c).mul_ground(G.from_sympy(S.sympify(g(m)))) for m,c in levels.items()),R.zero)
        res.append(S.Poly.from_dict(p,d,domain=G))
    return res

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("raw",type=Path);ap.add_argument("journal",type=Path)
    ap.add_argument("--sample",type=int,default=5)
    a=ap.parse_args()
    certified=sorted([json.loads(l) for l in a.journal.read_text().splitlines()],key=lambda j:j[1])[:a.sample]
    pending={tuple(map(tuple,r)):(p,f) for _,r,p,f,_ in certified}
    F.angular=fast_angular
    for r,num,p in json.loads(a.raw.read_bytes())["pinched_rows"]:
        key=tuple(map(tuple,r))
        if key not in pending:
            continue
        t=monotonic()
        _,p1,f1,_=M.contract((key,[(tuple(k),S.sympify(c)) for k,c in num],p))
        p0,f0=pending[key]
        assert p0==p1 and S.expand(S.sympify(f0)-S.sympify(f1))==0,key
        print("identical Laurent expansion",key,"seconds",monotonic()-t,flush=True)
if __name__=="__main__":main()
