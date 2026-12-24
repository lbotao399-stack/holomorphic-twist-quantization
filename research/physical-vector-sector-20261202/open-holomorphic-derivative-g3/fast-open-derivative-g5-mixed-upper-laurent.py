#!/usr/bin/env python3
"""Sparse Gaussian-rational accumulation in the existing BMHV scalar basis."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("mixed_route",str(H/"reduce-open-derivative-g5-ordinary-mixed-upper.py")).load_module()
F=R.F
I=S.QQ_I
ZERO=S.S.Zero
ONE=S.S.One

def split(e):
    out=defaultdict(lambda:I.zero)
    for t in S.Add.make_args(S.expand(e)):
        if not t:
            continue
        cn,fs=t.as_independent(*t.free_symbols,*t.atoms(S.log),as_Add=False)
        out[fs]+=I.from_sympy(cn)
    return {k:v for k,v in out.items() if v}

def expr(f):
    return S.Add(*(I.to_sympy(c)*k for k,c in f.items() if c))

@lru_cache(maxsize=16000)
def scalar(routes,powers):
    p,f=F.scalar(routes,powers)
    return I.from_sympy(p),split(f)

@lru_cache(maxsize=22000)
def finish(routes,powers):
    live=tuple(i for i,p in enumerate(powers) if p>0)
    if len(live)<2:
        return I.zero,{}
    if len(live)==len(routes):
        return scalar(routes,powers)
    missing=tuple(i for i,p in enumerate(powers) if p<0)
    kept=tuple(routes[i] for i in live)
    kept_powers=tuple(powers[i] for i in live)
    if not missing:
        return scalar(kept,kept_powers)
    ds,P0,mu,T,_=F.setup(kept)
    r=S.Matrix.hstack(*(S.Matrix(routes[j])-P0 for j in missing))
    lin=[ds[0]+col.dot(col)+2*mu.dot(col) for col in (r[:,k] for k in range(r.cols))]
    dot=4*r.T*T*r
    pol=F.angular(kept,[(tuple(-powers[j] for j in missing),ONE)],lin,dot)
    return sum_poly(kept,kept_powers,pol)

def sum_poly(routes,powers,polys):
    p0=I.zero
    f0=defaultdict(lambda:I.zero)
    for e,poly in enumerate(polys):
        for m,c in poly.rep.terms():
            new=tuple(p-j for p,j in zip(powers,m))
            p,f=finish(routes,new)
            if e==0:
                p0+=c*p
                for k,v in f.items():f0[k]+=c*v
            else:
                f0[ONE]+=c*p
    return p0,{k:v for k,v in f0.items() if v}

def public_reduce(routes,powers,polys):
    p,f=sum_poly(routes,powers,polys)
    return I.to_sympy(p),expr(f)

def install():
    F.reduce_polys=public_reduce

if __name__=="__main__":
    install()
    R.main()
