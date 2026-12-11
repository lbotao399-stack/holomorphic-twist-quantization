#!/usr/bin/env python3
"""Validate reversal of each gauge-ring word on its original affine loop variable."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import comb, prod
from pathlib import Path
import json
import sympy as S

Q=S.QQ_I

def canon(r):return tuple(sorted(r,key=lambda x:(any(x),x)))

@lru_cache(None)
def decode(x):return Q.from_sympy(S.sympify(x))

@lru_cache(None)
def pows(ex,P):
    return tuple((a,(-1)**sum(ex)*prod(comb(k,j)*m**(k-j) for k,j,m in zip(ex,a,P)))
                 for a in product(*(range(k+1) if m else (k,) for m,k in zip(P,ex))))

def rebase(poly,P):
    pol=defaultdict(lambda:Q.zero)
    for e,x in poly:
        z=decode(x)
        for a,c in pows(tuple(e),P):
            pol[a]+=z*c
    return {e:x for e,x in pol.items() if x}

def coefficients(row):
    return {tuple(e):decode(x) for e,x in row if decode(x)}

def main():
    p=ArgumentParser()
    for n in ('journal','census','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=a.journal.read_bytes()
    pr=json.loads(a.census.read_text())['external_momenta']
    masks={tuple(sum(pr[j][k] for j in range(5) if m>>j&1) for k in range(4)):m for m in range(32)}
    assert len(masks)==32
    d={(tuple(r[0]),r[1],r[2]):r[6] for _,r in map(json.loads,raw.splitlines())}
    receipt=[]
    for k,v in sorted(d.items()):
        w,*q=k
        rev=(tuple(reversed(w)),*q)
        if rev not in d or k>rev:continue
        lookup={tuple(map(tuple,r)):entry for r,*entry in d[rev]}
        assert len(lookup)==len(v)
        checked=0; monomials=0
        for rawroute,p,pole,hat,soft in v:
            r=tuple(map(tuple,rawroute))
            P=max(r,key=lambda p:masks[p].bit_count())
            assert all((masks[P]&masks[x])==masks[x] for x in r)
            k2=canon(tuple(tuple(a-b for a,b in zip(P,x)) for x in r))
            old,pa,ha,sh=lookup[k2]
            assert decode(pa)==decode(pole) and decode(ha)==decode(hat),(k,r,pa,pole,ha,hat)
            assert rebase(p,P)==coefficients(old),(k,r)
            assert rebase(soft,P)==coefficients(sh),(k,r)
            checked+=1;monomials+=len(p)+len(soft)
        receipt.append([list(w),*q,checked,monomials])
    a.out.write_text(json.dumps({"source_sha256":sha256(raw).hexdigest(),
                    "word_pairs":len(receipt),"checked_route_pairs":sum(x[3] for x in receipt),
                    "checked_polynomial_monomials":sum(x[4] for x in receipt),"pairs":receipt},indent=1)+'\n')
    print(len(receipt),sum(x[3] for x in receipt),sum(x[4] for x in receipt),flush=True)
if __name__=="__main__":main()
