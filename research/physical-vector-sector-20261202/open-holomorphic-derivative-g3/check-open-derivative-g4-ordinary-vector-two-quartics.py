#!/usr/bin/env python3
"""Independent action-Hessian check for both quartic Yang–Mills vertices."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations,product
from pathlib import Path
import json
import numpy as np

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
V=load("replay-open-derivative-g4-ordinary-vector-pentagons")
O=load("ordered-bb-vector-cycle")
import run_ff_derivative as D

def quartic(a,b,c,d,v,w):
    # Coefficient of four distinct test fields in -[V_mu,V_nu]^2/4.
    out=np.zeros((4,4),complex)
    for i,j in product(range(4),repeat=2):
        pol=np.array((np.eye(4)[i],np.eye(4)[j],v,w))
        cols=(a,b,c,d)
        for x,y,z,t in permutations(range(4)):
            f=sum(O.C.structure(k,cols[x],cols[y])*O.C.structure(k,cols[z],cols[t]) for k in (1,2,3))
            out[i,j]-=f*(pol[x]@pol[z])*(pol[y]@pol[t])/4
    return out

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    args=a.parse_args()
    mom,pol,colors=V.settings(4)
    A,B,*ex=colors
    f=O.M.f_part()[0].tensor
    deriv=np.array([1j*s[0,0] for s in D.MD.SIG])
    rows={}
    qq={}
    for i,j in combinations(range(4),2):
        qq[i,j]={ (a,b):quartic(a,b,ex[i],ex[j],pol[i],pol[j])
                  for a,b in product((1,2,3),repeat=2)}
    for first in combinations(range(4),2):
        last=tuple(i for i in range(4) if i not in first)
        mat=sum((qq[first][A,j]@qq[last][j,B]-qq[first][B,j]@qq[last][j,A])/2 for j in (1,2,3))
        P=mom.sum(axis=0)
        r=(O.Z,tuple(map(int,mom[list(first)].sum(axis=0))),tuple(map(int,P)))
        left={O.E[i]:-f[:,i] for i in range(4)}
        right={O.E[i]:f[:,i] for i in range(4)}
        right[O.Z]=f@P
        num=defaultdict(complex)
        for u,v in product(left,right):
            k=O.join(u,v)
            c=left[u]@mat@right[v]
            num[k]-=(deriv@P)*c
            for i in range(4):
                num[O.join(k,O.E[i])]-=2*deriv[i]*c
        row={(k,0,0):V.R.M.R.dyadic(z) for k,z in num.items() if z}
        if row:rows[r]=row
    got=[d[-1] for d in json.loads(args.raw.read_text()) if d[:5]==[4,"partial",0,"qq","raw"]]
    assert len(got)==1
    got={tuple(map(tuple,r)):{(tuple(e),h,k):V.S.sympify(z) for e,h,k,z in n} for r,n in got[0]}
    assert rows==got,(rows.keys(),got.keys())
    print("Independent Yang–Mills quartic Hessian numerators:",len(rows),"oriented triangle routes.")

if __name__=="__main__":main()
