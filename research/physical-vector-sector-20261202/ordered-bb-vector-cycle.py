#!/usr/bin/env python3
"""Color-stripped primitive vector cycle with two linear curvature source slots."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
from math import prod
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
C=SourceFileLoader("color",str(d/"audit-bb-higher-ordinary-color.py")).load_module()
K=SourceFileLoader("four_cut",str(d/"check-bb-g3-ordinary-box-cut.py")).load_module()
F=SourceFileLoader("five_point",str(d/"bmhv-five-route-master-probe.py")).load_module()
A,L,M=C.A,C.L,C.M
Z=(0,0,0,0)
E=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))

def join(x,y):
    return tuple(i+j for i,j in zip(x,y))

def matprod(A,B):
    R={}
    for u,a in A.items():
        for v,b in B.items():
            dest=join(u,v)
            x=a@b
            if np.any(x): R[dest]=R.get(dest,0)+x
    return R

def vertex(P,m,V):
    """-i g δ_ac p_a[b] on the three ordered vector slots, summed with color signs."""
    outs=P+m
    constant=(P,-outs,m)
    slope=(1,-1,0)
    data={k:np.zeros((4,4),complex) for k in (Z,*E)}
    for i,j,k in product(range(4),repeat=3):
        if V[k]==0:continue
        mu=(i,j,k)
        for a,b,c in permutations(range(3)):
            if mu[a]!=mu[c]:continue
            phase=-1j*((b-a)*(c-a)*(c-b)//2)
            data[Z][i,j]+=phase*constant[a][mu[b]]*V[k]
            data[E[mu[b]]][i,j]+=phase*slope[a]*V[k]
    return {k:p for k,p in data.items() if np.any(p)}

def color(words):
    n=len(words)
    return sum(prod(C.structure(vals[j],vals[(j+1)%n],words[j]) for j in range(n))
               for vals in product((1,2,3),repeat=n))

def internal(mom,pol,col):
    n=len(col)
    source=M.f_part()[0].tensor
    arrays=[]
    for perm in permutations(range(n)):
        group=color(tuple(col[j] for j in perm))
        if group==0:continue
        P=np.zeros(4,dtype=int)
        left={E[j]:-source[:,j] for j in range(4)}
        ps=[Z]
        for j in perm:
            left=matprod(left,vertex(P,mom[j],pol[j]))
            P=P+mom[j]
            ps.append(tuple(map(int,P)))
        right={E[j]:source[:,j] for j in range(4)}
        right[Z]=source@P
        result=matprod(left,right)
        poly=tuple((k,str(L.num(group*v))) for k,v in sorted(result.items()) if v!=0)
        if poly: arrays.append((perm,tuple(ps),poly))
    return arrays

def match_box():
    m=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0)))
    v=(M.QV_bar_spinor()[:,2],np.array((1,0,0,1)),np.array((0,1,1,-1)))
    sums=defaultdict(lambda:S.Integer(0))
    for _,rt,raw in internal(m,v,(1,2,3)):
        which,_,_=K.W.N.canonical(tuple(sorted(set(rt))))
        sums[which]+=K.cut(rt,raw)
    rec=json.loads((d/"out/bb-g3-ordinary-box-cut-s0-spin0.json").read_text())
    assert len(sums)==len(rec)
    for r,t,_ in rec:
        assert S.expand(sums[tuple(map(tuple,r))]-S.sympify(t["vector"]))==0,(r,sums,t)
    print("Three g^3 scalar boxes agree with the independent full Wick engine.",flush=True)

def main():
    match_box()
    m=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)))
    v=(M.QV_bar_spinor()[:,2],np.array((1,0,0,1)),np.array((0,1,1,-1)),np.array((0,0,1,1)))
    for i,g in enumerate(C.PROBES[4]):
        data=[]
        for perm,rt,nums in internal(m,v,g):
            p,f=F.reduce(rt,nums)
            data.append([perm,rt,str(p),str(f)])
        assert data
        out=d/"out"/("bb-g4-ordered-vector-cycle-"+str(i)+".json")
        out.write_text(json.dumps(data,indent=1)+"\n")
        print("probe",g,"ordered pentagons",len(data),"pole",S.expand(sum(S.sympify(x[2]) for x in data)),flush=True)
if __name__=="__main__":
    main()
