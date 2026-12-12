#!/usr/bin/env python3
"""Check the physical relative-source Ward vertex before a vector loop is sewn."""
from argparse import ArgumentParser
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):
    return SourceFileLoader(n.replace("-","_"),str(H/(n+".py"))).load_module()

W=load("replay-open-derivative-g5-ordinary-outgoing-wick")
F=load("replay-open-derivative-antifield-incoming")
A=load("replay-open-derivative-g4-rigid-antifield-pentagons")
M=W.C.R.V.W.M
SIG=np.array([M.C4@g for g in M.GAM])
QV=M.QV_bar_spinor()

def color(a,b,c):
    return (b-a)*(c-a)*(c-b)//2

@lru_cache(None)
def color_factor(terms,assignment,inputs):
    fixed=dict(zip(("A","B"),inputs))
    for s,z in zip(terms.slots,assignment):
        if s.col in fixed and fixed[s.col]!=z:return 0
        fixed[s.col]=z
    dummy=tuple(sorted({a for c in terms.colour for a in (c[1:] if c[0]=="d" else c)}-fixed.keys()))
    ans=0
    for v in product((1,2,3),repeat=len(dummy)):
        d=fixed|dict(zip(dummy,v))
        q=1
        for c in terms.colour:
            q*=int(d[c[1]]==d[c[2]]) if c[0]=="d" else color(*(d[k] for k in c))
            if not q:break
        ans+=q
    return ans

def vertex(terms,fields,momentum,polar,col,inputs):
    value=0j
    for t in terms:
        if t.hat_mom or any(s.hat for s in t.slots):continue
        for j in permutations(range(len(fields))):
            if tuple(s.f for s in t.slots)!=tuple(fields[k] for k in j):continue
            cf=color_factor(t,tuple(col[k] for k in j),inputs)
            if not cf:continue
            z=t.tensor
            for s,k in zip(t.slots,j):
                if s.axis():z=np.tensordot(polar[k],z,axes=(0,0))
            for q in t.mom_slots:z=np.tensordot(momentum[j[q]],z,axes=(0,0))
            value+=cf*z
    return value

def sources(af,n):
    return [t for v in F.relative_sources(af).values() for t in v.terms if t.order==n and len(t.slots)==n+2]

def main():
    p=ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--length",type=int,default=7)
    a=p.parse_args()
    bs=sources(False,1)
    af1=sources(True,1)
    af0=sources(True,0)
    rt=[t for t in W.C.vertices_and_source("rigid")[1].terms if t.order==1 and len(t.slots)==3]
    m,pol,col=W.C.settings(5,False)
    triples=[(m[0],m[i],m[j]) for i,j in ((1,2),(1,3),(1,4),(2,3),(2,4),(3,4))]
    triples.append((m[0]+(1,2,-1,0),m[1]+(0,1,1,-1),m[2]+(1,0,0,1)))
    E=np.eye(4)
    results=[]
    def calc(mm,v,cs,ic):
        q=(QV@v[0],v[1],v[2])
        incoming_v=vertex(bs,"VVV",mm,q,cs,ic)
        incoming_e1=A.euler(mm,v[0])[1]*vertex(af1,"DVV",mm,v,cs,ic)
        incoming_e3=0j
        for j,k in ((1,2),(2,1)):
            spin=(np.einsum("m,mab->ab",v[j],SIG)@v[0])[1]
            for internal in (1,2,3):
                cf=color(internal,cs[j],cs[0])
                if cf:
                    incoming_e3+=cf*spin*vertex(af0,"DV",(mm[0]+mm[j],mm[k]),
                                                  (v[0],v[k]),(internal,cs[k]),ic)
        out=vertex(rt,"LVV",mm,v,cs,ic)
        return [W.J.dyadic(complex(z)) for z in (incoming_v,incoming_e1,incoming_e3,out)]
    for mm in triples[:a.length]:
        run=[]
        for v in [(pol[0],pol[1],pol[2]),(E[3],E[0],E[2]),(E[2],E[1],E[3]),(E[3],E[1],E[1])]:
            for c in product(range(1,4),repeat=3):
                xs=calc(mm,v,c,tuple(col[:2]))
                if any(xs):run.append(xs)
        results+=run
    data=S.Matrix(results)
    kernel=data.nullspace()
    constructed=tuple(data*S.Matrix((1,1,1,-1)))
    o={"count_nonzero_constraints":len(results),"kernel":[list(map(str,v)) for v in kernel],
       "classical_sign_residual_nonzero":sum(bool(z) for z in constructed),
       "example_nonzero_rows":[[str(x) for x in r] for r in results[:8]]}
    a.out.write_text(json.dumps(o,indent=2)+"\n")
    print(o,flush=True)
if __name__=="__main__":main()
