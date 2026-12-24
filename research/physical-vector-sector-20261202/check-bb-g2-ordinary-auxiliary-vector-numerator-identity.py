#!/usr/bin/env python3
"""Prove a symbolic identity for the two barred ordinary source partners."""
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader("symbolic_aux",str(H/"replay-bb-g2-ordinary-auxiliary-antifield-source.py")).load_module()
V=SourceFileLoader("symbolic_vector",str(H/"check-bb-g2-ordinary-vector-antifield-curvature-sewing.py")).load_module()
B,C,L,M=A.B,A.C,A.L,A.M
e=S.symbols("p0:4 q0:4")
x=S.symbols("ell0:4")
variables=x+e
xi=M.CV.XI4
gamma=M.CV.GAMMA
plus=S.Matrix([S.expand(-sum(e[4+a]*((gamma[a]*gamma[b]-gamma[b]*gamma[a])*xi)[0]
                                 for a in range(4))/2) for b in range(4)])
assert S.expand(sum(e[4+i]*plus[i] for i in range(4)))==0

class Symbolic(B.Ring):
    def __init__(self,ext,local=False):
        super().__init__(M.Model,B.Engine(2,1) if local else C.W.N.Numerator(2,4))
        self.local=local
        self.ext=ext
        self.values=defaultdict(lambda:defaultdict(lambda:0))
        self.count=0
    def evaluate(self,terms,legs,lines,assign,ext,res):
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        key=c[1]
        w=C.weights(key,2)[0]
        if not w:return
        route=np.zeros((len(terms),2),dtype=int)
        for (v,_),j in assign.items():
            if v:route[v:,ext[j][1]]+=1
        rt=tuple(sorted(tuple(map(int,r)) for r in route))
        bits=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,bits)
        if self.local:
            for p,byhat in bits.get(key,{}).items():
                for n in (0,1):
                    if n in byhat:self.values[rt][n,p]+=w*byhat[n]
        else:
            for (m,k,p),byhat in bits.get(key,{}).items():
                assert len(rt)==m
                if 0 in byhat:self.values[rt][k,p]+=w*byhat[0]
        self.count+=1

def get(kind,local=False):
    if kind=="auxiliary":
        all_args=((A.source,seq,A.ext) for seq in ((A.gg,A.rigid),(A.rigid,A.gg)))
    else:
        all_args=((src,seq,ext) for fam,src,seq,ext in C.W.census() if fam=="vector-antifield")
    out=defaultdict(lambda:[S.Integer(0)]*4)
    cnt=0
    for src,seq,ext in all_args:
        b=Symbolic(ext,local)
        b.run(src if local else A.T.select(src),seq if local else tuple(map(A.T.select,seq)),ext,order=2)
        cnt+=b.count
        for rt,t in b.values.items():
            for (k,p),v in t.items():
                if not np.any(v):continue
                base=S.prod(z**n for z,n in zip(e if local else variables,p if local else k+p))
                for i in range(4):
                    z=L.num(v[i]) if kind=="auxiliary" else sum(L.num(v[i,j])*plus[j] for j in range(4))
                    out[(rt,k) if local else rt][i]+=base*z
    return {r:list(map(S.expand,n)) for r,n in out.items() if any(map(S.expand,n))},cnt

a,wa=get("auxiliary")
v,wv=get("vector")
assert len(a)==len(v)==2 and all(len(r)==3 for r in a)
# The shift in the missing inverse propagator is purely four-dimensional.
# The hat-squared completion could see only the leading barred angular
# trace of an auxiliary numerator; that trace is identically zero.
assert all(S.Poly(z,*x).total_degree()<=2 and S.expand(sum(S.diff(z,t,2) for t in x))==0
           for n in a.values() for z in n)
ah,wah=get("auxiliary",True)
vh,wvh=get("vector",True)
assert not ah and not vh,(ah,vh)
out=[]
for route,p in sorted(v.items()):
    c=Counter(route)
    r=next(k for k,n in c.items() if n==2)
    assert len(c)==3
    other=a[tuple(sorted(c))]
    d=sum((x[j]+r[0]*e[j]+r[1]*e[j+4])**2 for j in range(4))
    assert all(S.expand(2*p[i]-d*other[i])==0 for i in range(4)),route
    out.append({"route":route,"double_route":r,
                "vector_monomial_counts":[len(S.Poly(z,*variables).terms()) if z else 0 for z in p],
                "auxiliary_monomial_counts":[len(S.Poly(z,*variables).terms()) if z else 0 for z in other]})
r={"barred_numerator_identity":True,"normalization":"linear curvature vector momentum -q, before Ward sign",
   "unrestricted_cartesian_momenta":True,"auxiliary_barred_trace_zero":True,
   "independent_local_pole_and_explicit_evanescent_coefficients_vanish":True,
   "local_auxiliary_attachments":wah,"local_vector_antifield_attachments":wvh,"auxiliary_attachments":wa,"vector_antifield_attachments":wv,"routes":out}
(H/"out/bb-g2-ordinary-auxiliary-vector-numerator-identity.json").write_text(json.dumps(r,indent=1)+"\n")
print(json.dumps(r,indent=1))
