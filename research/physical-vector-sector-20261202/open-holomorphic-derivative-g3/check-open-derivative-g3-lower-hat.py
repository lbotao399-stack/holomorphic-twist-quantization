#!/usr/bin/env python3
"""Verify pointwise lower poles and compute explicit hatted traces in BMHV."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
import json
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
P=SourceFileLoader("lower",str(H/"replay-open-derivative-g3-nonlinear-lower.py")).load_module()
C,B,L,M=P.C,P.C.B,P.L,P.M

class Engine(B.Engine):
    def __init__(self,mom):
        super().__init__(len(mom),2)
        self.mom=mom
        self.e1=(1,)+(0,)*(4*len(mom)-1)
        self.e2=(2,)+(0,)*(4*len(mom)-1)

    def momvec(self,mom,axis):
        s,rt=mom
        t=super().momvec((s,[0]*self.NE),axis)
        p=np.asarray(rt)@self.mom
        if np.any(p):
            t.t[(0,self.zero_k,self.e1)]=p
        return t

    def inv_sq(self,mom):
        s,rt=mom
        p=np.asarray(rt)@self.mom
        u=np.eye(4,dtype=int)
        r={(1,self.zero_k,self.zero_e):np.array(1.)}
        if np.any(p):
            r[(2,self.zero_k,self.e2)]=np.array(-(p@p))
        for j,x in enumerate(p):
            if x:
                r[(2,tuple(u[j]),self.e1)]=np.array(-2*s*x)
        for j,x in enumerate(p):
            for k,y in enumerate(p):
                if x and y:
                    key=(3,tuple(u[j]+u[k]),self.e2)
                    r[key]=r.get(key,0)+np.array(4*x*y)
        return B.PT([],r)

class Hat(B.Ring):
    def __init__(self,mom,pol,sgn,colors):
        super().__init__(M.Model,Engine(mom))
        self.pol,self.sgn,self.colors=pol,sgn,colors
        self.results=[0j,0j]

    def evaluate(self,terms,legs,lines,assign,ext,results):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:
            return
        col=C.weight(ck[1],self.colors)
        if not col or all(v==0 for v,_ in assign): # all physical transfer on source, scaleless
            return
        out=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,out)
        for tags in out.get(ck[1],{}).values():
            for h,u in tags.items():
                if h not in (0,1):
                    continue
                for p in self.pol:
                    u=np.tensordot(u,p,axes=(0,0))
                self.results[h]+=u*col*self.sgn*(1 if h==0 else -2)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("barred",type=Path)
    p.add_argument("dest",type=Path)
    a=p.parse_args()
    expected=json.loads(a.barred.read_text())
    vals={}
    for name,n,mom,pol,sgn,colors in P.jobs():
        raw=[0j,0j]
        for tag,src,seq,ext in C.census(order=2,box_only=False,barred=False):
            if tag!=name:
                continue
            r=Hat(mom,pol,sgn,colors)
            r.run(src,seq,ext,order=2)
            raw=[a+b for a,b in zip(raw,r.results)]
        # All operations before the angular integration are dyadic at this probe.
        # Bind the small rational only for the Taylor angular division.
        p,h=[S.Rational(z.real).limit_denominator(10080)+S.I*S.Rational(z.imag).limit_denominator(10080) for z in raw]
        assert abs(complex(p)-raw[0])<1e-10 and abs(complex(h)-raw[1])<1e-10
        assert raw[1]==0, (name,n,raw[1])
        key=f"{name}-{n}"
        assert p==S.sympify(expected["rows"][key]["pole"]),(key,p,expected["rows"][key]["pole"])
        vals[key]=[str(p),str(h)]
        print(key,"pole",p,"explicit hat",h,flush=True)
    total=S.expand(sum(S.sympify(h) for _,h in vals.values()))
    a.dest.write_text(json.dumps(dict(rows=vals,hat_total=str(total)),indent=2)+"\n")
    print("lower explicit hatted finite total",total,flush=True)
if __name__=="__main__":
    main()
