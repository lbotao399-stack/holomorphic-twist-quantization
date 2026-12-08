#!/usr/bin/env python3
"""Independent denominator-first simplex replay of all upper explicit hat terms."""
import json
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import factorial,prod,comb
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("upper_hats",str(H/"replay-open-derivative-g3-upper-hats.py")).load_module()
B,C,L,M=R.B,R.C,R.L,R.T.M

@lru_cache(None)
def simplex(routes,k,hatrank):
    n=len(routes)
    x=S.symbols(f"x:{n}")
    shift=[sum(a*r[j] for a,r in zip(x,routes)) for j in range(4)]
    delta=sum(a*sum(j*j for j in r) for a,r in zip(x,routes))-sum(a*a for a in shift)
    polynomial=S.S.Zero
    for k0 in product(*(range(0,j+1,2) for j in k)):
        assert hatrank%2==0
        j=(sum(k0)+hatrank)//2
        t=2+j-n
        if t<0:continue
        assert sum(k)-sum(k0)+2*t<=2,(routes,k,hatrank,k0)
        mult=prod(comb(a,b)*B.dfact(b-1) for a,b in zip(k,k0))
        angular=S.Rational(mult,prod(4+2*i for i in range(j)))
        radial=S.Rational(factorial(j+1),factorial(n-1)*factorial(t))
        polynomial+=angular*radial*(-delta)**t*prod((-a)**(b-c) for a,b,c in zip(shift,k,k0))
    if not polynomial:return S.S.Zero
    return sum(c*S.Rational(factorial(n-1)*prod(factorial(m) for m in ex),factorial(n-1+sum(ex)))
               for ex,c in S.Poly(polynomial,*x).terms())

def dyadic(n):
    a,b=map(S.Rational,(float(n.real),float(n.imag)))
    assert all(x.q<=1024 and not (int(x.q)&(int(x.q)-1)) for x in (a,b))
    return a+S.I*b

class Numerator(C.X.U.G.Numerator):
    def uv(self,tensor,hat_rank):
        return {(m,k,hat_rank):v for (m,k,ee),v in tensor.t.items() if ee==self.zero_e and np.any(v)}

class Ring(B.Ring):
    def __init__(self,mom,pol,sgn,colors):
        super().__init__(M.Model,Numerator(mom))
        self.mom,self.pol,self.sgn,self.colors=mom,pol,sgn,colors
        self.raw=defaultdict(complex)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None: return
        col=C.weight(ck[1],self.colors)
        if not col:return
        rt=np.zeros((len(terms),len(self.mom)),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,j]+=1
        rt=tuple(tuple(map(int,r)) for r in rt@self.mom)
        if len(set(rt))==1:return
        partial=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,partial)
        for (m,k,hr),tags in partial.get(ck[1],{}).items():
            assert m==len(rt)
            for h,v in tags.items():
                if h>1:continue
                for q in self.pol:v=np.tensordot(v,q,axes=(0,0))
                self.raw[rt,k,hr,h]+=v*col*self.sgn
    def integrate(self):
        ans=[S.S.Zero,S.S.Zero]
        for (rt,k,hr,h),n in self.raw.items():
            if n:
                ans[h]+=dyadic(n)*simplex(rt,k,hr)*(1 if not h else -2)
        return list(map(S.expand,ans))

def main():
    data={}
    for name in R.U.FAMILIES:
        pole,hat=S.S.Zero,S.S.Zero
        checks=0
        groups=[]
        for src,seq,ext,j,mm,pp,sgn,colors in R.configurations(name):
            r=Ring(mm,pp,sgn,colors)
            r.run(src,seq,ext,order=3)
            p,h=r.integrate()
            if p or h:
                groups.append(dict(source=src.name,vertices=[u.name for u in seq],exchange=bool(j),
                                   pole=str(p),hat=str(h)))
            pole+=p
            hat+=h
            checks+=1
        data[name]=dict(pole=str(pole),hat=str(hat),runs=checks,groups=groups)
        print(name,checks,pole,hat,flush=True)
    out=H/"out/open-relative-g3-upper-hats-simplex.json"
    out.write_text(json.dumps(data,indent=2)+"\n")
    exp=H/"out/open-relative-g3-upper-hats.json"
    if exp.exists():
        assert data==json.loads(exp.read_text())["rows"]
        print("All nonzero vertex runs reproduce both Taylor coefficients.")
if __name__=="__main__":main()
