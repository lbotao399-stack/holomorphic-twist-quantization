#!/usr/bin/env python3
"""Direct ordinary bulk cubic form factors on the active SU(3) Ward ray."""
from importlib.machinery import SourceFileLoader
from collections import defaultdict
import itertools
from pathlib import Path
import math
import numpy as np
import sympy as S
import run_ff as F

d=Path(__file__).resolve().parent
I=SourceFileLoader("sectors",str(d/"integrate-open-derivative-barred-sectors.py")).load_module()
G,L,B=I.T.G,I.T.G.L,I.T.G.B

def color(c):
    return G.SU.R.contract((c[0],c[1]+(("D","E"),)),(3,2,1,1,1),3)

class BulkRing(B.Ring):
    def __init__(self,mom,pols):
        super().__init__(F.MD.Model,G.Numerator(mom))
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.pols=pols

    def evaluate(self,terms,legs,lines,assign,externals,results):
        c=self.colour(terms,lines,assign,externals)
        if c is None or not color(c[1]):
            return
        temp=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,externals,temp)
        m=len(terms)
        routes=np.zeros((m,3),dtype=int)
        for (j,_),k in assign.items():
            if j:
                routes[j:,k]+=1
        row=self.rows[tuple(map(tuple,routes))]
        for ck,group in temp.items():
            assert ck==c[1]
            for (count,k),value in group.items():
                assert count==m
                if 0 not in value:
                    continue
                a=value[0]
                for p in self.pols:
                    a=np.tensordot(a,p,axes=(0,0))
                row[k]+=a*float(color(ck))

def local_parts(src,seq,ext,pols):
    store=L.run_seq(src,seq,ext,sum(v.order for v in seq),0)
    check=defaultdict(complex)
    for graphs in store.values():
        for ck,ce in graphs.items():
            for ee,rr in ce.items():
                assert not any(ee)
                for n,payload in rr.items():
                    a=payload
                    for p in pols:
                        a=np.tensordot(a,p,axes=(0,0))
                    check[n]+=a*float(color(ck))
    return L.num(check[0]),L.num(-2*check[1])

def configs(which):
    if which=="Euler":
        yield "fermion-exchange", [(F.gg,[F.gg,F.gg])], S.Rational(1,3)
        ordered=set(itertools.permutations((F.gg,F.gg,F.g3)))
        yield "vector-exchange", [(a,[b,c]) for a,b,c in sorted(ordered,key=lambda v:tuple(x.name for x in v))], S.Rational(1,3)
    else:
        mix=F.MD.mixing(); vdd=L.v_dd_vertex()
        for others in ((F.gg,F.gg),(F.gg,F.g3),(F.gg,F.gh)):
            ordered=set(itertools.permutations((mix,*others)))
            yield "+".join(x.name for x in others),[(vdd,list(seq)) for seq in sorted(ordered,key=lambda v:tuple(x.name for x in v))],S.Integer(1)

def main():
    for s in (-1,0,1,2):
        q=np.array((1,s,2,2*s))
        p=np.array((0,1,0,2))
        mom=np.array((-q-p,q,p))
        for which in ("Euler","rigid"):
            ext=[(x,j,"ABC"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
            first=(np.array((0,1,0,0)) if which=="Euler" else F.MD.f_part()[0].tensor@(-mom[0]))
            pols=[first,np.array((0,0,1,0)),p]
            for fam,variants,weight in configs(which):
                p0=S.Integer(0)
                expect=S.Integer(0)
                hat=S.Integer(0)
                val=[0j,0j,0j]
                nonzero=0
                for src,seq in variants:
                    ring=BulkRing(mom,pols)
                    order=sum(v.order for v in seq)
                    ring.run(src,seq,ext,order=order)
                    lhs,h=local_parts(src,seq,ext,pols)
                    expect+=weight*lhs
                    hat+=weight*h
                    for rt,poly in ring.rows.items():
                        terms=[(k,str(L.num(v))) for k,v in poly.items() if abs(v)>1e-12]
                        if not terms:
                            continue
                        routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
                        assert len(set(routes))>1
                        nonzero+=1
                        radial=I.moments(terms,len(routes))
                        p0+=weight*I.exact_pole(routes,radial)
                        for j,(n,scale) in enumerate(((38,1),(42,2),(300,1))):
                            z=I.integrate(routes,radial,n,scale)[1] if j<2 else I.duffy(routes,radial,n,scale)
                            val[j]+=float(weight)*sum(z.values())
                assert S.simplify(p0-expect)==0,(s,which,fam,p0,expect)
                assert abs(val[1]-val[0]-complex(p0)*math.log(2))<1e-7
                assert abs(val[2]-val[0])<1e-6
                print(s,which,fam,nonzero,p0,*val,"explicit_hat",S.simplify(hat),flush=True)

if __name__=="__main__":
    main()
