#!/usr/bin/env python3
"""Reduce the extra contracted bb g^2 antifield source kernels at generic off-shell points."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import prod
import json
import sympy as S
d=Path(__file__).resolve().parent
R=SourceFileLoader("bb_audit_masters",str(d/"reduce-open-derivative-scalar-masters.py")).load_module()
p=d/"out/bb-additional-af-barred-g2.json"
samples=[(((1,1,0,0),(-1,0,1,0)),(1,0,0,1)),(((1,0,2,0),(0,1,0,2)),(1,0,0,1)),
         (((1,2,0,1),(-1,1,2,0)),(1,-2,1,1)),
         (((0,2,-1,1),(1,0,-2,4)),(2,0,-2,3))]
for moms,polar in samples:
    for f,rows in json.loads(p.read_text()).items():
        a,b=0,0
        direct=0j
        triangles=[]
        for rt,nterms in rows:
            shift=rt[0]
            routes=tuple(tuple(sum((r[j]-shift[j])*moms[j][mu] for j in range(2))
                               for mu in range(4)) for r in rt)
            terms=defaultdict(lambda:S.Integer(0))
            for k,e,vals in nterms:
                c=sum(S.sympify(n)*prod(polar[i] for i in ix) for ix,n in vals)
                terms[tuple(k)]+=c*prod(v**w for v,w in zip(sum(moms,()),e))
            # New loop momentum is old loop momentum plus the first routing shift.
            shift_mom=tuple(sum(shift[j]*moms[j][mu] for j in range(2)) for mu in range(4))
            from itertools import product
            moved=defaultdict(lambda:S.Integer(0))
            for exp,c in terms.items():
                for u in product(*(range(k+1) for k in exp)):
                    moved[u]+=c*prod(S.binomial(k,j)*(-x)**(k-j) for x,k,j in zip(shift_mom,exp,u))
            kept=[(k,str(S.expand(v))) for k,v in moved.items() if v]
            ap,bp=R.reduce_row(routes,kept)
            if kept:
                assert len(set(routes))==3
                table=R.I.moments(kept,len(routes))
                assert R.I.exact_pole(routes,table)==ap
                direct+=sum(R.I.duffy(routes,table,120,1).values())
                tri=R.I.moments([((0,0,0,0),"1")],3)
                t=sum(R.I.duffy(routes,tri,120,1).values())
                triangles.append(complex(bp.coeff(R.TRI))*t)
            a+=ap
            b+=bp
        a,b=map(S.expand,(a,b))
        assert a==0
        if moms==((1,1,0,0),(-1,0,1,0)) and f in ("rigid-plus","rigid-plus-bulk-minus"):
            expected=(4*S.I*R.TRI/3+S.Rational(1,6)-S.I/3 if f=="rigid-plus"
                      else -4*(1+S.I)*R.TRI/3)
            assert S.expand(b-expected)==0,(f,b,expected)
        evaluation=complex(b.subs({R.LOG:0,R.L2:S.log(2),R.TRI:0}))+sum(triangles)
        assert abs(evaluation-direct)<3e-6,(moms,f,evaluation,direct)
        print(moms,polar,f,"pole",a,"finite",b,"Duffy at mu2=1",direct,flush=True)
