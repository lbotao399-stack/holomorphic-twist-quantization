#!/usr/bin/env python3
"""Audit the bubble input to the active finite Ward comparison independently."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import math
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
C=SourceFileLoader("assembly",str(d/"check-open-derivative-barred-ward-assembly.py")).load_module()
W=SourceFileLoader("walk",str(d/"replay-open-derivative-barred-partners.py")).load_module()
P,I=C.P,C.I
T=I.T.X

def lower(sample,sub):
    q,p1,p2=[C.A.LEGS[j]["p"] for j in range(3)]
    l=C.A.LEGS[0]["L"]
    v=C.A.LEGS[2]["V"]
    a=q[0]+p1[0];b=p2[0]
    e=(p1[1]*l[2]-p1[0]*l[3])*(p2[1]*v[0]-p2[0]*v[1])
    pol1=((-9*a+14*b)*e/4).xreplace(sub)
    pol2=((-18*a+12*b)*e/4).xreplace(sub)
    cn=((-162*a+157*b)*e/12).xreplace(sub)
    q,u,w=sample
    origin=q+u
    return tuple(map(S.nsimplify,(pol1,pol2,cn))), (int(w@w),int(origin@origin))

def polynomial(sample):
    result={}
    for part,ext,src,seq,mode in W.work():
        if len(seq)!=1 or sum(v.order for v in seq)>(2 if part in ("rigid","gauge") else 3):
            continue
        ring=W.G.Ring(ext,sample,mode)
        ring.run(src,seq,ext,order=3)
        sign=-1 if part in ("rigid","gauge") else 1
        for rt,graphs in ring.data.items():
            for (name,placement),pol in graphs.items():
                terms=[[list(k),str(W.G.L.num(v))] for k,v in sorted(pol.items()) if abs(v)>1e-12]
                if not terms:
                    continue
                routes=np.array(rt)@sample
                q=routes[1]-routes[0]
                assert q@q>0
                args=(rt,name,placement,terms)
                a,b=T.bubble(args,sample.tolist())
                key=int(q@q)
                p,z,n=result.get(key,(S.Integer(0),S.Integer(0),0))
                result[key]=(p+sign*a,z+sign*b,n+1)
    return result

def run():
    for s in (-1,0,1,2):
        k=np.array(((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
        sub,_=P.substitutions(k.tolist())
        (l1,l2,l0),scales=lower(k,sub)
        (c,e,f,_),rs=C.bubbles(k.tolist(),sub)
        from_raw=polynomial(k)
        const=l0+sum(z for p,z,n in from_raw.values())
        exact={j:v[0] for j,v in from_raw.items()}
        for key,val in zip(scales,(l1,l2)):
            exact[key]=exact.get(key,0)+val
        target={}
        for key,val in zip(rs,(c,e)):
            target[key]=target.get(key,0)+val
        assert all(S.expand(exact.get(j,0)-target.get(j,0))==0 for j in exact.keys()|target.keys()),(s,exact,target)
        print(s,"unexpanded actual bubbles",from_raw)
        print(s,"combined constant",const,"earlier formula",f)
        assert S.expand(const-f)==0,(s,const,f)

if __name__=="__main__":
    run()
