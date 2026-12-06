#!/usr/bin/env python3
"""Directly investigate omitted incoming ordinary gluino-antifield channels."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import permutations, product
import math
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
W=SourceFileLoader("partners",str(d/"replay-open-derivative-barred-partners.py")).load_module()
C=SourceFileLoader("cut",str(d/"check-open-derivative-triangle-cut.py")).load_module()
F,G,I=W.F,W.G,C.I
B=G.B
M=F.MD
ext=F.ext

def jrigid(j):
    cv=M.CV
    assert j in (0,1)
    w=np.array([[-1j*complex(((cv.GAMMA[m]*cv.GAMMA[n]-cv.GAMMA[n]*cv.GAMMA[m])*cv.XI4/4)[j])*M.g
                 for n in range(4)] for m in range(4)])
    assert np.array_equal(w,-w.T)
    t=B.Term([B.Slot("D","a"),B.Slot("V","b"),B.Slot("V","c")],w,
              colour=[("a","b","c")],name="rigid_curvature_antifield")
    return B.Vertex("rigid_curvature",[t],1)

def jgauge(j):
    t=G.L.lambda_dd_vertex().terms[0]
    slots=[*t.slots[:2],B.Slot("D","z")]
    x=B.Term(slots,t.tensor[:,j],bilinears=t.bilinears,colour=t.colour,name="gauge_antifield")
    return B.Vertex("gauge_antifield",[x],1)

def work():
    sources=F.relative_sources(False)
    gs=tuple(map(G.A.barred,(G.A.R.R.g3,G.A.R.R.g4)))
    gg,gh=G.A.R.R.gg,G.A.R.R.gh
    mix=M.mixing()
    for ch in ("rigid_plus","gauge"):
        for j in ((0,) if ch=="rigid_plus" else (0,1)):
            tag=jrigid(j) if ch=="rigid_plus" else jgauge(j)
            if ch=="rigid_plus":
                seqs=G.L.sequences(gs,2,extra=tag)
            else:
                # The external antifield insertion has a ghost and an
                # adjoint gluino. The mix joins them. Both can also
                # hit ordinary gauge vertices en route to the vector source.
                ords=(gg,gh,*gs)
                seqs=[]
                for raw in G.L.sequences(ords,2):
                    group=(tag,mix,*raw)
                    seqs+=sorted(set(permutations(group)),key=lambda r:tuple(v.name for v in r))
            for name,src in sources.items():
                for seq in seqs:
                    if len(seq)+1 not in (2,3,4) or sum(v.order for v in seq)>3:
                        continue
                    yield ch,j,name,src,seq

class Lower(G.Ring):
    def evaluate(self,terms,legs,lines,assign,externals,results):
        from collections import defaultdict
        c=self.colour(terms,lines,assign,externals)
        if c is None:
            return
        f,ds=c[1]
        vals={"A":3,"B":8,"C":3,"D":8}
        extra=sorted({i for p in (*f,*ds) for i in p}-vals.keys())
        wt=0
        for v in product(range(1,9),repeat=len(extra)):
            z=vals|dict(zip(extra,v))
            if not all(z[a]==z[b] for a,b in ds):
                continue
            w=S.Integer(1)
            for a in ds:
                if z[a[0]]==8:w*=3
            for t in f:
                w*=G.SU.R.SU3.get(tuple(z[i] for i in t),0)
            wt+=w/3**(v.count(8)+1)
        if not wt:return
        temp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,externals,temp)
        routes=np.zeros((len(terms),3),dtype=int)
        for (j,_),k in assign.items():
            if j:routes[j:,k]+=1
        row=self.data.setdefault(tuple(map(tuple,routes)),defaultdict(complex))
        for k, group in temp.items():
            assert k==c[1]
            for (m,n),v in group.items():
                assert m==len(terms)
                if 0 in v:
                    row[n]+=np.tensordot(v[0],self.polar[1],axes=(0,0))*float(wt)*self.phase

def lower(s):
    q,p1,p2=map(np.array,((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
    mom=np.array((q+p1,p2,(0,0,0,0)))
    extlo=[("D",0,"C"),("V",1,"D")]
    total={}
    for part,j,name,src,seq in work():
        if sum(v.order for v in seq)>2:
            continue
        r=Lower(extlo,mom,"other-antifield")
        r.polar=(None,np.array((1,0,0,1)),None)
        r.phase=sum(p1[n]*(M.C4@M.GAM[n])[j,2] for n in range(4))
        r.run(src,seq,extlo,order=2)
        for rt,poly in r.data.items():
            terms=[(k,str(G.L.num(v))) for k,v in poly.items() if abs(v)>1e-12]
            if terms:
                routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
                assert len(set(routes))>1
                fam=I.moments(terms,len(routes))
                p=I.exact_pole(routes,fam)
                zz=sum(I.integrate(routes,fam,38,1)[1].values())
                n,po,f=total.get((part,j),(0,S.Integer(0),0j))
                total[part,j]=n+1,po+p,f+zz
    return total

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("previous_sewing",type=Path)
    args=p.parse_args()
    old=next(q for q in args.previous_sewing.read_text().splitlines() if q.startswith("residuals ("))
    old=[complex(v) for v in old.split(": ",1)[1].split()]
    fin=[]
    for s in (-1,0,1,2):
        mom=np.array(((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
        seen=[]
        poles=S.Integer(0)
        tc=S.Integer(0)
        nums=[0j,0j,0j]
        for mode,j,name,src,seq in work():
            ring=G.Ring(ext,mom,"other-antifield")
            ring.phase=1j*sum(mom[0,n]*(M.C4@M.GAM[n])[j,2] for n in range(4))
            ring.run(src,seq,ext,order=3)
            for rt,graphs in ring.data.items():
                for (label,placement),coeffs in graphs.items():
                    terms=[(k,str(G.L.num(v))) for k,v in sorted(coeffs.items()) if abs(v)>1e-12]
                    if not terms:
                        continue
                    assert (mode,j,name)==("rigid_plus",0,"connection")
                    seen.append(([v.name for v in seq],placement))
                    routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
                    assert len(set(routes))==3
                    fam=I.moments(terms,len(routes))
                    pole=I.exact_pole(routes,fam)
                    assert pole==0
                    poles+=pole
                    _,coef=C.triangle(routes,terms)
                    tc+=coef
                    nums[0]+=sum(I.integrate(routes,fam,38,1)[1].values())
                    nums[1]+=sum(I.integrate(routes,fam,42,2)[1].values())
                    nums[2]+=sum(I.duffy(routes,fam,300,1).values())
        assert len(seen)==2 and not lower(s)
        prev=S.expand(sum((C.source(d/"out/open-relative-active-shape",s,mom)|C.bulk(mom)).values()))
        assert S.expand(prev+tc)==0,(s,prev,tc)
        assert abs(nums[0]-nums[1])<1e-7 and abs(nums[0]-nums[2])<1e-7
        fin.append(nums)
        print(s,"labels",seen,"pole",poles,"old and new triangle coefficients",prev,tc,
              "additional finite",*nums,flush=True)
    def contrast(vals):
        a,b,c,d=vals
        return d-3*c+3*b-a
    add=list(map(contrast,zip(*fin)))
    residual=[x+y for x,y in zip(old,add)]
    print("Additional contrast",*add,flush=True)
    print("Corrected finite nonlocal contrast",*residual,flush=True)
    assert max(map(abs,residual))<2e-8

if __name__=="__main__":
    main()
