#!/usr/bin/env python3
"""Parameter-first UV residues for the first open-color derivative at g^3."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
import run_ff_derivative as R

L, B, MD = R.L, R.B, R.MD
EXT = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]

def simplex(n):
    # Exact for degree at most two under the normalized simplex measure.
    rows = [((Q(1,n),)*n,Q(n,n+1))]
    rows += [(tuple(int(j==i) for j in range(n)),Q(1,n*(n+1))) for i in range(n)]
    for i,j in product(range(n),repeat=2):
        assert sum(w*x[i]*x[j] for x,w in rows)==Q(1+(i==j),n*(n+1))
    return rows

class Shifted(B.Engine):
    def setup(self,routes,x):
        x=np.array(x,dtype=float)
        self.shift=x@routes
        variance=(routes.T*x)@routes-np.outer(self.shift,self.shift)
        self.delta=defaultdict(float)
        for i,j in product(range(self.NE),repeat=2):
            if variance[i,j]==0:
                continue
            for mu in range(4):
                e=list(self.zero_e)
                e[4*i+mu]+=1
                e[4*j+mu]+=1
                self.delta[tuple(e)]+=variance[i,j]

    def momvec(self,mom,axis):
        a,c=mom
        return super().momvec((a,[u-a*v for u,v in zip(c,self.shift)]),axis)

    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})

    def uv(self,A,r):
        out={}
        for (m,k,e),a in A.t.items():
            rank=sum(k)+r
            if rank%2 or any(j%2 for j in k):
                continue
            excess=2+rank//2-m
            if excess not in (0,1):
                continue
            scale=float(Q(R.prod(B.dfact(j-1) for j in k),
                          R.prod(4+2*j for j in range(rank//2))))
            if excess==0:
                out[e]=out.get(e,0)+scale*a
            elif sum(e)==0:
                for w,x in self.delta.items():
                    out[w]=out.get(w,0)-m*x*scale*a
        return out

class Ring(B.Ring):
    def __init__(self, model, engine):
        super().__init__(model,engine)
        self.store={}
        self.samples=0

    def evaluate(self,terms,legs,lines,assign,externals,results):
        n=len(terms)
        # Propagator j carries the sum of exterior momenta at cycle
        # vertices 1 through j, with vertex 0 the local insertion.
        routes=np.zeros((n,3))
        for (v,_),e in assign.items():
            if v:
                routes[v:,e]+=1
        label=(tuple(x.name for x in terms),
               tuple(sorted((EXT[e][0]+str(e),v) for (v,_),e in assign.items())))
        for x,w in QUADRATURE[n]:
            self.E.setup(routes,x)
            tmp=defaultdict(lambda:defaultdict(dict))
            super().evaluate(terms,legs,lines,assign,externals,tmp)
            self.samples+=1
            for ck,es in tmp.items():
                dest=self.store.setdefault(label,{}).setdefault(ck,{})
                for e,hs in es.items():
                    a=dest.setdefault(e,{})
                    for h,val in hs.items():
                        a[h]=a.get(h,0)+float(w)*val

QUADRATURE={n:simplex(n) for n in range(1,5)}

def normalize_polys(polys):
    assert all(d["pole"]=="0" for a in polys.values() for d in a.values())
    return polys

def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("kind",choices=["partial","connection"])
    ap.add_argument("out",type=Path)
    ap.add_argument("--site",default="A",choices=["A","B"])
    ap.add_argument("--engine",choices=["taylor","simplex"],default="simplex")
    ap.add_argument("--checkpoint",type=Path,help="Resume per-sequence results from this directory")
    ap.add_argument("--sequence", action="append", help="Only this ordered family, e.g. gg|3g")
    args=ap.parse_args()
    if args.checkpoint:
        args.checkpoint.mkdir(parents=True,exist_ok=True)
    row,_=R.sources(args.site,args.kind,0)
    out={}
    if args.engine=="taylor":
        R.enable_scaled_angular()
    for s in L.sequences(R.R.ORD,3):
        if sum(v.order for v in s)>3:
            continue
        key="|".join(v.name for v in s)
        if args.sequence and key not in args.sequence:
            continue
        saved=(args.checkpoint / f"{args.kind}-{args.site}-{args.engine}-{key.replace('|','_') or 'empty'}.json"
               if args.checkpoint else None)
        if saved and saved.exists():
            for p,a in json.loads(saved.read_text()).items():
                out[key+" :: "+p]=a
            continue
        engine=(L.P.PDRing(MD.Model,B.Engine(3,2)) if args.engine=="taylor"
                else Ring(MD.Model,Shifted(3,2)))
        engine.run(row,s,EXT,order=3)
        polys=normalize_polys(L.store_to_polys(engine.store,EXT))
        if saved:
            saved.with_suffix(".tmp").write_text(json.dumps(polys)+"\n")
            saved.with_suffix(".tmp").replace(saved)
        for p,a in polys.items():
            out[key+" :: "+p]=a
        if polys:
            print(key,len(polys),sum(map(len,polys.values())),flush=True)
    args.out.with_suffix(".tmp").write_text(json.dumps(out,indent=0)+"\n")
    args.out.with_suffix(".tmp").replace(args.out)
    print("total",len(out),sum(map(len,out.values())),flush=True)

if __name__=="__main__":
    main()
