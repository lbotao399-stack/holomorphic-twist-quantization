#!/usr/bin/env python3
"""Exact finite barred constants of the lower incoming antifield/vector bubbles."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import importlib.util
import json
from pathlib import Path
import numpy as np

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("driver",d/"replay-open-derivative-incoming-vector.py")
X=importlib.util.module_from_spec(spec)
spec.loader.exec_module(X)
A,L,P=X.A,X.L,X.P
ext=[("D",0,"C"),("V",1,"D")]
P.EXT = ext
points=((0,1),(Q(1,2),Q(1,2)),(1,0))
flat=(Q(1,6),Q(2,3),Q(1,6))
log=(Q(4,9),Q(10,9),Q(4,9))
def moments(points,flat,log):
  for k in range(3):
    H=sum(Q(1,n) for n in range(1,k+2))
    assert sum(w*x[0]**k for x,w in zip(points,flat)) == Q(1,k+1)
    assert sum(w*x[0]**k for x,w in zip(points,log)) == (H+Q(1,k+1))/(k+1)

class FiniteBubble(P.Shifted):
    def setup_weights(self,log_weight,flat_weight):
        self.logweight = log_weight
        self.flatweight = flat_weight

    def uv(self,tensor,hats):
        assert not hats
        out={}
        for (m,k,e),a in tensor.t.items():
            j=sum(k)//2
            if any(t%2 for t in k):
                continue
            assert m==2 and j in (0,1)
            angular=Q(A.R.prod(A.B.dfact(t-1) for t in k),
                      A.R.prod(4+2*b for b in range(j)))
            if not j:
                out[e]=out.get(e,0)+a*float(angular*self.logweight)
            elif not sum(e):
                for w,variance in self.delta.items():
                    out[w]=out.get(w,0)-m*variance*a*float(angular*(self.logweight+self.flatweight))
        return out

class Ring(P.Ring):
    def use_quadrature(self, points, log, flat):
        moments(points,flat,log)
        self.quadrature=tuple(zip(points,log,flat))

    def evaluate(self,terms,legs,lines,assign,externals,results):
        assert len(terms)==2
        routes=np.zeros((2,2))
        for (vertex,_),leg in assign.items():
            if vertex:
                routes[1,leg]+=1
        if not routes[1].any():
            raise AssertionError("Scaleless bubble requires separate treatment")
        label=(tuple(t.name for t in terms),
               tuple(sorted((ext[e][0]+str(e),v) for (v,_),e in assign.items())))
        for x,wl,wf in self.quadrature:
            self.E.setup(routes,x)
            self.E.setup_weights(wl,wf)
            rows=defaultdict(lambda:defaultdict(dict))
            super(P.Ring,self).evaluate(terms,legs,lines,assign,externals,rows)
            for ck,es in rows.items():
                dest=self.store.setdefault(label,{}).setdefault(ck,{})
                for mom, powers in es.items():
                    target=dest.setdefault(mom,{})
                    for power, poly in powers.items():
                        target[power]=target.get(power,0)+poly

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("output",type=Path)
    ap.add_argument("--interior",action="store_true")
    args=ap.parse_args()
    data={}
    for loc in ("source","bulk"):
        bulk=A.barred(A.R.R.g3) if loc=="source" else A.rigid_vertex()
        for part,src in A.relative_sources(loc=="source").items():
            ring=Ring(A.MD.Model,FiniteBubble(2,2))
            if args.interior:
                ring.use_quadrature(((Q(1,4),Q(3,4)),points[1],(Q(3,4),Q(1,4))),
                                    (Q(16,9),-Q(14,9),Q(16,9)),(Q(2,3),-Q(1,3),Q(2,3)))
            else:
                ring.use_quadrature(points,log,flat)
            ring.run(src,[bulk],ext,order=2)
            for graph,row in L.store_to_polys(ring.store,ext).items():
                sub={ck:e["pole"] for ck,e in row.items() if e["pole"]!="0"}
                if sub:
                    data[f"{loc} {part} {bulk.name} :: {graph}"]=sub
    args.output.write_text(json.dumps(data,indent=0)+"\n")
    print(len(data),sum(map(len,data.values())))

if __name__=="__main__":
    main()
