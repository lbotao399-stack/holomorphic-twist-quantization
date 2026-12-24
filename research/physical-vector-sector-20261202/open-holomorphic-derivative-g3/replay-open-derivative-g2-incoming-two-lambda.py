#!/usr/bin/env python3
"""Incoming relative first derivative with two exterior gluinos at g^2."""
import argparse
from pathlib import Path
from collections import defaultdict
from importlib.machinery import SourceFileLoader
import numpy as np
import sympy as S
import json
import run_ff_derivative as R
HERE=Path(__file__).resolve().parent
def load(name):
 return SourceFileLoader(name,str(HERE/(name+".py"))).load_module()
D=load("reintegrate-relative-general-jets")
P=load("check-open-derivative-gauge-g2-repeated")
L,B,M=R.L,R.B,R.MD
ext=[("L",0,"C"),("L",1,"D")]
D.EXT=ext
def src():
 terms=[]
 for site,sign in (("A",1),("B",-1)):
  for side in ("partial","connection"):
   _,o=R.sources(site,side,0)
   for t in o.terms:
    if all(x.f=="V" for x in t.slots):
     terms.append(B.Term(t.slots,sign*t.tensor,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order))
 return B.Vertex("relative",terms,0)
class Shift(D.Ring):
 def evaluate(self,terms,legs,lines,assign,external,results):
  n=len(terms)
  routes=np.zeros((n,2))
  for (v,_),e in assign.items():
   if v: routes[v:,e]+=1
  label=(tuple(x.name for x in terms),tuple(sorted((ext[e][0]+str(e),v) for (v,_),e in assign.items())))
  for x,w in D.QUADRATURE[n]:
   self.E.setup(routes,x)
   out=defaultdict(lambda:defaultdict(dict))
   B.Ring.evaluate(self,terms,legs,lines,assign,external,out)
   for ck,es in out.items():
    dest=self.store.setdefault(label,{}).setdefault(ck,{})
    for e,hs in es.items():
     a=dest.setdefault(e,{})
     for h,val in hs.items(): a[h]=a.get(h,0)+float(w)*val

def local_laurent():
 old=L.num
 sv=src()
 gg=M.gaugino_gluon()
 ans={}
 for mode in ("simplex","taylor"):
  if mode=="taylor":
   R.enable_scaled_angular()
   a=L.P.PDRing(M.Model,B.Engine(2,2))
  else:
   L.num=old
   a=Shift(M.Model,D.Shifted(2,2))
  a.run(sv,[gg,gg],ext,order=2)
  ans[mode]=L.store_to_polys(a.store,ext)
  assert not ans[mode], (mode,ans[mode])
 assert ans["simplex"]==ans["taylor"]
 L.num=old
 return ans

def projection(mom,spins,colors):
 pol=np.eye(4,dtype=int)[list(spins)]
 r=P.Raw(mom,pol,dict(zip("ABCD",colors)))
 gg=M.gaugino_gluon()
 r.run(src(),[gg,gg],ext,order=2)
 totals=[S.S.Zero,S.S.Zero]
 for rt,row in r.rows.items():
  terms=[(k,P.number(v)) for k,v in row.items() if v]
  if terms: totals=[S.expand(x+y) for x,y in zip(totals,P.F.reduce(rt,terms))]
 assert totals[0]==0
 return totals

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument("output",type=Path)
 args=ap.parse_args()
 receipt={"complete_local_pole_and_hat":local_laurent(),"finite_probes":[],"external_exchange":[]}
 geometries=(((1,0,2,1),(2,1,0,-1)),((2,1,-1,1),(1,-1,1,-2)),((1,0,2,1),(1,-1,1,3)))
 for mom in geometries:
  for spins in ((0,2),(0,3),(1,2),(1,3)):
   a=projection(mom,spins,(1,2,1,2))
   b=projection(mom,spins,(1,2,2,1))
   assert S.expand(a[1]+b[1])==0
   assert bool(a[1]) == (spins[0]==0)
   if a[1]:
    tri,=[v for v in a[1].free_symbols if str(v).startswith("triangle_")]
    assert a[1].coeff(tri) and P.F.LOG not in a[1].free_symbols
   receipt["finite_probes"].append({"momenta":mom,"spin_components":spins,
     "colors_1212":list(map(str,a)),"colors_1221":list(map(str,b))})
  spin=(0,2); c=(1,2,1,2)
  first=projection(mom,spin,c)
  second=projection(mom[::-1],spin[::-1],(1,2,2,1))
  assert S.expand(first[1]+second[1])==0,(mom,first,second)
  receipt["external_exchange"].append({"momenta":mom,"sign":-1})
 # Check that the nonzero plus entry actually feeds the physical rigid
 # Ward operation: take the first loop probe and vary its first gluino.
 q=geometries[0][0]
 v=(1,0,0,0)
 gam,xi=M.CV.GAMMA,M.CV.XI4
 vertex=S.zeros(4,1)
 for j in range(4):
  for k in range(4):
   vertex+=(gam[j]*gam[k]-gam[k]*gam[j])*xi*(q[j]*v[k]-q[k]*v[j])/4
 assert vertex==S.Matrix([S.I,-2,0,0])
 receipt["linear_rigid_replacement_on_first_geometry"]={"vector_polarization":v,
      "gaugino_components":list(map(str,vertex))}
 args.output.write_text(json.dumps(receipt,indent=2)+"\n")
 print(len(receipt["finite_probes"]), "paired exact probes")

if __name__=="__main__":
 main()
