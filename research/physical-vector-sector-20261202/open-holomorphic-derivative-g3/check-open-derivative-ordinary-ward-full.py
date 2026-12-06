#!/usr/bin/env python3
"""Coefficient-by-coefficient SU(N) ordinary source and bulk Ward check."""
import argparse
import importlib.util
from pathlib import Path
from collections import defaultdict
from itertools import product
import sympy as S
p = argparse.ArgumentParser()
p.add_argument("out", type=Path)
p.add_argument("--su2", action="store_true", help="Also replay all 243 SU(2) basis tuples")
args = p.parse_args()
d = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("m",d/"check-open-derivative-su3-single-longitudinal.py")
m = importlib.util.module_from_spec(s)
s.loader.exec_module(m)
A,O = m.A,m.O
read = lambda x:m.U.read(args.out/x)
t=O.unpack_table
field=t(read("open-relative-vvv/simplex-partial.json")|read("open-relative-vvv/simplex-connection.json"))
anti=t(read("open-relative-incoming-antifield-simplex.json"))
rigid=t(read("open-relative-outgoing-rigid-simplex.json"))
gauge=t(read("open-relative-outgoing-gauge-simplex.json"))
src=m.lower_table(read("open-relative-incoming-antifield-quadratic-simplex.json"))
q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
var=dict(zip(A.LEGS[0]["V"],(l[2],l[3],0,0)))
E=[v[1]*l[2]-v[0]*l[3] for v in (v1,v2)]
F=[p[1]*v[0]-p[0]*v[1] for p,v in ((p1,v1),(p2,v2))]
data=defaultdict(lambda:S.S.Zero)
for k,v in field.items():data[k]+=-2*v.xreplace(var)
for k,v in anti.items():data[k]+=v.xreplace({A.LEGS[0]["D"]:A.equation()})
for t in (rigid,gauge):
 for k,v in t.items():data[k]-=v
def ren(k,r):
 return tuple(tuple(tuple(r.get(x,x) for x in row) for row in group) for group in k)
def adj_times(key):
 fs,ds=ren(key,{"A":"wick-adj"})
 return fs+(("A","wick-pair-1","wick-pair-2"),("wick-adj","wick-pair-1","wick-pair-2")),ds
for j,(i,o) in enumerate((("D","E"),("E","D"))):
 momenta=[p1,p2];vectors=[v1,v2]
 # Attach the signed nonlinear Euler tensor to the previously external
 # antifield slot, and route the sum momentum into that slot.
 r=dict(zip(q,(x+y for x,y in zip(q,momenta[j]))))
 r.update(zip(p1,momenta[1-j]));r.update(zip(v1,vectors[1-j]))
 r[A.LEGS[0]["D"]]=-S.I*E[j]
 for k,v in src.items():
  fs,ds=ren(k,{"C":"wick-anti","D":o})
  data[fs+(("wick-anti",i,"C"),),ds]+=v.xreplace(r)
 x=(q[0]+momenta[j][0]-momenta[1-j][0])*E[j]*F[1-j]/2
 for left,right,sign in (("A","B",1),("B","A",-1)):
  data[adj_times((((left,i,"C"),),((right,o),)))]+=sign*x
  data[adj_times((((left,"C",i),),((right,o),)))]+=-sign*l[2]*F[0]*F[1]/2
normalized = O.normal(data)
res = O.trace(normalized)
# The fundamental trace reducer uses the full matrix-unit completeness
# relation. SU(N) internal commutators may include that extra identity
# direction because it is killed by both ends of any structure constant;
# external generators are explicitly restricted to be traceless.
assert all(any(len(word)==1 for word in key) for key in res), res
assert len(res)==4
print("All traceless SU(N) source and bulk pole coefficients cancel.")
if args.su2:
    for colors in product((1,2,3),repeat=5):
        assert not O.su2(normalized,colors), colors
    print("All 243 independent SU(2) color tuples pass.")
