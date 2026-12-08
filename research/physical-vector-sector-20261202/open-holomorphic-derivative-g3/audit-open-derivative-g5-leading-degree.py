#!/usr/bin/env python3
"""Verify logarithmic degree and the constant simplex moment independently."""
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import product
from math import factorial
from pathlib import Path

H=Path(__file__).resolve().parent
R=SourceFileLoader("complete",str(H/"replay-open-derivative-g4-complete-marked.py")).load_module()

class Degrees(R.Fast):
    def __init__(self):
        self.max_degrees=Counter()
        self.only_loop_degrees=Counter()

    def emit(self,terms,legs,ext,remaining):
        n=len(terms)
        # Each internal Majorana propagator has a numerator of degree one
        # in either its barred or hatted branch. Vector propagators have none.
        gluinos=int(terms[0].slots[legs[0][0]].f=="L")
        gluinos+=sum(int(terms[i].slots[legs[i][1]].f=="L") for i in range(1,n))
        degree=gluinos+sum(len(t.mom_slots)+len(t.hat_mom) for t in terms)
        loop_degree=gluinos+sum(
            sum(s in legs[i] for s in t.mom_slots)+len(t.hat_mom)
            for i,t in enumerate(terms))
        assert degree==2*n-4,(n,degree)
        assert loop_degree<=degree
        self.max_degrees[n,degree]+=factorial(len(ext)-1)
        self.only_loop_degrees[n,loop_degree]+=factorial(len(ext)-1)

def main():
    ext=tuple((x,j,"CDEFG"[j]) for j,x in enumerate(("L","V","V","V","V")))
    verts={v.name:v for v in R.M.D.R.ORD}
    r=Degrees()
    for kind,order,names in R.rows_for(5):
        r.run(R.M.source(kind,order),tuple(verts[n] for n in names),ext,5)
    assert sum(r.max_degrees.values())==3367488
    print("Total degree by cycle length:",sorted(r.max_degrees.items()))
    print("Loop degree by cycle length:",sorted(r.only_loop_degrees.items()))
    checks=0
    for n in range(2,7):
        routes=tuple((j,(-1)**j*(1+j),j*j,j%3) for j in range(n))
        for h in range(0,2*n-3,2):
            for k in product(range(0,2*n-3,2),repeat=4):
                if sum(k)+h != 2*n-4:continue
                assert R.constant_simplex(n,k,h)==R.M.R.simplex(routes,k,h),(n,k,h)
                checks+=1
    print("Exact comparison with untruncated shifted simplex:",checks)

if __name__=="__main__":
    main()
