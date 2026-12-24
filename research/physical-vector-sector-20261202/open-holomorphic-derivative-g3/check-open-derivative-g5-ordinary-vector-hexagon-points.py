#!/usr/bin/env python3
"""Independent momentum-point evaluation of the ordered barred numerators."""
from itertools import permutations, product
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import prod
import argparse,json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
R=SourceFileLoader("hexagon",str(H/"replay-open-derivative-g5-ordinary-vector-hexagons.py")).load_module()
O=R.P.load("ordered-bb-vector-cycle")
import run_ff_derivative as D

def cubic(p,q,v):
    # Pair the six raw cubic slots into three differences of momenta.
    m= -p-q
    return -1j*(np.eye(4)*((m-p)@v)
        + np.outer(v,p-q)
        + np.outer(q-m,v))

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    opts=a.parse_args()
    doc=json.loads(opts.raw.read_bytes())
    P,V,C=R.settings(5)
    # Check the regrouped cubic formula against the signed six raw
    # action slots before using it in the whole commuting-number product.
    for ell,q,v in product(((2,-1,3,4),(0,1,-3,2)),P,V):
        p=np.array(ell)
        got=cubic(p,q,v)
        val=O.vertex(p,q,v)[O.Z]
        assert np.array_equal(got,val),(p,q,v,got,val)
    src=O.M.f_part()[0].tensor
    deriv=np.array([1j*s[0,0] for s in D.MD.SIG])
    count=0
    probes=((0,0,0,0),(1,2,-1,5),(-2,4,2,1),(2,-3,-1,3))
    for perm,route,items,_,_ in doc["rows"]:
        a,b,*colors=C
        # Bracket chain built by multiplying adjoint generator matrices
        # separately from the Lorentz algebra.
        u=np.eye(3,dtype=int)
        for j in perm:
            t=np.array([[O.C.structure(x,y,colors[j]) for y in (1,2,3)] for x in (1,2,3)])
            u=u@t
        color=(u[a-1,b-1]-u[b-1,a-1])/2
        for p in probes:
            ell=np.array(p)
            chain=-src@ell
            for i,j in enumerate(perm):
                chain=chain@cubic(ell+np.array(route[i]),P[j],V[j])
            end=ell+np.array(route[-1])
            expected=-(deriv@(ell+end))*color*(chain@(src@end))
            observed=sum(S.sympify(z)*prod(x**v for x,v in zip(p,k)) for k,z in items)
            assert S.expand(observed-R.P.R.M.R.dyadic(expected))==0,(perm,p,observed,expected)
            count+=1
    print(count,"exact whole-numerator momentum checks")
if __name__=="__main__":main()
