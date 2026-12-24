#!/usr/bin/env python3
"""Compose only the bare retained g^4 row into the zero-jet g^6 Ward term."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import json
from math import prod

import sympy as S

from check_two_derivative_su2 import eps

COLORS=range(1,4)
MODES=tuple(product(COLORS,range(2)))
FIELDS=S.symbols("Lb0_0 Lb0_1 Lb1_0 Lb1_1 Vp2_0 Vp2_1 Vp3_0 Vp3_1")
X=S.symbols("V10 V11 V20 V21 V30 V31")

def map_row(data):
    pairs=defaultdict(lambda:S.S.Zero)
    for ((u,b,c,d,e,f),(zero,fin)) in data["nonzero_rows"]:
        assert zero=="0"
        for expo,k in S.Poly(fin,*FIELDS).terms():
            j,l,m,n=(expo[i+1] for i in range(0,8,2))
            assert all(sum(expo[i:i+2])==1 for i in range(0,8,2))
            if (c,j)<(d,l):
                pairs[(u,b,(c,j),(d,l))]+=k*X[2*(e-1)+m]*X[2*(f-1)+n]/2
    return pairs

def main():
    p=ArgumentParser(description=__doc__)
    for n in ("input","output"):p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=a.input.read_bytes()
    data=json.loads(raw)
    assert data["nonzero_poles"]==0
    rec=map_row(data)
    # Nonlinear part of f_{++}/g in the four-dimensional paper convention.
    cf={w:sum(eps(w,e,f)*X[2*(e-1)]*X[2*(f-1)+1] for e,f in product(COLORS,repeat=2))
        for w in COLORS}
    out={}
    for aa,bb in combinations_with_replacement(COLORS,2):
        for c,d in combinations(MODES,2):
            val=-4*sum(cf[w]*(eps(w,aa,u)*rec[u,bb,c,d]+eps(w,bb,u)*rec[u,aa,c,d])
                       for w,u in product(COLORS,repeat=2))
            val=S.expand(val)
            if val:
                out[aa,bb,c,d]=val

    # Independent polarized coefficient check: sum all assignments of the
    # two vector slots of the curvature and the two slots of the loop.
    cache={}
    for (u,b,c,d,e,f),(zero,fin) in data["nonzero_rows"]:
        for expo,k in S.Poly(fin,*FIELDS).terms():
            j,l,m,n=(expo[i+1] for i in range(0,8,2))
            cache[u,b,(c,j),(d,l),(e,m),(f,n)]=k
    def pair(u,b,c,d,x,y):
        return cache.get((u,b,c,d,x,y),0)
    checked=0
    kind=tuple(combinations_with_replacement(MODES,4))
    for aa,bb in combinations_with_replacement(COLORS,2):
        for c,d in combinations(MODES,2):
            coeffs=S.Poly(out.get((aa,bb,c,d),S.S.Zero),*X).as_dict()
            for vec in kind:
                v=0
                for x,y,z,t in set(permutations(vec)):
                    if x[1]==0 and y[1]==1:
                        for u,w in product(COLORS,repeat=2):
                            v+=eps(w,x[0],y[0])*(eps(w,aa,u)*pair(u,bb,c,d,z,t)
                                                   +eps(w,bb,u)*pair(u,aa,c,d,z,t))
                v*=-2
                expo=tuple(vec.count(i) for i in MODES)
                assert v==coeffs.get(expo,0),(aa,bb,c,d,vec,v,coeffs.get(expo,0))
                checked+=1
    payload={"scope":"Bare contribution only at fixed ordinary exterior jets. Finite pair normalization not chosen.",
             "input_sha256":sha256(raw).hexdigest(),"polarization_checks":checked,
             "nonzero_source_and_antigluino_mode_rows":len(out),
             "output_rows":[[key,str(z)] for key,z in sorted(out.items())]}
    a.output.write_text(json.dumps(payload,indent=2)+"\n")
    print(checked,len(out),next(iter(out.items()),None),flush=True)

if __name__=="__main__":
    main()
