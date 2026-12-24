#!/usr/bin/env python3
"""Check the full g5 linear mixed-convergence argument against the vertex table."""
import argparse
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations
import json
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent
U=SourceFileLoader("upper",str(H/"replay-open-derivative-g5-ordinary-mixed-upper.py")).load_module()

def deriv(t):
    return len(t.mom_slots)+len(t.hat_mom)

def main():
    p=argparse.ArgumentParser();p.add_argument("dest",type=Path);a=p.parse_args()
    V=U.V.W
    s=V.G.P.F.relative_sources(False)
    data={}
    for k,v in s.items():
        degrees=Counter()
        for t in v.terms:
            assert all(x.f=="V" for x in t.slots)
            assert not t.bilinears
            q=t.order
            assert len(t.slots)==q+2 and deriv(t)==3-q
            degrees[q]+=1
        data[k]=dict(sorted(degrees.items()))
    gauge={"vector-antifield":(V.L.v_dd_vertex(),1,0),"ghost":(V.M.ghost_gluon(),1,1),
           "gaugino":(V.M.gaugino_gluon(),1,0),"cubic":(V.G.P.F.R.R.g3,1,1),
           "quartic":(V.G.P.F.R.R.g4,2,0),"mixing":(V.M.mixing(),0,1)}
    terms={}
    for key,(vv,order,rank) in gauge.items():
        assert len(vv.terms)>0 and vv.order==order
        for t in vv.terms:
            assert len(t.slots)==(2 if key=="mixing" else 4 if key=="quartic" else 3)
            assert deriv(t)<=rank and t.order==0
            if key=="mixing":
                assert sorted(x.f for x in t.slots)==["L","cb"] and deriv(t)==1
            if key=="gaugino":
                assert sorted(x.f for x in t.slots)==["L","L","V"]
        terms[key]={"terms":len(vv.terms),"maximum_explicit_momentum_degree":rank,"g_power":order}
    mom,_,_=U.X.P.R.settings(5)
    norms=[]
    for n in range(1,6):
        for i in combinations(range(5),n):
            v=np.sum(mom[list(i)],axis=0)
            sq=int(v@v)
            assert sq>0
            norms.append(sq)
    examples=[]
    for D,ch in [(1,"vector-antifield"),(0,"antighost")]:
        for power in range(4):
            for q in range((5-power-D)//2+1):
                other=5-power-D-2*q
                N=2+D+q+other
                rank=3-power+other+1
                assert rank==2*N-5-D
                assert rank<2*N-4
                examples.append([ch,power,q,N,rank,2*N-4-rank])
    a.dest.write_text(json.dumps({"source_terms_by_g_power":data,"ordinary_vertices":terms,
                                 "nonzero_exterior_subset_sums":len(norms),
                                 "minimum_exterior_subset_squared_norm":min(norms),
                                 "bounds_before_field_compatibility_filter":examples},indent=1)+"\n")
    print("all structural ranks subcritical; distinct shifts:",len(norms),flush=True)

if __name__=="__main__":main()
