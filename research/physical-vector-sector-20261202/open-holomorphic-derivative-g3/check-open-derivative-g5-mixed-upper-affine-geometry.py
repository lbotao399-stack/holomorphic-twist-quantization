#!/usr/bin/env python3
"""Check the distinct shifts and color obstruction before mixing-line pinches."""
import argparse
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import permutations
import json
from pathlib import Path
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
U=SourceFileLoader("upper",str(H/"replay-open-derivative-g5-ordinary-mixed-upper.py")).load_module()

def main():
    ap=argparse.ArgumentParser();ap.add_argument("dest",type=Path);a=ap.parse_args()
    mom,pol,colors=U.X.P.R.settings(5)
    assert colors==(1,2,1,2,3,1,2)
    tadpoles=Counter()
    homogeneous=[]
    for i in permutations(range(5)):
        r=np.vstack((np.zeros(4,dtype=int),np.cumsum(mom[list(i)],axis=0))).tolist()
        m=S.Matrix([[1]*len(r),*map(list,zip(*r))])
        ker=m.nullspace()
        assert len(ker)==1
        v=ker[0]
        delta=v.dot(S.Matrix([sum(y*y for y in x) for x in r]))
        channels=[]
        # Every cubic factor carries a single SU(2) structure constant.
        # The two linear source colors are fixed, and the valence-two
        # mixing carries the identity. Rearranging the color slots can
        # only change the overall sign; test both source orientations.
        trace=S.eye(3)
        for j in i:
            c=colors[2+j]
            trace=trace*S.Matrix(3,3,lambda a,b:S.LeviCivita(a+1,c,b+1))
        if not delta:
            A,B=colors[:2]
            assert trace[A-1,B-1]==trace[B-1,A-1]==0
            homogeneous.append({"external_order":i,"shifts":r,"affine_coefficients":list(map(str,v)),
                                "open_color_both_orientations":[0,0]})
        else:
            assert any(v)
        tadpoles[bool(delta)]+=1
    assert tadpoles=={True:118,False:2}
    out={"nonzero_constant_affine_relations":tadpoles[True],
         "homogeneous_and_color_zero":homogeneous,
         "overlaps_note":"Duplicating a shift at the mixing does not change this linear relation among the distinct shifts.",
         "antighost_sewing_dot_products":[int(p@v) for p,v in zip(mom[1:],pol[1:])]}
    a.dest.write_text(json.dumps(out,indent=1)+"\n")
    print(out,flush=True)
if __name__=="__main__":main()
