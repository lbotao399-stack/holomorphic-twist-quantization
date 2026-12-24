#!/usr/bin/env python3
"""Regression for treating physical exterior colors as fixed, not summed."""
import json
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import product
import sys

ROOT=Path(__file__).resolve().parent
R=SourceFileLoader("rigid",str(ROOT/"replay-open-derivative-g4-ordinary-outgoing-rigid.py")).load_module()
C=R.C
legacy=C.weight
fixed=R.outgoing_weight
tests=[
  ("six-color external delta", ((),(("B","F"),)), (1,2,1,2,3,1), 1, 0),
  ("seven-color external delta", ((),(("F","G"),)), (1,2,1,2,3,1,2), 3, 0),
  ("five-color agreement", ((),(("D","E"),)), (1,2,1,2,2), 1, 1),
  ("seven-color nonzero structure", ((("D","F","E"),),(("B","G"),)), (1,2,1,2,3,1,2), -1, -1),
]

def main():
    out=[]
    for name,key,cs,old,new in tests:
        lhs,rhs=legacy(key,cs),fixed(key,cs)
        assert (lhs,rhs)==(old,new),(name,lhs,rhs)
        out.append({"test":name,"key":key,"color_tuple":cs,"legacy":int(lhs),"fixed":int(rhs)})
    # Lower-order agreement does not establish the old g=5 projection.
    checked=0
    for cs in product((1,2,3),repeat=5):
        for _,key,_,_,_ in tests:
            if C.OUT.O.contract(key,dict(zip("ABCDE",cs))) != fixed(key,cs):raise AssertionError(cs)
            checked+=1
    print(json.dumps({"canonical_weights":out,"five_color_regressions":checked},indent=2))
if __name__=="__main__":main()
