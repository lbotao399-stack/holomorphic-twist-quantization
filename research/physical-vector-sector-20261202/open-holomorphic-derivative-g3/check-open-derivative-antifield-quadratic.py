#!/usr/bin/env python3
"""Exact local algebra of the lower-order incoming antifield source."""
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys
import sympy as S

def read(path):
    return json.loads(Path(path).read_text())

def main():
    left,right = map(read,sys.argv[1:])
    assert left == right
    assert len(left) == 9 and sum(map(len,left.values())) == 24
    d,v1,v2,q,p1,p2 = S.symbols("D0 Vp1_0 Vp1_1 pp0_0 pp1_0 pp1_1")
    f = v1*p2 - v2*p1
    sums = defaultdict(lambda:S.S.Zero)
    for row in left.values():
        for color,poly in row.items():
            sums[color] += S.sympify(poly)
    x,y = "x0","x1"
    expected = [
        ([["B",x,y],["D",x,y]], [["A","C"]], -(9*q-14*p1)/12),
        ([["A",x,y],["D",x,y]], [["B","C"]], +(9*q-14*p1)/12),
        ([["A","C",x],["B","D",x]], [], -(3*q-2*p1)/4),
        ([["A","D",x],["B","C",x]], [], +(3*q-2*p1)/4),
        ([["B",x,y],["C",x,y]], [["A","D"]], +(3*q-2*p1)/2),
        ([["A",x,y],["C",x,y]], [["B","D"]], -(3*q-2*p1)/2),
    ]
    assert {k:S.expand(v) for k,v in sums.items()} == {
        json.dumps([fs,ds]):S.expand(S.I*d*f*e) for fs,ds,e in expected}
    eps = {(1,2,3):1,(2,3,1):1,(3,1,2):1,(2,1,3):-1,(3,2,1):-1,(1,3,2):-1}
    for a,b,c,e in product((1,2,3),repeat=4):
        found = 0
        for fs,ds,amp in expected:
            internal = sorted({label for row in fs for label in row} - set("ABCD"))
            for values in product((1,2,3),repeat=len(internal)):
                z = dict(zip("ABCD",(a,b,c,e))) | dict(zip(internal,values))
                if all(z[k]==z[l] for k,l in ds):
                    weight = S.prod(eps.get(tuple(z[k] for k in triple),0) for triple in fs)
                    found += amp*weight
        target = ((a==c and b==e)-(a==e and b==c))*(-63*q+58*p1)/12
        assert S.expand(found-target) == 0, (a,b,c,e)
    print("Six exact color rows and every SU(2) component verified.")

if __name__ == "__main__":
    main()
