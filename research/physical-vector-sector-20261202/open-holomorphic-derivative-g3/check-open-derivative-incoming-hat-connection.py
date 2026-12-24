#!/usr/bin/env python3
"""Check the explicit hatted-vector part of the finite incoming connection."""
import importlib.util
import json
from pathlib import Path
import sys

d = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("incoming",d/"check-open-derivative-incoming-vector.py")
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
A, O, S = c.A, c.O, c.S

def main():
    left,right = (json.loads(Path(f).read_text()) for f in sys.argv[1:])
    assert left == right
    assert len(left) == 6 and sum(map(len,left.values())) == 36
    assert all("3g_bhb,3g_bhb" in key for key in left)
    raw = O.unpack_table(left)
    assert len(raw) == 18 and len(O.trace(raw)) == 36
    v = [A.LEGS[i]["V"] for i in range(3)]
    p = [A.LEGS[i]["p"] for i in range(3)]
    l = A.LEGS[0]["L"]
    neutral = O.su2(raw,(1,2,3,3,3))
    monomial = v[0][0]*v[1][0]*v[2][0]
    assert neutral.coeff(monomial*p[0][1]*p[1][1]) == -S.Rational(1,4)
    assert neutral.coeff(monomial*p[0][1]**2) == S.Rational(1,6)
    vary = dict(zip(v[0],(l[2],l[3],0,0)))
    replace = dict(zip((*v[1],*v[2]),(*p[1],*p[2]))) | dict.fromkeys(p[0],0)
    det = p[1][0]*p[2][1]-p[1][1]*p[2][0]
    for colors,k in (((1,2,3,3,3),12),((1,2,1,1,3),48)):
        projected = (-2*O.su2(raw,colors)).xreplace(vary).xreplace(replace)
        assert S.expand(projected-l[2]*det**2/k) == 0
    print("Both finite hatted connection projections verified.")

if __name__=="__main__":
    main()
