#!/usr/bin/env python3
"""Exact tests of the plain-derivative finite hatted-vector contribution."""
import importlib.util
from itertools import permutations
import json
from pathlib import Path
import sys

d = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("incoming",d/"check-open-derivative-incoming-vector.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
A, O, S = m.A, m.O, m.S

def main():
    left,right = (json.loads(Path(f).read_text()) for f in sys.argv[1:])
    assert left == right and len(left)==30 and sum(map(len,left.values()))==108
    assert all(key.split(" :: ")[0] in ("partial 3g|3g","partial 3g|3g|3g") for key in left)
    raw = O.unpack_table(left)
    trace = O.trace(raw)
    assert len(raw)==18 and len(trace)==36
    assert O.trace(O.crossed(raw,{"A":"B","B":"A"},{})) == {k:-v for k,v in trace.items()}
    v = [A.LEGS[i]["V"] for i in range(3)]
    p = [A.LEGS[i]["p"] for i in range(3)]
    l = A.LEGS[0]["L"]
    order = (*v[0],*v[1],*v[2],*p[0],*p[1],*p[2])
    for perm in permutations(range(3)):
        slots = dict(zip(order,tuple(t for i in perm for t in v[i])+tuple(t for i in perm for t in p[i])))
        cmap = {k:"CDE"[i] for k,i in zip("CDE",perm)}
        assert O.trace(O.crossed(raw,cmap,slots)) == trace
    vary = dict(zip(v[0],(l[2],l[3],0,0)))
    replace = dict(zip((*v[1],*v[2]),(*p[1],*p[2]))) | dict.fromkeys(p[0],0)
    a,b = p[1][:2]
    c,e = p[2][:2]
    det = a*e-b*c
    tests = [
        ((1,2,3,3,3),det*(l[2]*(a*b-c*e-3*det)+l[3]*(c*c-a*a))/60),
        ((1,2,1,1,3),-det*(l[2]*(a*b-b*c+6*c*e)-l[3]*(a*a-a*c+6*c*c))/240),
    ]
    for colors,expected in tests:
        assert S.expand((-2*O.su2(raw,colors)).xreplace(vary).xreplace(replace)-expected)==0
    print("Two independent finite hatted plain-source tables and both projections agree.")

if __name__=="__main__":
    main()
