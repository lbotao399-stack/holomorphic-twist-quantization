#!/usr/bin/env python3
"""Check the exact ghost-pair identities from stored BMHV graph coefficients. No colour sampling."""
from collections import Counter, defaultdict
from itertools import permutations
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
X, Y, V = [sp.symbols(f"{name}_0 {name}_1") for name in ("Lb0", "Lb1", "Vp2")]
P0, P1 = [sp.symbols(f"pp{i}_0 pp{i}_1") for i in range(2)]

def wedge(x, y):
    return x[0]*y[1] - x[1]*y[0]

def read(rows, n):
    acc = defaultdict(int)
    for row in rows.values():
        for colour, data in row.items():
            assert data["pole"] == "0"
            fs, ds = json.loads(colour)
            assert len(fs) == n and not ds
            assert fs[0][0::2] == ["A", "x0"]
            assert fs[1][0::2] == ["B", "x" + str(n-2)]
            if n == 3:
                assert fs[2][1:] == ["x0", "x1"]
            term = sp.sympify(data["fin"])
            assert not term.has(sp.Float)
            key = fs[0][1] + (fs[2][0] if n==3 else "") + fs[1][1]
            acc[key] += term
    assert set(acc) == {"".join(w) for w in permutations("CDE"[:n])}
    return {k: sp.expand(v) for k,v in acc.items()}

def same(a,b):
    assert a.keys() == b.keys()
    for k in a:
        diff = sp.expand(a[k]-b[k])
        assert diff == 0, (k,diff)

def g2():
    src = ROOT / "stage36/ch3_2_3_5/out/deriv_offshell.json"
    tables = json.loads(src.read_text())["cf_LL"]
    for d, b in [(0,0),(1,0),(1,1),(2,0),(2,1)]:
        dirs = ((b,) if d==1 else (), (b,) if d==2 else ())
        data = tables[str(dirs)]
        op = read({k:v for k,v in data.items() if not k.startswith("D0|")},2)
        bulk = read({k:v for k,v in data.items() if k.startswith("D0|")},2)
        assert all(v==0 for v in bulk.values())
        expected = {}
        for name,p,q in [("CD",P0,P1),("DC",P1,P0)]:
            wt = [1,sp.I*(2*p[b]+q[b])/3,sp.I*(p[b]+2*q[b])/3][d]
            expected[name] = -sp.I*wedge(X,Y)*wt
        same(op,expected)
        print("g2",dirs,"PASS",len(data),"rows")

def cubic(b, x=X, y=Y, v=V):
    # Three oriented colours before exterior polarization.  Paper units 1/(16*pi^2).
    a, t = wedge(x,y)*v[b], x[b]*wedge(y,v)
    return {"CDE":-2*a/3, "ECD":-a/3, "CED":-(2*a+t)/3}

def qzero(b):
    # QV = -2 lambda. Antisymmetrize the three external odd variables.
    acc = defaultdict(int)
    for p in permutations(range(3)):
        sg = (-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        rename = str.maketrans("CDE", "".join("CDE"[i] for i in p))
        for k,v in cubic(b,*[(X,Y,V)[i] for i in p]).items():
            acc[k.translate(rename)] -= 2*sg*v
    assert len(acc)==6 and all(sp.expand(v)==0 for v in acc.values())

def g3(case):
    b = int(case[-1])
    data = json.loads((HERE / (case + ".json")).read_text())
    op = read(data["operator"],3)
    bulk = read(data["bulk"],3)
    assert all(v==0 for v in bulk.values())
    # One coefficient of an ordered monomial contributes both fermion assignments.
    swap = str.maketrans("CD","DC")
    pred = cubic(b)
    pred.update({k.translate(swap):-v for k,v in cubic(b,Y,X).items()})
    sign = -1 if case.startswith("dc") else 1
    same({k:2*sp.I*v for k,v in op.items()}, {k:sign*v for k,v in pred.items()})
    qzero(b)
    print("g3",case,"PASS, six chains, bulk zero, Q zero")
    for cut, rows in data.items():
        print(cut,dict(Counter(" ".join(sorted(k.partition(" :: ")[0].split("|"))) for k in rows)))
    return op

if __name__ == "__main__":
    g2()
    f0 = g3("cd0")
    g3("cd1")
    c0 = g3("dc0")
    same(f0,{k:-v for k,v in c0.items()})
    print("g3 total derivative PASS")
