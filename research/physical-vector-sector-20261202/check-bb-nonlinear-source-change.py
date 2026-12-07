#!/usr/bin/env python3
"""Exact gauge, rigid and Euler tests of an optional local bb source change."""
from itertools import permutations, product
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import sympy as S

H = Path(__file__).resolve().parent
pinned = H / "bmhv-replay-engine" / "stage25" / "conventions.py"
if not pinned.is_file():
    pinned = H.parents[1] / "stage25" / "conventions.py"
C = SourceFileLoader("pinned_majorana", str(pinned)).load_module()
I = S.I
g, h = S.symbols("g h")
symvec = lambda name: S.Matrix(S.symbols(f"{name}:3"))
basis = [S.eye(3)[:, k] for k in range(3)]
br = lambda a, b: a.cross(b)
dot = lambda a, b: a.dot(b)
zero = lambda x: S.expand(x) == 0

# Write the free primitive with independent first jets. For the one-ghost
# coefficient, keep the ghost first and the antifield last throughout.
Va, Vb, A, daA, dbA, c, dac, dbc = (
    symvec(k) for k in ("Va", "Vb", "A", "daA", "dbA", "c", "dac", "dbc")
)
dVa, dVb, dA = dac + g*br(Va,c), dbc + g*br(Vb,c), g*br(A,c)
ddaA = g*(br(daA,c)+br(A,dac))
ddbA = g*(br(dbA,c)+br(A,dbc))
curvature_vertex = dot(br(Va,Vb),A)
variation_vertex = dot(br(dVa,Vb)+br(Va,dVb),A)+dot(br(Va,Vb),dA)
gauge = dot(dVb,daA)+dot(Vb,ddaA)-dot(dVa,dbA)-dot(Va,ddbA)-h*g*variation_vertex
expected = dot(dbc,daA)-dot(dac,dbA)
assert zero(gauge-expected-(1-h)*g*variation_vertex)
assert zero(gauge.subs(h,1)-expected)
assert not zero(S.expand(gauge-expected).coeff(g))
assert zero(S.expand(gauge).coeff(g,2))
assert not zero(curvature_vertex)

# Obtain both derivative and commutator Euler coefficients from the same
# Majorana row, independently of the projection formula.
la, lb = S.symbols("lb1 lb2")
spin = S.Matrix([0,0,la,lb])
spinrow = [(C.C4*m)[C.L_MINUS,:] for m in C.GAMMA]
for mu in range(4):
    # Free Fourier Euler is minus i times this row.
    assert zero(-(spinrow[mu]*spin)[0]-[ -lb,I*la,la,-I*lb ][mu])
rigid = [S.expand((I*C.XI4.T*C.C4*m*spin)[0]) for m in C.GAMMA]
amap = lambda x: x[0]+I*x[3]
bmap = lambda x: x[1]-I*x[2]
assert zero(amap(rigid)+2*I*la) and zero(bmap(rigid)+2*lb)
assert all((I*C.XI4.T*C.C4*m)[:,:2]==S.zeros(1,2) for m in C.GAMMA)
assert all((-C.XI4.T*C.C4*C.G5*m)[:,:2]==S.zeros(1,2) for m in C.GAMMA)

for Cc, D, E in product(basis, repeat=3):
    fac = dot(br(E,Cc),D)
    for pol in S.eye(4).columnspace():
        dv_a, dv_b = amap(rigid)*Cc, bmap(rigid)*Cc
        shift = -(dot(br(dv_a,bmap(pol)*E)+br(amap(pol)*E,dv_b),D))/12
        assert zero(shift+fac*(I*la*bmap(pol)-lb*amap(pol))/6)
        if (Cc,D,E) == tuple(basis):
            fixed = (S.Rational(5,4))*(I*la*bmap(pol)-lb*amap(pol))
            assert zero(fixed-shift-S.Rational(17,12)*(I*la*bmap(pol)-lb*amap(pol)))

out = H / "out"
for geom in range(2):
    rows = json.loads((out / f"bb-g3-ordinary-minus-antifield-polarization-basis-geometry{geom}.json").read_text())["rows"]
    assert len(rows)==8
    for entry in rows:
        polynomial = I*la*bmap(S.eye(4)[:,entry["vector_unit_component"]])-lb*amap(S.eye(4)[:,entry["vector_unit_component"]])
        target = polynomial.coeff([la,lb][entry["gluino_spin"]-2])
        assert zero(S.sympify(entry["literal_finite"])-S.Rational(5,4)*target)
        assert zero(S.sympify(entry["literal_finite"])+target/6-S.Rational(17,12)*target)

rank4 = json.loads((out / "bb-g4-ordinary-rank-four-separated.json").read_text())
assert rank4["ordinary_complete"] and rank4["matches_independent_marked"]
pols = [(1,0,0,1), (0,1,1,-1), (0,0,1,1)]
quartic = []
for colors in ((1,1,2,2),(1,2,1,2),(1,2,2,1)):
    cc = [basis[k-1] for k in colors]
    # Direct Euler row from the Majorana kinetic vertex after replacing
    # derivative by [V, .]. Independent exterior vector assignments.
    total = 0
    for j,k,l in permutations(range(3)):
        euler = sum((-(spinrow[m]*S.Matrix([0,0,1,0]))[0]*pols[l][m]
                     for m in range(4)), S.S.Zero)*br(cc[l+1],cc[0])
        term = -dot(br(amap(pols[j])*cc[j+1],bmap(pols[k])*cc[k+1]),euler)/12
        predicted = -I*amap(pols[j])*bmap(pols[k])*bmap(pols[l])*dot(
            br(cc[j+1],cc[k+1]),br(cc[l+1],cc[0]))/12
        assert zero(term-predicted)
        total += term
    quartic.append(S.expand(total))
fixed = list(map(S.sympify,rank4["independent_marked_targets"]))
assert fixed[0]==S.sympify(rank4["ordinary_literal_bb"])
print("Quartic Euler shifts in the three ordered color projections:", quartic)
print("Corresponding values after subtracting the local source variation:",
      [S.expand(x-y) for x,y in zip(fixed,quartic)])
print("Gauge polynomial and 108 rigid color/polarization tests passed.")
