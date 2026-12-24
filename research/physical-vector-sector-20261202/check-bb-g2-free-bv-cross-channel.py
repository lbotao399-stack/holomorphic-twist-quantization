#!/usr/bin/env python3
"""Exact fixed-BMHV regression across three independently integrated bb rows."""
from pathlib import Path
import json
import sympy as S
from importlib.machinery import SourceFileLoader
H=Path(__file__).resolve().parent
pinned=H/"bmhv-replay-engine"/"stage25"/"conventions.py"
if not pinned.is_file():pinned=H.parents[1]/"stage25"/"conventions.py"
C=SourceFileLoader("pinned_majorana",str(pinned)).load_module()
I=S.I
p,q,V=(S.symbols(f"{k}:4") for k in ("p","q","V"))
L=S.symbols("lb1 lb2")
t=S.symbols("t")
def a(v):return v[0]+I*v[3]
def b(v):return v[1]-I*v[2]
def f(k,v):return b(k)*a(v)-a(k)*b(v)
zero=lambda x:S.expand(x)==0
def get(name):return json.loads((H/"out"/(name+".json")).read_text())
row=lambda v:S.expand(sum(x*l for x,l in zip(v,L)))
euler=I*sum((x*C.C4*g for x,g in zip(p,C.GAMMA)),S.zeros(4))
physical_euler=-row(euler[C.L_MINUS,2:])
E=lambda k: b(k)*L[0]+I*a(k)*L[1]
assert zero(physical_euler+E(p))
rigid=S.Matrix.vstack(*(I*C.XI4.T*C.C4*g for g in C.GAMMA))
rigidV=tuple(rigid*S.Matrix([0,0,*L]))
assert rigid[:,:2]==S.zeros(4,2)
# Direct auxiliary and shifted gauge-fixing rigid vertices also have no
# undotted gluino slot; no extra free rigid lambda-minus antifield variation.
assert all((-C.XI4.T*C.C4*C.G5*g)[:,:2]==S.zeros(1,2) for g in C.GAMMA)
assert all((C.XI4.T*C.C4*g)[:,:2]==S.zeros(1,2) for g in C.GAMMA)
field=(I/12)*(E(p)*f(p,V)+2*E(p)*f(q,V)+6*E(q)*f(q,V))
receipt=get("bb-g2-fields-generic")["comparison_rows"]
assert len(receipt)==8
for entry in receipt:
    spin,mu=entry["dotted_spin"]-1, entry["vector_cartesian_component"]
    assert zero(S.expand(field).coeff(L[spin]).diff(V[mu])+S.sympify(entry["marked_engine"])/4)
ghost_results=get("bb-g2-marked-mixed-ghost-antifield")["results"]
marked=[sum(S.sympify(k["signed_engine_finite"]) for k in r["packets"]) for r in ghost_results]
assert [marked[i] for i in (0,2,3)]==[0]*3
# The ghost is now at momentum q, while the antifield is at p.
# Swapping labels does not swap their Grassmann order.
mixed=S.expand(marked[1].xreplace(dict(zip(p+q,q+p)))/4)
longitudinal=S.expand(field.xreplace(dict(zip(V,[I*x for x in q]))))
assert not zero(longitudinal) and zero(longitudinal-mixed*physical_euler)
# s0 acting on the antifield to the right of the odd gauge ghost
# supplies the minus sign in the second term.
assert zero(longitudinal+(-mixed*physical_euler))

# Expand the three projections of the pointwise primitive
# t*(V_b partial_a lambda^dd- - V_a partial_b lambda^dd-)/12,
# without an integration by parts at the insertion.
p_primitive_field=S.expand((b(V)*I*a(p)-a(V)*I*b(p))*physical_euler/12)
p_primitive_ghost=S.expand((b([I*x for x in q])*I*a(p)-a([I*x for x in q])*I*b(p))/12)
p_primitive_rigid=S.expand((b(rigidV)*I*a(q)-a(rigidV)*I*b(q))/12)
assert zero(p_primitive_field-I*E(p)*f(p,V)/12)
assert zero(p_primitive_ghost-mixed)
assert zero(p_primitive_rigid+E(q)/6) and not zero(p_primitive_rigid)
minus=get("bb-g2-marked-minus-antifield-ward")["literal_bb_physical_antifield_marked_sum"]
assert len(minus)==4 and list(map(S.sympify,minus[:2]))==[0,0]
rigid_fixed=row(list(map(S.sympify,minus[2:])))
assert zero(rigid_fixed-(-E(p)/3+5*E(q)/6))
assert zero(rigid_fixed-p_primitive_rigid-(-E(p)/3+E(q)))
assert zero((field-p_primitive_field).xreplace(dict(zip(V,[I*v for v in q]))))
print("Eight field coefficients, ghost-first Ward sign, and the rigid companion verified.")
print("The pinned BMHV source is unchanged.")
