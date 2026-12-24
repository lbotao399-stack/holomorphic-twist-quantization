#!/usr/bin/env python3
"""Check one off-shell neutral longitudinal ordinary-pole coefficient."""
import importlib.util
import json
from pathlib import Path
import sys
import sympy as S

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("anti_check",d/"check-open-derivative-antifield-incoming.py")
A=importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
O=A.O

def read(s):
    return json.loads(Path(s).read_text())

if len(sys.argv) not in (5,6):
    raise SystemExit("usage: field-taylor lambda-antifield-incoming outgoing-rigid outgoing-gauge [field-simplex]")
field=read(sys.argv[1])
if len(sys.argv)==6:
    assert field==read(sys.argv[5])
plain=sum(map(S.sympify,field["partial"].values()))
connection=sum(map(S.sympify,field["connection"].values()))
assert (plain,connection)==(1,-S.Rational(7,2))
q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
l,v1,v2=[A.LEGS[j][key] for j,key in enumerate(("L","V","V"))]
a,b,c=S.symbols("gluino_momentum first_vector_momentum second_vector_momentum")
sub=dict.fromkeys((*q,*p1,*p2,*l,*v1,*v2),0)
sub.update({q[1]:a,p1[0]:b,p2[1]:c,l[2]:1,v1[0]:b,v2[0]:1})
def projection(table):
    return O.su2(O.unpack_table(table),(1,2,3,3,3))
anti=projection(read(sys.argv[2])).xreplace({A.LEGS[0]["D"]:A.equation()})
anti=S.expand(anti.xreplace(sub))/(a*b*c)
rigid=S.expand(projection(read(sys.argv[3])).xreplace(sub))/(a*b*c)
gauge=S.expand(projection(read(sys.argv[4])).xreplace(sub))/(a*b*c)
assert (anti,rigid,gauge)==(S.Rational(7,4),-S.Rational(1,2),-S.Rational(1,4))
assert plain+connection+anti==rigid+gauge
print(f"Incoming: {plain} + ({connection}) + {anti} = {plain+connection+anti}; outgoing: {rigid} + ({gauge}) = {rigid+gauge}")
print("Exact ordinary-pole match in the neutral off-shell longitudinal coefficient.")
