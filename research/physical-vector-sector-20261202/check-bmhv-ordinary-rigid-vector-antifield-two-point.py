#!/usr/bin/env python3
"""Direct rigid-vector-antifield bulk two-point pole and finite factor."""
import sympy as S
import lib36 as L
from run_ff import gg

ext=[("Vd",(1,0),"A"),("L",(-1,0),"B")]
mix=L.MD.mixing()
# The only one-loop 1PI topology has a gauge vector-antifield vertex,
# one gauge-gaugino vertex and one quadratic shifted-gauge mixing.
tab=L.run_family(L.v_dd_vertex(),[[gg,mix],[mix,gg]],ext,1,0)
assert len(tab)==4
l=L.LEGS[1]["L"]
v=L.LEGS[0]["Vd"]
pole=-l[2]*v[3]+l[3]*v[2]
assert pole!=0
for label,data in tab.items():
    assert len(data)==1
    color,x=next(iter(data.items()))
    assert color=='[[["A", "x0", "x1"], ["B", "x0", "x1"]], []]'
    b,h=S.sympify(x["pole"]),S.sympify(x["fin"])
    if "mix_bar" in label:
        assert S.expand(b-pole/2)==0 and h==0,(label,b,h)
    else:
        assert "mix_hat" in label
        assert b==0 and S.expand(h+pole/4)==0,(label,b,h)
# The ghost and the gluino on the two sides of the mixing
# carry the same routed momentum. The shifted barred numerator
# splits into a rank-two and a rank-zero term.
x=S.Symbol("x",positive=True)
rank2_pole=S.integrate(2*x,(x,0,1))
rank2_finite=-S.integrate(2*x*S.log(x*(1-x)),(x,0,1))
rank0_finite=S.integrate(1-x,(x,0,1))
assert rank2_pole==1 and rank2_finite==2 and rank0_finite==S.Rational(1,2)
assert rank2_finite+rank0_finite-S.Rational(1,2)==2
print("Rigid vector-antifield pole tensor, common uncontracted color word:",pole)
print("Barred rank-zero finite and explicit hat finite divided by residue: +1/2, -1/2")
print("Ordinary finite divided by residue: 2+log(mu^2/q^2)")
