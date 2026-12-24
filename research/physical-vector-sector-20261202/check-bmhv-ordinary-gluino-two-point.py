#!/usr/bin/env python3
"""Direct Majorana self-energy pole and its complete one-loop finite factor."""
import sympy as S
import lib36 as L
from run_ff import gg

# The ordinary two-vertex term has 1/2! relative to a tagged insertion.
ext=[("L",(1,0),"A"),("L",(-1,0),"B")]
tab=L.run_family(gg,[[gg]],ext,1,1,sign=0.5)
p0,p1,m0,m1=L.LEGS[0]["p"]
l0,l1=[L.LEGS[j]["L"] for j in range(2)]
def pair(l,r):
    return -l[2]*r[1]*p1+l[2]*r[0]*m1+l[3]*r[1]*p0-l[3]*r[0]*m0
pole=pair(l0,l1)+pair(l1,l0)
b=0
h=0
assert len(tab)==4
for label,data in tab.items():
    assert len(data)==1
    color,c=next(iter(data.items()))
    assert color=='[[["A", "x0", "x1"], ["B", "x0", "x1"]], []]'
    v=S.nsimplify(c["pole"])
    f=S.nsimplify(c["fin"])
    if "gg_bar,gg_bar" in label:
        assert v==S.expand(pole/2) and f==0,(label,v,f)
        b+=v
    else:
        assert "gg_hat,gg_hat" in label
        assert v==0 and f==S.expand(-pole/2),(label,v,f)
        h+=f
assert S.expand(b-pole)==S.expand(h+pole)==0
# No angular d-dependent factor: only the rank-zero shifted coefficient
# of the linear numerator survives. The Feynman weight is x or 1-x.
x=S.Symbol("x",positive=True)
w=S.integrate(x,(x,0,1))
c=-S.integrate(x*S.log(x),(x,0,1))-S.integrate((1-x)*S.log(x),(x,0,1))
assert c/w==2 and w==S.Rational(1,2)
assert -S.integrate(x*S.log(x*(1-x)),(x,0,1))==1
print("Barred pole tensor, common uncontracted color word:",pole)
print("Explicit hat contribution divided by barred residue: -1")
print("Ordinary finite divided by residue: 1+log(mu^2/q^2)")
