#!/usr/bin/env python3
"""Check all coefficients of the two Bose-symmetric outgoing color tensors."""
from itertools import product
from sympy import LeviCivita as C, Rational

colors=(1,2,3)
delta=lambda i,j: int(i==j)

def gluino_square(I,c,d,e):
    return delta(I,c)*delta(d,e)

def curvature_contraction(I,c,d,e):
    return Rational(1,2)*(delta(I,d)*delta(c,e)+delta(I,e)*delta(c,d))

def gluino_exchange(t,I,Cc,D,E):
    return sum(t(I,c,d,E)*C(c,Cc,u)*C(d,D,u) +
               t(I,c,D,d)*C(c,Cc,u)*C(d,E,u)
               for c,d,u in product(colors,repeat=3))

def curvature_exchange(t,I,Cc,D,E):
    return sum(t(I,Cc,d,e)*C(d,D,u)*C(e,E,u)
               for d,e,u in product(colors,repeat=3))

def main():
    s,t=gluino_square,curvature_contraction
    for indices in product(colors,repeat=4):
        sv,tv=s(*indices),t(*indices)
        assert gluino_exchange(s,*indices)==0
        assert gluino_exchange(t,*indices)==3*tv-sv
        assert curvature_exchange(s,*indices)==2*sv
        assert curvature_exchange(t,*indices)==sv-tv
    print("324 exact color checks passed.")

if __name__=="__main__":
    main()
