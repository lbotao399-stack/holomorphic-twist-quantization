#!/usr/bin/env python3
"""Independently pinch the repeated route, retaining its dimensional remainder."""
from collections import Counter

import numpy as np
import sympy as S

T = __import__("replay-open-derivative-g2-incoming-vector-antifield")
ELL = S.symbols("l:4")


def check(raw):
    n = 0
    for route in sorted({route for route,_ in raw}):
        powers = Counter(route)
        repeated, = (x for x,count in powers.items() if count == 2)
        poly = S.Poly.from_dict({k:v for (r,k),v in raw.items() if r==route}, ELL, domain=S.QQ_I)
        barred_norm = S.Poly(sum((a+b)**2 for a,b in zip(ELL,repeated)), *ELL,domain=S.QQ_I)
        quotient, remainder = poly.div(barred_norm)
        assert not remainder and quotient.total_degree() <= 3
        # Full denominator = barred norm + hat norm. At nonexceptional
        # momenta the explicit hat norm has no IR pole: the numerator
        # vanishes at least quadratically at the repeated soft route.
        # Its UV residue uses only rank two of the shifted quotient.
        # The mean simplex shift has the normalized weights (1,2,1)/4.
        mean = tuple(sum(n*x[j] for x,n in powers.items())/S.Integer(4) for j in range(4))
        shifted = quotient.as_expr().subs(dict(zip(ELL,(e-m for e,m in zip(ELL,mean)))),simultaneous=True)
        coeff = S.Poly(shifted,*ELL)
        quadratic_trace = sum(coeff.coeff_monomial(e**2) for e in ELL)
        # (d-4)/(d(d+2)) divided by epsilon is -1/12.
        hat = -quadratic_trace/12
        assert hat == 0
        expected = T.P.F.reduce(tuple(powers),quotient.terms())
        repeated_direct = T.P.F.reduce(route,poly.terms())
        assert expected[0]==repeated_direct[0]==0
        assert S.expand(repeated_direct[1]-expected[1]+hat)==0
        n += 1
    return n


if __name__=="__main__":
    q = np.array((1,0,2,1))
    v = np.array((1,0,0,0))
    c = dict(zip("ABCD",(1,2,2,1)))
    for p in ((2,1,0,-1),(1,-1,1,3)):
        for spin in (2,3):
            lam = np.eye(4,dtype=int)[spin]
            raw,_ = T.wick((p,tuple(q)),(lam,-int(q@q)*v+q*int(q@v)),c,"Vd")
            assert check(raw) == 2
            print("Independent exact pinch and dimensional remainder:",p,spin,flush=True)
