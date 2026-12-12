#!/usr/bin/env python3
"""Exact Cartan-projected BV and finite outgoing-mixing checks."""
import itertools
import sympy as S
import lib36 as L

N = range(1, 4)
I = S.I
eps = S.LeviCivita


def tree_color(A, B, c, d, e):
    return eps(A, c, d)*int(B==e) - eps(B, c, d)*int(A==e)


def exchange_color(A, B, C, D, E):
    # First sum acts on the gaugino and first curvature, second on the
    # gaugino and second curvature. Use an ordered curvature pair.
    return (
        sum(tree_color(A, B, c, d, E)*eps(c, C, u)*eps(d, D, u)
            for c, d, u in itertools.product(N, repeat=3)),
        sum(tree_color(A, B, c, D, e)*eps(c, C, u)*eps(e, E, u)
            for c, e, u in itertools.product(N, repeat=3)),
    )


def check_fixed_jet():
    """Null momentum polarization, Q lambda and Q V in the pinned engine."""
    cv = L.MD.CV
    v = S.Matrix([r[0] for r in L.MINV_Q])
    p = S.Matrix([r[1] for r in L.MINV_Q])
    lam = S.Matrix([0,0,1,0])
    assert v.dot(p)==p.dot(p)==0
    F = p*v.T-v*p.T
    S_F = sum(((cv.GAMMA[m]*cv.GAMMA[n]-cv.GAMMA[n]*cv.GAMMA[m])*F[m,n]/4
               for m,n in itertools.product(range(4),repeat=2)), S.zeros(4))
    assert S_F * cv.XI4 == S.zeros(4,1)
    QV = S.Matrix([(I*cv.XI4.T*cv.C4*gm*lam)[0] for gm in cv.GAMMA])
    assert QV == -2*v
    assert p.dot(QV)==0
    # QV is a constant Cartan-mode vector and is locally ∂(QV · x).


def main():
    check_fixed_jet()
    a,b,g=S.symbols("a b g")
    color = exchange_color(1,2,3,3,3)
    assert color == (0,2)
    assert exchange_color(2,1,3,3,3) == (0,-2)
    assert tree_color(1,2,3,3,3) == 0
    coeff = S.expand(S.Rational(1,2)*g*2*(-I*a)*(-I*b)*sum(color))
    assert coeff == -2*g*a*b
    # R contains the factor g²/(4π)². The two terms now have identical units.
    # s'_1 = s_1 + s_0 R - R s_0 with R=-4 times the color exchange.
    assert S.expand(8*g*a*b - (-4)*coeff) == 0
    print("Cartan fixed jet, color exchange (0, 2), and finite output cancellation verified.")


if __name__ == "__main__":
    main()
