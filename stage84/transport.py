"""Finite-scale contact homotopy and a square with nonconstant curvature."""

from math import factorial, comb
from fractions import Fraction as Q

import sympy as s
from gauge import seg, q2, t, r
from lines import Q as momenta


def gaussian():
    d, m, _, _, P, B, R = next(seg("chiral"))
    n = s.I * s.sqrt(2)
    assert d["names"][0] == "phi" and d["names"][4] == "bar_phi"
    assert m[2, 0] == -n and m[:, 4].is_zero_matrix
    assert P[4, 0] == 1 - t and R[4, 0] == 1
    assert s.expand(B[4, 2] + n * q2 / 2) == 0
    assert B[:5, :5].xreplace({p: 0 for p in momenta}).is_zero_matrix
    # Scalar tower, remove hbar/(16 pi^2 L^(m+1)) on each entry.
    for j in range(31):
        ordinary = -Q(factorial(j + 1), j + 1)
        endpoint = factorial(j + 1)
        diagonal = -n * (-n / 2) * (-Q(factorial(j + 2), j + 1))
        assert -ordinary + endpoint == diagonal
    print("31 Laplacian insertions: finite-scale boundary = (m+2) m!")

    # Evaluate each Wick pairing directly and then integrate in the path.
    count = 0
    for a in range(10):
        for b in range(10):
            for power in range(1, min(a, b) + 1):
                # product of the two heat tangents on the unvaried input
                scalar = comb(a, power) * comb(b, power) * factorial(power)
                composed = 0
                boundary = 0
                for j in range(power + 1):
                    z = power - j
                    composed += (
                        (-1) ** power
                        * comb(a, j)
                        * comb(b, j)
                        * factorial(j)
                        * comb(a - j, z)
                        * comb(b - j, z)
                        * factorial(z)
                    )
                    if j == power:
                        continue
                    # Variation of a phi, B-pair with a bar_phi, j
                    # ordinary pairs and z-1 pairs from endpoint transport.
                    boundary += (
                        2
                        * a
                        * b
                        * Q((-1) ** (power - 1), power)
                        * comb(a - 1, j)
                        * comb(b - 1, j)
                        * factorial(j)
                        * comb(a - 1 - j, z - 1)
                        * comb(b - 1 - j, z - 1)
                        * factorial(z - 1)
                    )
                assert -composed == boundary == -((-2) ** power) * scalar
                count += 1
    print(count, "nonconstant scalar contact coefficients through degree (9,9): exact")


def curvature():
    # 2 even and 2 odd slots. s0 e0 = f0, s0 f1 = e1.
    # An r-dependent conjugation and a t-transport path.
    d = s.zeros(4)
    d[2, 0] = d[1, 3] = 1
    h = s.zeros(4)
    h[0, 2] = h[3, 1] = 1
    h[3, 0] = 2
    h[1, 2] = 3
    B = d * h + h * d
    assert d * d == s.zeros(4) and B != s.eye(4)
    # Use a nilpotent exact generator with nontrivial off-diagonal blocks.
    h = h - s.Matrix([[0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 1, 0, 0]])
    B = d * h + h * d
    assert B * B == s.zeros(4) and B != s.zeros(4)
    I4 = s.eye(4)
    E = s.zeros(4)
    E[0, 1], E[2, 3] = 1, -1

    def U(a, b):
        return I4 + a * b * E

    def S(a, b):
        return U(a, b) * d * U(-a, b)

    def path(a, b, c):
        return U(a, b) * (I4 - a**2 * (b - c) * B) * U(-a, c)

    ut = -r * E + U(r, t) * r**2 * B * U(-r, t)
    ur = -t * E
    v = -2 * r * U(r, t) * h * U(-r, t)

    def zero(matrix):
        assert not matrix.applyfunc(s.expand).todok()

    zero(S(r, t) ** 2)
    zero(S(r, t).diff(t) + ut * S(r, t) - S(r, t) * ut)
    zero(S(r, t).diff(r) + ur * S(r, t) - S(r, t) * ur)
    F = ut.diff(r) - ur.diff(t) + ur * ut - ut * ur
    zero(F + S(r, t) * v + v * S(r, t))
    assert F.subs({t: 0, r: 1}).todok()
    zero(path(r, t, 0).diff(t) + ut * path(r, t, 0))
    integrand = U(1, 1) * U(-r, 1) * path(r, 1, t) * v * path(r, t, 0)
    H = integrand.applyfunc(lambda x: s.integrate(s.expand(x), (t, 0, 1), (r, 0, 1)))
    delta = path(1, 1, 0) - U(1, 1) * path(0, 1, 0)
    assert delta.todok()
    zero(delta - S(1, 1) * H - H * d)
    print(
        "two paths: nonzero curvature and endpoint change cancel against the transported degree-two component"
    )


if __name__ == "__main__":
    gaussian()
    curvature()
