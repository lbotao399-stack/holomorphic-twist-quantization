"""Primitive tables for the two sorted inverse-time sectors.

Use exact rational multiples of logs and dilogarithms. No quadrature is
used for the values. A jet monomial returns the logarithmic residues on
both outer pairs, the bare square finite part and the dressed answer.
"""

from functools import cache
from math import comb
from sympy import QQ
import sympy as sp
from sympy.polys.rings import ring
from cone import SYMBOLS, P, collect, sectors, jet

K, L2, L3, D2, D3, Pi2 = ring("L2 L3 D2 D3 Pi2", QQ)
H = QQ(1, 2)
T = QQ(3, 2)


def expr(v):
    """Substitute the actual periods only at the end."""
    return v.as_expr().subs(
        dict(
            zip(
                K.symbols,
                (
                    sp.log(2),
                    sp.log(3),
                    sp.polylog(2, -sp.Rational(1, 2)),
                    sp.polylog(2, -sp.Rational(1, 3)),
                    sp.pi**2,
                ),
            )
        )
    )


@cache
def rational(b, k, d):
    """Finite part on [0,1] of t^b (1+t)^(-k) (3+t)^(-d)."""
    assert b >= -1
    if k < 0:
        return rational(b, k + 1, d) + rational(b + 1, k + 1, d)
    if d < 0:
        return 3 * rational(b, k, d + 1) + rational(b + 1, k, d + 1)
    if b == -1:
        if k:
            return rational(-1, k - 1, d) - rational(0, k, d)
        if d:
            return (rational(-1, 0, d - 1) - rational(0, 0, d)) / 3
        return K.zero
    if b > 0:
        if k:
            return rational(b - 1, k - 1, d) - rational(b - 1, k, d)
        if d:
            return rational(b - 1, 0, d - 1) - 3 * rational(b - 1, 0, d)
        return K(QQ(1, b + 1))
    if k and d:
        return (rational(0, k, d - 1) - rational(0, k - 1, d)) / 2
    if k:
        return L2 if k == 1 else K((QQ(2) ** (1 - k) - 1) / (1 - k))
    return 2 * L2 - L3 if d == 1 else K((QQ(4) ** (1 - d) - QQ(3) ** (1 - d)) / (1 - d))


@cache
def logarithmic(b, k):
    """Same finite part with d=0 and numerator log((3+t)/2)."""
    assert b >= -1
    if k < 0:
        return logarithmic(b, k + 1) + logarithmic(b + 1, k + 1)
    if b == -1:
        return logarithmic(-1, k - 1) - logarithmic(0, k) if k else -D3
    if not k:
        return (L2 - rational(b + 1, 0, 1)) / (b + 1)
    if b:
        return logarithmic(b - 1, k - 1) - logarithmic(b - 1, k)
    if k == 1:
        return D2 + Pi2 / 12
    return (L2 * QQ(2) ** (1 - k) - (L3 - L2) - rational(0, k - 1, 1)) / (1 - k)


@cache
def basis(a, b, c, d):
    """r^a t^b / ((1+t)^c (1+r*(1+t))^d), 0<r<1/2 and 0<t<1."""
    out = K.zero
    k = c + a + 1
    for i in range(a + 1):
        e = 1 + i - d
        v = (
            logarithmic(b, k)
            if not e
            else (rational(b, k, -e) * H**e - rational(b, k, 0)) / e
        )
        out += (-1) ** (a - i) * comb(a, i) * v
    return out


@cache
def primitive(e):
    return (L3 - L2) if not e else K((T**e - 1) / e)


@cache
def radial(a, d, logarithm):
    """Integral of r^a/(1+r)^d with optional log r on [0,1/2]."""
    out = K.zero
    for i in range(a + 1):
        e = 1 + i - d
        v = primitive(e)
        if logarithm:
            v *= -L2
            if e == 0:
                v += D2
            elif e > 0:
                v -= sum((primitive(j) for j in range(1, e + 1)), K.zero) / e
            else:
                v += sum((primitive(j) for j in range(e + 1, 1)), K.zero) / e
        out += (-1) ** (a - i) * comb(a, i) * v
    return out


@cache
def lower(angular_power):
    """Integral of z^angular_power log min(z,1-z) on the full unit interval."""

    def piece(j):
        return (-L2 - QQ(1, j + 1)) * H ** (j + 1) / (j + 1)

    return piece(angular_power) + sum(
        (
            (-1) ** j * comb(angular_power, j) * piece(j)
            for j in range(angular_power + 1)
        ),
        K.zero,
    )


def evaluate(section, held):
    ordinary = collect(section)
    fixed = collect(held)
    finite = K.zero
    log = K.zero
    for (a, b, c, d, angular_power), cf in ordinary.items():
        assert angular_power == 0
        finite += basis(a, b, c, d) * cf
        if b == -1:
            log += radial(a, d, False) * cf
            finite += radial(a, d, True) * cf
    face = {}
    for (a, b, c, d, angular_power), cf in fixed.items():
        if b == -1:
            face[angular_power] = (
                face.get(angular_power, K.zero) + radial(a, d, False) * cf
            )
    face = {k: v for k, v in face.items() if v}
    assert log == sum((v / (k + 1) for k, v in face.items()), K.zero)
    outer = sum((lower(k) * v for k, v in face.items()), K.zero)
    return face, log, finite, finite - outer


def integrate(label, f):
    """In order, pair (2,4) long, pair (0,3) long."""
    return tuple(
        evaluate(first, second)
        for first, second in zip(
            sectors(label, f), sectors(label, f, True), strict=True
        )
    )


def total(f):
    return sum((v[3] for lab in SYMBOLS for v in integrate(lab, f)), K.zero)


if __name__ == "__main__":
    import sys

    pol = jet(sys.argv[1:]) if sys.argv[1:] else P.one
    print("input", pol)
    for label in SYMBOLS:
        rows = integrate(label, pol)
        print(label, [r[0] for r in rows], sum(r[3] for r in rows), flush=True)
    print("total", total(pol), flush=True)
