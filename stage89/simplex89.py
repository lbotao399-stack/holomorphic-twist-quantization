"""One-loop heat tangent. J is the full two-slot scalar polynomial in the
first incoming plus symbol q, after substituting total minus q on slot two.
p and k are the outgoing plus symbols at the first and second Hessians.
Names follow README. Colour and field factors are kept outside.
"""

from functools import lru_cache
from math import comb, factorial
import sympy as s

q = s.symbols("x y")
p = s.symbols("a0 b0")
k = s.symbols("a1 b1")
total = tuple(a + b for a, b in zip(p, k))
shifts = ((s.S.Zero, s.S.Zero), p, total)
u, v = s.symbols("_u _v")
half = s.Rational(1, 2)
log = s.log(s.Rational(3, 2))


def at(J, point):
    return s.sympify(J).xreplace(dict(zip(q, point, strict=True)))


@lru_cache(None)
def power(n, m):
    """Integral of x**n/(1+x)**m for x from zero to 1/2."""

    def piece(h):
        return log if h == 0 else ((1 + half) ** h - 1) / h

    return s.expand(
        sum((-1) ** (n - a) * comb(n, a) * piece(a + 1 - m) for a in range(n + 1))
    )


@lru_cache(None)
def side(n, h):
    # h is the exponent of the parameter on the opposite face.
    plain = power(h, 0)
    lg = -(half ** (h + 1) * log - power(h + 1, 1)) / (h + 1)
    return s.expand(
        -plain + 2 * lg - 2 * sum((plain - power(h, m)) / m for m in range(1, n + 2))
    )


@lru_cache(None)
def moment(n, h):
    return s.expand(
        side(n, h) + sum((-1) ** a * comb(h, a) * side(n, a) for a in range(h + 1))
    )


def face(J, j):
    """The subtracted triangle arranged around line j."""
    if j not in range(3):
        raise ValueError(j)
    left, right = [x for a, x in enumerate(shifts) if a != j]
    point = tuple(
        start + u * ((1 - v) * a + v * b - start)
        for start, a, b in zip(shifts[j], left, right)
    )
    poly = s.Poly(at(J, point), u, v)
    return s.expand(sum(value * moment(*deg) for deg, value in poly.terms()))


def simplex(J):
    """Integral over alpha1,alpha2>=0 with sum at most one."""
    point = tuple(u * a + v * b for a, b in zip(p, total))
    poly = s.Poly(at(J, point), u, v)
    return s.expand(
        sum(
            value * s.Rational(factorial(a) * factorial(b), factorial(a + b + 2))
            for (a, b), value in poly.terms()
        )
    )


def scalar(J):
    """The quadratic background in W'' at F, one outgoing momentum p."""
    return s.expand(
        sum(
            value / (a + 1)
            for (a,), value in s.Poly(at(J, tuple(u * x for x in p)), u).terms()
        )
    )


def cut(channel, J=1):
    J = s.sympify(J)
    if channel == "Z":
        return scalar(J) / 2
    if channel == "DY":
        return face(J, 0) / 2
    if channel == "bY":
        return s.I * face(J, 0) / 2
    if channel == "cY":
        return s.expand(s.I * s.sqrt(2) * (face(J, 1) - face(J, 0)) / 4)
    if channel in ("V0", "V1"):
        i = int(channel[1])
        return (-1) ** i * 2 * simplex(J.diff(q[1 - i])) / 3
    raise ValueError(channel)
