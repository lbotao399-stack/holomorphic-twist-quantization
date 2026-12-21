"""Exact face integrals for an ordinary subtracted BV cut, any number of edges."""

from functools import lru_cache
from itertools import product
from math import comb, factorial, prod

import sympy as s

q = s.symbols("x y")


@lru_cache(None)
def power(n, h, m):
    """Integral from 0 to 1/n of z^h (1+z)^(-m)."""
    b = s.Rational(n + 1, n)

    def primitive(a):
        return (b**a - 1) / a if a else s.log(b)

    return s.expand(
        sum((-1) ** (h - r) * comb(h, r) * primitive(r - m + 1) for r in range(h + 1))
    )


@lru_cache(None)
def interval(n, h, d):
    # d = radial power of the input monomial, h = folded power of z.
    log = s.log(s.Rational(n + 1, n))
    lg = (power(n, h + 1, 1) - log * s.Rational(1, n ** (h + 1))) / (h + 1)
    return s.expand(
        lg - sum((power(n, h, 0) - power(n, h, j)) / j for j in range(1, n + d))
    )


@lru_cache(None)
def moment(powers):
    n = len(powers)
    if n < 2:
        raise ValueError("at least two integrated lines")
    d = sum(powers)
    # beta_i=z on the sector where beta_i is minimal. For every other l,
    # beta_l=z+(1-n*z)u_l with u on the residual unit simplex.
    result = s.S.Zero
    for i in range(n):
        other = powers[:i] + powers[i + 1 :]
        for b in product(*(range(m + 1) for m in other)):
            m = sum(b)
            w = s.Rational(
                prod(comb(a, k) * factorial(k) for a, k in zip(other, b)),
                factorial(n - 2 + m),
            )
            for k in range(n - 1 + m):
                result += w * (-n) ** k * comb(n - 2 + m, k) * interval(n, d - m + k, d)
    return s.expand(result)


def coordinates(shifts, j):
    if not 0 <= j < len(shifts):
        raise IndexError(j)
    axes = s.symbols(f"_u0:{len(shifts) - 1}")
    other = shifts[:j] + shifts[j + 1 :]
    mean = tuple(
        a + sum(z * (b[i] - a) for z, b in zip(axes, other))
        for i, a in enumerate(shifts[j])
    )
    return axes, dict(zip(q, mean, strict=True))


def integral(J, shifts, j):
    axes, place = coordinates(shifts, j)
    poly = s.Poly(s.sympify(J).xreplace(place), *axes)
    return s.expand(sum(v * moment(tuple(sorted(p))) for p, v in poly.terms()))


def simplex(J, shifts):
    axes, place = coordinates(shifts, 0)
    poly = s.Poly(s.sympify(J).xreplace(place), *axes)
    return s.expand(
        sum(
            v * s.Rational(prod(factorial(i) for i in p), factorial(len(p) + sum(p)))
            for p, v in poly.terms()
        )
    )


def divergence(J, shifts, k):
    # Equivalent to differentiating the uncut heat time t_k.
    return s.expand(
        (len(shifts) - 2) * J
        + sum((x - a) * s.diff(J, x) for x, a in zip(q, shifts[k]))
    )


def reduced(J, shifts, j, k):
    """Antisymmetric pair of cut positions, j first then k."""
    if j == k:
        return s.S.Zero

    def drop(i):
        return shifts[:i] + shifts[i + 1 :]

    return s.expand(
        integral(J, drop(k), j - int(k < j)) - integral(J, drop(j), k - int(j < k))
    )
