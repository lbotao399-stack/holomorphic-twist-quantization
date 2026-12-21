"""Compute logarithmic densities by contracting the short loop first.

The integration and the differentiation are independent of the two-loop
inverse-time reduction. t0..t4 are inner times, inv their inverse sum.
"""

from collections import defaultdict
from functools import cache
from math import comb, factorial, prod
from itertools import product
from sympy import QQ
from sympy.polys.rings import ring

from rectangle import K, log, zero, one

R, *slots = ring("k0 k1 k2 k3 r0 r1 r2 r3 t0 t1 t2 t3 t4 inv", QQ)
k = tuple(slots[:4])
r = tuple(slots[4:8])
t = tuple(slots[8:13])
inv = slots[-1]
origin = (R.zero,) * 4
p = (R.one, R.zero, R.zero, R.zero)
both = (R.one, R.one, R.zero, R.zero)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm(v):
    return v[1] * v[2] - v[0] * v[3]


def D(f, v):
    return f.diff(v[1]).diff(v[2]) - f.diff(v[0]).diff(v[3])


def at(poly, args):
    ans = R.zero
    for powers, coef in poly.items():
        term = R.one * coef
        for a, x in zip(powers, args, strict=True):
            if a:
                term *= x**a
        ans += term
    return ans


@cache
def fixed(m, powers, contact):
    count = len(powers)
    out = K.zero
    for choice in product(*(range(a + 1) for a in powers)):
        deg = m - sum(choice) - count
        value = QQ(
            prod(comb(a, i) * factorial(i) for a, i in zip(powers, choice)),
            factorial(m - 1),
        )
        if deg > 0:
            value *= factorial(deg - 1) * (
                QQ(1, (count + 1) ** deg) - (QQ(1, count**deg) if contact else zero)
            )
            out += K(value)
        else:
            assert deg == 0 and contact, (m, powers, contact)
            out += value * log(QQ(count, count + 1))
    return out


@cache
def harmonic(n):
    return sum((QQ(1, i) for i in range(1, n + 1)), zero)


@cache
def angular(powers):
    """Split into regions labelled by the smallest fraction."""
    n = len(powers)
    norm = QQ(prod(factorial(i) for i in powers), factorial(n - 1 + sum(powers)))
    if n == 1:
        return one, K.zero
    expected = zero
    lower = K.zero
    for pos in range(n):
        for choice in product(
            *(range(d + 1) if i != pos else (0,) for i, d in enumerate(powers))
        ):
            j = sum(powers) - sum(choice)
            m = n - 2 + sum(choice)
            coef = QQ(
                prod(comb(d, b) * factorial(b) for d, b in zip(powers, choice))
                * factorial(j),
                n ** (j + 1) * factorial(j + m + 1),
            )
            expected += coef
            lower += coef * (K(harmonic(j) - harmonic(j + m + 1)) - log(QQ(n)))
    assert norm == expected
    return norm, lower


def direct(h, c, m, f, jet, side):
    a = (0, 3, 4) if h == 1 else (0, 3)
    b = (2, 4) if h == 0 else (2,)
    if side == 0:
        outer = a
        q, other = r, k
        centers = {1: origin, 2: sub(both, r)}
        if h == 0:
            centers[4] = sub(p, r)
    else:
        outer = b
        q, other = k, sub(sub(both, k), r)
        centers = {0: origin, 1: sub(both, r), 3: p}
        if h == 1:
            centers[4] = both
    order = len(outer) - 2 + int(m in outer)
    n = int(h != 3)
    if c in outer or not 0 <= order <= n:
        return K.zero, K.zero
    poly = at(f, (*q, *other)) * at(jet, (*q[:2], *other[:2]))
    beta = tuple(
        sum((t[i] * v[j] for i, v in centers.items()), R.zero) for j in range(4)
    )
    saddle = (*(inv * y for y in beta), *r, *t, inv)
    if n:
        inner = at(D(poly, k), saddle) * inv
        if not order:
            value = inner
        else:
            eta = inv * norm(beta) - sum(
                (t[i] * norm(v) for i, v in centers.items()), R.zero
            )
            value = D(at(poly, saddle) + eta * inner, r)
    else:
        value = at(poly, saddle)
    value *= inv**2
    if m in centers:
        value *= t[m]
    result = defaultdict(lambda: K.zero)
    for powers, v in value.items():
        assert not any(powers[:4]) and not any(powers[8 + i] for i in outer)
        if any(powers[6:8]):
            continue
        n0, n1 = powers[4:6]
        if side == 0 and h != 1 and n1:
            continue
        if side == 1 and (n0 or (h and n1)):
            continue
        integral = fixed(
            powers[-1],
            tuple(powers[8 + i] for i in centers if i != c),
            m is not None and not powers[8 + c],
        )
        for j in range(n0 + 1 if h == 1 and side == 0 else 1):
            d = {i: int(m == i) for i in outer}
            if side == 0:
                d[3] += n0 - j
            if 4 in outer:
                d[4] += j + n1
            result[tuple(d.values())] += v * comb(n0, j) * integral
    res, low = K.zero, K.zero
    for powers, v in result.items():
        avg, weighted = angular(powers)
        res += avg * v
        low += weighted * v
    return res, low
