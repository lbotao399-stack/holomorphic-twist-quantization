"""One W and one Wbar. All rational factors before i**jets/(16*pi**2)**n.

The dictionary key is the exponent tuple in P^2,Q^2,(P+Q)^2,P1,P2,Q1,Q2.
P enters the chiral vertex, Q the antichiral one. Entries are ordered by loop
number externally. The kernel includes no 1/h! for the unlabelled scalar
lines between vertices. The acted-on input scalars are labelled.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, prod


@lru_cache(None)
def harmonic(k):
    assert k >= 0
    return sum((F(1, i) for i in range(1, k + 1)), F(0))


def partitions(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield i, j, n - i - j, comb(n, i) * comb(n - i, j)


@lru_cache(None)
def jets(scalars, fermion):
    # u=1-v-w. The two momenta in each dotted component are
    # (u+v)P+uQ for the scalar bundle and wP+(v+w)Q for the auxiliary line.
    z = {(0,) * 7: 1}
    for pos, count in enumerate(scalars + fermion):
        dot = pos % 2
        terms = (
            [(0, 3 + dot), (1, 3 + dot), (0, 5 + dot)]
            if pos < 2
            else [(2, 3 + dot), (1, 5 + dot), (2, 5 + dot)]
        )
        for _ in range(count):
            new = defaultdict(int)
            for key, c in z.items():
                for t, x in terms:
                    p = list(key)
                    p[t] += 1
                    p[x] += 1
                    new[tuple(p)] += c
            z = new
    return z


def bundle(degrees):
    """Constant and logarithmic derivative of the regular gamma quotient."""
    m = len(degrees)
    s = sum(degrees) + m - 1
    return F(prod(map(fac, degrees)), fac(s)), (
        m * harmonic(s) - sum(map(harmonic, degrees))
    )


def moment(m, h, logs, u, v, w):
    """The epsilon**-1 and epsilon**0 coefficients after proper subtractions."""
    a = 2 - m + w
    b = 2 - h + v
    total = a + b + u
    assert a + b >= 2 and u >= 0
    if a > 0 and b > 0:
        return F(0), F(fac(u) * fac(a - 1) * fac(b - 1), fac(total))
    cm, ch = logs
    if b <= 0:
        a, b, m, h, cm, ch = b, a, h, m, ch, cm
    assert a <= 0 and b > 0 and m > 1
    residue = F((-1) ** (-a) * fac(u) * fac(b - 1), fac(-a) * fac(total))
    finite = harmonic(-a) - harmonic(total)
    cross = harmonic(b - 1) - harmonic(total)
    return -residue / h, residue * (
        finite + cm / (m - 1) - ch / h - F(h - 1, h) * cross
    )


def kernel(scalars, fermion, h, *, pole=False):
    """Argument example: ((1,0),(0,1)), (0,0), 2 for three loops."""
    m = len(scalars)
    if min(m, h) < 1 or any(len(x) != 2 or min(x) < 0 for x in (*scalars, fermion)):
        raise ValueError("one or more scalar lines on both sides and nonnegative jets")
    n = m + h - 1
    cm, lm = bundle(tuple(map(sum, scalars)))
    ch, lh = bundle((0,) * h)
    factor = F((-1) ** (n - 1), fac(n)) * cm * ch
    inputs = tuple(map(sum, zip(*scalars)))
    out = defaultdict(F)
    for (i, j, k, mult), (key, coeff) in product(
        partitions(n - 1), jets(inputs, tuple(fermion)).items()
    ):
        # (v w P^2 + u v Q^2 + u w (P+Q)^2)**(n-1)
        u, v, w = key[:3]
        numbers = moment(m, h, (lm, lh), u + j + k, v + i + j, w + i + k)
        out[(i, j, k) + key[3:]] += factor * mult * coeff * numbers[0 if pole else 1]
    return {x: y for x, y in sorted(out.items()) if y}


def const_bar(scalars, fermion):
    """Only the Q=0 channels of the kernel with h=1, after S^2=P^2."""
    m = len(scalars)
    d = sum(map(sum, scalars))
    return F(
        (-1) ** (m - 1) * (m + d) * prod(map(fac, map(sum, (*scalars, fermion)))),
        fac(m) * fac(m + d + sum(fermion) + 1),
    )
