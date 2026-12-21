"""Two iterated finite parts. Endpoints, numerators and primitive values are exact.

For (a,b,c,d), integrate x^a y^b / ((x+y)^c (1+x+y)^d), first y,
then x. Keep a common ordering on overlapping rectangles.
"""

from collections import defaultdict
from functools import cache
from math import comb, gcd

import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

H = QQ(1, 2)
zero, one = QQ.zero, QQ.one
primes = (2, 3, 5, 7, 11, 13, 17)
args = tuple(
    QQ(i, j) for j in range(3, 19) for i in range(1, (j + 1) // 2) if gcd(i, j) == 1
)
K, Pi2, *basis = ring(
    "Pi2 "
    + " ".join("L" + str(v) for v in primes)
    + " "
    + " ".join(f"D{v.numerator}_{v.denominator}" for v in args),
    QQ,
)
L = dict(zip(primes, basis))
D = dict(zip(args, basis[len(primes) :], strict=True))


def expr(poly):
    return poly.as_expr().xreplace(
        {
            Pi2.as_expr(): sp.pi**2,
            **{v.as_expr(): sp.log(j) for j, v in L.items()},
            **{
                v.as_expr(): sp.polylog(2, sp.Rational(j.numerator, j.denominator))
                for j, v in D.items()
            },
        }
    )


@cache
def log(x):
    # At the lower endpoint log(0) denotes its zero constant coefficient.
    if not x:
        return K.zero
    assert x > 0
    out = K.zero
    for p in primes:
        while x.numerator % p == 0:
            x /= p
            out += L[p]
        while x.denominator % p == 0:
            x *= p
            out -= L[p]
    assert x == 1, x
    return out


@cache
def dilog(x):
    assert x <= 1
    if x < 0:
        return -dilog(x / (x - 1)) - log(1 - x) ** 2 / 2
    if x == 0:
        return K.zero
    if x == 1:
        return Pi2 / 6
    if x == H:
        return Pi2 / 12 - L[2] ** 2 / 2
    if x > H:
        return Pi2 / 6 - log(x) * log(1 - x) - dilog(1 - x)
    return D[x]


@cache
def monomial(n, t, X):
    if n == -1:
        return log(X + t) - log(t)
    return K(((X + t) ** (n + 1) - (t ** (n + 1) if t else 0)) / (n + 1))


def bin(n, i):
    return (-1) ** i * comb(-n + i - 1, i) if n < 0 else (comb(n, i) if n >= i else 0)


def series(factors, m):
    coeffs = [one] + [zero] * m
    for a, b, n in factors:
        poly = [bin(n, j) * a ** (n - j) * b**j for j in range(m + 1)]
        coeffs = [
            sum(poly[k] * coeffs[i - k] for k in range(i + 1)) for i in range(m + 1)
        ]
    return coeffs


def product(*factors):
    result = defaultdict(int)
    for h, n in factors:
        result[h] += n
    return tuple(sorted((h, n) for h, n in result.items() if n))


@cache
def decompose(factors):
    """Principal parts at every pole and polynomial part at infinity."""
    ans = []
    for t, n in factors:
        if n >= 0:
            continue
        v = series([(s - t, one, m) for s, m in factors if s != t], -n - 1)
        ans.extend((c, t, n + j) for j, c in enumerate(v) if c)
    degree = sum(m for s, m in factors)
    if degree >= 0:
        v = series([(one, s, m) for s, m in factors], degree)
        ans.extend((c, zero, degree - j) for j, c in enumerate(v) if c)
    return tuple(ans)


@cache
def primitive(n, t, X, s=None):
    """Integral of (x+t)^n with optional log(x+s) from zero to X."""
    if s is None:
        return monomial(n, t, X)
    if n == -1:

        def end(x):
            v = x + t
            if s == t:
                return log(v) ** 2 / 2
            if s > t:
                return log(s - t) * log(v) - dilog(-v / (s - t))
            return log(v) ** 2 / 2 + dilog((t - s) / v)

        return end(X) - end(zero)
    a = n + 1
    res = (X + t) ** a * log(X + s)
    if t:
        res -= t**a * log(s)
    elif a < 0 and s:
        res -= K(QQ((-1) ** (-a - 1), -a) * s**a)
    return (res - rat(product((t, a), (s, -1)), X)) / a


@cache
def rat(factors, X, s=None):
    return sum((c * primitive(n, t, X, s) for c, t, n in decompose(factors)), K.zero)


@cache
def inner(a, b, h, m, X, Y):
    """Integrate x^a y^b (x+y+h)^m on the rectangle."""

    def J(i, j=0, s=None):
        return rat(product((zero, a), (h, i), (h + Y, j)), X, s)

    if b == -1:
        if m >= 0:
            return log(Y) * J(m) + sum(
                (bin(m, j) * Y**j * J(m - j) / j for j in range(1, m + 1)), K.zero
            )
        return (
            log(Y) * J(m)
            + J(m, s=h)
            - J(m, s=h + Y)
            - sum(((J(m + j, -j) - J(m)) / (-j) for j in range(1, -m)), K.zero)
        )
    assert b >= 0
    ans = K.zero
    for i in range(b + 1):
        e = m + i + 1
        v = (J(b - i, e) - J(b - i + e)) / e if e else J(b - i, s=h + Y) - J(b - i, s=h)
        ans += (-1) ** (b - i) * comb(b, i) * v
    return ans


@cache
def box(a, b, c, d, X, Y):
    assert a >= -1 and b >= -1
    return sum(
        (
            coef * inner(a, b, h, n, X, Y)
            for coef, h, n in decompose(product((zero, -c), (one, -d)))
        ),
        K.zero,
    )


@cache
def face(a, d, X):
    """Single radial integral on a logarithmic face."""
    return rat(product((zero, a), (one, -d)), X)
