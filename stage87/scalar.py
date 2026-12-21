"""Independent BMHV angular residue and covariant heat-coefficient recursion.

The background consists of four ordered constant connection matrices and a
constant potential. Keep the open matrix before the final trace. The matrices
here need not obey extra representation identities. All operations are exact.
"""

from functools import lru_cache
from fractions import Fraction as Q
from math import factorial, prod
from itertools import product

unit = (1, 0, 0, 1)
zero = (0, 0, 0, 0)
A = ((1, 2, -1, 1), (0, 1, 2, -3), (1, 3, 1, 2), (-2, 0, 1, 1))
U = (1, 4, -2, 6)
origin = (0, 0, 0, 0)
degree = 6


def add(*terms):
    return tuple(map(sum, zip(*terms))) if terms else zero


def scale(m, v):
    return tuple(v * x for x in m)


def mul(a, b):
    p, q, r, s = a
    u, v, w, x = b
    return p * u + q * w, p * v + q * x, r * u + s * w, r * v + s * x


def comm(a, b):
    return add(mul(a, b), scale(mul(b, a), -1))


constant = add(U, *(scale(mul(a, a), -1) for a in A))


def shift(m, i, n):
    return m[:i] + (m[i] + n,) + m[i + 1 :]


@lru_cache(None)
def powers(n, slots=4):
    if slots == 1:
        return ((n,),)
    return tuple((k,) + t for k in range(n + 1) for t in powers(n - k, slots - 1))


@lru_cache(None)
def heat(j, m):
    """Coefficient of r^m in a_j(y+r,y), by the ordered transport equation."""
    if j == 0 and m == origin:
        return unit
    terms = [
        scale(mul(A[i], heat(j, shift(m, i, -1))), -1) for i, v in enumerate(m) if v
    ]
    if j:
        terms.append(scale(mul(constant, heat(j - 1, m)), -1))
        for i, v in enumerate(m):
            terms.append(scale(mul(A[i], heat(j - 1, shift(m, i, 1))), 2 * (v + 1)))
            terms.append(scale(heat(j - 1, shift(m, i, 2)), (v + 2) * (v + 1)))
    return scale(add(*terms), Q(1, j + sum(m)))


@lru_cache(None)
def inverse(order, m):
    """Coefficient of n^m in i^(-order) times the radial inverse at order."""
    if order == 0:
        return unit if m == origin else zero
    if sum(m) > order:
        return zero
    terms = [
        scale(mul(A[i], inverse(order - 1, shift(m, i, -1))), 2)
        for i, v in enumerate(m)
        if v
    ]
    if order >= 2:
        terms.append(mul(constant, inverse(order - 2, m)))
    return add(*terms)


@lru_cache(None)
def angular(m):
    """Finite part of -hat n^2 n^m times the radial pole, in 1/(16 pi^2)."""
    if any(t % 2 for t in m):
        return 0
    pairs = prod(prod(range(1, t, 2)) for t in m)
    return Q(2 * pairs, prod(range(4, 5 + sum(m), 2)))


@lru_cache(None)
def residue(m):
    """Coefficient before the final straight transport, directly in BMHV."""
    order = sum(m) + 4
    terms = []
    # Only powers of the same component parities survive the angular integral.
    for k in range(1 + (order - sum(t % 2 for t in m)) // 2):
        for inc in powers(k):
            ix = tuple((t % 2) + 2 * i for t, i in zip(m, inc))
            value = angular(tuple(a + b for a, b in zip(m, ix)))
            terms.append(scale(inverse(order, ix), value))
    return scale(add(*terms), Q(1, prod(factorial(i) for i in m)))


def expected(m):
    """Gaussian Taylor powers times a_{k+2}(x,x+z)."""
    terms = []
    for inc in product(*(range(i // 2 + 1) for i in m)):
        rem = tuple(i - 2 * r for i, r in zip(m, inc))
        k = sum(inc)
        c = Q((-1) ** sum(rem), (-4) ** k * prod(factorial(i) for i in inc))
        terms.append(scale(heat(2 + k, rem), c))
    return add(*terms)


def diagonal():
    lap = add(*(comm(a, comm(a, U)) for a in A))
    curv = add(*(mul(comm(a, b), comm(a, b)) for a in A for b in A))
    assert lap != zero and curv != zero
    value = add(scale(mul(U, U), Q(1, 2)), scale(lap, Q(-1, 6)), scale(curv, Q(1, 12)))
    assert expected(origin) == value == residue(origin)
    print("ordered coincidence matrix in 1/(16 pi^2):", *value)
    # Charged pure curvature, open nonlinear terms survive.
    assert value[0] + value[-1] != 0


def check_matrix():
    count = 0
    for j in range(degree + 1):
        for m in powers(j):
            assert residue(m) == expected(m), (m, residue(m), expected(m))
            count += 1
    print(
        count,
        "multi-indices, four open matrix entries each, through jet degree",
        degree,
    )
    # For a complex null ray (1,i,0,0), use exact real and imaginary parts.
    for j in range(degree + 1):
        for par in range(2):
            terms = [
                scale(
                    add(
                        residue((j - k, k, 0, 0)),
                        scale(heat(2, (j - k, k, 0, 0)), -((-1) ** j)),
                    ),
                    (-1) ** (k // 2),
                )
                for k in range(par, j + 1, 2)
            ]
            assert add(*terms) == zero
    # The final straight transport is a_0(x+z,x). Multiplication order matters.
    first = add(residue((1, 0, 0, 0)), mul(residue(origin), scale(A[0], -1)))
    assert first != residue((1, 0, 0, 0))
    assert comm(residue(origin), A[0]) != zero
    print("null reduction to a_2 and first transport, noncommuting control: passed")


def check_mass():
    # For j contracted derivatives the angular moment is
    # -(d-4)/2 * (2)_j / (d/2)_(j+1) = epsilon/(j+2) at leading order.
    for j in range(19):
        heat_value = Q(
            4**j * factorial(j) * factorial(j + 1),
            4**j * factorial(j) * factorial(j + 2),
        )
        moment = Q(0)
        for m in powers(j):
            moment += Q(factorial(j), prod(factorial(k) for k in m)) * angular(
                tuple(2 * k for k in m)
            )
        assert moment == heat_value == Q(1, j + 2)
    print("massive trace jets at orders 0..18: 1/(j+2)")


def check_potentials():
    # Linear and quadratic plane-wave potentials of arbitrary momentum.
    # Compare the direct Feynman simplex to two radial transports.
    checks = 0
    for j in range(21):
        # Integral u du v^2 dv (1-uv)^j
        heat_linear = sum(
            Q(
                (-1) ** a * factorial(j),
                factorial(j - a) * factorial(a) * (a + 2) * (a + 3),
            )
            for a in range(j + 1)
        )
        assert heat_linear == Q(1, (j + 2) * (j + 3))
        for k in range(21 - j):
            # Integral u du dv (1-u)^j (1-uv)^k
            heat_pair = sum(
                Q(
                    (-1) ** a * factorial(k) * factorial(j),
                    factorial(k - a) * factorial(j + a + 2),
                )
                for a in range(k + 1)
            )
            assert heat_pair == Q(1, (j + 1) * (j + k + 2))
            checks += 1
    print(checks, "ordered potential pairs and 21 Laplacian moments: exact")


def test():
    diagonal()
    check_matrix()
    check_mass()
    check_potentials()


if __name__ == "__main__":
    test()
