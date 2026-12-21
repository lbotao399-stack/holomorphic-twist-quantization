"""Telescoping cut, the two input paths and the first curvature coefficient."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
import sympy as sp
from wilson import A, X, Y, simple
from chain import coef, d, dot, wedge, I, rt, M, N, L, R, get
from rigid import fourth
from wilson import rows, Counter


def cut(n):
    table = dict(zip("CDEF", (L, R, *A)))
    data = defaultdict(int)
    for order in permutations("CDEF"[:n]):
        j, k = sorted((order.index("C"), order.index("D")))
        fs = [table[x] for x in order]
        total = 0
        for a in range(j + 1, k + 1):
            tag = "".join(order[:a]) + "".join(order[a:]).lower()
            value = 2 * (1 if order[j] == "C" else -1) * coef(order, fs, j, a)
            data["".join(order), tag[::-1]] += value
            total += (-1) ** (n - a) * value
        assert (
            sp.expand(
                total
                + 2 * I * rt * wedge(L, R) * sp.prod(dot(d, v) for v in A[: n - 2])
            )
            == 0
        )
    return simple(data)


def moments(m, n, a, b):
    # x'=alpha and x''=beta. a first-slot alpha assignments, b second-slot alpha assignments.
    # t_C^a(1-t_C)^(m-a) t_D^b(1-t_D)^(n-b) on 0<t_D<t_C<1.
    import math

    assert a <= m and b <= n
    return sum(
        (-1) ** (i + j)
        * math.comb(m - a, i)
        * math.comb(n - b, j)
        * Q(1, (b + j + 1) * (a + i + b + j + 2))
        for i in range(m - a + 1)
        for j in range(n - b + 1)
    )


def holonomy():
    from math import comb

    for m in range(11):
        for n in range(11):
            value = sum(
                comb(m, j) * comb(n, k) * moments(m, n, j, k)
                for j in range(m + 1)
                for k in range(n + 1)
            )
            assert value == Q(1, 2)
    print(
        "triangle moments",
        moments(0, 0, 0, 0),
        moments(1, 0, 1, 0),
        moments(0, 1, 0, 1),
        moments(1, 1, 1, 1),
    )
    t = sp.Symbol("t")
    point = tuple(y + t * u for y, u in zip(Y, d))
    area = wedge(Y, X) / 2
    assert sp.expand(wedge(point, d) / 2 - area) == 0
    assert sp.expand(wedge(point, point)) == 0
    # Generator t=i rho of charge +1. The -1 chiral cancels its gauge anomaly.
    assert (-I) ** 3 + I**3 == 0
    first = -2 * I * rt * sp.Rational(1, 2) * (-I) ** 2
    second = -2 * I * rt * sp.Rational(3, 6) * (-I) ** 3 * area
    assert first == I * rt and sp.expand(second - rt * area) == 0
    print(
        "charge +1, curvature coefficient of beta^1 alpha^2 - beta^2 alpha^1",
        sp.cancel(second / (2 * area)),
    )
    # A straight return path contributes the negative for each insertion time.
    r = sp.Symbol("r")
    yback = tuple(x - r * v for x, v in zip(X, d))
    assert sp.expand(wedge(yback, tuple(-x for x in d)) / 2 + area) == 0
    print("direct abelian line, reverse segment cancellation", 0)


if __name__ == "__main__":
    assert (
        sp.expand(
            wedge(M, L) * dot(d, N) - wedge(M, N) * dot(d, L) - wedge(N, L) * dot(d, M)
        )
        == 0
    )
    print("two-spinor identity ok")
    for n in (2, 3, 4):
        source = get("marked", n) if n < 4 else rows(n, Counter(), method=fourth)
        raw = {
            (reg, w): v
            for (fs, s, reg, w), v in source.items()
            if not s and fs[:2] == "LL"
        }
        assert cut(n) == raw
        print(n, "straddling cut entries", len(raw), "all matched")
    holonomy()
