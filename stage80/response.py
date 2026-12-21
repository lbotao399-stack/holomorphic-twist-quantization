"""Exact test of the Legendre subtraction by independent Wick moments.

A finite algebra test, not a regulator. A single antifield coefficient R(x)
is tagged by an external odd parameter. The finite integration-by-parts
identity includes the supertrace term -hbar R'(x).
"""

from collections import defaultdict
from math import factorial, prod
from fractions import Fraction as F
import sympy as sp


def moments(degree, top):
    # Mean field x=0. S'=5+2x+3x^2+4x^3. Insert
    # exp((J-5)x/hbar-x^3/hbar-x^4/hbar) in the centred Gaussian.
    # With x=t y, hbar=t^2, every interaction has positive t degree.
    j = {}
    for order in range(1, top + 1):

        def expand():
            b = [defaultdict(F) for _ in range(2 * top + 1)]
            b[0][0] = F(1)
            terms = [(1, 3, -1), (2, 4, -1)] + [(2 * i - 1, 1, a) for i, a in j.items()]
            for k in range(1, 2 * top + 1):
                for l0, m, a in terms:
                    if k >= l0:
                        for e, c in b[k - l0].items():
                            b[k][e + m] += F(l0, k) * a * c

            def wick(power):
                if power % 2:
                    return 0
                return F(prod(range(1, power, 2)), 2 ** (power // 2))

            return [
                {
                    k: sum(c * wick(e + r) for e, c in terms.items())
                    for k, terms in enumerate(b)
                }
                for r in range(degree + 1)
            ]

        j[order] = -2 * expand()[1][2 * order - 1]
    z = expand()
    assert not any(z[1].values())
    out = []
    for r in range(degree + 1):
        m = []
        for n in range(top + 1):
            m.append(
                z[r].get(2 * n - r, 0)
                - sum(z[0][2 * i] * m[n - i] for i in range(1, n + 1))
            )
        out.append(m)
    return out, j


def check():
    # p is the point test. The p^2 term exercises a nonlinear point change.
    order, loops = 4, 2
    h, x, p = sp.symbols("h x p")
    M, j = moments(2 * order + 7, loops + order + 2)
    S = 5 * x + x**2 + x**3 + x**4
    R = 1 + 3 * x + 2 * x**2
    B = p * (x + 2 * x**2) + p**2 * (3 * x + x**2)
    delta = R * sp.diff(S, x) - h * sp.diff(R, x)
    J = 5 + sum(v * h**i for i, v in j.items())
    ms = [sum(v * h**i for i, v in enumerate(row)) for row in M]

    def expect(a):
        return sp.expand(sum(v * ms[i] for (i,), v in sp.Poly(a, x).terms()))

    def coef(a, i):
        return sp.expand(a).coeff(p, i)

    def cut(a, n=loops):
        return (
            sum(
                c * h**i
                for (i,), c in sp.Poly(sp.expand(a * h**order), h).terms()
                if i <= n + order
            )
            / h**order
        )

    def weighted(a):
        out = 0
        for k in range(order + 1):
            v = sp.Poly(sp.expand(a * B**k), p)
            for i in range(order + 1):
                out += p**i * expect(v.nth(i)) / (factorial(k) * h**k)
        return [
            sp.expand(cut(coef(out, i), loops + order - i)) for i in range(order + 1)
        ]

    Z = weighted(1)
    assert Z[0] == 1

    def mean(a):
        m = weighted(a)
        for i in range(order + 1):
            m[i] = sp.expand(
                cut(
                    m[i] - sum(Z[k] * m[i - k] for k in range(1, i + 1)),
                    loops + order - i,
                )
            )
            assert sp.denom(m[i]).is_Integer
        return m

    shift = mean(x)
    rb = mean(R)
    marked = mean(R * sp.diff(B, x))
    defect = mean(delta)
    W = mean(sp.diff(B, p))
    Jp = sp.series(h / ms[2], h, 0, loops + 1).removeO()
    Rp = sp.series(expect(x * R) / ms[2], h, 0, loops + 1).removeO()
    slope = sp.series(expect(x * delta) / ms[2], h, 0, loops + 1).removeO()
    assert not sp.expand(cut(slope - Jp * rb[0] - J * Rp))
    assert not sp.expand(cut(defect[0] - J * rb[0]))
    # Solve the forced stationary equation independently.
    y = 0
    for k in range(1, order + 1):
        y -= p**k * coef((sp.diff(S - B, x) - 5).subs(x, y), k) / 2
    H = sp.diff(S - B, x, 2).subs(x, y)
    W0 = -(S - B).subs(x, y) + 5 * y
    W1 = (
        sp.series(-sp.log(H / 2) / 2, p, 0, order + 1).removeO() + sp.Rational(3, 2) * y
    )
    assert sp.diff(J, h).subs(h, 0) == sp.Rational(3, 2)
    omitted = []
    for i in range(1, order + 1):
        lhs = Jp * shift[i] * rb[0] + J * (Rp * shift[i] - rb[i])
        rhs = marked[i] - defect[i] + slope * shift[i]
        assert not sp.expand(cut(lhs - rhs))
        assert coef(y, i) == shift[i].coeff(h, 0)
        assert coef(W0, i) == W[i - 1].coeff(h, 0) / i
        assert coef(W1, i) == W[i - 1].coeff(h, 1) / i
        omitted.append(sp.expand(cut(slope * shift[i])).coeff(h, 0))
    assert all(omitted)
    print(
        "Ward identity, independent Gaussian vs Legendre response, p degrees",
        order,
        "loop coefficients 0 to",
        loops,
    )
    print(
        "tree and determinant all coefficients; tangent terms", list(map(str, omitted))
    )


if __name__ == "__main__":
    check()
