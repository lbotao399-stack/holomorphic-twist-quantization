"""Exact source identities and the three contributions to one all-order entry."""

from collections import defaultdict
from itertools import permutations, product
from math import comb, factorial
from flow import Flow, mix, F, add, tidy


def c(i, x=0, y=0):
    return "c", i, x, y


def b(i, x=0, y=0):
    return "b", i, x, y


def gamma(i, x=0, y=0):
    return "gamma", i, x, y


def beta(i, x=0, y=0):
    return "beta", i, x, y


def abelian():
    rho = {(0, 0, 0): 1, (0, 1, 1): -1}
    G = {
        (gamma(0, 1), gamma(1), c(0, 0, 1)): F(1, 2),
        (gamma(0, 0, 1), gamma(1), c(0, 1)): -F(1, 2),
    }
    out = Flow({}, rho, G)
    assert out.P == {(c(0, 0, 1), c(0, 1), gamma(0), gamma(1)): -1}
    return out


def adjoint():
    C = {
        (i, j, k): (j - i) * (k - i) * (k - j) // 2
        for i, j, k in permutations(range(3))
    }

    def d(i, a):
        return c(i, 1 - a, a)

    G = defaultdict(int)
    for (i, j, k), q in C.items():
        for u, v in product(range(2), repeat=2):
            add(
                G,
                (c(i, 2 - u - v, u + v), d(j, 1 - u), d(k, 1 - v)),
                q * (-1) ** (u + v),
            )
    out = Flow(C, {}, tidy(G))
    assert len(out.P) == 3 and set(out.P.values()) == {-12}
    return out


def tower(f, limit):
    for n in range(limit + 1):
        w = (b(0),) * (n + 1)
        coefficient = F(n + 3, 6 * factorial(n) * factorial(n + 1))
        want = {
            (gamma(0, n + 1 - j, j), gamma(1, j, n + 1 - j)): coefficient
            * (-1) ** j
            * comb(n + 1, j)
            for j in range(n + 2)
        }
        assert f.R(n, w) == want
        if n <= limit - 1:
            changed, lhs, rhs = f.test(n, w)
            key = c(0, 0, 1), gamma(0, n + 1), gamma(1, 0, n)
            a = F(1, factorial(n) ** 2)
            assert changed[key] == -a
            assert [x.get(key, 0) for x in rhs] == [0] * n + [a / 2]
            left = [0] * (n + 1)
            left[n] = -a * (n + 3) / 6
            if n:
                left[n - 1] = a * n / 6
            assert [x.get(key, 0) for x in lhs] == left
            print(
                "U(1)",
                n,
                "R / Q_1 R / Q_0 R / -R_0 Q / change",
                coefficient,
                a * n / 6,
                -a * (n + 3) / 6,
                -a / 2,
                changed[key],
            )
        else:
            print(
                "U(1)",
                n,
                "R",
                coefficient,
                "all",
                len(want),
                "derivative distributions",
            )


def transport(f, n, w):
    data = {w: 1}
    x = [f.transport(i, data) for i in range(n + 1)]
    inv = mix(*((1, f.transport(n - i, x[i], -1)) for i in range(n + 1)))
    assert inv == ({} if n else data)
    # Work on sorted input or only compare words after both operations.
    left = mix(*((1, f.q.linear(n - i, x[i])) for i in range(n + 1)))
    right = mix(*((1, f.transport(n - i, f.p.act(i, w))) for i in range(n + 1)))
    assert left == right, (n, len(left), len(right))
    return len(x[n]), len(left)


def main(full=False):
    f = abelian()
    tower(f, 5 if not full else 6)
    w = (b(0), b(0), beta(0), beta(1))
    print(
        "inverse and intertwining, terms in map and charge",
        [transport(f, n, w) for n in range(3)],
    )
    t = adjoint()
    print(
        "SU(2) four ghost jets",
        len(t.P),
        "ordered coefficients",
        sorted(set(map(str, t.P.values()))),
    )
    for j, w in enumerate(
        (
            (b(0), b(1), b(2), b(1)),
            (b(0, 1), b(1, 0, 1), b(2), b(1)),
            (c(1), b(1), b(0), b(2)),
        )
    ):
        rows = []
        for n in range(4 if full else 3):
            op = w[: n + 1]
            y, _, _ = t.test(n, op)
            rows.append((len(t.R(n, op)), len(y)))
        print("SU(2) word", j, "terms in R and change by loop", rows)


if __name__ == "__main__":
    import sys

    main("--full" in sys.argv)
