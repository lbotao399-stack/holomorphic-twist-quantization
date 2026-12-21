"""Physical ordinary cuts, transverse-degree reduction and independent endpoint tests."""

from collections import Counter
from itertools import combinations
from math import factorial
import sympy as s

from opened import rows, alternating, skew, direct, shifts, response, mu
from moments90 import q, integral, moment, divergence, reduced
from covariant import Covariant
from colour import canonical, combine
from compare90 import theories, cross
from radial import Edge, Word, finite, q as cart  # noqa: E402


def identities():
    for n in range(2, 8):
        assert (
            s.expand(moment((0,) * n) + s.log(s.Rational(n + 1, n)) / factorial(n - 1))
            == 0
        )
    count = 0
    for n in range(3, 7):
        st = tuple((i * (i - 2), i**2 - 4) for i in range(n + 1))
        for j, k in combinations(range(n + 1), 2):
            for J in (1, q[0], q[0] * q[1], q[0] ** 2 * q[1]):
                a = integral(divergence(J, st, k), st, j) - integral(
                    divergence(J, st, j), st, k
                )
                b = reduced(J, st, j, k)
                assert not s.expand(a - b)
                assert not b.has(s.log)
                count += 1
    print(
        count,
        "antisymmetric heat derivatives equal lower cuts, constant periods n=2 through 7",
    )


def geometry():
    H = rows(True)
    P = rows()
    assert all(P[k] == v for k, v in H.items())
    assert all(alternating(v) is not None for v in H.values())
    counts = Counter()
    tests = 0
    for (pair, w), r in P.items():
        n = len(w)
        if n == 2:
            generic = alternating(r) is not None
            assert generic == ((pair, w) in H)
            assert generic or "Z" in w or bool(set(pair) & set("01"))
        else:
            generic = skew(r) is not None
            assert generic == not_vector(pair)
        counts[n, generic] += 1
        if generic:
            for J in (s.S.One, q[0], q[0] * q[1]):
                a = direct(r, J, n)
                b = response(pair, w, J)
                assert not s.expand(a - b)
                assert not b.has(s.log)
                tests += 1
    assert counts == {(2, True): 20, (2, False): 54, (3, True): 21, (3, False): 24}
    print("open rows", sorted(counts.items()))
    print(
        tests,
        "symbolic comparisons of collapsed and uncollapsed integrals, no logarithm",
    )


def not_vector(pair):
    return not set(pair) & set("01")


def radial():
    # Check the actual full Cartesian cut integral separately for every
    # marked placement using two independent output directions.
    replace = dict(
        zip(
            mu,
            (
                cart[0] + s.I * cart[3],
                s.I * cart[1] + cart[2],
                s.I * cart[1] - cart[2],
                cart[0] - s.I * cart[3],
            ),
        )
    )
    ntests = 0
    from opened import external

    for i, (u, v) in enumerate(((1, 2), (-1, 1), (2, -1))):
        replace[external(i)[0]] = s.Integer(u)
        replace[external(i)[1]] = s.Integer(v)
    for (pair, w), r in rows().items():
        n = len(w)
        st = shifts(n)

        def delta(x, y):
            a = x.xreplace(replace)
            b = y.xreplace(replace)
            return -a / 2, s.I * b / 2, -b / 2, s.I * a / 2

        offsets = tuple(delta(*xy) for xy in st)
        for j, c in r.items():
            val = c * q[0]
            words = [
                Word(
                    (2 * rate - 1) * val.xreplace(replace),
                    0,
                    tuple(
                        Edge(d, 0, rate) if k == j else Edge(d, 1)
                        for k, d in enumerate(offsets)
                    ),
                )
                for rate in (0, 1)
            ]
            result = finite(words)
            integrand = (
                val if n == 2 else val.diff(mu[3], mu[0]) - val.diff(mu[2], mu[1])
            )
            expect = integral(integrand, st, j).xreplace(replace)
            assert not s.expand(result - expect), (pair, w, j, result, expect)
            ntests += 1
    print(ntests, "Cartesian marked line comparisons")


def deriv(values, dot):
    def terms():
        for word, v in values.items():
            for i, (x, j, a, b) in enumerate(word):
                nxt = (
                    word[:i]
                    + ((x, j, a + int(dot == 0), b + int(dot == 1)),)
                    + word[i + 1 :]
                )
                out, sign = canonical(nxt)
                yield out, sign * v

    return combine(terms())


def action():
    log = s.log(s.Rational(3, 2))
    for T, ng, nr in theories():
        G = Covariant(T.C, T.rho)
        rho = [
            s.Matrix(nr, nr, lambda i, j: T.rho.get((a, i, j), 0)) for a in range(ng)
        ]
        K = sum((r * r for r in rho), s.zeros(nr))
        base = {(("f", i, ()), ("g", i, ())): 1 for i in range(nr)}
        plain = G.linear(base)
        for d in (0, 1):
            left = {(("f", i, (d,)), ("g", i, ())): 1 for i in range(nr)}
            right = {(("f", i, ()), ("g", i, (d,))): 1 for i in range(nr)}
            both = G.linear(left | right)
            assert both == deriv(plain, d)
            values = G.linear(left)
            for a in range(ng):
                B = sum((r * rho[a] * r for r in rho), s.zeros(nr))
                expected = (1 - 4 * log) * B - (s.Rational(1, 2) - log) * K * rho[a]
                got = s.Matrix(
                    nr,
                    nr,
                    lambda i, j: values.get(
                        (
                            ("c", a, int(d == 0), int(d == 1)),
                            ("f", j, 0, 0),
                            ("g", i, 0, 0),
                        ),
                        0,
                    ),
                )
                assert not (got - expected).applyfunc(s.expand).todok()
        print(
            "cubic gauge correction and total derivatives",
            ng,
            nr,
            "both dotted directions",
        )
        for label, i in (("b", 0), ("f", 0), ("g", 1), ("dc0", 0)):
            lhs = G.linear(
                {
                    ((label, i, dots), ("g", 0, (1,))): v
                    for dots, v in [((0, 1), 1), ((1, 0), -1)]
                }
            )
            rhs = G.linear(
                {
                    (("F", a, ()), (label, j, ()), ("g", 0, (1,))): rho
                    for a, j, rho in G.generators(label, i)
                }
            )
            assert lhs == rhs, (label, i, lhs, rhs)
        print("ordered covariant commutators", ng, nr, "all four letter types")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    geometry()
    radial()
    action()
    cross()
