"""Independent finite checks of the ordered colour and derivative formula."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import sympy as s

from kernel import coefficient, moment, pair, transport
from matter import S, add, commands, finite, first, group, k, p, plus, q, t


def lines():
    a, b = s.symbols("p1:5"), s.symbols("k1:5")
    for kind, number in (("gg", 5), ("pair", 3), ("fg", 3), ("ff", 0)):
        e, entries = group(0, kind, a, b)
        assert len(entries) == number

        # Each item is the product p_{- dot a} r_+^{dot a}.
        def product_pm(x, y):
            x0, x1 = (sum(m[1, i] * v for m, v in zip(S, x)) for i in range(2))
            y0, y1 = (sum(m[0, i] * v for m, v in zip(S, y)) for i in range(2))
            return x0 * y1 - x1 * y0

        aa, ab, aq = [product_pm(a, v) for v in (a, b, q)]
        ba, bq = [product_pm(b, v) for v in (a, q)]
        test = {
            "gg": {
                (0, 0): ab + ba - bq,
                (1, 1): aa + ab - aq + bq,
                (2, 2): -aa + aq + ba,
                (2, 1): -aa + aq,
                (0, 1): ba - bq,
            },
            "pair": {(0, 0): -aa - ab + aq, (1, 1): -aa - ab + aq, (2, 1): aa - aq},
            "fg": {(1, 1): -bq, (2, 2): -bq, (0, 1): -ba + bq},
            "ff": {},
        }[kind]
        assert entries.keys() == test.keys()
        assert all(
            s.expand(entries[key] - 2 * (t - 1) * value) == 0
            for key, value in test.items()
        )
        for v in entries.values():
            assert s.expand(v.diff(q[3]) - s.I * v.diff(q[0])) == 0
            assert s.expand(v.diff(q[2]) + s.I * v.diff(q[1])) == 0
            assert s.Poly(v, *q).total_degree() == 1
            assert s.Poly(v, *a, *b, *q).total_degree() == 2
        assert not group(1, kind, a, b)[1]
        print(
            kind,
            len(entries),
            "triangle numerators, all loop momenta on the plus plane, second segment zero",
        )
    for dot in range(2):

        def ray(mom):
            return s.expand(s.I * sum(m[0, dot] * x for m, x in zip(S, mom)))

        for kind in ("gamma", "psi"):
            _, entries = group(0, kind, a, b, dot)
            test = {
                "gamma": {
                    (0, 0): -2 * ray(add(a, q, -1)),
                    (1, 1): -2 * ray(q),
                    (0, 1): -2 * ray(add(a, q, -1)),
                },
                "psi": {(1, 1): 2 * ray(q), (0, 1): 2 * ray(add(b, q, -1))},
            }
            assert entries == test[kind]
            assert not group(1, kind, a, b, dot)[1]
    print(
        "two dotted components of every active-connection numerator, arbitrary shift: exact"
    )


def heat():
    for kind in ("gamma", "psi"):
        e, c = group(0, kind, first(p), first(p))
        assert all(not z.has(t) for z in c.values())
        for j in range(7):
            observed = finite(commands(e, c, plus(q) ** j))
            expected = (-2 if kind == "gamma" else 2) * moment(kind, j) * p ** (j + 1)
            assert s.expand(observed - expected) == 0
        if kind == "gamma":
            control = finite(commands(e, {i: v for i, v in c.items() if i[0] == i[1]}))
            assert control == -p / 2
    print(
        "14 independent radial moments agree, omitting B changes gamma from -5p/4 to -p/2"
    )


def addto(d, key, c):
    d[key] += c
    if not d[key]:
        del d[key]


def translate(word, axis):
    for i, (kind, jet) in enumerate(word):
        val = list(word)
        val[i] = kind, tuple(n + (r == axis) for r, n in enumerate(jet))
        yield tuple(val)


def rotations():
    count = 0
    for kind in ("gamma", "psi"):
        for a, b, c, d in product(range(4), repeat=4):
            if a + b + c + d > 6:
                continue
            w = (("gamma", (a, b)), (kind, (c, d)), ("psi", (1, 1)))
            for axis in range(2):
                values = defaultdict(F)
                for v, x in pair(w, 0, 1):
                    for out in translate(v, axis):
                        addto(values, out, x)
                for v in translate(w, axis):
                    for out, x in pair(v, 0, 1):
                        addto(values, out, -x)
                assert not values
                count += 1
    print(
        "ordered pair commutes with both total derivatives:", count, "mixed-jet tests"
    )


def independent():
    # A direct variation of both connections before using the singlet
    # identity. Scalar momenta are p and k. Divide out -C_rho (the
    # positive trace Casimir in an irreducible unitary representation)
    # and g^2/(8 pi^2).
    u = s.Symbol("u")

    def diffpow(n, x, y):
        return sum(x**j * y ** (n - 1 - j) for j in range(n))

    def average(kind, f):
        return sum(s.Rational(moment(kind, j)) * v for (j,), v in s.Poly(f, u).terms())

    for n in range(7):
        for a in range(n + 1):
            b = n - a
            w = (("gamma", (a, 0)), ("psi", (b, 0)))
            left = (
                -diffpow(a, u * p, p) * k**b
                + diffpow(b, k, k + (1 - u) * p) * (u * p) ** a
            )
            right = (
                diffpow(b, u * k, k) * p**a
                - diffpow(a, p, p + (1 - u) * k) * (u * k) ** b
            )
            # gamma bubble carries minus, psi bubble plus. Contracting
            # kappa rho rho gives the negative of the removed Casimir.
            direct = p * average("gamma", left) - k * average("psi", right)
            projected = sum(
                c * p ** v[0][1][0] * k ** v[1][1][0] for _, _, v, c in transport(w)
            )
            assert s.expand(direct - projected) == 0
            if b == 0:
                value = s.sympify(projected).subs({p: 1, k: -1})
                assert value == coefficient("gamma", n, 0) + coefficient("psi", n, 0)
    print("direct four connection placements versus invariant pair: 28 rows")
    print(
        "two-site quotient at spin 1,2,3:",
        *[
            2 * (coefficient("gamma", n, 0) + coefficient("psi", n, 0))
            for n in range(1, 4)
        ],
    )


if __name__ == "__main__":
    lines()
    heat()
    rotations()
    independent()
