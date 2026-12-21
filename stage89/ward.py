"""Wess-Zumino connected Ward identity with a completed spinor and a scalar."""

from itertools import product
import sympy as s
from critical import Chain, vertices
from matrices import names, t  # noqa: E402
from chains import external  # noqa: E402
import simplex89 as sol
from operators import operator, symbol
from radial import finite, Word, Edge, q, zero  # noqa: E402


def run():
    G = Chain(0, vertices=vertices())
    coeffs = {}
    for tags in ("KPP", "PKP", "PPK"):
        for word in ("DZ", "ZD"):
            row = G.calc(tags, word)[names.index("f"), names.index("g")].subs(t, 0)
            if row:
                coeffs[tags, word] = row
    assert coeffs == {("KPP", "DZ"): -s.I * s.sqrt(2)}
    assert not any(
        G.calc(tags, word)[3, 2].subs(t, 1)
        for tags in ("KPP", "PKP", "PPK")
        for word in ("DZ", "ZD")
    )
    print(
        "ordinary Ward numerator",
        coeffs["KPP", "DZ"],
        "only KPP survives, split numerator zero",
    )
    values = []
    for i, j in product(range(4), repeat=2):
        if i + j > 3:
            continue
        root = (("psi", (0,) * i), ("gamma", (1,) * j))
        rows = list(operator(root))
        DY = sum(r.coefficient for r in rows if r.channel == "DY")
        Z = sum(
            r.coefficient
            for r in operator((("gamma", (0,) * i), root[1]))
            if r.channel == "Z"
        )
        assert (
            s.expand(Z - sol.scalar(sol.q[0] ** i * (sol.p[1] - sol.q[1]) ** j) / 2)
            == 0
        )
        # d Psi inserts Wbar'. When one of its scalars is opened, derivatives
        # can hit the uncut Wbar''(p) or the scalar on the bubble.
        face = sum(
            s.binomial(i, n)
            * sol.p[0] ** (i - n)
            * sol.k[0] ** n
            * sol.k[1] ** j
            * s.Rational(1, (n + j + 1) * s.binomial(n + j, n))
            for n in range(i + 1)
        )
        rhs = s.I * s.sqrt(2) * (DY + face / 2) / 3
        for a, b, c, d in [(1, 0, 0, 1), (1, 2, -1, 1)]:
            x, y = (q[0] + s.I * q[3], s.I * q[1] + q[2])

            def shift(h, j2):
                return -s.Rational(h, 2), s.I * j2 / 2, -s.Rational(j2, 2), s.I * h / 2

            # This calculation has a single K-difference and no one-form.
            direct = finite(
                Word(
                    (2 * rate - 1)
                    * coeffs["KPP", "DZ"]
                    * (-s.Rational(1, 3))
                    * x**i
                    * (b + d - y) ** j,
                    0,
                    (
                        Edge(zero, 0, rate),
                        Edge(shift(a, b), 1),
                        Edge(shift(a + c, b + d), 1),
                    ),
                )
                for rate in (0, 1)
            )
            expect = rhs.subs(
                dict(zip(external(0)[:2] + external(1)[:2], (a, b, c, d)))
            )
            assert not s.expand(direct - expect), (i, j, direct, expect)
            values.append(direct)
    assert not s.expand(values[0] + s.I * s.sqrt(2) * sol.log / 3)
    print(
        len(values),
        "connected Ward comparisons, including the acyclic F substitution and derivatives of Wbar double prime",
    )


def ordered():
    # New V response is transverse to the incoming momentum. A curl in
    # front of the scalar inserts q0 V1 - q1 V0 with q the first slot.
    second = tuple(a - b for a, b in zip(sol.total, sol.q))
    for n in range(7):
        ds = tuple(i % 2 for i in range(n))

        def vector(word):
            return sum(
                row.coefficient for row in operator(word) if row.channel.startswith("V")
            )

        left = vector((("gamma", (0, 1) + ds),)) - vector((("gamma", (1, 0) + ds),))
        right = sol.cut("V1", sol.q[0] * symbol(ds, second)) - sol.cut(
            "V0", sol.q[1] * symbol(ds, second)
        )
        assert s.expand(left - right) == 0
    print(
        "ordered curl at the same scalar through six further derivatives, zero residual"
    )
