"""Gauge-time integrated numerator with maximal transverse degree."""

from collections import Counter
import sympy as s
from critical import Chain, critical, vertices, acyclic
from matrices import names, mu, t, inv  # noqa: E402
from chains import marks_sign, external  # noqa: E402
from simplex89 import shifts


def signed(v, j, word, tags):
    n = sum(a in "cfYA" for a in word)
    return v * marks_sign(tags) * (-1) ** (n * int(names[j] in "cf") + n * (n - 1) // 2)


def leading(v, d):
    z = s.Dummy()
    return s.expand(v.xreplace({x: z * x for x in mu[2:]})).coeff(z, d)


def reverse(v, degree):
    return (-1) ** degree * s.expand(
        v.xreplace(
            dict(
                zip(
                    mu[:2] + external(0)[:2] + external(1)[:2],
                    tuple(a - b for a, b in zip(shifts[2], mu))
                    + external(1)[:2]
                    + external(0)[:2],
                )
            )
        )
    )


def h(j):
    a, b = shifts[j]
    x, y, lm, m = mu
    return m * (x - a) - lm * (y - b)


def column(j):
    out = {}
    for k in range(3):
        if k == j:
            continue
        row = ["P"] * 3
        row[k] = "R"
        out["".join(row)] = -h(j)
        row[k] = "B"
        row[j] = "K"
        out["".join(row)] = h(k)
    return out


def expected():
    rows = {("gg", "Z", k): s.Rational(1, 2) for k in ("RP", "PR")}
    for i in range(2):
        for tag in ("RPP", "PRP", "PPR"):
            rows[str(i) + "g", "fY", tag] = -2 * mu[2 + i] / 3
    L = column(0)
    for tag, v in L.items():
        rows["fg", "DY", tag] = v / 2
        rows["bg", "fY", tag] = s.I * v / 2
    R = column(1)
    for tag in sorted(set(L) | set(R)):
        v = s.expand(R.get(tag, 0) - L.get(tag, 0))
        if v:
            rows["gg", "cY", tag] = s.I * s.sqrt(2) * v / 4
    for (pair, w, tag), v in list(rows.items()):
        if len(w) == 2:
            rows[pair[::-1], w[::-1], tag[::-1]] = reverse(v, 1)
    return rows


def compare():
    acyclic()
    V = vertices()
    assert not Chain(1, vertices=V).reach()[0]
    G = Chain(0, vertices=V)
    got = {}
    counts = []
    original = Counter()
    for n, (number, ends) in enumerate(critical(G), 1):
        assert set(ends.values()) == {-1}
        counts.append((number, len(ends)))
        for (i, j, tags, w), d in ends.items():
            # Only surviving transverse degree, no zero-time identification.
            v = G.calc(tags, w)[i, j]
            if not v:
                continue
            assert s.Poly(v, *mu[2:]).total_degree() <= n + d
            top = leading(v, n - 1)
            if not top:
                continue
            if not any(x.isupper() for x in w):
                original[n] += 1
                continue
            key = names[i] + names[j], w, tags
            val = s.integrate(signed(top, j, w, tags), (t, 0, 1))
            assert not val.has(*external(0)[2:], *external(1)[2:])
            if val:
                got[key] = val
    assert counts == [(39, 58), (118, 130), (48, 36)]
    assert original == {1: 48}
    want = expected()
    assert got.keys() == want.keys(), got.keys() ^ want.keys()
    for key, v in got.items():
        assert not s.expand(v - want[key]), (key, v, want[key])
    print("critical prefixes and endpoints", counts, "second interval empty")
    print(
        "unchanged Stage 88 rows",
        original[1],
        "additional rows",
        len(got),
        "including reversals",
    )
    print("new Hessian words", sorted(Counter(w for pair, w, tags in got).items()))
    return got


def arbitrary():
    for leg, expected_counts in enumerate(((5, 1), (2, 0))):
        # All elementary slots, independent of source polarizations.
        graph = Chain(leg, roots=inv.T, vertices=vertices())
        rows = list(critical(graph))
        n = len(rows)
        maximum = max(d for _, ends in rows for d in ends.values())
        print(
            "all elementary roots, segment",
            leg + 1,
            "maximum Hessian count",
            n,
            "max d-n",
            maximum,
        )
        assert (n, maximum) == expected_counts
