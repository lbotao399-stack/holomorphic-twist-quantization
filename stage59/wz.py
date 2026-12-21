"""Unrestricted physical momenta in the nongauged cubic model."""

from collections import defaultdict
from functools import cache
import sys
import sympy as sp
from sector import Matter
from spin import T, EXTRA, loop, ROOT
from vertices import vertices, source, SM, B
from pole import pair

sys.path.insert(0, str(ROOT / "stage57"))
import cycle

X, Y = "phib:P", "Psi:P"


def plans(n):
    V = vertices()
    (W,) = [v for v in V["verts"] if v.name == "W_P"]
    ds3 = B.Vertex("dW", [t for t in V["DS3"].terms if t.name.startswith("s[W")], 1)
    for block, m in ((V["DS2"], n), (ds3, n - 1)):
        for j in range(m + 1):
            yield [W] * j + [block] + [W] * (m - j)


def route(terms, legs, assign, n):
    pairs, sign, mom, m, _ = cycle.routing(terms, legs, assign, n, True)
    lines = tuple(
        mom[s] for s, t in pairs if loop.ENGINE.den_line(terms[s[0]].slots[s[1]])
    )
    slots = tuple(("XY"[j], "1", *mom[0, j]) for j in range(2))
    return pairs, sign, mom, (m, lines, slots)


@cache
def monomial(w, fields, sign):
    # Rotational scalar from the pairing k_{-dot 2} with k_{+dot 1}, etc.
    x, u, v, r, s = T.decode(w)[:5]
    for j, f in enumerate(fields):
        pol = w // T.POL[j] % 16
        assert f == "LP" and pol == 1 or f in ("SbP", "FP") and pol == 0
    assert not any(w // j % 16 for j in EXTRA)
    assert w // T.GEN % 16 == 0
    if r + s == 0:
        assert not u + v and not any((w // d) % 16 for row in T.MOM for d in row)
        return sp.I**x
    # Keep two separate components of every momentum and of both source shifts.
    out = sp.I**x * (-1) ** s
    for j, f in enumerate(fields):
        for l, mul in enumerate(T.MOM[j]):
            out *= sp.Symbol(f"p{j}{l}") ** (w // mul % 16)
    return (
        out
        * pair(sp.Symbol("K0"), sign * sp.Symbol("z0"), u, s)
        * pair(sp.Symbol("K1"), sign * sp.Symbol("z1"), v, r)
    )


def rows(x, y, fields, cnt):
    n = len(fields)
    ext = tuple((f, j, "CDEF"[j]) for j, f in enumerate(fields))
    fam = source(x, y)
    flip = -1 if fam["odd"] else 1
    acc = defaultdict(int)
    for seq in plans(n):
        for terms, legs, assign in cycle.diagrams(
            [fam["O"], *seq], fields, 0, SM.can_line
        ):
            cnt["wick"] += 1
            rt = route(terms, legs, assign, n)
            for ck, sig, r, h, e, d, z, tr in loop.raw(
                terms, legs, assign, None, cnt, routed=rt, externals=ext, basis=Matter
            ):
                if h > 1:
                    continue
                fac = (
                    flip
                    * z
                    * sp.S(-2) ** h
                    * sp.sqrt(2) ** e
                    * sp.S(2) ** (-1 - d - r // 2)
                )
                v = 0
                for w, k in tr.items():
                    cnt["eligible"] += 1
                    assert 2 * sum(T.decode(w)[3:5]) + r == 2 * sig[0] - 4 and not any(
                        (w // j) % 16 for j in EXTRA
                    ), (w, sig)
                    v += k * monomial(w, fields, sig[2][0][2])
                acc[ck, sig, h] += fac * v
    return {k: sp.expand(v) for k, v in acc.items() if sp.expand(v)}
