"""One gauge factor per curvature, with cubic superpotential vertices."""

from collections import defaultdict
from itertools import permutations
from wz import (
    Matter,
    T,
    EXTRA,
    loop,
    vertices,
    source,
    SM,
    B,
    cycle,
    route,
    monomial,
    sp,
)


def sequence(n, ff=False):
    vs = vertices()
    (W,) = [v for v in vs["verts"] if v.name == "W_P"]
    g = B.Vertex(
        "G", [t for v in vs["verts"] if v.order == 1 and v != W for t in v.terms], 1
    )
    dW = B.Vertex("dW", [t for t in vs["DS3"].terms if t.name.startswith("s[W")], 1)
    dG = B.Vertex("dG", [t for t in vs["DS3"].terms if not t.name.startswith("s[W")], 1)
    if ff:
        assert n == 3
        for kind, pieces in [
            ("E", [g, g, W]),
            ("DS", [g, g, W, vs["DS2"]]),
            ("DS", [g, g, dW]),
            ("DS", [g, dG, W]),
            ("DB", [vs["DB"], vs["MIX"], g, W]),
        ]:
            used = set()
            for row in permutations(pieces):
                key = tuple(v.name for v in row)
                if key not in used:
                    used.add(key)
                    yield kind, list(row)
        return
    for kind, extra in [
        ("E", [g]),
        ("DS", [g, vs["DS2"]]),
        ("DS", [g, dW]),
        ("DS", [dG]),
        ("DB", [vs["DB"], vs["MIX"]]),
    ]:
        m = n - sum(v.order for v in extra)
        if m < 0:
            continue
        for pos in permutations(range(len(extra) + m), len(extra)):
            at = dict(zip(pos, extra))
            yield kind, [at.get(j, W) for j in range(m + len(extra))]


def rings(x, y, fields, cnt):
    n = len(fields)
    ext = tuple((f, j, "CDEF"[j]) for j, f in enumerate(fields))
    fam = source(x, y)
    acc = defaultdict(int)
    for kind, seq in sequence(n, x == "f" and y == "f"):
        flip = -1 if fam["odd"] and kind != "E" else 1
        root = fam["E" if kind == "E" else "O"]
        for terms, legs, assign in cycle.diagrams([root, *seq], fields, 0, SM.can_line):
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
                acc[kind, ck, sig, h] += fac * v
    return {k: sp.expand(v) for k, v in acc.items() if sp.expand(v)}
