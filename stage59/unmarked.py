"""Difference ordinary minus paired, computed at the unvaried source."""

from collections import defaultdict
from wz import SM, T, sp, cycle, vertices, route, loop, B, Matter, monomial
from vertices import MM, CR, dyadic
import numpy as np

F = "F:P"


def root(x, y):
    def pieces(k, idx, l):
        if k == F:
            t = B.Term(
                [MM.SSlot("F", "x", sp="P")],
                np.array(1 + 0j),
                colour=[("d", "x", idx)],
                name="F",
            )
            return CR.DM.tag([t], l)
        return [t for t in CR.letter_pieces(k, idx, l) if t.order == 0]

    terms = CR.DM.product(pieces(x, "A", "X"), pieces(y, "B", "Y"))
    for t in terms:
        t.power = 0
        t.shift, t.entries = dyadic(t)
    return B.Vertex("unmarked", terms, 0)


def difference(x, y, fields, stats):
    n = len(fields)
    ext = tuple((f, j, "CDEF"[j]) for j, f in enumerate(fields))
    (W,) = [v for v in vertices()["verts"] if v.name == "W_P"]
    O = root(x, y)
    acc = defaultdict(int)
    for terms, legs, assign in cycle.diagrams([O] + [W] * n, fields, 0, SM.can_line):
        stats["wick"] += 1
        rt = route(terms, legs, assign, n)
        pairs, sign, mom, sig = rt
        assert sig[0] == n  # exactly one auxiliary line
        lines = tuple(mom[a] for a, b in pairs)
        fullsig = (n + 1, lines, sig[2])
        # P_o - P_p = -hat(k)^2/k^2. Restore the denominator and one
        # hat pair after the tensor sum. Both sides of the radial test
        # increase by two. The normal F contraction already provides -1.
        for ck, s, r, h, e, d, z, tr in loop.raw(
            terms, legs, assign, None, stats, routed=rt, externals=ext, basis=Matter
        ):
            assert not r and not h and not e
            fac = -z * sp.S(2) ** (-1 - d)
            for w, k in tr.items():
                assert 2 * sum(T.decode(w)[3:5]) == 2 * n - 4
                acc[ck, fullsig] += fac * k * monomial(w, fields, sig[2][0][2])
    return {k: sp.expand(v) for k, v in acc.items() if sp.expand(v)}
