"""Eliminate structure trees by commutators, then use the invariant intertwiner."""

from collections import defaultdict
import sympy as sp


def add(*weighted):
    d = defaultdict(int)
    for scale, row in weighted:
        for key, value in row.items():
            d[key] += scale * value
    return {k: sp.expand(v) for k, v in d.items() if sp.expand(v)}


def multiply(a, b):
    out = defaultdict(int)
    for x, c in a.items():
        for y, d in b.items():
            out[x + y] += c * d
    return dict(out)


def expand(ck):
    fs, deltas = ck
    if deltas:
        assert deltas == (("A", "C"),)
        if len(fs) == 2:
            assert fs == (("B", "x0", "x1"), ("D", "x0", "x1"))
            return {"C_BD": 1}
        if fs == (("B", "x0", "x1"), ("D", "E", "x2"), ("x0", "x1", "x2")):
            return {"C_BX F_XDE": 1}
        assert fs == (("B", "x0", "x1"), ("D", "x0", "x2"), ("E", "x1", "x2")), fs
        return {"C_BX F_XDE": sp.S.Half}
    rs = [m for m in fs if m[0] == "r"]
    triples = [m for m in fs if m[0] != "r"]
    assert all(len(m) == 3 for m in triples)

    def tree(x):
        if not x.startswith("x"):
            assert x in ("B", "D", "E")
            return {x: 1}
        (t,) = [m for m in triples if x in m]
        triples.remove(t)
        i = t.index(x)
        u = tree(t[(i + 1) % 3])
        v = tree(t[(i + 2) % 3])
        return add((1, multiply(u, v)), (-1, multiply(v, u)))

    left = "C"
    word = {"": 1}
    while left != "A":
        candidates = [m for m in rs if m[3] == left]
        if len(candidates) != 1:
            raise ValueError(("transpose or open endpoint", ck))
        (m,) = candidates
        rs.remove(m)
        word = multiply(word, tree(m[2]))
        left = m[4]
    assert not rs and not triples
    return word


def open_words(row):
    return add(*[(w, expand(net)) for net, w in row.items()])


def invariant(row):
    # Coefficients relative to Y_D (two generators), or rho_E Y_D (three).
    factors = {
        "BD": 1,
        "DB": 0,
        "C_BD": 1,
        "BED": sp.S.Half,
        "BDE": -sp.S.Half,
        "EBD": 1,
        "DBE": -1,
        "DEB": 0,
        "EDB": 0,
        "C_BX F_XDE": -1,
    }
    return sum(i * factors[k] for k, i in row.items())
