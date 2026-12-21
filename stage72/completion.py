"""Exact two-site equations through fourth order for the undifferentiated pair."""

import json
from collections import defaultdict
from functools import cache

import sympy as sp
from two_site import A, BS, G, L, O, R, combine, lift, trees


def connected(key):
    edges = key[0] + key[1]
    component = {"A"}
    while True:
        before = len(component)
        for row in edges:
            if component.intersection(row):
                component.update(row)
        if len(component) == before:
            return "B" in component


@cache
def symbols(s):
    value = sp.sympify(s)
    assert not value.has(sp.Float)
    return value


def two_site(family):
    raw = defaultdict(int)
    for row in family.values():
        for key, item in row.items():
            colour = L.ck_load(key)
            assert item["pole"] == "0"
            if connected(colour):
                raw[colour] += symbols(item["fin"])
    return combine((1, trees.reduce_colours(raw)))


def symbol(op, order):
    ext = [("L" if j == 0 else "V", j, "CDEGH"[j]) for j in range(order)]
    return combine((1, trees.reduce_colours(O.me(op, ext))))


def completion():
    e = [
        O.scale(op, c)
        for c, (_, op) in zip([-R(2, 3), R(1, 12)] * 2, A.E_basis("0", 0), strict=True)
    ]
    for name, n in (("xzy", 1), ("yzx", -1), ("zxy", -1), ("zyx", 1)):
        t = BS.tri_sum(lambda a, c: (O.Vp(a), O.Vp(c), BS.E()), BS.chain_col(name))
        e.append(O.scale(t, R(n, 16)))
    return O.add(*e)


def check():
    first, second = A.files("0", 0)
    g4 = json.loads((G.T.S36 / "out/ff4_offshell.json").read_bytes())
    assert not g4["g4_LVVV_D0"]
    for n, fam in enumerate((first, second, g4["g4_LVVV"]), 2):
        D = two_site(fam)
        P = symbol(G.pairs_P("0", 0), n)
        kernel = symbol(lift("0", 0), n)
        equation = symbol(completion(), n)
        assert D == combine((1, kernel), (R(1, 4), P), (1, equation))
        print(n, len(fam), "graphs", len(D), "associative words checked", flush=True)


if __name__ == "__main__":
    check()
