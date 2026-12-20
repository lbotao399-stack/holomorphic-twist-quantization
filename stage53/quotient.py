"""Balanced Cartan weight monomials of the reduced CE complex."""

from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import comb
from collections import defaultdict
from pathlib import Path
import json


@cache
def slots(name, count, left, right, lower=(0, 0)):
    if not count:
        return ((),) if left == right == 0 else ()
    r = []
    for i in range(lower[0], left + 1):
        if i * count > left:
            break
        first = lower[1] if i == lower[0] else 0
        if i == 0 and name == "H":
            first = max(first, 1)
        for j in range(first, right + 1):
            for a in slots(
                name, count - 1, left - i, right - j, (i, j + int(name == "H"))
            ):
                r.append(((name, i, j),) + a)
    return tuple(r)


def basis(duals, degree, weight):
    assert weight % 2 == 0
    bound = weight // 2 + degree
    for nn in range(min(duals, degree, 1) + 1):
        for a, b in product(range(bound + 1), repeat=2):
            for hs in slots("H", degree - nn, a, b):
                for fs in slots("F", duals - nn, bound - a, bound - b):
                    yield fs + hs + (("n", 0, 0),) * nn


@cache
def dgen(v):
    x, i, j = v

    def h(i, j):
        return ("H", i, j)

    def f(i, j):
        return ("F", i, j)

    if x == "n":
        assert i + j == 0
        return (((h(1, 0), h(0, 1), f(0, 0)), 1),)
    out = []
    for a in range(i + 1):
        for b in range(j + 1):
            w = comb(i, a) * comb(j, b)
            if x == "H":
                out.append(((h(a, b + 1), h(i - a + 1, j - b)), w))
            else:
                out.append(((h(a, b + 1), f(i - a + 1, j - b)), w))
                out.append(((h(a + 1, b), f(i - a, j - b + 1)), -w))
    return tuple(out)


def column(m):
    out = defaultdict(int)
    sign = 1
    for i, x in enumerate(m):
        for u, v in dgen(x):
            w = m[:i] + u + m[i + 1 :]
            odds = [a for a in w if a[0] != "F"]
            if len(odds) != len(set(odds)):
                continue
            s = sum(a > b for idx, a in enumerate(odds) for b in odds[idx + 1 :])
            out[tuple(sorted(w))] += sign * (-1) ** s * v
        if x[0] != "F":
            sign = -sign
    return {k: v for k, v in out.items() if v}


def derivation(vec):
    d = defaultdict(int)
    for m, u in vec.items():
        for k, w in column(m).items():
            d[k] += w * u
    return {k: v for k, v in d.items() if v}


def data(path, field="z"):
    return {
        tuple(map(tuple, m)): Q(w) for m, w in json.loads(Path(path).read_text())[field]
    }
