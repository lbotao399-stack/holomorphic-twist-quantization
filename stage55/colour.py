"""Antisymmetric representation matrices, Jacobi and potential invariance."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
import sympy as sp
from majorana import GC


@cache
def canon(key):
    factors, ds = key
    variants = []
    for f in factors:
        variants.append(
            ((1, f), (-1, f[:3] + (f[4], f[3]))) if f[0] == "r" else ((1, f),)
        )
    terms = defaultdict(set)
    for choice in product(*variants):
        row = GC.canon([f for w, f in choice] + [("d",) + p for p in ds])
        if row is not None:
            sign, k = row
            for w, f in choice:
                sign *= w
            terms[k].add(sign)
    if not terms:
        return 0, None
    k = min(terms)
    return (0, None) if len(terms[k]) > 1 else (next(iter(terms[k])), k)


def r(X, row_slot, J):
    return ("r", "P", X, row_slot, J)


def f(X, Y, Z):
    return ("F", X, Y, Z)


def relations():
    for X, Y, row_slot, J in permutations("ABCD"):
        yield [
            (1, (r(X, row_slot, "m"), r(Y, "m", J))),
            (-1, (r(Y, row_slot, "m"), r(X, "m", J))),
            (-1, (f("m", X, Y), r("m", row_slot, J))),
        ]
        yield [
            (1, (f(X, Y, "m"), f("m", row_slot, J))),
            (1, (f(X, row_slot, "m"), f("m", J, Y))),
            (1, (f(X, J, "m"), f("m", Y, row_slot))),
        ]
        for tag in ("Y", "Yb"):
            yield [
                (1, (r(X, L, "m"), (tag, "m", M, N)))
                for L, M, N in ((Y, row_slot, J), (row_slot, J, Y), (J, Y, row_slot))
            ]


def eliminate(row, pivots):
    row = {k: x for k, x in row.items() if x}
    for pivot in sorted(pivots, reverse=True):
        if pivot not in row:
            continue
        v = row.pop(pivot)
        for k, x in pivots[pivot].items():
            new = row.get(k, 0) - v * x
            if new:
                row[k] = new
            else:
                row.pop(k, None)
    return row


@cache
def basis():
    pivots = {}
    for rel in relations():
        row = defaultdict(Q)
        for c, pair in rel:
            sign, k = canon((pair, ()))
            if sign:
                row[k] += c * sign
        row = eliminate(row, pivots)
        if row:
            pivot = max(row)
            v = row.pop(pivot)
            pivots[pivot] = {k: x / v for k, x in row.items()}
    return pivots


@cache
def normal(key):
    sign, k = canon(key)
    return eliminate({k: Q(sign)}, basis()) if sign else {}


def reduce(densities):
    ans = defaultdict(int)
    for (net, word, region), v in densities.items():
        if not v:
            continue
        for tensor, t in normal(net).items():
            ans[tensor, word, region] += t * v
    return {k: sp.expand(v) for k, v in ans.items() if sp.expand(v)}


if __name__ == "__main__":
    print("pivots", len(basis()))
    for rel in relations():
        total = defaultdict(Q)
        for w, pair in rel:
            for k, x in normal((pair, ())).items():
                total[k] += w * x
        assert not any(total.values())
    print("checked", len(list(relations())))
