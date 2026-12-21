"""An ordered list of disjoint contractions joining two polynomials.

Each monomial has exactly one end of each indicated line. No truncation.
A line acts only on its two momentum modes. Its actual BV operator supplies
the scalar, including the sign of the marked Laplacian.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from superpoly import gq


class Contractions:
    def __init__(self, space, labels):
        self.S = space
        self.labels = labels
        self._scalar = lru_cache(maxsize=32768)(self._entry)

    def _entry(self, line, x, y):
        product = self.S.mmul((x,), (y,))
        if product is None:  # identical Grassmann coordinates square to zero
            assert x==y and self.S.par[x]
            return 0
        sign, pair = product
        result = line({pair: gq(sign)})
        assert not result.keys() - {()}
        return result.get((), 0)

    def _split(self, poly, order):
        groups = defaultdict(list)
        par = self.S.par
        for mon, weight in poly.items():
            if not weight:
                continue
            rest = list(mon)
            ends = []
            odd = 0
            for label in order:
                j, = [k for k, x in enumerate(rest) if self.labels[x] == label]
                end = rest.pop(j)
                if par[end]:
                    odd += sum(par[x] for x in rest[:j])
                ends.append(end)
            groups[tuple(ends)].append((tuple(rest), -weight if odd % 2 else weight,
                                        sum(par[x] for x in rest) % 2))
        return groups

    def join(self, left, right, lines):
        if not left or not right:
            return {}
        if not lines:
            return self.S.mul(left, right)
        keys, ops = zip(*lines)
        par = self.S.par
        left = self._split(left, keys)
        right = self._split(right, keys)
        options = []
        for i, op in enumerate(ops):
            xs, ys = {x[i] for x in left}, {y[i] for y in right}
            table = {x: [(y, v) for y in ys if (v := self._scalar(op, x, y))] for x in xs}
            options.append(table)
        result = {}
        for xs, remnants in left.items():
            row = [tab[x] for x, tab in zip(xs, options)]
            for entries in product(*row):
                ys = tuple(y for y, v in entries)
                if ys not in right:
                    continue
                coeff, ypar = 1, 0
                for x, (y, value) in zip(xs, entries):
                    if ypar % 2 and par[x]:
                        coeff = -coeff
                    ypar += par[y]
                    coeff *= value
                for u, a, up in remnants:
                    factor = (-coeff if up and ypar % 2 else coeff) * a
                    for v, b, _ in right[ys]:
                        ordered = self.S.mmul(u, v)
                        if ordered is not None:
                            s, mon = ordered
                            value = (factor if s == 1 else -factor) * b
                            result[mon] = result[mon] + value if mon in result else value
        return self.S.clean(result)


def by_mode(md, momenta):
    names = {}
    for q in momenta:
        for p in (q, tuple(-x for x in q)):
            names[md.idx[p]] = q
    return Contractions(md.S, [names.get(g // md.n) for g in range(md.S.n)])


def fan_sum(fan, source, marked, operations, size):
    if not hasattr(fan, "_pairing"):
        fan._pairing = Contractions(fan.S, [fan.cls[g // size] for g in range(fan.S.n)])
    current = source
    for j in range(fan.n + 1):
        lines = []
        for edge in [("e", j)] + ([("r", j)] if j else []):
            heat, propagator = operations(edge)
            lines.append(("".join(map(str, edge)), heat if edge == marked else propagator))
        current = fan._pairing.join(current, fan.Iv[j], lines)
        if not current:
            return {}
    assert all(fan.cls[g // size].startswith("x") for mon in current for g in mon)
    return current
