"""Gauge and matter tensors along an ordered response kernel.

C[a,b,c] = f_bc^a, rho[a,j,i] = (-i t_a)^j_i, before multiplying by g.
K is the lower invariant metric, inverse is its inverse. W and Wbar
use ordinary monomial coefficients. All external b slots are raised.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
import sympy as s
from opened import external, jet


def combine(terms):
    out = defaultdict(int)
    for key, c in terms:
        out[key] += c
    return {k: s.expand(v) for k, v in out.items() if s.expand(v)}


def canonical(letters):
    fields = [a for a in letters if a[0] in "cf"]
    if len(set(fields)) != len(fields):
        return (), 0
    n = sum(u > v for i, u in enumerate(fields) for v in fields[i + 1 :])
    return tuple(sorted(letters)), (-1) ** n


def deriv(poly, n):
    for monomial, coeff in poly.items():
        for indices in permutations(range(len(monomial)), n):
            selected = tuple(monomial[i] for i in indices)
            rest = tuple(("g", a) for i, a in enumerate(monomial) if i not in indices)
            yield selected, rest, s.sympify(coeff)


def differentiate(block, x, y):
    # Powers of the derivative of a product, with genuine multiplicities.
    if not block:
        if not x and not y:
            yield (), 1
        return
    if len(block) == 1:
        yield (block[0] + (x, y),), 1
        return
    for i, j in product(range(x + 1), range(y + 1)):
        for more, c in differentiate(block[1:], x - i, y - j):
            yield (block[0] + (i, j),) + more, c * s.binomial(x, i) * s.binomial(y, j)


def distribute(blocks, poly):
    roots = [x for i in range(len(blocks)) for x in external(i)[:2]]
    for powers, c in s.Poly(poly, *roots).terms():
        possibilities = [
            differentiate(block, *powers[2 * i : 2 * i + 2])
            for i, block in enumerate(blocks)
        ]
        for term in product(*possibilities):
            out = tuple(x for part, v in term for x in part)
            yield out, c * s.prod(v for part, v in term)


def charge(label):
    return {"f": 1, "g": -1}.get(label, 0)


class Theory:
    def __init__(self, C, rho, W=None, Wbar=None, g=1, K=None, inverse=None):
        self.metric = K
        self.inverse = inverse
        if (K is None) != (inverse is None):
            raise ValueError("give both metric and inverse")
        self.g = g
        self.C = C
        self.rho = rho
        self.W = {} if W is None else W
        self.Wbar = {} if Wbar is None else Wbar
        self.options = lru_cache(None)(self._options)
        self.tensors = lru_cache(2048)(self._tensors)

    def lower(self, a):
        if self.metric is None:
            yield a, 1
        else:
            for (i, j), k in self.metric.items():
                if i == a:
                    yield j, k

    def attach(self, kind, i):
        if kind or self.inverse is None:
            yield i, 1
        else:
            for (a, b), k in self.inverse.items():
                if a == i:
                    yield b, k

    def coupling(self, label, left):
        # Internal charges are left and right. When the outgoing letter is
        # a gauge slot and both internals are gauge, use f_{L R Z}.
        if label in "cbgf":
            z = charge(label)
            right = -left - z
            if left == right == z == 0:
                for (a, b, c), f in self.C.items():
                    for e, k in self.lower(a):
                        yield b, c, right, ((label, e),), k * f * self.g
            else:
                order = (left, right, z)
                if set(order) != {-1, 0, 1}:
                    return
                sign = 1 if order in ((0, 1, -1), (1, -1, 0), (-1, 0, 1)) else -1
                for (a, j, i), rho in self.rho.items():
                    index = {0: a, -1: j, 1: i}
                    yield (
                        index[left],
                        index[right],
                        right,
                        ((label, index[z]),),
                        sign * rho * self.g,
                    )
        elif label == "D":
            if left == -1:
                for (i, j), tail, c in deriv(self.Wbar, 2):
                    yield i, j, -1, tail, c
        elif label in "YZ":
            if left == 1:
                for (i, j, k), unused, c in deriv(self.W, 3):
                    if unused:
                        continue
                    if label == "Y":
                        yield i, j, 1, (("f", k),), c / 3
                    else:
                        for (h,), tail, d in deriv(self.Wbar, 1):
                            if h == k:
                                yield i, j, 1, tail, -c * d / 3
        else:
            raise ValueError(label)

    def _options(self, label, kind, index):
        return tuple(
            (b, right, out, c * k)
            for a, k in self.attach(kind, index)
            for lft, b, right, out, c in self.coupling(label, -kind)
            if a == lft
        )

    def _tensors(self, first, last, w):
        state = {(charge(first[0]), first[1], ()): 1}
        for label in w:
            state = combine(
                ((r, b, tail + (out,)), v * c)
                for (kind, index, tail), v in state.items()
                for b, r, out, c in self.options(label, kind, index)
            )
        return combine(
            (tail, v * k)
            for (kind, index, tail), v in state.items()
            if kind == -charge(last[0])
            for j, k in self.attach(kind, index)
            if j == last[1]
        )

    def pair(self, first, last, split=False):
        """Fields are (letter,component,dotted index tuple). Keep this order."""
        pair = first[0] + last[0]
        for w, poly in jet(pair, first[2], last[2], split):
            for blocks, tensor in self.tensors(first[:2], last[:2], w).items():
                for out, c in distribute(blocks, poly):
                    yield out, tensor * c

    def act_pair(self, first, last, split=False):
        def terms():
            for out, c in self.pair(first, last, split):
                word, sign = canonical(out)
                yield word, c * sign

        return combine(terms())
