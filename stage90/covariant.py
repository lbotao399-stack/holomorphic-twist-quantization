"""Ordered covariant words before invariant contraction. All indices are
components here. Use the two-slot kernel only after the full expansion has
been differentiated. v0/v1 in intermediate expressions are always active.
"""

from collections import defaultdict
from itertools import combinations
from functools import lru_cache

import sympy as s
from colour import Theory, canonical, combine


def add_derivative(word, i, d):
    return (
        word[:i]
        + ((word[i][0], word[i][1], tuple(sorted(word[i][2] + (d,)))),)
        + word[i + 1 :]
    )


def active(word):
    return sum(tag in ("0", "1") for tag, _, _ in word)


def mult(left, right):
    return combine(
        (a + b, c * d)
        for a, c in left.items()
        for b, d in right.items()
        if active(a) + active(b) <= 2
    )


def position_sign(w, i, j):
    f = [int(a[0] in "cf") for a in w]
    return (-1) ** (f[i] * sum(f[:i]) + f[j] * (sum(f[:j]) - f[i]))


class Covariant(Theory):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.site = lru_cache(1024)(self._site)
        self.ordered_pair = lru_cache(4096)(self._pair)

    def generators(self, tag, i):
        if tag in ("c", "dc0", "dc1", "b", "F"):
            for (j, a, k), v in self.C.items():
                if j == i:
                    yield a, k, v
        elif tag == "f":
            for (a, j, k), v in self.rho.items():
                if j == i:
                    yield a, k, v
        elif tag == "g":
            for (a, j, k), v in self.rho.items():
                if k == i:
                    yield a, j, -v
        else:
            raise ValueError(tag)

    def _site(self, tag, i, ds):
        if not ds:
            if tag in ("dc0", "dc1"):
                return {(("c", i, (int(tag[-1]),)),): 1}
            if tag == "F":
                # The literal plus curvature with no antifield.
                return combine(
                    [((("1", i, (0,)),), 1), ((("0", i, (1,)),), -1)]
                    + [
                        ((("0", a, ()), ("1", b, ())), self.g * v)
                        for (j, a, b), v in self.C.items()
                        if j == i
                    ]
                )
            if tag == "b":
                return combine(
                    [((("b", i, ()),), 1)]
                    + [
                        ((("0", a, ()), ("1", b, ())), s.I * self.g * v / 2)
                        for (j, a, b), v in self.C.items()
                        if j == i
                    ]
                )
            if tag not in ("g", "f", "c"):
                raise ValueError(tag)
            return {((tag, i, ()),): 1}
        d = ds[0]
        if d not in (0, 1):
            raise ValueError(ds)
        vals = defaultdict(int)
        for w, c in self.site(tag, i, ds[1:]).items():
            for k in range(len(w)):
                vals[add_derivative(w, k, d)] += c
        for a, k, rho in self.generators(tag, i):
            for w, c in self.site(tag, k, ds[1:]).items():
                if active(w) < 2:
                    vals[((str(d), a, ()),) + w] += rho * c * self.g
        return {k: s.expand(v) for k, v in vals.items() if s.expand(v)}

    def expand_word(self, word):
        result = {(): 1}
        for letter in word:
            result = mult(result, self.site(*letter))
        return result

    def _pair(self, x, y, split):
        return tuple(self.pair(x, y, split))

    def plain(self, w, split=False):
        for i, j in combinations(range(len(w)), 2):
            tail = w[:i] + w[i + 1 : j] + w[j + 1 :]
            if active(tail):
                continue
            spectators = tuple((a, b, d.count(0), d.count(1)) for a, b, d in tail)
            sign = position_sign(w, i, j)
            for out, v in self.ordered_pair(w[i], w[j], split):
                key, sig = canonical(out + spectators)
                if sig:
                    yield key, sign * sig * v

    def act(self, word, split=False):
        return combine(
            (key, v * c)
            for w, c in self.expand_word(word).items()
            for key, v in self.plain(w, split)
        )

    def linear(self, terms, split=False):
        return combine(
            (key, v * c)
            for w, c in terms.items()
            for key, v in self.act(w, split).items()
        )
