"""The difference between ordinary and symmetrized covariant plus translations."""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage69"))
from ordinary import Ordinary, record, sp  # noqa: E402


def su2(g=1):
    return Ordinary(
        {p: sp.LeviCivita(*p).doit() for p in permutations(range(3))}, {}, {}, g
    )


def word(*letters):
    out = defaultdict(int)
    record(out, letters, 1)
    return dict(out)


def clean(data):
    # Only Laurent polynomials in loop units and polynomial vertices occur here.
    return {k: v for k, z in data.items() if (v := sp.expand(z))}


def add(*parts):
    out = defaultdict(int)
    for data in parts:
        for w, v in data.items():
            out[w] += v
    return clean(out)


def times(a, data):
    return {w: a * v for w, v in data.items() if a * v != 0}


def apply(operation, data):
    return add(*(times(v, operation(w)) for w, v in data.items()))


def relative(data):
    return {
        w: v
        for w, v in data.items()
        if not any(x == "c" and not (i or j) for x, _, i, j in w)
    }


def replace(w, slot, new):
    return word(*w[:slot], new, *w[slot + 1 :])


def derivative(index, w):
    return add(
        *(
            replace(w, k, (x, i, p + int(index == 0), q + int(index == 1)))
            for k, (x, i, p, q) in enumerate(w)
        )
    )


def contraction(index, w):
    rows = []
    sign = 1
    for k, (x, i, p, q) in enumerate(w):
        j = q if index == 0 else -p
        if x == "c" and j:
            rows.append(
                times(
                    sign * sp.Rational(j, (p + q) * (p + q + 1)),
                    replace(w, k, ("b", i, p - int(index == 1), q - int(index == 0))),
                )
            )
        if x in ("c", "beta"):
            sign = -sign
    return add(*rows)


class Jets:
    """Use physical letters from Stage 69 with an orthonormal compact Lie basis."""

    def __init__(self, ordinary):
        self.ordinary = ordinary
        self.action = lru_cache(4096)(ordinary.act)
        self.relative_action = lru_cache(4096)(self.relative_action)
        self.delta = lru_cache(2048)(self.delta)

    def relative_action(self, n, w):
        return relative(self.action(n, w))

    def s(self, n, x):
        return apply(lambda w: self.relative_action(n, w), x)

    def delta(self, n, index, w):
        a = self.s(n, contraction(index, w))
        b = apply(lambda z: contraction(index, z), self.relative_action(n, w))
        return add(a, b)

    def translate(self, n, index, x):
        v = apply(lambda w: self.delta(n, index, w), x)
        return v if n else add(v, apply(lambda w: derivative(index, w), x))

    def homotopy(self, n, x):
        first = apply(
            lambda w: contraction(0, w), apply(lambda w: self.delta(n, 1, w), x)
        )
        second = apply(
            lambda w: self.delta(n, 1, w), apply(lambda w: contraction(0, w), x)
        )
        return add(first, times(-1, second))
