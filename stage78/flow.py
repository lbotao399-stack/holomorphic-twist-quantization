"""Finite source map for the image of an odd density by the gauge differential.

Use the same jets as stage43/derivative.py and the same stripped loop factor.
The auxiliary c of colour -1 encodes a constant odd coefficient placed at left.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43"))
from derivative import JetCharge, odd  # noqa: E402
from charge import add, tidy  # noqa: E402

DT = ("c", -1, 0, 0)


def mix(*parts):
    out = defaultdict(int)
    for a, x in parts:
        for w, k in x.items():
            out[w] += a * k
    return tidy(out)


class Flow:
    """The generators C and rho include g and ig respectively, as in Stage 42."""

    def __init__(self, C, rho, G):
        assert all(a >= 0 for a, *_ in C) and all(a >= 0 for a, *_ in rho)
        assert all(
            sum(map(odd, m)) % 2
            and all(
                i >= 0 and (tag == "gamma" or (tag == "c" and p + q))
                for tag, i, p, q in m
            )
            for m in G
        )
        self.q = JetCharge(C, rho, {})
        self.P = self.q.linear(0, G)
        assert not any(tag == "c" and not (p + q) for m in self.P for tag, i, p, q in m)
        self.p = JetCharge(C, rho, self.P)
        self.g = JetCharge(C, rho, {(DT,) + m: v for m, v in G.items()})
        self.R = lru_cache(4096)(self.R)

    def R(self, n, w):
        """Coefficient of dt at left, including permutation of odd spectators."""
        assert all(i >= 0 for tag, i, p, q in w)
        o = defaultdict(int)
        for v, z in self.g.act(n, w).items():
            if DT in v:
                i = v.index(DT)
                add(o, v[:i] + v[i + 1 :], z * (-1) ** sum(map(odd, v[:i])))
        return tidy(o)

    def linearR(self, n, x):
        return mix(*((v, self.R(n, u)) for u, v in x.items()))

    def transport(self, n, x, t=1):
        """Loop coefficient of exp(t R), from the deformed to the original basis."""
        count = max((sum(y[0] in ("beta", "b") for y in w) for w in x), default=0)
        powers = [x] + [{} for _ in range(n)]
        total = dict(powers[n])
        for j in range(1, count - n + 1):
            powers = [
                mix(*((1, self.linearR(i, powers[m - i])) for i in range(m + 1)))
                for m in range(n + 1)
            ]
            total = mix((1, total), (t**j * F(1, factorial(j)), powers[n]))
        return total

    def test(self, n, w):
        left = [self.q.linear(n - i, self.R(i, w)) for i in range(n + 1)]
        right = [self.linearR(n - i, self.q.act(i, w)) for i in range(n + 1)]
        changed = mix((1, self.p.act(n, w)), (-1, self.q.act(n, w)))
        comm = mix(*[(1, x) for x in left], *[(-1, x) for x in right])
        assert comm == changed, (n, w, len(comm), len(changed))
        return changed, left, right
