"""Dotted SU(2) averaging of linear maps triangular in jet order."""

from collections import defaultdict
from functools import lru_cache
from math import comb, factorial
from translation import clean, record, sp


@lru_cache(8192)
def coefficients(w):
    """Choose r zero-to-one and s one-to-zero moves, signs added by the caller."""
    data = defaultdict(lambda: defaultdict(int))

    def fill(k, a, r, s, z):
        if k == len(w):
            record(data[r, s], a, z)
            return
        x, i, p, q = w[k]
        for u in range(p + 1):
            for v in range(q + 1):
                y = (x, i, p - u + v, q + u - v)
                fill(k + 1, a + (y,), r + u, s + v, z * comb(p, u) * comb(q, v))

    fill(0, (), 0, 0, 1)
    return {k: {w: v for w, v in row.items() if v} for k, row in data.items()}


def average(op, w):
    p = sum(i for _, _, i, _ in w)
    q = sum(j for _, _, _, j in w)
    out = defaultdict(int)
    for (r, s), orbit in coefficients(w).items():
        raw = defaultdict(int)
        for z, a in orbit.items():
            for t, b in op(z).items():
                raw[t] += a * b
        for t, b in raw.items():
            if not b:
                continue
            u = sum(i for _, _, i, _ in t)
            v = sum(j for _, _, _, j in t)
            assert u - v == p - q - 2 * (r - s)
            for (m, n), orbit_out in coefficients(t).items():
                if r + m != s + n:
                    continue
                k = p - r + v - n
                h = r + m
                assert k == q - s + u - m
                weight = (-1) ** (s + m) * sp.Rational(
                    factorial(k) * factorial(h), factorial(k + h + 1)
                )
                for z, a in orbit_out.items():
                    out[z] += weight * b * a
    return clean(out)
