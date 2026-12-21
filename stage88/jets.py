"""Integrated gauge tangent, before the forward minus sign.

Use e.g. ordered((('gamma',(0,1)),('psi',()))) for an ordered pair
of derivatives acting on the first slot. Symmetric uses counts instead,
e.g. symmetric((('gamma',(1,1)),('psi',(0,0)))). Zero and one label
the two dotted directions. dc0 and dc1 include the first ghost derivative.
Multiply each output by the indicated tensor, power of g and factor in
README section 3, including 1/(16*pi**2). Coefficients are rational.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
from typing import NamedTuple


class Cut(NamedTuple):
    kind: str
    i: int
    j: int
    word: tuple
    coefficient: F


def validate(word, counts=False):
    for field, idx in word:
        if field not in ("c", "dc0", "dc1", "gamma", "psi", "b"):
            raise ValueError(field)
        if counts:
            if len(idx) != 2 or any(n < 0 or not isinstance(n, int) for n in idx):
                raise ValueError(idx)
        elif any(i not in (0, 1) for i in idx):
            raise ValueError(idx)


@lru_cache(None)
def moment(field, n):
    if field == "c":
        return F(1, n + 1)
    if field == "gamma":
        return F(1, 2 ** (n + 2) * (n + 2)) + F(
            2 ** (n + 1) - 1, 2 ** (n + 1) * (n + 1)
        )
    if field in ("dc0", "dc1", "b", "psi"):
        return F(1, n + 2)
    raise ValueError(field)


@lru_cache(None)
def weight(field, n, m):
    """Integral u^n (1-u)^m f_field(u) du."""
    return sum(
        ((-1) ** j * comb(m, j) * moment(field, n + j) for j in range(m + 1)), F()
    )


def parts(a):
    for subset in product(*(range(n + 1) for n in a)):
        yield (
            subset,
            tuple(n - r for n, r in zip(a, subset)),
            prod(comb(n, r) for n, r in zip(a, subset)),
        )


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def remove(a, k):
    return tuple(x - int(i == k) for i, x in enumerate(a))


def beta(m, n):
    return F(1, (m + n + 1) * comb(m + n, m))


def symmetric(word):
    """Symmetrized covariant jets with invariant final contraction only."""
    validate(word, True)
    for i, (left, a) in enumerate(word):
        if left == "b":
            yield Cut("self", i, i, word, F(-1))
        for j, (right, b) in enumerate(word):
            if i == j:
                continue
            for moved, rest, c in parts(a):
                n, m = sum(b), sum(moved)
                val = (
                    weight(right, n, m - 1)
                    if m
                    else -sum((moment(right, r) for r in range(n)), F())
                )
                if not val:
                    continue
                out = list(word)
                out[i] = left, rest
                out[j] = right, add(b, moved)
                yield Cut("move", i, j, tuple(out), c * val)
            if i > j:
                continue
            for k in range(2):
                d = 1 - k
                if not a[k] * b[d]:
                    continue
                for u, la, h in parts(remove(a, k)):
                    for v, lb, ways in parts(remove(b, d)):
                        out = list(word)
                        out[i] = left, la
                        out[j] = right, lb
                        out.append(("b", add(u, v)))
                        m, n = sum(u), sum(v)
                        c = (
                            (-1) ** k
                            * a[k]
                            * b[d]
                            * h
                            * ways
                            * beta(m, n)
                            / ((m + 1) * (n + 1))
                        )
                        yield Cut("curvature", i, j, tuple(out), c)


def counts(seq):
    return seq.count(0), seq.count(1)


def ordered(word):
    """No final invariant contraction is needed for these coefficients."""
    validate(word)
    root = tuple((field, counts(idx)) for field, idx in word)
    for i, (left, a) in enumerate(word):
        if left == "b":
            yield Cut("self", i, i, root, F(-1))
        for k, x in enumerate(a):
            before = counts(a[:k])
            after = counts(a[k + 1 :])
            yield Cut("move", i, i, root, moment(left, len(a) - 1 - k))
            for j, (right, b) in enumerate(word):
                if j != i:
                    for moved, rest, h in parts(before):
                        out = list(root)
                        out[i] = left, add(rest, after)
                        out[j] = right, add(root[j][1], add(moved, counts((x,))))
                        val = h * weight(right, len(b), sum(moved))
                        yield Cut("move", i, j, tuple(out), val)
                if j < i:
                    continue
                for position in range(k + 1 if i == j else 0, len(b)):
                    if b[position] == x:
                        continue
                    sign = (-1) ** x
                    for moved, rest, h in parts(before):
                        mid = counts(b[k + 1 : position] if i == j else b[:position])
                        for moved2, rest2, h2 in parts(mid):
                            out = list(root)
                            if i == j:
                                out[i] = (
                                    left,
                                    add(add(rest, rest2), counts(a[position + 1 :])),
                                )
                                val = F(1, sum(moved2) + 1)
                            else:
                                out[i] = left, add(rest, after)
                                out[j] = right, add(rest2, counts(b[position + 1 :]))
                                val = beta(sum(moved), sum(moved2))
                            out.append(("b", add(moved, moved2)))
                            yield Cut(
                                "curvature", i, j, tuple(out), sign * h * h2 * val
                            )
