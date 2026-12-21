"""Finite heat coefficients on a marked one-loop word in four dimensions.

Units: multiply by 1/(16*pi**2) exactly once. Each edge has momentum
q+shift, a denominator (momentum squared)**power and heat rate 0 or 1
(or any nonnegative integer). Put all signed numerators into numerator,
including factors of i on differentiated slots. Use a rate-zero term
together with its subtraction partner as explained in RADIAL.md.
"""

from collections import defaultdict
from functools import lru_cache
from math import comb, factorial, prod
from typing import NamedTuple

import sympy as s

q = s.symbols("q1:5")
zero = (0,) * 4


class Edge(NamedTuple):
    shift: tuple = zero
    power: int = 0
    rate: int = 1


class Word(NamedTuple):
    numerator: object
    epsilon: int
    edges: tuple


@lru_cache(None)
def sphere(powers):
    if any(j % 2 for j in powers):
        return s.S.Zero
    degree = sum(powers) // 2
    return s.Rational(
        prod(prod(range(1, j, 2)) for j in powers),
        2**degree * factorial(degree + 1),
    )


@lru_cache(256)
def shifted(shift, power, rate, order):
    """Coefficients (Taylor order, number of heat derivatives) on the unit sphere."""
    if shift == zero:
        return {(0, 0): s.S.One}
    linear = 2 * sum(k * p for k, p in zip(q, shift, strict=True))
    constant = sum(p**2 for p in shift)
    out = defaultdict(int)
    # Choose m factors of 2 z q.p + z^2 p^2,
    # h from the heat factor, m-h from the denominator.
    for m in range(order + 1):
        for h in range(m + 1):
            if not power and h != m:
                continue
            c = (
                (-1) ** m
                * s.Rational(rate**h, factorial(h))
                * (comb(power + m - h - 1, m - h) if power else 1)
            )
            if not c:
                continue
            for j in range(min(m, order - m) + 1):
                out[m + j, h] += c * comb(m, j) * linear ** (m - j) * constant**j
    return dict(out)


def coefficients(words):
    totals = defaultdict(int)
    for numerator, epsilon, edges in words:
        if not all(e.power >= 0 and e.rate >= 0 for e in edges) or epsilon < 0:
            raise ValueError("Negative heat power, rate or denominator")
        rate = sum(e.rate for e in edges)
        denom = sum(e.power for e in edges)
        pieces = defaultdict(int)
        for powers, c in s.Poly(numerator, *q).terms():
            need = 4 + sum(powers) - 2 * (denom + epsilon)
            if need >= 0 and c:
                pieces[need] += c * prod(x**n for x, n in zip(q, powers))
        for need, poly in pieces.items():
            t = {(0, 0): poly}
            for edge in edges:
                new = defaultdict(int)
                mult = shifted(*edge, need)
                for (k, i), v in t.items():
                    for (j, h), w in mult.items():
                        if k + j <= need:
                            new[k + j, i + h] += v * w
                t = new
            for (k, h), v in t.items():
                if k != need:
                    continue
                totals[rate, h + epsilon] += sum(
                    c * sphere(powers) for powers, c in s.Poly(v, *q).terms()
                )
    return {key: s.factor(v) for key, v in totals.items() if s.expand(v)}


def finite(words):
    """Integrate the local coefficient of a group of short-boundary words."""
    result = logs = s.S.Zero
    for (rate, j), value in coefficients(words).items():
        if not rate:
            raise ValueError("Unregulated term. Combine contacts before integrating.")
        if j == 0:
            logs += value
            result -= value * s.log(rate)
        else:
            result += value * s.Rational(factorial(j - 1), rate**j)
    if s.expand(logs) != 0:
        raise ValueError("Missing subtraction partner or unmarked nonlocal word")
    return s.factor(result)
