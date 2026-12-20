"""Separate moments of the BMHV cuts. Same inputs as Stage 42 period.py.
All functions return the coefficient including division by the loop number.
No random numbers or numerical quadrature.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage42" / "eft"))
from period import ordered_numerator, fan_moment, moment, bump  # noqa: E402


@lru_cache(maxsize=32768)
def pivot(pairs, idx, h=None):
    """Ordered exponential integral including alpha_idx/nu_idx.
    h=None for ordinary fans. h>=0 is the exponent on the extra beta_0
    of an arm. Its independent factorial h! is included by the caller.
    """
    left, right = pairs[:idx], pairs[idx + 1 :]
    p, q = pairs[idx]
    result = Q(0)
    unmarked = Q(0)
    for k in product(*(range(a + 1) for a, b in left)):
        lhs = tuple((a - u, b + u) for (a, b), u in zip(left, k))
        left_factor = ordered_numerator(lhs)
        for (a, b), u in zip(left, k):
            left_factor *= comb(a, u)
        for lags in product(*(range(b + 1) for a, b in right)):
            rhs = tuple((a + v, b - v) for (a, b), v in zip(right, lags))
            term = left_factor * ordered_numerator(rhs) * factorial(p + q + 1)
            for (a, b), v in zip(right, lags):
                term *= comb(b, v)
            i = p + sum(k) + sum(a + 1 for a, b in right)
            j = q + sum(lags) + sum(b + 1 for a, b in left)
            term *= Q(factorial(i) * factorial(j), factorial(i + j + 1))
            unmarked += term
            result += term / (j if h is None else j + h + 1)
    assert unmarked == ordered_numerator(pairs)
    return result


def fan(pairs):
    """Dict of unnormalized cell moments, by line, for an ordinary fan."""
    n = len(pairs) - 1
    assert n > 0 and all(a >= 0 and b >= 0 for a, b in pairs)
    total = fan_moment(pairs)

    def term(i, j):
        # beta_j alpha_i/nu_i, including the compensating beta_j.
        updated = bump(pairs, j, 1)
        p, q = map(sum, zip(*pairs))
        return pivot(updated, i) / (factorial(n + p) * factorial(n + q))

    answer = {("t", i): (total - term(i, i)) / n for i in range(n + 1)}
    for j in range(1, n + 1):
        answer["u", j] = sum(term(j - 1, k) - term(j, k) for k in range(j)) / n
    assert sum(answer.values()) == total and min(answer.values()) > 0
    return answer


def spider(center, arms):
    """The central spoke is ('t',0). Each arm starts at vertex 1.
    Other keys are (kind, arm starting at 1, vertex starting at 1).
    """
    n = sum(len(pairs) for h, pairs in arms)
    assert n and center >= 0 and all(pairs and h >= 0 for h, pairs in arms)
    total = moment(center, arms)
    answer = {("t", 0): (total - moment(center + 1, arms)) / n}
    for arm, (h, pairs) in enumerate(arms):
        m = len(pairs)

        @lru_cache(None)
        def term(idx, j, extra):
            # Y_idx beta_j alpha_extra. Index 0 for beta means beta_0.
            # extra=None means no extra alpha. Y_0 = 1/beta_0.
            new = bump(pairs, extra - 1, 0) if extra is not None else pairs
            if idx == 0:
                assert j == 0
                data = (h, new)
            else:
                new = bump(new, j - 1, 1) if j else new
                data = (h + int(not j), new)
            factor = moment(center, arms[:arm] + (data,) + arms[arm + 1 :])
            if idx == 0:
                return factor
            # The degree in this beta simplex drops by one from Y_idx.
            degree = m + data[0] + sum(b for a, b in new)
            return (
                factor * degree * pivot(new, idx - 1, data[0]) / ordered_numerator(new)
            )

        for j in range(1, m + 1):
            answer["t", arm + 1, j] = (total - term(j, j, None) - term(j, 0, j)) / n

            def edge(idx):
                return sum(term(idx, k, None) for k in range(j)) - sum(
                    term(idx, 0, k) for k in range(j, m + 1)
                )

            answer["u", arm + 1, j] = (edge(j - 1) - edge(j)) / n
        term.cache_clear()
    assert sum(answer.values()) == total and min(answer.values()) > 0
    return answer


def central(center, arms):
    """Closed form if only center and beta_i0 have powers.
    arms is a tuple of (power of beta_i0, number of vertices).
    """
    n = sum(m for h, m in arms)
    assert n
    integral = moment(center, tuple((h, ((0, 0),) * m) for h, m in arms))
    d = n + 2 + center
    ans = {("t", 0): integral / d}
    for i, (h, m) in enumerate(arms, 1):
        for j in range(1, m + 1):
            diagonal = Q(2, m + 1) * (j + Q((h + 1) * (m - j + 1), d)) / (h + j + 1)
            rail = Q((h + 1) * (m + 1) + j * (j - 1), m + 1) - Q(
                (h + 1) * (m - j + 1) * (m - j + 2), d * (m + 1)
            )
            ans["t", i, j] = integral * (1 - diagonal) / n
            ans["u", i, j] = integral * rail / ((h + j) * (h + j + 1) * n)
    assert sum(ans.values()) == integral and min(ans.values()) > 0
    return ans
