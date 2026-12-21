"""Invariant two-site heat transport on unnormalised symmetric plus derivatives.

No gauge-group specialisation. Multiply an ordered term (i,j) by
kappa^{AB} rho_{i,A} rho_{j,B} and g^2/(8 pi^2) for the integrated
generator. The forward map has the opposite sign. Slots here are
('gamma' or 'psi', (number of dot+, number of dot-)).
"""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, prod


@lru_cache(None)
def moment(species, n):
    """Integral of u^n against the cut weight."""
    if species == "psi":
        return Fraction(1, n + 2)
    if species == "gamma":
        return Fraction(1, 2 ** (n + 2) * (n + 2)) + Fraction(
            2 ** (n + 1) - 1, 2 ** (n + 1) * (n + 1)
        )
    raise ValueError(species)


@lru_cache(None)
def coefficient(species, n, r):
    if r == 0:
        return -sum((moment(species, k) for k in range(n)), Fraction(0))
    return sum((-1) ** k * comb(r - 1, k) * moment(species, n + k) for k in range(r))


def pair(word, i, j):
    """Ordered segment i -> j. Keep the original order of the fields."""
    if not (0 <= i < len(word) and 0 <= j < len(word) and i != j):
        raise ValueError("Choose two distinct existing slots")
    left, a = word[i]
    right, b = word[j]
    for moved in product(*(range(h + 1) for h in a)):
        c = coefficient(right, sum(b), sum(moved))
        if c:
            c *= prod(comb(h, u) for h, u in zip(a, moved, strict=True))
            out = list(word)
            out[i] = (left, tuple(h - u for h, u in zip(a, moved, strict=True)))
            out[j] = (right, tuple(h + u for h, u in zip(b, moved, strict=True)))
            yield tuple(out), c


def transport(word):
    """Return the two colour positions, output word, and exact coefficient."""
    for i in range(len(word)):
        for j in range(len(word)):
            if i != j:
                for out, c in pair(word, i, j):
                    yield i, j, out, c


if __name__ == "__main__":
    for row in transport((("gamma", (2, 0)), ("psi", (0, 0)))):
        print(*row)
