"""All additional potential-dependent rows on ordered covariant jets.

Return polynomial coefficients at fixed field order. See the tensor table
in README. Multiply all outputs by 1/(16 pi**2). The generator is added to
Stage 88 before changing the sign for forward transport.
"""

from functools import lru_cache
from itertools import combinations
from math import prod
from typing import NamedTuple

import sympy as s
from simplex89 import cut, p, q, total


class Term(NamedTuple):
    channel: str
    i: int
    j: int
    coefficient: object


def spectator(i):
    return s.symbols(f"d{i}_0 d{i}_1")


def symbol(directions, momentum):
    return prod(momentum[d] for d in directions)


@lru_cache(maxsize=1024)
def response(name, d1, d2):
    out = p if name == "Z" else total
    jets = symbol(d1, q) * symbol(d2, tuple(a - b for a, b in zip(out, q)))
    return cut(name, jets)


def operator(word):
    """Select two active slots and keep the other tree jets in place.

    A V term with different sites includes derivatives of the field at i
    explicitly through spectator(i), never multiply those derivatives twice.
    """
    for tag, ds in word:
        if tag not in ("c", "dc0", "dc1", "b", "gamma", "psi") or any(
            d not in (0, 1) for d in ds
        ):
            raise ValueError((tag, ds))
    for i, j in combinations(range(len(word)), 2):
        left, a = word[i]
        right, b = word[j]
        if left == right == "gamma":
            yield Term("Z", i, j, response("Z", a, b))
    second = tuple(x - y for x, y in zip(total, q))
    for j, (field, b) in enumerate(word):
        if field != "gamma":
            continue
        for i, (other, a) in enumerate(word):
            if i != j and other in ("psi", "b", "gamma"):
                name = {"psi": "DY", "b": "bY", "gamma": "cY"}[other]
                value = response(name, a, b)
                if value:
                    yield Term(name, i, j, value)
            # One connection in an ordered jet, paired with gamma.
            momentum = second if i == j else spectator(i)
            before = total if i == j else tuple(x + y for x, y in zip(momentum, q))
            for pos, dot in enumerate(a):
                J = symbol(a[:pos], before) * symbol(a[pos + 1 :], momentum)
                if i != j:
                    J *= symbol(b, second)
                name = "V" + str(dot)
                value = cut(name, J)
                if value:
                    yield Term(name, i, j, value)


if __name__ == "__main__":
    for term in operator((("gamma", (0, 1)), ("psi", ()), ("gamma", (1,)))):
        print(*term)
