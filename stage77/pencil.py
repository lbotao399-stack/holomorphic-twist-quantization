"""Lift a diagonal orbit sum to a determinant semi-invariant modulo the F-terms.

Each input is a list of four exponents A1,A2,B1,B2 for each colour. By
default the output is an explicit polynomial in all physical matrix entries.
"""

from collections import Counter
from itertools import combinations, permutations
from math import factorial, prod
import sympy as sp


def matrices(r):
    return [
        sp.Matrix(r, r, lambda i, j: sp.Symbol(f"{x}_{i + 1}_{j + 1}"))
        for x in ("A1", "A2", "B1", "B2")
    ]


def charge(powers):
    i, j, k, ell = powers
    assert all(isinstance(p, int) and p >= 0 for p in powers)
    return i + j - k - ell


def companion(fields, terms, B, reverse=False):
    """terms pairs a scalar coefficient with the four exponents of a monomial."""
    A1, A2, B1, B2 = fields
    r = A1.rows
    first = [sp.zeros(r) for _ in range(max(B, 1))]
    for coeff, (a, b, c, d) in terms:
        assert a + b - c - d == B
        left = [0] * a + [1] * b
        right = [B1] * c + [B2] * d
        if reverse:
            left.reverse()
            right.reverse()
        f = sp.eye(r)
        for i, back in enumerate(right):
            f = f * fields[left[i]] * back
        if B == 0:
            first[0] += coeff * f
            continue
        column = sum(left[len(right) :])
        first[max(column - 1, 0)] += coeff * f * (A2 if column else A1)
    rows = [sp.Matrix.hstack(*first)]
    for i in range(1, B):
        row = [sp.zeros(r) for _ in range(B)]
        row[i - 1], row[i] = -A2, A1
        rows.append(sp.Matrix.hstack(*row))
    return sp.Matrix.vstack(*rows)


def lift(fields, words, reverse=False):
    """An unsigned sum of distinct assignments to diagonal positions."""
    r = fields[0].rows
    assert r == len(words) > 0 and all(x.shape == (r, r) for x in fields)
    words = [tuple(w) for w in words]
    B = charge(words[0])
    assert all(charge(w) == B for w in words)
    if B < 0:
        fields = fields[2:] + fields[:2]
        words = [w[2:] + w[:2] for w in words]
        B = -B
    # Mixed determinant, no division by a field, and no auxiliary formal variables.
    ans = sp.S.Zero
    for k in range(1, r + 1):
        for subset in combinations(words, k):
            M = companion(fields, [(1, w) for w in subset], B, reverse)
            ans += (-1) ** (r - k) * M.det(method="berkowitz")
    return sp.expand(ans / prod(factorial(n) for n in Counter(words).values()))


def diagonal_check(words):
    r = len(words)
    values = tuple(range(1, 4 * r + 1))
    diag = [sp.diag(*values[i * r : (i + 1) * r]) for i in range(4)]
    want = sum(
        prod(values[i * r + j] ** p for j, w in enumerate(a) for i, p in enumerate(w))
        for a in set(permutations(words))
    )
    assert lift(diag, words) == want
    assert lift(diag, words, True) == want
    # Check the determinant character away from simultaneous diagonal frames.
    left = sp.Matrix(r, r, lambda i, j: int(bool(i >= j)) * (i + j + 2))
    right = sp.Matrix(r, r, lambda i, j: int(bool(i <= j)) * (i + j + 3))
    moved = [left * X * right.inv() for X in diag[:2]] + [
        right * Y * left.inv() for Y in diag[2:]
    ]
    expected = (left.det() / right.det()) ** charge(words[0]) * want
    assert lift(moved, words) == expected
    assert lift(moved, words, True) == expected


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "words",
        nargs="+",
        help="nonnegative exponents in the order A1,A2,B1,B2, comma separated",
    )
    args = parser.parse_args()
    words = [tuple(map(int, w.split(","))) for w in args.words]
    if any(len(w) != 4 or min(w) < 0 for w in words):
        parser.error("Expected four nonnegative powers in each colour")
    if len({charge(w) for w in words}) != 1:
        parser.error("Use one determinant weight in the flux block")
    print(lift(matrices(len(words)), words))


if __name__ == "__main__":
    main()
