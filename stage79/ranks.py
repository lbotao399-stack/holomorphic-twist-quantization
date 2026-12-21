"""Full finite components for one SU(2) adjoint and zero potential.

Work after inverting g. Use Cartan weights on the complexified adjoint
in the basis H,E,F with [H,E]=2E, [H,F]=-2F and [E,F]=H.
"""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from boundary import c, gamma, product, trace

bracket = {(1, 0, 1): 2, (2, 0, 2): -2, (0, 1, 2): 1}
C = {**bracket, **{(k, j, i): -v for (k, i, j), v in bracket.items()}}
rho = {(i, k, j): -v for (k, i, j), v in C.items()}


def spin(i, a):
    return c(i, 1 - a, a)


def weight(w):
    return sum((0, 2, -2)[i] * (-1 if t == "gamma" else 1) for t, i, _, _ in w)


@lru_cache(None)
def basis(k, r):
    if r < 0 or k < 0:
        return ()
    return tuple(
        w + x
        for w in combinations(sorted(spin(i, a) for i in range(3) for a in range(2)), r)
        for x in combinations_with_replacement([gamma(i) for i in range(3)], k)
    )


def classical(k, r):
    for i in range(3):
        for a in range(2):
            rel = {
                (spin(j, a), gamma(h2)): v for (j, h2, h), v in rho.items() if h == i
            }
            for w in basis(k - 1, r - 1):
                yield product(rel, {w: 1})
            for b in range(a, 2):
                rel = {
                    (spin(j, a), spin(h2, b)): v
                    for (h, j, h2), v in C.items()
                    if h == i
                }
                for w in basis(k, r - 2):
                    yield product(rel, {w: 1})


def quantum(k, r):
    for w in basis(k + 1, r - 2):
        for i in range(3):
            yield trace(rho, {i: {w: 1}})


def block(k, r):
    # Exactness of invariants permits working with all covariant coefficients.
    # For an sl2 module the number of trivial summands is dim V_0 - dim V_2.
    coeff = {0: 1, 2: -1}
    count = sum(coeff.get(weight(w), 0) for w in basis(k, r))
    cols = 0
    pivots = {}
    dims = [count]
    for data in (classical, quantum):
        for v in data(k, r):
            if not v:
                continue
            cols += 1
            labels = {weight(w) for w in v}
            assert len(labels) == 1
            label = labels.pop()
            if label not in coeff:
                continue
            v = {w: F(x) for w, x in v.items()}
            while v:
                i = max(v)
                if i not in pivots:
                    count -= coeff[label]
                    pivots[i] = {w: x / v[i] for w, x in v.items()}
                    break
                x = v[i]
                for w, z in pivots[i].items():
                    v[w] = v.get(w, 0) - x * z
                    if not v[w]:
                        del v[w]
        dims.append(count)
    expected = 1 if k % 2 == 0 and r in (0, 2) else 2 if k % 2 == 1 and r == 1 else 0
    assert dims[1:] == [expected, expected if r != 2 else 0], (k, r, dims)
    return cols, dims


def check(limit=6):
    cols, size = 0, 0
    totals = defaultdict(int)
    for k in range(limit + 1):
        for r in range(7):
            n, dims = block(k, r)
            cols += n
            size += len(basis(k, r))
            for i, d in enumerate(dims):
                totals[i] += d
    print(
        "adjoint scalar degree 0 to",
        limit,
        "all exterior degrees, words / columns",
        size,
        cols,
    )
    print(
        "invariant dimensions before / classical / quantum over Laurent series",
        list(totals.values()),
    )


if __name__ == "__main__":
    check()
