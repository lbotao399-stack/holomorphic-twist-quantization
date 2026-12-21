"""Exact derivative-symbol ranks, with the vector curvature built from the connection."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import comb, gcd


def rank(rows):
    basis = {}
    for row in rows:
        row = {m: c for m, c in row.items() if c}
        while row:
            i = max(row)
            if i not in basis:
                g = gcd(*row.values())
                basis[i] = {m: c // g for m, c in row.items()}
                break
            old = basis[i]
            p, q = row[i], old[i]
            for k in row:
                row[k] *= q
            for m, c in old.items():
                value = row.get(m, 0) - p * c
                if value:
                    row[m] = value
                else:
                    row.pop(m, None)
    return len(basis)


def powers(n):
    if n < 0:
        return
    for s in combinations_with_replacement(range(4), n):
        yield tuple(s.count(i) for i in range(4))


def append(w, *es):
    a = list(w)
    for e in es:
        a[e] += 1
    return tuple(a)


def curvature(i, j, dotted):
    """Twice a symmetric curvature, using epsilon^{+-}=+1."""

    def index(i, j):
        return 2 * j + i if dotted else 2 * i + j

    out = Counter()
    for a, b in [(i, j), (j, i)]:
        out[index(a, 0), index(b, 1)] += 1
        out[index(a, 1), index(b, 0)] -= 1
    return out


def check(n):
    def size(m):
        return comb(m + 3, 3) if m >= 0 else 0

    scalar = []
    spin = []
    f = []
    fb = []
    for w in powers(n - 2):
        scalar.append({append(w, 0, 3): 1, append(w, 1, 2): -1})
    for w in powers(n - 1):
        for i in range(2):
            spin.append({(append(w, 2 * i), 1): 1, (append(w, 2 * i + 1), 0): -1})
    # Use general spinor polarizations on all the undotted and dotted slots.
    symmetric = [defaultdict(Counter) for _ in range(3)]
    for w in powers(n):
        u = w[2] + w[3]
        v = w[1] + w[3]
        factor = 1
        total = n
        for i in w:
            factor *= comb(total, i)
            total -= i
        symmetric[0][u, v][w] += factor
        for i in range(2):
            symmetric[1][u, v + i][w, i] += factor
        for i, j in combinations_with_replacement(range(2), 2):
            for dotted, rows in [(False, f), (True, fb)]:
                row = {
                    (append(w, e), k): m
                    for (e, k), m in curvature(i, j, dotted).items()
                }
                rows.append(row)
                if dotted:
                    for key, m in row.items():
                        symmetric[2][u, v + i + j][key] += (
                            factor * m * (1 if i == j else 2)
                        )
    a, b, c = [list(d.values()) for d in symmetric]
    assert [len(a), len(b), len(c)] == [
        (n + 1) * (n + 1),
        (n + 1) * (n + 2),
        (n + 1) * (n + 3),
    ]
    assert len(scalar) + len(a) == rank(scalar + a) == size(n)
    assert len(spin) + len(b) == rank(spin + b) == 2 * size(n)
    assert rank(f + fb) == 4 * size(n + 1) - size(n + 2)
    assert len(f) + len(c) == rank(f + c) == rank(f + fb)
    return [size(n), 2 * size(n), len(f) + len(c)]


def main(limit=10):
    results = [check(n) for n in range(limit + 1)]
    print(
        "jets 0 to",
        limit,
        "scalar, spinor and vector total dimensions",
        [sum(t) for t in zip(*results)],
    )
    print("last order", results[-1])


if __name__ == "__main__":
    main()
