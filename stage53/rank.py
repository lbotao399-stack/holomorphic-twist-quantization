"""Finite-field minors for lower bounds. Upper bounds use cycles over Q."""

from collections import defaultdict
from heapq import heapify, heappop, heappush
from math import isqrt
from quotient import basis, column


def minor(duals, degree, weight, prime=1009):
    assert prime >= 2 and all(prime % j for j in range(2, isqrt(prime) + 1))
    rows = defaultdict(dict)
    dim = 0
    for k, m in enumerate(basis(duals, degree, weight)):
        dim += 1
        for u, c in column(m).items():
            if c % prime:
                rows[u][k] = c % prime
    matrix = list(rows.values())
    del rows
    conn = [set() for _ in range(dim)]
    for i, row in enumerate(matrix):
        for j in row:
            conn[j].add(i)
    heap = [(len(row), i) for i, row in enumerate(matrix)]
    heapify(heap)
    pivots = 0
    while heap:
        n, i = heappop(heap)
        row = matrix[i]
        if row is None or len(row) != n:
            continue
        matrix[i] = None
        if not n:
            continue
        pivot = min(row, key=lambda j: (len(conn[j]), j))
        for j in row:
            conn[j].remove(i)
        inv = pow(row[pivot], -1, prime)
        pivots += 1
        for k in sorted(conn[pivot]):
            coeff = -matrix[k][pivot] * inv % prime
            for j, w in row.items():
                old = matrix[k].get(j, 0)
                c = (old + coeff * w) % prime
                if c:
                    matrix[k][j] = c
                    if not old:
                        conn[j].add(k)
                else:
                    del matrix[k][j]
                    conn[j].remove(k)
            heappush(heap, (len(matrix[k]), k))
    return dim, pivots


if __name__ == "__main__":
    result = [minor(6, g, 4) for g in range(5)]
    incoming = 0
    for g, (dim, r) in enumerate(result):
        upper = dim - r - incoming
        print(
            "degree",
            g,
            "dimension",
            dim,
            "rank bound",
            r,
            "cohomology upper bound",
            upper,
        )
        assert upper == int(g == 4)
        incoming = r
