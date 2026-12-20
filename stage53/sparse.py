"""Eliminate by short rows. Retain rational certificates for either outcome."""

from collections import defaultdict
from fractions import Fraction as Q
from heapq import heapify, heappush, heappop


def axpy(row, w, other):
    for k, v in other.items():
        new = row.get(k, 0) + w * v
        if new:
            row[k] = new
        else:
            row.pop(k, None)


def solve(columns, vec, track=True, verbose=False):
    rows = defaultdict(dict)
    names = []
    for j, (name, d) in enumerate(columns):
        names.append(name)
        for u, c in d.items():
            if c:
                rows[u][j] = Q(c)
    for u in vec:
        rows[u]
    ids = sorted(rows)
    matrix = [rows[u] for u in ids]
    del rows
    rhs = [Q(vec.get(u, 0)) for u in ids]
    conn = [set() for _ in names]
    for i, row in enumerate(matrix):
        for j in row:
            conn[j].add(i)
    heap = [(len(row), i) for i, row in enumerate(matrix)]
    heapify(heap)
    reduced = []
    history = [{i: 1} for i in range(len(ids))] if track else None
    while heap:
        n, i = heappop(heap)
        row = matrix[i]
        if row is None or len(row) != n:
            continue
        matrix[i] = None
        if not n:
            if rhs[i]:
                if history is None:
                    return False, len(reduced), {}
                return (
                    False,
                    len(reduced),
                    {ids[j]: c / rhs[i] for j, c in history[i].items()},
                )
            continue
        pivot = min(row, key=lambda j: (len(conn[j]), j))
        for j in row:
            conn[j].remove(i)
        lead = row[pivot]
        reduced.append((pivot, i, row))
        for k in sorted(conn[pivot]):
            coeff = -matrix[k][pivot] / lead
            for j, w in row.items():
                old = matrix[k].get(j, 0)
                c = old + coeff * w
                if c:
                    matrix[k][j] = c
                    if not old:
                        conn[j].add(k)
                else:
                    del matrix[k][j]
                    conn[j].remove(k)
            rhs[k] += coeff * rhs[i]
            if track:
                axpy(history[k], coeff, history[i])
            heappush(heap, (len(matrix[k]), k))
        if track:
            history[i] = None
        if verbose and len(reduced) % 500 == 0:
            print("pivots", len(reduced), "row length", n, flush=True)
    solution = {}
    for j, i, row in reversed(reduced):
        w = rhs[i] - sum(c * solution.get(k, 0) for k, c in row.items() if k != j)
        if w:
            solution[j] = w / row[j]
    return True, len(reduced), {names[j]: v for j, v in solution.items()}


def dot(a, b):
    return sum(c * b.get(k, 0) for k, c in a.items())
