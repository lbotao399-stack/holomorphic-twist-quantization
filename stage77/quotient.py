"""Exact weight multiplicities before taking the radical of the F-term ideal.

The letters in order are A1,A2,B1,B2. A monomial is a sorted sequence of
entry numbers. We use the dual of the diagonal coordinate action on functions
so an entry of a forward arrow has weight e_row - e'_column.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import gcd


def eliminate(rows, row):
    """Integer row operations over the rationals. Return the primitive residue."""
    row = {m: c for m, c in row.items() if c}
    while row:
        m = max(row)
        if m not in rows:
            break
        prev = rows[m]
        a, b = prev[m], row[m]
        if a == b:
            a = b = 1
        elif a == -b:
            a, b = 1, -1
        if a != 1:
            row = {k: a * v for k, v in row.items()}
        for k, v in prev.items():
            w = row.get(k, 0) - b * v
            if w:
                row[k] = w
            else:
                row.pop(k, None)
        if a != 1 and row:
            d = gcd(*row.values())
            if d > 1:
                row = {k: v // d for k, v in row.items()}
    if row:
        d = gcd(*row.values())
        if d > 1:
            row = {k: v // d for k, v in row.items()}
    return row


def merge(a, b):
    return tuple(sorted(a + b))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def character(rank, limit):
    """All unordered rank-one monomials of the same determinant weight."""
    single = defaultdict(list)
    for u in product(range(limit + 1), repeat=4):
        w = u[0] + u[1] - u[2] - u[3]
        if sum(u) + (rank - 1) * abs(w) <= limit:
            single[w].append(u)
    answer = Counter()
    for items in single.values():
        by_degree = sorted(items, key=sum)

        def take(start, n, u):
            if not n:
                answer[u] += 1
                return
            for k in range(start, len(by_degree)):
                v = by_degree[k]
                if sum(u) + n * sum(v) > limit:
                    break
                take(k, n - 1, plus(u, v))

        take(0, rank, (0,) * 4)
    return answer


def denominator(r):
    """Weyl denominator in the positive chamber at a determinant weight."""
    shifts = Counter()
    for perm in permutations(range(r)):
        sign = (-1) ** sum(i > j for k, i in enumerate(perm) for j in perm[k + 1 :])
        key = tuple(sorted(v - i for i, v in enumerate(perm)))
        shifts[key] += sign
    return [
        (p + q, a * b) for p, a in shifts.items() for q, b in shifts.items() if a * b
    ]


class Quotient:
    def __init__(self, r):
        self.r = r
        self.weights = []
        self.kinds = []
        for index, i, j in product(range(4), range(r), range(r)):
            w = [0] * (2 * r)
            if index < 2:
                w[i], w[r + j] = 1, -1
            else:
                w[r + i], w[j] = 1, -1
            self.kinds.append(index)
            self.weights.append(tuple(w))
        self.relations = list(self.fterms())
        self.count = lru_cache(20000)(self.count)
        self.basis = lru_cache(12)(self.basis)
        self.weyl = denominator(r)
        self.columns = self.pivots = self.inputs = self.blocks = 0

    def entry(self, t, i, j):
        return (t * self.r + i) * self.r + j

    def grade(self, m):
        u = [0] * 4
        w = (0,) * (2 * self.r)
        for index in m:
            u[self.kinds[index]] += 1
            w = plus(w, self.weights[index])
        return tuple(u), w

    def fterms(self):
        e = self.entry
        for i, j, t in product(range(self.r), range(self.r), range(4)):
            left, right = (0, 1) if t >= 2 else (2, 3)
            row = Counter()
            for k, ell in product(range(self.r), repeat=2):
                for a, b, sign in ((left, right, 1), (right, left, -1)):
                    m = tuple(sorted((e(a, i, k), e(t, k, ell), e(b, ell, j))))
                    row[m] += sign
            row = {m: c for m, c in row.items() if c}
            if row:
                grades = {self.grade(m) for m in row}
                assert len(grades) == 1
                yield *grades.pop(), row

    def count(self, t, n):
        start = t * self.r**2
        d = defaultdict(list)
        for m in combinations_with_replacement(range(start, start + self.r**2), n):
            d[self.grade(m)[1]].append(m)
        return d

    def monomials(self, u, w):
        if min(u) < 0:
            return

        # Match weights of A and B monomials by a meet-in-the-middle sum.
        def pair(i):
            d = defaultdict(list)
            for x, a in self.count(i, u[i]).items():
                for y, b in self.count(i + 1, u[i + 1]).items():
                    d[plus(x, y)].extend(m + n for m in a for n in b)
            return d

        a = pair(0)
        b = pair(2)
        for x, left in a.items():
            right = b.get(minus(w, x), ())
            for m in left:
                for n in right:
                    yield m + n

    def basis(self, u, w):
        rows = {}
        for s, z, relation in self.relations:
            for m in self.monomials(minus(u, s), minus(w, z)):
                self.inputs += 1
                row = eliminate(rows, {merge(m, k): c for k, c in relation.items()})
                if row:
                    rows[max(row)] = row
        self.pivots += len(rows)
        self.blocks += 1
        return rows

    def multiplicity(self, u):
        w, d = divmod(u[0] + u[1] - u[2] - u[3], self.r)
        if d:
            return 0
        weight = (w,) * self.r + (-w,) * self.r
        result = 0
        for delta, c in self.weyl:
            v = plus(weight, delta)
            if sum(abs(a) for a in v) > 2 * sum(u):
                continue
            total = sum(1 for _ in self.monomials(u, v))
            if total:
                self.columns += total
                rank = len(self.basis(u, v))
                assert 0 <= rank <= total
                result += c * (total - rank)
        return result

    def check(self, limit):
        expected = character(self.r, limit)
        cases = 0
        totals = Counter()
        for n in range(limit + 1):
            for i, j, k in product(range(n + 1), repeat=3):
                ell = n - i - j - k
                if min(i, j, k, ell) < 0 or (i + j - k - ell) % self.r:
                    continue
                if i < j or k < ell or (i, j) < (k, ell):
                    continue
                u = i, j, k, ell
                cases += 1
                a = self.multiplicity(u)
                assert a == expected[u], (u, a, expected[u])
                totals[n] += a
        print("rank / degree / flavour orbits", self.r, limit, cases)
        print(
            "weights / monomials / F-term multiples / pivots",
            self.blocks,
            self.columns,
            self.inputs,
            self.pivots,
        )
        print(
            "all flavour multiplicities",
            sorted(
                Counter(
                    {
                        n: sum(a for u, a in expected.items() if sum(u) == n)
                        for n in totals
                    }
                ).items()
            ),
            flush=True,
        )


if __name__ == "__main__":
    import sys

    Quotient(int(sys.argv[1])).check(int(sys.argv[2]))
