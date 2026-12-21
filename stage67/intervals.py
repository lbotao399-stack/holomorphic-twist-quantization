"""Polarizations of the proper interval covariance of the full two-input matter numerator."""

from itertools import combinations
from random import Random
from join import Matrix, Two, b, c, pairs


def probe(n, rng):
    count = cancelled = 0
    for a, z in combinations(range(n + 1), 2):
        if a == 0 and z == n:
            continue
        for k in (1, 2):
            for directions in combinations(range(a + 1, z + 1), k):
                rails = [b]
                for j in range(1, n + 1):
                    if j <= a:
                        p = (a + 1 - j) * b
                    elif j > z:
                        p = -(j - z) * c
                    else:
                        p = Matrix(
                            [rng.randint(2, 17), rng.randint(-17, -1), 7, -4, 0, 0]
                        )
                    if j in directions:
                        p[5] = 1
                    rails.append(p)
                rails.append(-c)
                qs = [r - s for r, s in zip(rails, rails[1:])]
                w = Two(b, c, qs)
                f = tuple(range(n + 1))
                for i, second in pairs(f):
                    v = w.verify(f, i, second)
                    assert not sum(v)
                    cancelled += int(any(v))
                    count += 1
    print(n, "loops, variance tests / nonzero before sum", count, cancelled, flush=True)


def parallel(n, rng):
    tests = 0
    for j in range(n):
        f = tuple(range(j)) + ((j, j + 1),) + tuple(range(j + 2, n + 1))
        qs = [Matrix([rng.randrange(-9, 10) for _ in range(6)]) for _ in range(n + 1)]
        qs[j + 1][:2, 0] = 4 * qs[j][:2, 0]
        qs[0 if j else n] += b + c - sum(qs, 0 * b)
        w = Two(b, c, qs)
        for i, second in pairs(f):
            assert not sum(w.verify(f, i, second))
            tests += 1
    return tests


if __name__ == "__main__":
    rng = Random(673)
    count = 0
    for n in range(2, 6):
        probe(n, rng)
        count += parallel(n, rng)
    print("parallel insertions", count)
