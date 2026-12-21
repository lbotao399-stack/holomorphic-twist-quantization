"""All diagonal and mixed polarizations of the possible first inner variance."""

from random import Random
from itertools import combinations
from scalar import Scalar, b, c
from action import Matrix, det


def intervals(n):
    rng = Random(6400 + n)
    count = cancelled = 0
    for a, z in combinations(range(n + 1), 2):
        if (a, z) == (0, n):
            continue
        for k in (1, 2):
            for directions in combinations(range(a + 1, z + 1), k):
                rails = [b]
                for i in range(1, n + 1):
                    if i <= a:
                        p = (a - i + 1) * b
                    elif i > z:
                        p = -(i - z) * c
                    else:
                        p = Matrix(
                            [rng.randint(1, 17), rng.randint(-17, -1), 4, -2, 0, 0]
                        )
                    if i in directions:
                        p[4] = 1
                    rails.append(p)
                rails.append(-c)
                qs = [x - y for x, y in zip(rails, rails[1:])]
                w = Scalar(b, c, qs)
                for pos in range(n + 1):
                    parts = w.evaluate(tuple(range(n + 1)), pos)
                    assert sum(parts) == 0, (a, z, directions, pos, parts)
                    cancelled += int(any(parts))
                    count += 1
    return count, cancelled


def parallel():
    rng = Random(643)
    tests = cancelled = 0
    for n in range(2, 6):
        for j in range(n):
            f = tuple(range(j)) + ((j, j + 1),) + tuple(range(j + 2, n + 1))
            qs = [
                Matrix([rng.randrange(-9, 10) for _ in range(6)]) for _ in range(n + 1)
            ]
            qs[j + 1][:2, 0] = 3 * qs[j][:2, 0]
            qs[0 if j else n] += b + c - sum(qs, 0 * b)
            assert det(qs[j], qs[j + 1]) == 0
            w = Scalar(b, c, qs)
            for pos in range(n + 1):
                assert not sum(w.evaluate(f, pos))
                tests += 1
            cancelled += w.cancellations
    assert cancelled > 0
    return tests, cancelled


if __name__ == "__main__":
    for n in range(2, 6):
        print(
            n,
            "loops, interval tests / nonzero rows before summation",
            *intervals(n),
            flush=True,
        )
    print("parallel tests / cancelled matter merges", *parallel())
