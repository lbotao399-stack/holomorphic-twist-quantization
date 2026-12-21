"""Every first inner variance and all adjacent parallel-spoke cancellations."""

from itertools import combinations
from random import Random
from endpoint import Matter, Matrix, b, c


def probe(n, rng):
    count = totals = 0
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
                            [rng.randint(1, 19), rng.randint(-19, -1), 7, -4, 0, 0]
                        )
                    if j in directions:
                        p[5] = 1
                    rails.append(p)
                rails.append(-c)
                qs = [r - s for r, s in zip(rails, rails[1:])]
                parts = Matter(c, b, qs).ends(tuple(range(n + 1)))
                assert not sum(parts), (a, z, parts)
                count += 1
                totals += int(any(parts))
    print(n, "loops, variance tests / nonzero before sum", count, totals, flush=True)


def parallel(n, rng):
    for j in range(n):
        f = tuple(range(j)) + ((j, j + 1),) + tuple(range(j + 2, n + 1))
        qs = [Matrix([rng.randrange(-11, 12) for _ in range(6)]) for _ in range(n + 1)]
        qs[j + 1][:2, 0] = 4 * qs[j][:2, 0]
        qs[0 if j else n] += b + c - sum(qs, 0 * b)
        assert not any(Matter(c, b, qs).ends(f))


if __name__ == "__main__":
    rng = Random(653)
    for n in range(2, 7):
        probe(n, rng)
        parallel(n, rng)
    print("All 20 adjacent parallel mergers vanish in each insertion group")
