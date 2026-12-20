"""Compare every cut to the determinant of the cycle quadratic form."""

from fractions import Fraction as Q
from math import prod
from random import Random

rng = Random(1701)


def compositions(n):
    if not n:
        yield ()
    for j in range(1, n + 1):
        for tail in compositions(n - j):
            yield (j,) + tail


def det(mat):
    a = [list(v) for v in mat]
    total = 1
    for i, row in enumerate(a):
        for v in a[i + 1 :]:
            x = v[i] / row[i]
            for j in range(i + 1, len(row)):
                v[j] -= x * row[j]
        total *= row[i]
    return total


def verify(lengths):
    n = sum(lengths)
    # The pairs use distinct ordered ratios. The common alpha denominator
    # and the independent beta denominators are imposed after sorting.
    raw = []
    for m in lengths:
        while True:
            data = [(rng.randint(1, 51), rng.randint(1, 49)) for j in range(m)]
            if len({Q(a, b) for a, b in data}) == m:
                break
        raw.append(
            (rng.randint(2, 15), sorted(data, key=lambda xy: Q(*xy), reverse=True))
        )
    a0 = rng.randint(2, 17)
    den = a0 + sum(a for _, data in raw for a, b in data)
    alpha0 = Q(a0, den)
    t0 = ("t", 0)
    times = {t0: 1 / alpha0}
    predicted = {t0: 1 - alpha0}
    cycle = {}
    beta_zero = []
    for arm, (z, data) in enumerate(raw, 1):
        d = z + sum(b for a, b in data)
        b0 = Q(z, d)
        beta_zero.append(b0)
        a = sum(Q(u, den) for u, v in data)
        b = b0
        prev = t0
        last = 1 / b0
        for j, (u, v) in enumerate(data, 1):
            x, y = Q(u, den), Q(v, d)
            nu = a * y + b * x
            spoke = ("t", arm, j)
            rail = ("u", arm, j)
            times[spoke] = b0 / nu
            times[rail] = (last - x / nu) * b0 / a
            assert times[rail] > 0 and times[spoke] > 0
            cycle[rail] = {prev: 1, rail: 1, spoke: -1}
            predicted[spoke] = 1 - x * (y + b0 * x) / nu
            predicted[rail] = (b - b0 * a) * (last - x / nu)
            a -= x
            b += y
            prev = spoke
            last = x / nu
        assert a == 0 and b == 1

    # Every reduced cycle is a triangle. Each rank-one derivative is
    # evaluated by changing just that resistance and recomputing det.
    def polynomial(data):
        return det(
            [
                [
                    sum(data[k] * c * other.get(k, 0) for k, c in row.items())
                    for other in cycle.values()
                ]
                for row in cycle.values()
            ]
        )

    U = polynomial(times)
    assert U == prod(t for k, t in times.items() if k[0] == "t") / prod(beta_zero)
    for edge in times:
        w = polynomial({**times, edge: 2 * times[edge]}) / U - 1
        assert w == predicted[edge], (edge, w, predicted[edge])
    assert sum(predicted.values()) == n
    return len(times)


if __name__ == "__main__":
    for n in range(1, 9):
        length_data = list(compositions(n))
        tests = sum(verify(rows) for rows in length_data)
        print(
            "loops",
            n,
            "ordered compositions",
            len(length_data),
            "cuts",
            tests,
            flush=True,
        )
