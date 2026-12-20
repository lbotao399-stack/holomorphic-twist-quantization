"""Joint checks on ordinary fans, changes of coordinates and spider moments."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from random import Random

from cuts import fan, spider, central, fan_moment, moment, bump, pivot
from network import compositions


def fan_in_arm(pq):
    # Convert the full fan monomial and measure to the single-arm chart.
    # beta^fan_0 = alpha_0 beta_0, beta^fan_j = beta_j + alpha_j beta_0.
    # The extra alpha_0 Jacobian already occurs in spider().
    ans = defaultdict(Q)
    center = pq[0][0] + pq[0][1]
    for take in product(*(range(q + 1) for p, q in pq[1:])):
        h = pq[0][1]
        coeff = 1
        items = []
        for (p, q), i in zip(pq[1:], take):
            coeff *= comb(q, i)
            items.append((p + i, q - i))
            h += i
        for key, value in spider(center, ((h, tuple(items)),)).items():
            ans[key[0], key[-1]] += coeff * value
    return dict(ans)


def denominator(pq, h, j):
    # Y_j nu_j = alpha_j. Do this on the unnormalized exponential variables.
    out = 0
    for k in range(len(pq)):
        updated = bump(bump(pq, max(j, k), 0), min(j, k), 1)
        out += pivot(updated, j, h)
    if h is not None:
        out += (h + 1) * pivot(bump(pq, j, 0), j, h + 1)
    from cuts import ordered_numerator

    assert out == ordered_numerator(bump(pq, j, 0))


def zero_fan(n):
    total = Q(1, factorial(n) ** 2 * factorial(n + 1))
    shares = fan(((0, 0),) * (n + 1))
    assert all(
        v == total / (n + 2) if name == "t" else v == total / (n * (n + 2))
        for (name, j), v in shares.items()
    )


def run():
    for n in range(1, 21):
        zero_fan(n)
    print("unweighted fans", 20)
    rng = Random(20261220)
    example = ((1, 0), (0, 2), (0, 1))
    print("powers", example, "integral", fan_moment(example))
    for key, value in fan(example).items():
        print("".join(map(str, key)), str(value))
    tests = 0
    for m in range(1, 8):
        for _ in range(10):
            powers = tuple((rng.randrange(3), rng.randrange(3)) for j in range(m))
            for h in (None, 0, rng.randint(1, 5)):
                for idx in range(m):
                    denominator(powers, h, idx)
                    tests += 1
    print("denominators cancelled", tests)
    tests = 0
    for n in range(1, 7):
        for _ in range(18):
            powers = ((0, 0),) * (n + 1)
            for k in range(1 + _ % 6):
                powers = bump(powers, rng.randrange(n + 1), rng.randrange(2))
            actual = fan(powers)
            reverse = fan(tuple((b, a) for a, b in powers[::-1]))
            assert actual == {
                (e, n - j + int(e == "u")): value for (e, j), value in reverse.items()
            }
            assert actual == fan_in_arm(powers)
            tests += len(actual)
    print("reversed and single-arm charts, matched cuts", tests)
    tests = 0
    for n in range(1, 8):
        for lengths in compositions(n):
            for center in (0, 1, 4):
                data = tuple((rng.randrange(5), m) for m in lengths)
                arms = tuple((h, ((0, 0),) * m) for h, m in data)
                assert central(center, data) == spider(center, arms)
                tests += 1
    print("closed form with nonzero transfer powers, graphs", tests)
    tests = 0
    for n in range(1, 7):
        for lengths in compositions(n):
            center = rng.randrange(3)
            arms = tuple(
                (
                    rng.randrange(3),
                    tuple((rng.randrange(2), rng.randrange(2)) for _ in range(m)),
                )
                for m in lengths
            )
            totals = spider(center, arms)
            assert sum(totals.values()) == moment(center, arms)
            tests += 1
    print("general weighted spider sums", tests)


if __name__ == "__main__":
    run()
