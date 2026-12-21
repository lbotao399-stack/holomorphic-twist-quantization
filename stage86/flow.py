"""Exact decay integral in the physical F, bar_F fibre of Stage 81."""

from functools import lru_cache
from fractions import Fraction as Q
from math import factorial, comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage81"))
import fibre as f  # noqa: E402


def reverse(x):
    return f.add(f.times(f.atom(2), f.diff(x, 0)), f.times(f.atom(3), f.diff(x, 1)))


def perturb(m):
    x = {m: Q(1)}
    return f.add(reverse(f.s(x)), f.s(reverse(x)), f.scale(x, -sum(m[:4])))


@lru_cache(None)
def convolve(n, k, j):
    """Integral from 0 to t of exp(-n(t-u)) exp(-k u) u^j."""
    if n == k:
        return {(n, j + 1): Q(1, j + 1)}
    out = {
        (k, j - m): Q((-1) ** m * factorial(j), factorial(j - m) * (n - k) ** (m + 1))
        for m in range(j + 1)
    }
    out[n, 0] = -out[k, 0]
    return out


@lru_cache(None)
def evolve(m):
    """Duhamel expansion on one monomial, coefficients of t^j exp(-kt)."""
    n = sum(m[:4])
    out = {(m, n, 0): Q(1)}
    for a, c in perturb(m).items():
        assert a[4] > m[4] or a[5] > m[5] and sum(a[:4]) < n
        for (b, k, j), w in evolve(a).items():
            for (rate, power), z in convolve(n, k, j).items():
                key = (b, rate, power)
                out[key] = out.get(key, 0) - c * w * z
    out = {key: v for key, v in out.items() if v}
    assert all(k or j == 0 for b, k, j in out)
    assert f.add(*[{b: w} for (b, k, j), w in out.items() if j == 0]) == {m: Q(1)}
    return out


def check_flow():
    tested = terms = repeated = 0
    for degree in range(6):
        for u in range(2):
            for w in range(2):
                for i in range(degree + 1 - u - w):
                    m = (i, degree - i - u - w, u, w, 0, 0)
                    x = {m: Q(1)}
                    y = evolve(m)
                    limit = {a: c for (a, k, j), c in y.items() if k == 0}
                    assert limit == f.p(x)
                    primitive = f.add(
                        *[
                            {a: c * Q(factorial(j), k ** (j + 1))}
                            for (a, k, j), c in y.items()
                            if k
                        ]
                    )
                    assert reverse(primitive) == f.homotopy(x)
                    assert not reverse(limit)
                    tested += 1
                    terms += len(y)
                    repeated += sum(j > 0 for a, k, j in y)
    print("flow to Wick projection and integrated reverse to graph homotopy")
    print(
        tested,
        "graded inputs,",
        terms,
        "time coefficients,",
        repeated,
        "positive time powers",
    )
    assert repeated > 0


@lru_cache(None)
def cumulant(i, j):
    """All partners of a fixed first v (or z if i=0), by the binomial theorem."""
    assert i + j
    if not i:
        return cumulant_z(j)
    out = f.moment((i, j, 0, 0, 0, 0))
    for r in range(1, i + 1):
        for t in range(j + 1):
            if (r, t) == (i, j):
                continue
            left = cumulant(r, t)
            right = f.moment((i - r, j - t, 0, 0, 0, 0))
            out = f.add(
                out, f.scale(f.times(left, right), -comb(i - 1, r - 1) * comb(j, t))
            )
    return out


def cumulant_z(j):
    out = f.moment((0, j, 0, 0, 0, 0))
    for r in range(1, j):
        left = cumulant(0, r)
        right = f.moment((0, j - r, 0, 0, 0, 0))
        out = f.add(out, f.scale(f.times(left, right), -comb(j - 1, r - 1)))
    return out


def truncate(x, n):
    return {a: c for a, c in x.items() if a[-1] <= n}


@lru_cache(None)
def rebuild(i, j, n):
    if i + j == 0:
        return {f.one: Q(1)}
    if not i:
        return rebuild_z(j, n)
    out = {}
    for r in range(1, min(i, n + 1) + 1):
        for t in range(min(j, n + 1 - r) + 1):
            left = truncate(cumulant(r, t), n)
            right = rebuild(i - r, j - t, n - r - t + 1)
            out = f.add(
                out, f.scale(f.times(left, right), comb(i - 1, r - 1) * comb(j, t))
            )
    return truncate(out, n)


def rebuild_z(j, n):
    return truncate(
        f.add(
            *[
                f.scale(
                    f.times(truncate(cumulant(0, r), n), rebuild(0, j - r, n - r + 1)),
                    comb(j - 1, r - 1),
                )
                for r in range(1, min(n + 1, j) + 1)
            ]
        ),
        n,
    )


def check_count():
    rows = marked = tests = 0
    for degree in range(1, 13):
        for i in range(degree + 1):
            j = degree - i
            row = cumulant(i, j)
            assert all(m[-1] >= degree - 1 for m in row)
            rows += 1
            marked += len(row)
            for n in range(6):
                assert rebuild(i, j, n) == truncate(f.moment((i, j, 0, 0, 0, 0)), n)
                tests += 1
    print(
        rows,
        "connected monomials,",
        marked,
        "nonzero coefficients through bulk order",
        f.order,
    )
    print(tests, "reconstructions through word degree 12 and loop order 5")
    # The commuting one-loop pair has amplitude -1/3 in the free fibre.
    for n in range(1, 13):
        assert (
            f.moment((n, n, 0, 0, 0, 0))[(0, 0, 0, 0, 0, n)]
            == factorial(n) * Q(-1, 3) ** n
        )
    assert cumulant(2, 2).get((0, 0, 0, 0, 0, 2), 0) == 0
    assert cumulant(2, 1).get((0, 0, 0, 0, 1, 2), 0) == Q(-2, 27)
    print(
        "v v z connected coefficient at b hbar^2 = -2/27; v v z z free at hbar^2 = 2/9, connected zero"
    )


if __name__ == "__main__":
    check_flow()
    check_count()
