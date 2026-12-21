"""Refined magnetic projection and the extremal limit of Kim's localized index."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from quotient import Quotient, denominator, minus, plus

unit = (0, 0, 0, 0)


def single(k, limit):
    """The four powers retain all flavour and topological weights."""
    assert k != 0
    for u in product(range(limit + 1), repeat=4):
        if sum(u) <= limit:
            m, j = divmod(u[0] + u[1] - u[2] - u[3], k)
            if not j:
                yield m, u


def product_series(a, b, limit):
    out = Counter()
    lists = sorted(b.items(), key=lambda pair: sum(pair[0]))
    for u, r in a.items():
        d = limit - sum(u)
        for v, s in lists:
            if sum(v) > d:
                break
            out[plus(u, v)] += r * s
    return out


def blocks(k, N, limit):
    """Exponential cycle formula separately for each flux, then multiply."""
    groups = defaultdict(list)
    for m, u in single(k, limit):
        groups[m].append(u)
    result = [Counter({unit: 1})] + [Counter() for _ in range(N)]
    for m, terms in sorted(groups.items()):
        power = [None] + [
            Counter(tuple(ell * x for x in u) for u in terms if sum(u) * ell <= limit)
            for ell in range(1, N + 1)
        ]
        sym = [Counter({unit: 1})]
        for n in range(1, min(N, limit // max(1, abs(k * m)) if m else N) + 1):
            row = Counter()
            for l0 in range(1, n + 1):
                row.update(product_series(sym[n - l0], power[l0], limit))
            assert all(v % n == 0 for v in row.values())
            sym.append(Counter({w: v // n for w, v in row.items()}))
        for n in range(N, 0, -1):
            for l0 in range(1, min(n + 1, len(sym))):
                result[n].update(product_series(result[n - l0], sym[l0], limit))
    return result


def direct(k, N, limit):
    """Insert each allowed single-colour word any number of times."""
    result = [Counter({unit: 1})] + [Counter() for _ in range(N)]
    for _, u in sorted(single(k, limit), key=lambda pair: -sum(pair[1])):
        d = limit - sum(u)
        for n in range(1, N + 1):
            for w, c in result[n - 1].items():
                if sum(w) <= d:
                    result[n][plus(w, u)] += c
    return result


def casimir(limit, rmax):
    samples = matches = 0
    for r in range(1, rmax + 1):
        flux = list(combinations_with_replacement(range(-limit, limit + 1), r))
        for m, v in product(flux, repeat=2):
            raw = sum(abs(i - j) for i, j in product(m, v))
            raw -= sum(abs(i - j) for w in (m, v) for i, j in combinations(w, 2))
            steps = sum(
                (sum(i > h for i in m) - sum(i > h for i in v)) ** 2
                for h in range(-limit, limit)
            )
            assert raw == steps and (raw == 0) == (m == v)
            samples += 1
            matches += int(m == v)
    print("bare exponents / zero sectors", samples, matches)


def holonomies():
    samples = 0
    for r, limit in [(1, 12), (2, 12), (3, 8), (4, 5)]:
        # A and B have opposite weights. Use both Weyl denominators in full.
        Q = Quotient(r)
        denom = denominator(r)
        counts = [
            {z: len(ms) for z, ms in Q.count(0, n).items()} for n in range(limit + 1)
        ]
        partitions = [1] + [0] * limit
        for j in range(1, r + 1):
            for i in range(j, limit + 1):
                partitions[i] += partitions[i - j]
        for i in range(limit + 1):
            for j in range(limit + 1 - i):
                B, rem = divmod(i - j, r)
                if rem:
                    continue
                desired = (B,) * r + (-B,) * r
                value = 0
                for shift, sign in denom:
                    v = plus(desired, shift)
                    value += sign * sum(
                        a * counts[j].get(minus(w, v), 0) for w, a in counts[i].items()
                    )
                assert value == partitions[min(i, j)], (r, i, j, value)
                samples += 1
        Q.count.cache_clear()
    print("two holonomies, scalar weights checked", samples)


def check():
    casimir(2, 5)
    holonomies()
    for k in (1, 2, 3, -4, 5):
        N, limit = 5, 10
        a = blocks(k, N, limit)
        b = direct(k, N, limit)
        assert a == b
        print(
            "level / all refined rows through degree 10, ranks 1-5",
            k,
            sum(len(t) for t in a[1:]),
        )
        if k == 1:
            assert [
                sum(c for u, c in a[2].items() if sum(u) == d) for d in range(7)
            ] == [1, 4, 20, 60, 170, 396, 868]
        if k == 2:
            assert [
                sum(c for u, c in a[2].items() if sum(u) == d) for d in range(0, 11, 2)
            ] == [1, 10, 90, 434, 1635, 4876]
            for n in (2, 3, 5):
                print(
                    "level 2 rank",
                    n,
                    "degree 0,2,4,6,8,10",
                    [
                        sum(c for u, c in a[n].items() if sum(u) == d)
                        for d in range(0, 11, 2)
                    ],
                )
            assert a[2][(2, 2, 0, 0)] == 3


if __name__ == "__main__":
    check()
