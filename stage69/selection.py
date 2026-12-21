"""Enumerate nonnegative solutions of the unreduced graph and spin equations."""

from itertools import product


def slots(m):
    # c, f, gamma, psi
    for c in range(m + 1):
        for f in range(m - c + 1):
            for y in range(m - c - f + 1):
                yield c, f, y, m - c - f - y


def graphs(n, m, bound):
    for v in range(min(bound, n + 1) + 1):
        for a in range(v + 1):
            # Total valences of holomorphic and antiholomorphic vertices.
            for H, B in product(
                range(2 * a, 6 * a + 1), range(2 * (v - a), 6 * (v - a) + 1)
            ):
                for p in range(n + 2 - v):
                    out = m - 2 * n + p + H + B - 2 * v
                    if out < 0:
                        continue
                    for loops in range(n + 2 - m):
                        # e endpoints = H+B-2v+2(C-loops), 0 <= e <= m+out
                        for C in range(loops + (m + out - H - B + 2 * v) // 2 + 1):
                            if C == 0 and (loops or v):
                                continue
                            if not a and v > C:
                                continue
                            if not v and loops > C:
                                continue
                            yield p, a, v, H, B, out, C, loops


def candidates(n, m, bound, d):
    # Solve for the output species without using the combined inequality.
    inputs = list(slots(m))
    rows = set()
    k = before = 0
    for p, a, v, H, B, out, C, loops in graphs(n, m, bound):
        if p + v > n + d:
            continue
        endpoints = H + B - 2 * v + 2 * (C - loops)
        dim = 3 * v - H - B
        extra = 2 * (m + d - out - dim)
        for c, f, y, x in inputs:
            k += 1
            matter = endpoints - x - y
            charge = x - y + H - B
            if not abs(charge) <= matter <= out or (matter + charge) % 2:
                continue
            X = (matter + charge) // 2
            Y = matter - X
            w = 3 * c + 2 * y + x + 3 * d - 2 * dim
            if w < 2 * Y + X or (w - 2 * Y - X) % 3:
                continue
            ghost = (w - 2 * Y - X) // 3
            F = out - matter - ghost
            if F < 0:
                continue
            before += 1
            assert 3 * (p + v - n - d + 1) == 3 * (c + F + C + n + 1 - m - loops) + H
            if out < 2 and extra > 0:
                continue
            assert p + v == n + d and m == n + 1 and not a and v in (0, 1)
            assert not loops and extra == 2 * n
            if v:
                assert not c and not y and not F and not X
                assert x == ghost + 2 - d and Y == B - 2 + d - ghost
            else:
                assert d and out == 2
                rows.add((c, y, x, ghost, Y, X))
    return k, before, rows


if __name__ == "__main__":
    expected = {
        (0, 0, 0, 1, 0, 0),
        (0, 0, 0, 0, 1, 1),
        (1, 0, 0, 2, 0, 0),
        (0, 1, 0, 1, 1, 0),
        (0, 0, 1, 1, 0, 1),
        (0, 1, 1, 2, 0, 0),
    }
    for n in range(1, 7):
        counts = [candidates(n, m, 4, 1) for m in range(1, n + 2)]
        assert set().union(*(x[2] for x in counts)) == expected
        bare = [candidates(n, m, 4, 0) for m in range(1, n + 2)]
        assert not any(x[2] for x in bare)
        print(
            n,
            "loops, count tests / nonnegative solutions before dotted spin / gauge rows / unmarked tests",
            sum(x[0] for x in counts),
            sum(x[1] for x in counts),
            len(expected),
            sum(x[0] for x in bare),
        )
