"""Test every covariance entry on proper intervals and central prefixes."""

from itertools import product, combinations_with_replacement
from random import Random
from math import prod
from spider import shapes


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def scale(a, x):
    return a * x[0], a * x[1]


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def arm(r, h):
    # Separate each new spoke square and each new rail square. The common
    # phase and representation factors have already been stripped.
    w = 1
    rows = []
    for j in reversed(range(len(r) - 1)):
        p, s = r[j + 1], r[j]
        k = sub(p, s)
        rows = [scale(-det(k, z), s) for z in rows]
        rows.extend([scale(-w * (h[j + 1] - h[j]) ** 2, s), scale(-w * h[j] ** 2, k)])
        w *= det(p, k)
    return w, rows


def forms(q0, rails, variable1, variable2=None):
    hats = [[0] * len(r) for r in rails]
    for i, j in (variable1, variable2):
        hats[i][j] += 1
    blocks = [arm(r, h) for r, h in zip(rails, hats)]
    ans = [sum(h[0] for h in hats) ** 2 * prod(w for w, _ in blocks)]
    for i, (_, rows) in enumerate(blocks):
        wt = prod(w for j, (w, _) in enumerate(blocks) if i != j)
        ans.extend(wt * det(q0, z) for z in rows)
    return ans


def test_at(q0, rails, support):
    pairs = 0
    for x, y in combinations_with_replacement(support, 2):
        assert not any(forms(q0, rails, x, y)), (q0, rails, x, y)
        pairs += 1
    return pairs


def check():
    rng = Random(201068)

    def point():
        return (rng.randint(1, 9), rng.randint(-19, 19))

    for n in range(2, 8):
        intervals = prefixes = pairs = controls = 0
        for lengths in shapes(n):
            r = [[point() for _ in range(m + 1)] for m in lengths]
            q0 = point()
            for l in product(*(range(m + 1) for m in lengths)):
                if not 0 < sum(l) < n:
                    continue
                # Central vertex and one initial segment on each arm. The
                # boundary rail is held fixed. An exterior tip remains.
                ext = [row[:] for row in r]
                support = []
                for i, end in enumerate(l):
                    support.extend((i, j) for j in range(end))
                    if end < lengths[i]:
                        ext[i][-2] = scale(3, ext[i][-1])
                pairs += test_at(q0, ext, support)
                prefixes += 1
                controls += any(forms(q0, r, support[0], support[0]))
            for i, m in enumerate(lengths):
                for left in range(m):
                    for right in range(left + 2, m + 1):
                        # Arm vertices [left,right). The first and last
                        # rails are external to this inner integration.
                        support = [(i, j) for j in range(left + 1, right)]
                        ext = [row[:] for row in r]
                        central = q0
                        if right < m:
                            ext[i][-2] = scale(3, ext[i][-1])
                        elif left:
                            ext[i][left - 1] = scale(3, ext[i][left])
                        else:
                            central = scale(2, ext[i][0])
                        pairs += test_at(central, ext, support)
                        intervals += 1
                        controls += any(forms(q0, r, support[0], support[0]))
        print(
            n,
            "loops, prefixes / intervals / polarizations / nonzero controls",
            prefixes,
            intervals,
            pairs,
            controls,
        )
        assert controls > 0


if __name__ == "__main__":
    check()
