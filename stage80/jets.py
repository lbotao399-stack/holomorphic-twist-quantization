"""Test the line variation in free, noncommuting Taylor coefficients."""

from collections import Counter
from math import comb


def multiply(left, right):
    out = Counter()
    for a, x in left.items():
        for b, y in right.items():
            out[a + b] += x * y
    return out


def single(tag, m=0, weight=1):
    return {((tag, m),): weight}


def combine(*terms):
    out = Counter()
    for k, s in terms:
        out.update({w: k * t for w, t in s.items()})
    return {w: t for w, t in out.items() if t}


def deriv(x):
    out = Counter()
    for w, t in x.items():
        for j, (tag, m) in enumerate(w):
            out[w[:j] + ((tag, m + 1),) + w[j + 1 :]] += t
    return out


def D(x, adjoint=False):
    a = single("A")
    return combine((1, deriv(x)), (1, multiply(a, x)), (-int(adjoint), multiply(x, a)))


def act(x, delta):
    out = Counter()
    for w, t in x.items():
        for j, letter in enumerate(w):
            for b, z in delta[letter].items():
                out[w[:j] + b + w[j + 1 :]] += z * t
    return {w: t for w, t in out.items() if t}


def check(limit=8):
    X = [single("X")]
    dX = [single("dX")]
    dA = [single("dA")]
    u = single("u")
    a = single("A")
    gauge = {
        ("A", 0): combine((1, multiply(u, a)), (-1, multiply(a, u)), (-1, deriv(u))),
        ("X", 0): multiply(u, X[0]),
    }
    for m in range(1, limit + 1):
        for tag in ("X", "A"):
            gauge[tag, m] = deriv(gauge[tag, m - 1])
        X.append(D(X[-1]))
        dX.append(D(dX[-1]))
        dA.append(D(dA[-1], True))
        line = combine(
            *((comb(m, j + 1), multiply(dA[j], X[m - 1 - j])) for j in range(m))
        )
        direct = act(
            X[m], {(t, j): single("d" + t, j) for t in ("X", "A") for j in range(m + 1)}
        )
        assert direct == combine((1, dX[m]), (1, line))
        assert act(X[m], gauge) == multiply(u, X[m])
        # On a radial gauge ray the original A jets vanish, its variations need not.
        pure = {w: z for w, z in line.items() if all(t != "A" for t, _ in w)}
        assert pure == {(("dA", j), ("X", m - 1 - j)): comb(m, j + 1) for j in range(m)}
    print(
        "arbitrary ordered matrices, derivatives through",
        limit,
        "line terms at last order",
        len(line),
        "after radial restriction",
        len(pure),
    )


if __name__ == "__main__":
    check()
