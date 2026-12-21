"""Noncommuting mixed compositions and a one-loop anomaly control."""

from compare import doublets, compare, beta, c, b, gamma
from ordinary import Ordinary, clean, sp, pi
from collections import defaultdict


def compose(G, x, n):
    terms = []
    total = defaultdict(int)
    for j in range(n + 1):
        part = defaultdict(int)
        for word, v in G.act(n - j, x).items():
            for out, w in G.act(j, word).items():
                part[out] += v * w
        row = clean(part)
        for out, val in row.items():
            total[out] += val
        terms.append(row)
    return terms, clean(total)


if __name__ == "__main__":
    G, H = doublets()
    for x in (
        (b(2, 1), beta(3, 0, 1), gamma(2)),
        (c(1, 1), beta(4), beta(3)),
        (beta(0, 1), beta(3), b(3)),
    ):
        print("Classical monomials", compare(G, H, 0, x), flush=True)
    X = (beta(4), beta(0), beta(3), b(3))
    for n in range(4):
        rows, delta = compose(G, X, n)
        assert not delta, (n, list(delta.items())[:3])
        print("Square", n, "loops", list(map(len, rows)), "sum zero", flush=True)
    # Deliberately uncancelled cubic U(1) trace. This is a check on the
    # open cochain calculation, not a consistent gauge theory.
    g = sp.Symbol("g")
    A = Ordinary({}, {(0, 0, 0): 1}, {}, g)
    terms, anomaly = compose(A, (b(0),), 1)
    assert anomaly == {(c(0, 0, 1), c(0, 1)): sp.I * g**3 / (8 * pi**2)}, anomaly
    print("Uncancelled single charge on curvature", list(anomaly.values())[0])
