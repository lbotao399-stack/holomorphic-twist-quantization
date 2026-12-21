"""Resolve the two-ghost ordering and compare the coefficient on both cells."""

import json
from itertools import product, combinations
from join import root, sp, I, Matrix, Two, sqrt2


def comparisons():
    b1, b2, c1, c2, yC, yW = sp.symbols("b1 b2 c1 c2 yC yW")
    loc = {str(t): t for t in (b1, b2, c1, c2, yC, yW)}
    b, c = Matrix([b1, b2, 0, 0, 0, 0]), Matrix([c1, c2, 0, 0, 0, 0])
    data = json.loads((root / "stage52/densities.json").read_text())
    count = 0
    for first, cell in product((True, False), ("T1", "T2")):
        tag = "Psi:P phib:P" if first else "phib:P Psi:P"
        P, B = "AB" if first else "BA"
        u = b if cell == "T1" else c
        q = yC * u + yW * (b + c) + Matrix([0, 0, 0, 0, 1, 0])
        i = 0 if first else 1
        j = 1 - i
        left = first == (cell == "T1")
        # Start at the ghost on the side of the incoming fermion.
        w = Two(b, c, [q, b + c - q]) if left else Two(c, b, [q, b + c - q])
        cuts = w.verify((i, j), i, j)
        assert not any(cuts[:3]) and cuts[3] and cuts[5]
        value = sp.expand((-1 if left else 1) * sum(cuts))
        assert not sp.expand(value - I * (b1 * c2 - b2 * c1) / sqrt2)
        product_net = [["r", "P", "C", P, "x0"], ["r", "P", "D", "x0", B]]
        commutator = [["F", "C", "D", "x0"], ["r", "P", "x0", P, B]]
        expected = [(product_net, value)]
        if not left:
            expected.append((commutator, -value))
        for net, z in expected:
            (row,) = [
                r
                for r in data[tag]
                if (r["output"], r["cell"], r["network"]) == (["cc0", "cc1"], cell, net)
            ]
            assert set(row["BMHV"]) == {"DB"}
            for v in (row["BMHV"]["DB"], row["HK"]):
                assert not sp.expand(sp.sympify(v, locals=loc) - z)
            count += 1
    assert count == 6
    print("Both input orders and both ghost assignments, six nonzero DB entries")


def phase():
    rows = 0
    for n in range(1, 21):
        for j, k in combinations(range(n + 1), 2):
            answer = (
                -((-2 * I) ** (n - 1))
                * (-I) ** n
                * (-1) ** (n - k)
                * (-1) ** (j + n - k)
                * (-I) ** (k - j + 1)
                / sqrt2
            )
            direct = (
                (-4) ** j
                * I
                * sqrt2
                * (-4 * I) ** (k - j - 1)
                * 4 ** (n - k)
                * (-sp.Rational(1, 2)) ** n
            )
            assert not sp.expand(answer - direct), (n, j, k, answer, direct)
            rows += 1
    print(rows, "colour phases through twenty loops")


if __name__ == "__main__":
    comparisons()
    phase()
