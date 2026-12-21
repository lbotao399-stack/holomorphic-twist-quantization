"""Compare individual insertions on both one-loop cells including commutators."""

from collections import defaultdict
from itertools import product
import json
from endpoint import Matter, Matrix, sp, I, sqrt2
from action import root


def compare():
    b1, b2, c1, c2, yC, yW = sp.symbols("b1 b2 c1 c2 yC yW")
    loc = {str(t): t for t in (b1, b2, c1, c2, yC, yW)}
    b, c = Matrix([b1, b2, 0, 0, 0, 0]), Matrix([c1, c2, 0, 0, 0, 0])
    rows = json.loads((root / "stage52/densities.json").read_text())["f f"]
    counts = 0
    for first, cell in product((True, False), ("T1", "T2")):
        x, y = (b, c) if first else (c, b)
        u = b if cell == "T1" else c
        q0 = yC * u + yW * (b + c) + Matrix([0, 0, 0, 0, 1, 0])
        qs = [q0, b + c - q0]
        order = (0, 1) if first == (cell == "T1") else (1, 0)
        a, d, h = Matter(y, x, qs).ends(order)
        # -1 from integrating the hatted square.  The unmarked companion
        # cell carries the opposite product of the colour matrices.
        test = {"E": -a - h, "DS": -d}
        out = ["PB0", "PS1"] if first else ["PB1", "PS0"]
        terms = defaultdict(lambda: defaultdict(int))
        for row in rows:
            if (row["output"], row["cell"]) != (out, cell):
                continue
            net = row["network"]
            if net[0][0] == "F":
                assert net[0] == ["F", "A", "B", "x0"] and net[1][2] == "x0"
                weights = {(0, 1): 1, (1, 0): -1}
            else:
                assert net[0][2:3] + net[1][2:3] == ["A", "B"]
                assert net[0][4] == net[1][3] == "x0"
                weights = {(0, 1): 1}
            assert set(row["BMHV"]) == {"E", "DS"}
            counts += 2
            for key in ("E", "DS", "HK"):
                value = row["HK"] if key == "HK" else row["BMHV"][key]
                for word, z in weights.items():
                    terms[word][key] += z * sp.sympify(value, locals=loc)
        for word in ((0, 1), (1, 0)):
            expect = test if word == order else {"E": 0, "DS": 0}
            for key in expect:
                assert not sp.expand(terms[word][key] - expect[key]), (first, cell, key)
            assert not sp.expand(terms[word]["HK"] - sum(expect.values()))
        print(out, cell, "colour order", order, "E, DS, sum matched")
    assert counts == 12
    print(counts, "nonzero single-loop cut entries before the commutator identity")


def phase():
    for n in range(1, 31):
        raw = sqrt2 * (-I) ** n
        converted = raw * (-2 * I) ** (n + 1) * (-I) ** (n + 1)
        predicted = (
            (-2 * sqrt2) * ((-2 * sqrt2) * (I * sqrt2)) ** n * (-sp.Rational(1, 2)) ** n
        )
        assert sp.expand(converted - predicted) == 0
        assert sp.expand(converted + 2 * sqrt2 * (2 * I) ** n) == 0
    print("Fourier, vertex and pairing phases through 30 loops")


if __name__ == "__main__":
    compare()
    phase()
