"""Individual one-loop cuts, then the general open colour normalization."""

import json
from itertools import product
from scalar import Scalar
from action import root, sp, I, Matrix, sqrt2


def endpoints():
    b1, b2, c1, c2, yC, yW = sp.symbols("b1 b2 c1 c2 yC yW")
    symbols = {str(t): t for t in (b1, b2, c1, c2, yC, yW)}
    b, c = Matrix([b1, b2, 0, 0, 0, 0]), Matrix([c1, c2, 0, 0, 0, 0])
    rec = json.loads((root / "stage52/densities.json").read_text())
    counts = []
    for tag in ("phib:P f", "f phib:P"):
        assert len(rec[tag]) == 4
        x, y = ("A", "B") if tag.startswith("f") else ("B", "A")
        for first, on_right in product((True, False), repeat=2):
            g, h = (b, c) if first else (c, b)
            G, D = ("C", "D") if first else ("D", "C")
            cell = "T1" if first == (on_right == tag.startswith("f")) else "T2"
            word = ["cc0", "PB1"] if first else ["cc1", "PB0"]
            if on_right:
                network = [["F", x, G, "x0"], ["r", "P", "x0", D, y]]
            else:
                network = [["r", "P", x, D, "x0"], ["r", "P", G, "x0", y]]
            (row,) = [
                r
                for r in rec[tag]
                if (r["cell"], r["output"], r["network"]) == (cell, word, network)
            ]
            q0 = (
                yC * (b if cell == "T1" else c)
                + yW * (b + c)
                + Matrix([0, 0, 0, 0, 1, 0])
            )
            qs = [q0, b + c - q0]
            if (cell == "T2") == first:
                qs.reverse()
            # A unit hatted square is integrated with a minus sign.
            # The alternating vertex F_{G x U} contributes one more
            # minus on replacing it by the archived F_{x G U}.
            parts = Scalar(g, h, qs).evaluate((0, 1), int(on_right))
            phase = 1 if on_right else -1
            cut = {"E": phase * sum(parts[:2]), "DS": phase * sum(parts[2:])}
            assert set(row["BMHV"]) == {k for k, v in cut.items() if sp.expand(v)}
            for name, value in row["BMHV"].items():
                assert not sp.expand(sp.sympify(value, locals=symbols) - cut[name]), (
                    row,
                    parts,
                )
            assert not sp.expand(
                sp.sympify(row["HK"], locals=symbols) - sum(cut.values())
            )
            counts.append(len(row["BMHV"]))
    print("Stage 52 networks", len(counts), "individual nonzero cuts", sum(counts))


def colour():
    nchecked = 0
    for n in range(1, 21):
        for j in range(n + 1):
            # Stage 25: order G, spoke, transmitted colour on the left.
            # On the right the scalar transports carry the reversed minors.
            raw = (-I) ** n * (-1) ** (n - j)
            frame = -((-2 * I) ** n)
            converted = frame * raw * (-1) ** j * (-I) ** (n - j + 1)
            # Product of the alternating gauge steps, the scalar step,
            # and the remaining matter steps. The factor (-1)^n acts
            # on Fourier symbols. The two denominators differ by 2^n.
            gauge = -4
            scalar = I
            matter = (-I * sqrt2) * (-2 * sqrt2)
            direct = sp.expand(gauge**j * scalar * matter ** (n - j) * (-1) ** n / 2**n)
            assert sp.expand(converted - direct) == 0, (n, j, converted, direct)
            nchecked += 1
    print("open colour coefficients in Paper I", nchecked)


if __name__ == "__main__":
    endpoints()
    colour()
