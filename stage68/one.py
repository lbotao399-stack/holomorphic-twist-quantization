"""Compare the independent cuts with the one-loop chiral vertex enumeration."""

from arms import root, Matrix, sp, I, sqrt2, centre, Arm
from itertools import product
import json


def test():
    b1, b2, c1, c2, yC, yW = sp.symbols("b1 b2 c1 c2 yC yW")
    loc = {str(z): z for z in (b1, b2, c1, c2, yC, yW)}
    b, c = Matrix([b1, b2, 0, 0, 0, 0]), Matrix([c1, c2, 0, 0, 0, 0])
    data = json.loads((root / "stage52/densities.json").read_text())
    actual = {}
    for tag, rows in data.items():
        for row in rows:
            if any(t[0] == "Yb" for t in row["network"]):
                key = tag, row["cell"], str(row["output"]), str(row["network"])
                assert key not in actual
                actual[key] = row
    count = 0
    for psi0, cell, converted in product((0, 1), ("T1", "T2"), (False, True)):
        q = yC * (b if cell == "T1" else c) + yW * (b + c) + Matrix([0, 0, 0, 0, 1, 0])
        q0 = q if psi0 == 0 else b + c - q
        k = b + c - q0
        central_b = (psi0 == 0) == (cell == "T1")
        tip = c if central_b else b
        test = Arm(tip, [k])
        vals = centre(q0, [test.verify((0,), 0 if converted else None)])
        aux, op, ds, h1, h2 = vals
        i, j = "AB"[psi0], "BA"[psi0]
        if converted:
            # Hat average and the interchange of the two odd inputs.
            sign = 2 * psi0 - 1
            tag = "Psi:P Psi:P"
            out = ["cc1", "PB0"] if central_b else ["cc0", "PB1"]
            v, w = "CD" if central_b else "DC"
            nets = [(1, [["Yb", i, v, "x0"], ["r", "P", w, j, "x0"]])]
            assert not op and not ds
            parts = {"DS": sign * aux, "DB": sign * (h1 + h2)}
        else:
            tag = ("Psi:P f", "f Psi:P")[psi0]
            out = ["PB0", "PB1"]
            # Invariance resolves Yb(i,C,x)*rho_j(D,x) into these two terms.
            nets = [
                (
                    -1 if central_b else 1,
                    [["Yb", i, "D", "x0"], ["r", "P", j, "C", "x0"]],
                )
            ]
            if central_b:
                nets.append((-1, [["Yb", "C", "D", "x0"], ["r", "P", j, i, "x0"]]))
            assert not h1 and not h2
            parts = {"DS": -(aux + ds), "E": -op}
        for mult, net in nets:
            row = actual.pop((tag, cell, str(out), str(net)))
            assert set(row["BMHV"]) == set(parts)
            for name, val in parts.items():
                count += 1
                got = sp.sympify(row["BMHV"][name], locals=loc)
                assert not sp.expand(got - mult * val), (name, tag, cell, net, got, val)
            assert not sp.expand(
                sp.sympify(row["HK"], locals=loc) - mult * sum(parts.values())
            )
    assert not actual and count == 20
    print(count, "separate cut coefficients and 10 sums on both one-loop cells")


def phase():
    a = (1 - I) / sqrt2
    count = 0
    for n in range(1, 16):
        for h in range(n + 1):
            for outer in range(n - h + 1 if h else 1):
                scalar = n - h - outer
                raw = -I * sqrt2 * I**n / sqrt2**h
                frame = sp.simplify(a ** (-h - 2) * (-a) ** h * a**2)
                assert frame == (-1) ** h
                value = (
                    raw
                    * frame
                    * (-2 * I) ** (n - h)
                    * (-I) ** (n - outer)
                    * (-1) ** outer
                )
                expected = (
                    -I * sqrt2 * (-1 / sqrt2) ** h * (-2 * I) ** scalar * (-2) ** outer
                )
                assert not sp.expand(value - expected)
                count += 1
    print(count, "ordered frame checks through fifteen loops")


if __name__ == "__main__":
    test()
    phase()
