"""Scheme difference as an exact form with zero flux separately on every edge."""

import json
from pathlib import Path
import sympy as sp


def check(name, cell, expr):
    b = sp.symbols("b1 b2")
    c = sp.symbols("c1 c2")
    al = sp.symbols("al1 al2")
    be = sp.symbols("be1 be2")
    yc, yw = sp.symbols("yC yW")
    assert cell in ("T1", "T2")
    p = b if cell == "T1" else c
    z = 1 - yc - yw
    h = yw if name == "f Psi:P" else z
    left = yc * (1 - yc) * h
    right = -yc * yw * h
    assert left.subs(yc, 0) == 0 and right.subs(yw, 0) == 0
    assert sp.expand((left + right).subs(yw, 1 - yc)) == 0
    phase = sp.I * sum(
        (al[j] - be[j]) * (yc * p[j] + yw * (b[j] + c[j])) for j in range(2)
    )
    divergence = (
        sp.diff(left, yc)
        + sp.diff(right, yw)
        + left * sp.diff(phase, yc)
        + right * sp.diff(phase, yw)
    )
    assert sp.expand(expr - sp.I * (b[0] * c[1] - b[1] * c[0]) * divergence / 2) == 0


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("schemes.json").read_text())
    count = 0
    for name, rows in data.items():
        for row in rows:
            sterile = sum(map(sp.sympify, row["sterile"].values()))
            majorana = sum(map(sp.sympify, row["Majorana"].values()))
            difference = sp.expand(sterile - majorana)
            if not difference:
                continue
            assert name in ("f Psi:P", "Psi:P f")
            check(name, row["cell"], difference)
            count += 1
            print(name, row["cell"], row["output"], "flux 0 0 0")
    assert count == 4
