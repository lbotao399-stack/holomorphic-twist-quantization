"""Check the uncombined mixed line by exact integration of its three boundary values."""

from functools import cache
from itertools import product
import json
from chains import Spinor, I, sp, Matrix
from action import root

b1, b2, c1, c2, yC, yW, al1, al2, be1, be2 = sp.symbols(
    "b1 b2 c1 c2 yC yW al1 al2 be1 be2"
)
symbols = {str(t): t for t in (b1, b2, c1, c2, yC, yW, al1, al2, be1, be2)}
b, c = Matrix([b1, b2, 0, 0, 0, 0]), Matrix([c1, c2, 0, 0, 0, 0])
X, Y = sp.symbols("X Y")


@cache
def moments(i, j):
    u, v = sp.symbols("u v")
    values = []
    for a, d, h in (
        (0, 0, 1 / (u * v)),
        (1, 0, 1 / (u * (u - v))),
        (0, 1, 1 / (v * (v - u))),
    ):
        for _ in range(i):
            h = sp.diff(h, u) + a * h
        for _ in range(j):
            h = sp.diff(h, v) + d * h
        values.append(sp.cancel(h).subs({u: X, v: X + Y}))
    return values


def corners(test, u, v):
    det = u[0] * v[1] - u[1] * v[0]
    table = {
        al1: be1 + (v[1] * X - u[1] * Y) / (I * det),
        al2: be2 + (u[0] * Y - v[0] * X) / (I * det),
    }
    coeffs = [0, 0, 0]
    for (i, j), value in sp.Poly(sp.cancel(test.subs(table)), yC, yW).terms():
        for k, qty in enumerate(moments(i, j)):
            coeffs[k] += value * qty
    return [sp.cancel(w) for w in coeffs]


def check():
    rec = json.loads((root / "stage52/densities.json").read_text())
    tests = exact = integral = 0
    for tag, first, cell in product(
        ("Psi:P f", "f Psi:P"), (True, False), ("T1", "T2")
    ):
        pos = 0 if tag.startswith("P") else 1
        x, y = (b, c) if first else (c, b)
        u, v = (b, c) if cell == "T1" else (c, b)
        qs = [yC * u + yW * (b + c) + Matrix([0, 0, 0, 0, 1, 0])]
        qs.append(b + c - qs[0])
        order = (0, 1) if first == (cell == "T1") else (1, 0)
        w = Spinor(x, y, qs)
        a, f, z, h, m, j, k = w.verify(order, pos)
        # Hat square gives -1 in the integrated density. The alternating
        # vertex is written F(A,C,x0), rather than F(C,A,x0), in the archive.
        sign = -1 if pos == order[0] else 1
        parts = {"E": sign * (a + f), "DB": sign * (h + j), "DB_mix": sign * (m + k)}
        assert not z
        out = ["cc0", "PS1"] if first else ["cc1", "PS0"]
        P, G = "AB"[pos], "BA"[pos]
        U, V = ("C", "D") if first else ("D", "C")
        commutator = [["F", G, U, "x0"], ["r", "P", "x0", P, V]]
        direct = [["r", "P", G, P, "x0"], ["r", "P", U, "x0", V]]
        # rho_U rho_G = rho_G rho_U - F(G,U,x) rho_x.
        # The archive orders its odd outputs by momentum. Our path starts at c.
        for net, mult in (
            [(commutator, 1)] if sign == 1 else [(direct, 1), (commutator, -1)]
        ):
            predicted = {
                name: mult * value * (1 if first else -1)
                for name, value in parts.items()
            }
            (row,) = [
                row
                for row in rec[tag]
                if (row["output"], row["cell"], row["network"]) == (out, cell, net)
            ]
            assert set(row["BMHV"]) == {
                name for name, value in predicted.items() if sp.expand(value)
            }
            for name, value in row["BMHV"].items():
                tests += 1
                delta = sp.expand(sp.sympify(value, locals=symbols) - predicted[name])
                if not delta:
                    exact += 1
                    continue
                assert name == "DB_mix", (
                    tag,
                    first,
                    cell,
                    net,
                    name,
                    sp.factor(delta),
                    predicted[name],
                )
                assert corners(delta, u, v) == [0] * 3
                assert any(corners(predicted[name], u, v))
                integral += 1
            assert not sp.expand(
                sp.sympify(row["HK"], locals=symbols) - sum(predicted.values())
            )
    print(
        tests,
        "nonzero entries,",
        exact,
        "pointwise,",
        integral,
        "mixed entries after exact integration",
    )
    print(
        "All",
        3 * integral,
        "exponential coefficients vanish on the differences, control nonzero",
    )


def phase():
    count = 0
    for n in range(1, 21):
        for j in range(n + 1):
            value = (
                -((-2 * I) ** n) * (-1) * (-I) ** n * (-1) ** j * (-I) ** (n - j + 1)
            )
            predicted = (
                (-4) ** j * (-I) * (-4 * I) ** (n - j) * (-sp.Rational(1, 2)) ** n
            )
            assert not sp.expand(value - predicted)
            assert not sp.expand(value + 2**n * I ** (n - j + 1))
            count += 1
    print(count, "ordered colour phases through twenty loops")


if __name__ == "__main__":
    check()
    phase()
