"""Match split-gauge numerators to the independently defined holomorphic differential."""

from itertools import permutations, product
import sys
import sympy as s
import colour
from opened import ROOT

sys.path.insert(0, str(ROOT / "stage42/eft"))
from charge import Charge  # noqa: E402


def theories():
    C = {(a, b, c): s.LeviCivita(a, b, c) for a, b, c in permutations(range(3))}
    rho = {(a, i, j): C[i, a, j] for i, a, j in C}
    yield colour.Theory(C, rho), 3, 3
    rho = {}
    for offset, weight in ((0, 1), (2, -1)):
        for i in (0, 1):
            rho[3, offset + i, offset + i] = -s.I * weight
            rho[2, offset + i, offset + i] = -s.I * (-1) ** i / 2
            rho[0, offset + i, offset + 1 - i] = -s.I / 2
            rho[1, offset + i, offset + 1 - i] = -s.Rational((-1) ** i, 2)
    y, z, g = s.symbols("Y Z g")
    Wbar = {
        (0, 3, 4): y,
        (1, 2, 4): -y,
        (0, 0, 3, 3): z,
        (0, 1, 2, 3): -2 * z,
        (1, 1, 2, 2): z,
    }
    yield colour.Theory(C, rho, Wbar=Wbar, g=g), 4, 5


factor = {"b": -2 * s.I, "c": -1, "g": 1, "f": s.I * s.sqrt(2)}
convert = {"b": "b", "c": "c", "g": "gamma", "f": "beta"}
restore = {b: a for a, b in convert.items()}


def expected(H, first, last):
    word = tuple((convert[x], i, d.count(0), d.count(1)) for x, i, d in (first, last))

    def terms():
        f = factor[first[0]] * factor[last[0]] * s.Rational(1, 2)
        for output, v in H.act(1, word).items():
            out = tuple((restore[x], i, k, h) for x, i, k, h in output)
            key, sign = colour.canonical(out)
            yield key, v * f * sign / s.prod(factor[x[0]] for x in out)

    return colour.combine(terms())


def cross():
    for T, ng, nr in theories():
        H = Charge(
            {k: v * T.g for k, v in T.C.items()},
            {k: -v * T.g for k, v in T.rho.items()},
            T.Wbar,
        )
        rows = coefficients = 0
        for x, y in product("cbgf", repeat=2):
            for i in range(ng if x in "cb" else nr):
                for j in range(ng if y in "cb" else nr):
                    a = (x, i, (0,) * int(x == "c" or i == 0))
                    b = (y, j, (1,) * int(y == "c" or j == 1))
                    actual = T.act_pair(a, b, True)
                    want = expected(H, a, b)
                    assert actual == want, (a, b, actual, want)
                    rows += 1
                    coefficients += len(actual)
        print(
            "holomorphic cross-check",
            ng,
            nr,
            rows,
            "input pairs",
            coefficients,
            "output coefficients",
        )


if __name__ == "__main__":
    cross()
