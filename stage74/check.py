"""Audit the analytic reduction at the archived point and on polynomial jets."""

import argparse
import json
from math import factorial
from itertools import product
from pathlib import Path
import subprocess
import sys

import sympy as sp

import cone
from cone import P, R, SADDLE, SYMBOLS, QQ
from period import integrate, K, L2, L3, D2, D3
from triangle import lower

HERE = Path(__file__).resolve().parent


def point():
    # Map the general external basis back to the archived rational test.
    file = HERE.parent / "stage36/ch7_1/out/scan_d0bbb_d0_seg1_planeD.jsonl"
    Q = sp.Rational
    mat = sp.Matrix([[Q(2, 3), Q(3, 4)], [-Q(5, 7), Q(1, 5)]])
    g, delta = sp.symbols("g q0")
    m = mat.adjugate()
    sub = dict(
        zip(
            sp.symbols("q0:4 b0:4"),
            (
                Q(3, 7),
                -Q(2, 5),
                *(m * sp.Matrix([Q(4, 9), -Q(7, 5)])),
                Q(5, 11),
                Q(1, 3),
                *(m * sp.Matrix([-Q(3, 8), Q(5, 13)])),
            ),
        )
    )
    rows = {}
    for row in map(json.loads, file.read_text().splitlines()):
        k = row["cut"] + "/" + (row["marked"] or "R")
        assert k not in rows
        rows[k] = row["class"]
        v = sp.sympify(SYMBOLS.get(k, "0")).xreplace(sub)
        value = v * mat.det() * sp.I * g**3 * (Q(3, 11) - 1) * delta
        assert row["class"] == ({"b b": str(value)} if value else {}), (k, value, row)
    assert len(rows) == 25 and sum(map(bool, rows.values())) == 8
    print("archived point", len(rows), "placements, 8 nonzero")


def factors():
    rho, u, z, w = cone.rho, cone.u, cone.z, cone.w
    divisors = (u * z, (1 - rho) * u * z, rho, 1 - rho, rho * u * w, u * w, u, u)
    for lab, div in zip(sorted(SYMBOLS), divisors, strict=True):
        val = cone.gaussian(lab, P.one)
        cols = [val] + [cone.gaussian(lab, f) - s * val for f, s in zip(P.gens, SADDLE)]
        assert all(a % div == R.zero for a in cols)
        if lab in ("L1/L3", "L1/L4"):
            # The contact sees no derivative of the input multiplier.
            assert all(a.subs(u, 1) == 0 for a in cols[1:])
            coeff = rho * (1 - w) if lab == "L1/L3" else (1 - rho) * (1 - z)
            assert val.subs(u, 1) == -2 * coeff
    print("40 symbol divisibilities and both middle contacts verified")


def base():
    # Unmarked inputs, eight archived finite parts in reciprocal-argument form.
    a = (310 * L2 - 203 * L3 + 12) / 36
    b = (-5 * L2 + 4 * L3) / 6
    c = 9 * L2 - 6 * L3 + D2 - D3 + QQ(5, 12)
    d = (14 * L2 - 13 * L3 + 3) / 36
    for lab, want in zip(sorted(SYMBOLS), (a, b, c, c, b, a, d, d), strict=True):
        got = sum(v[3] for v in integrate(lab, P.one))
        assert got == want, (lab, got, want)
    print("eight zero-jet finite values verified")


def test(degree):
    count = 0
    for powers in product(range(degree + 1), repeat=4):
        if sum(powers) != degree:
            continue
        f = P.from_dict({powers: QQ.one})
        a, b, c, d = powers
        contact = (
            QQ.zero
            if b
            else QQ(
                4 * factorial(a + 1) * factorial(c),
                factorial(a + c + 2) * (d + 1) * (d + 2),
            )
        )
        value = K.zero
        for label in SYMBOLS:
            pair = integrate(label, f)
            for (face, *_), outer in zip(pair, ((2, 4), (0, 3)), strict=True):
                direct = lower(label, f, outer)
                assert face == direct, (label, f, outer, face, direct)
            ans = sum(v[3] for v in pair)
            dilog = contact if label.startswith("L1/") else QQ.zero
            assert ans.get((0, 0, 1, 0, 0), 0) == dilog
            rest = ans - (D2 - D3) * dilog
            assert all(sum(key) <= 1 and not any(key[2:]) for key in rest)
            value += ans
        if powers in ((0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 1, 0)):
            print(f, "->", value, flush=True)
        count += 1
    print(
        "jet degree",
        degree,
        "monomials",
        count,
        "outer comparisons",
        16 * count,
        flush=True,
    )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--graphs", action="store_true")
    p.add_argument("--degree", type=int, default=4)
    args = p.parse_args()
    if args.graphs:
        log = subprocess.check_output(
            [sys.executable, "-B", "vertices.py"], cwd=HERE, text=True
        )
        assert log == (HERE / "vertices.log").read_text()
        print("278 fresh symbolic placements verified")
    point()
    factors()
    base()
    for i in range(args.degree + 1):
        test(i)


if __name__ == "__main__":
    main()
