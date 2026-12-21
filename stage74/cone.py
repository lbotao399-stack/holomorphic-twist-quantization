"""Marked fan with a polynomial in all three incoming plus momenta.

Coordinates of lines 0 and 1 in the ordered external basis are q0,q1
and b0,b1. Line 2 has coordinates 1-q0-b0, 1-q1-b1.
The input polynomial does not include Fourier i factors.
"""

from collections import defaultdict
from functools import cache
from math import comb
from pathlib import Path
import json

import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

HERE = Path(__file__).resolve().parent
SYMBOLS = json.loads((HERE / "symbols.json").read_bytes())
P, q0, q1, b0, b1 = ring("q0 q1 b0 b1", QQ)
ROOT = ((q0, q1), (b0, b1), (1 - q0 - b0, 1 - q1 - b1))
R, rho, u, z, w = ring("rho u z w", QQ)
SADDLE = (1 - z + rho * (1 - u) * z, rho * (1 - u) * w, u * z, u * w)
COV = ((rho * (1 - rho + rho * u), -rho * u), (-rho * u, u))


@cache
def substitute(key):
    return (
        SADDLE[0] ** key[0]
        * SADDLE[1] ** key[1]
        * SADDLE[2] ** key[2]
        * SADDLE[3] ** key[3]
    )


@cache
def sources(label):
    expr = sp.sympify(SYMBOLS[label])
    terms = sp.Poly(expr, *sp.symbols("q2 q3 b2 b3")).terms()
    by = [P.zero] * 4
    for powers, coefficient in terms:
        assert sum(powers) == 1
        by[powers.index(1)] = P.from_expr(coefficient)
    return tuple(by)


def gaussian(label, f):
    """After U^-2, remove the common x+y factor from the covariance."""
    a = sources(label)
    out = R.zero
    for i in range(2):
        for j in range(2):
            pol = (a[2 * j] * f).diff(P.gens[2 * i + 1]) - (a[2 * j + 1] * f).diff(
                P.gens[2 * i]
            )
            out += COV[i][j] * sum((c * substitute(k) for k, c in pol.items()), R.zero)
    return out


def line_numbers(label):
    c, m = label.split("/")
    return int(c[1]), (None if m == "R" else int(m[1]))


@cache
def bound(n, kind):
    """Pairs (power of inverse series time, coefficient)."""
    if kind == "full":
        d = [QQ((-1) ** j * comb(n + 1, j), n + 1) for j in range(n + 2)]
        d[-1] -= QQ(1, n + 1)
        return tuple((j, c) for j, c in enumerate(d) if c)
    if kind == "spoke":
        return ((n, QQ.one),) if n else ()
    if kind == "rail":
        return tuple((j, QQ((-1) ** j * comb(n, j))) for j in range(n + 1))
    assert kind == "hold"
    return ((0, QQ.one),)


def sectors(label, f, hold=False):
    """Two sectors, with long angular variable either integrated or retained.

    Keys (a,b,c,d,angular_power) represent r^a t^b (1+t)^(-c) (1+r+rt)^(-d)
    times the retained angular fraction to power angular_power, with dr dt measure.
    The first sector has y=r*t, the second x=r*t.
    """
    c, mark = line_numbers(label)
    raw = gaussian(label, f)
    if mark is not None:
        raw *= 1 - z if mark == 3 else 1 - w
    flags = [
        "spoke" if c == i else "rail" if c == j else "full" for i, j in ((0, 3), (2, 4))
    ]
    # A contact at the left/right spoke would extend its radial range.
    if c in (0, 2):
        assert not any(k[2 + c // 2] == 0 for k in raw), (label, "nonzero contact")
    x0 = -1 + int(c in (0, 3)) - int(mark == 3)
    y0 = -1 + int(c in (2, 4)) - int(mark == 4)
    out = []
    for side in (1, 0):
        d = defaultdict(lambda: QQ.zero)
        f0, f1 = [
            "hold" if hold and i == side and mode == "full" else mode
            for i, mode in enumerate(flags)
        ]
        for (i, j, angular_power, m), v in raw.items():
            # A fixed middle time gives H*((1+H)^(-j-2)-1).
            # Otherwise use ds/(s+H)^2 = du/H and integrate u^j.
            if c == 1:
                power = 2
                orders = range(1, j + 3)
                factor = -v
            else:
                power = 0
                orders = (j + 1,)
                factor = v / (j + 1)
            ang = angular_power if f0 == "hold" else m if f1 == "hold" else 0
            for left, cl in bound(angular_power, f0):
                for right, cr in bound(m, f1):
                    a = 1 + x0 + left + y0 + right + power
                    b = (y0 + right) if side else (x0 + left + i)
                    for n in orders:
                        d[a, b, i - power, n, ang] += factor * cl * cr
        out.append({k: v for k, v in d.items() if v})
    return out


def collect(section):
    """Eliminate spurious double angular poles before integrating."""
    ans = defaultdict(lambda: QQ.zero)
    for (a, b, c, d, angular_power), v in section.items():
        assert a >= 0 and b >= -2
        if b == -2:
            # t^-2 * (1+t)^(-c) after subtracting the value at t=0.
            ans[a, b, 0, d, angular_power] += v
            for j in range(1, c + 1):
                ans[a, -1, j, d, angular_power] -= v
            for j in range(c + 1, 1):
                ans[a, -1, j, d, angular_power] += v
        else:
            ans[a, b, c, d, angular_power] += v
    ans = {k: v for k, v in ans.items() if v}
    assert all(b >= -1 for a, b, c, d, angular_power in ans), list(
        k for k in ans if k[1] < -1
    )[:5]
    return ans


def jet(dots):
    return sp.prod(ROOT[j][int(q)] for j, word in enumerate(dots) for q in word) * P.one


if __name__ == "__main__":
    for label in SYMBOLS:
        for f in (P.one, q0, q1, b0, b1, q0 * b1, b0**2):
            for hold in (False, True):
                for section in sectors(label, f, hold):
                    collect(section)
        print(label, "passed", flush=True)
