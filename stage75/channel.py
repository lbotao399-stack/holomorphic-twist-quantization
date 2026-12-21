"""Use exact polynomial coefficients for every marking, including the contact."""

from collections import defaultdict
from functools import cache
from pathlib import Path
import json
import sys

import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage74"))
import cone  # noqa: E402
from cone import P, R, SADDLE, COV, w  # noqa: E402

T, *gens = ring("q0 q1 q2 q3 b0 b1 b2 b3 g y ybar unused rt im", QQ)
N, *moms = ring("q0 q1 q2 q3 b0 b1 b2 b3", QQ)
q0, q1, q2, q3, b0, b1, b2, b3 = moms
swap = (q0, q1, q2, q3, 1 - q0 - b0, 1 - q1 - b1, -q2 - b2, -q3 - b3)
reverse = (1 - q1 - b1, 1 - q0 - b0, q3 + b3, q2 + b2, b1, b0, -b3, -b2)


@cache
def parse(s):
    return T.from_expr(
        sp.sympify(
            s.replace("sqrt(2)", "rt").replace("I", "im"), locals={"im": T.symbols[-1]}
        )
    )


def split(text, ordinary=False):
    a = parse(text)
    if not ordinary:
        a, b = a.div(gens[11] - 1)
        assert not b
    d = defaultdict(dict)
    for k, v in a.items():
        d[k[8:]][k[:8]] = v
    return {k: N.from_dict(t) for k, t in d.items()}


def transform(f, ch):
    return f.compose({k: v for k, v in zip(moms, ch) if k != v})


def canonical(idx, c, m, f):
    if idx in [2, 4]:
        flip = {0: 2, 2: 0}
        f = transform(f, reverse)
        c, m = flip.get(c, c), flip.get(m, m)
        idx -= 1
    if idx and (c == 2 or (c != 1 and m == 1)):
        flip = {1: 2, 2: 1}
        f = transform(f, swap)
        c, m = flip.get(c, c), flip.get(m, m)
    return idx, c, m, f


def load(folder, idx, seg=1):
    return json.loads((Path(folder) / f"graph{idx}_{seg}.json").read_bytes())


def terms(data):
    for word, values in data.items():
        for key, s in values.items():
            out, lab = key.split("|")
            if lab.endswith("/S"):
                continue
            c, m = cone.line_numbers(lab)
            for pref, t in split(s).items():
                yield (word, out, pref), c, m, t


@cache
def compose(powers, kind):
    if kind == 1:
        return (SADDLE[1] + 1 - w) ** powers[1] * cone.substitute(
            (powers[0], 0, *powers[2:])
        )
    a = cone.substitute(powers)
    return a.subs(w, 1) if kind == 3 else a


def gaussian(f, kind, jet=P.one):
    out = R.zero
    for k, v in f.items():
        sign = k[2] + k[6] - k[3] - k[7]
        assert abs(sign) == sum(k[2:4] + k[6:8]) == int(kind != 3)
        power = k[:2] + k[4:6]
        if not sign:
            out += v * compose(power, kind)
            continue
        j = int(k[6] + k[7] > 0)
        for i in (0, 1):
            factor = sign * COV[i][j] * v
            a = 2 * i + int(sign == 1)
            for n, y in jet.items():
                order = tuple(t + s for t, s in zip(power, n))
                if not order[a]:
                    continue
                out += (
                    factor
                    * (y * order[a])
                    * compose(order[:a] + (order[a] - 1,) + order[a + 1 :], kind)
                )
    if kind == 3:
        out *= sum((v * compose(p, kind) for p, v in jet.items()), R.zero)
    return out
