"""Stage 23 free lines, projected Hessians and actual insertion columns."""

from functools import lru_cache
from pathlib import Path
import sys

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage83"))
from matter import Q, S, tables, t as t  # noqa: E402
import manuscript_cubic as src  # noqa: E402

basis = src.BLOCKS[0][1] + src.BLOCKS[1][1]
order = {k: j for j, k in enumerate(basis)}
labels = tuple(src.NAMES[k] for k in basis)
parity = tuple(src.PARITY[k] for k in basis)
charge = (0,) * 24 + (1,) * 4 + (-1,) * 8 + (1,) * 4
fields = "cbgf"
names = fields + "01"
odd = "cf"
# These are the eigenvalues of partial_+, partial_- as in Stage 85.
mu = s.symbols("x y l m")
x, y, ell, m = mu
r = s.symbols("r1:5")
chg = dict(
    zip(Q, [(x + m) / 2, -s.I * (y + ell) / 2, (y - ell) / 2, -s.I * (x - m) / 2])
)
chgp = {j: v.xreplace(dict(zip(mu, r))) for j, v in chg.items()}
C = s.Matrix([[1, 0, 1, 0], [0, 1, 0, 1], [0, s.I, 0, -s.I], [-s.I, 0, s.I, 0]])
T = s.diag(C, s.eye(8), C.inv().T, s.eye(24))
inv = T.inv()


def expand(A):
    return A.applyfunc(s.expand)


@lru_cache(None)
def action():
    # Keep all spectator modes while performing the gauge-fermion shift.
    md = src.Modes()
    return src.vertices(md, ["-k1", "k2", "p1"])


@lru_cache(None)
def marked(leg):
    result = {}
    for j, tag in enumerate("KPBR"):
        A = s.diag(*[tables()[kind][leg][j + 3] for kind in ("vector", "chiral")])
        result[tag] = expand(T.T * A.xreplace(chg) * T)
    return result


@lru_cache(None)
def projection():
    d = tables()["vector"][0][0]
    chi = tables()["chiral"][0][0]
    mat = s.diag(d["pi"][[7, 6], :], chi["pi"][[4, 7], :])
    # turn the free projected fermion coordinate into Psi
    mat[3, :] = mat[3, :] / 3
    return expand(mat.xreplace(chgp))


@lru_cache(None)
def hessian(tag):
    background = projection()[fields.index(tag), :]
    out = s.zeros(40)
    for sect in ("pure_gauge", "gauge_matter"):
        for (second, external, first), val in action()[sect].items():
            assert tuple(i // 40 for i in (first, second, external)) == (3, 1, 2)
            a, b, w = [order[i % 40] for i in (first, second, external)]
            if not background[w]:
                continue
            co = val.sym().xreplace(
                dict(zip(src.BASE, tuple(chg.values()) + tuple(chgp.values()) + (1,)))
            )
            # tr([E01,E20] E12)=-1. The vertex is even, so the cyclic
            # reordering to first,second,external costs (-1)^|first|.
            out[a, b] -= background[w] * co * (-1) ** parity[a]
    return expand(inv * out * inv.T)


@lru_cache(None)
def raw_inputs():
    d = tables()["vector"][0][0]
    chi = tables()["chiral"][0][0]
    rows = s.zeros(6, 40)
    rows[0:2, :24] = d["iota"][:, [7, 6]].T
    rows[2, 28] = 1
    rows[3, 24:] = 3 * chi["iota"][:, 7].T
    for j in range(2):
        for i in range(4):
            rows[4 + j, i] = S[i][0, j]
    return expand(rows.xreplace(chg))


@lru_cache(None)
def inputs():
    return expand(raw_inputs() * inv.T)


def consistency():
    for i in range(2):
        assert all(
            s.expand(
                s.I * sum(chg[Q[a]] * S[a][i, j] for a in range(4)) - mu[2 * i + j]
            )
            == 0
            for j in range(2)
        )
    L = raw_inputs()
    assert L[1, 17] == 1 and L[1, :17] == expand(
        s.I * (x * L[5, :17] - y * L[4, :17]) / 2
    )
    assert L[3, :].todok() == {(0, 25): 1, (0, 39): s.I * s.sqrt(2)}
    assert expand(L * projection().T.xreplace(dict(zip(r, mu)))) == s.eye(6)[:, :4]
    assert projection().todok() == {
        (0, 9): 1,
        (0, 6): r[0] / 2,
        (0, 7): r[1] / 2,
        (1, 17): 1,
        (2, 28): 1,
        (3, 25): s.Rational(1, 3),
        (3, 39): -s.I * s.sqrt(2) / 3,
    }
    for leg in (0, 1):
        for mark, A in marked(leg).items():
            for a, b in A.todok():
                assert charge[a] + charge[b] == 0
                assert parity[a] ^ parity[b] == int(mark in "KB")
    for tag in fields:
        for a, b in hessian(tag).todok():
            assert charge[a] + charge[b] + {"g": -1, "f": 1}.get(tag, 0) == 0
            assert parity[a] ^ parity[b] == int(tag in odd)
    print(
        "projected Hessians",
        [(tag, len(hessian(tag).todok())) for tag in fields],
        "parity and representation flow exact",
    )
