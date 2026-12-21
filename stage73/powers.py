"""Exact field-equation reduction without setting any external slots on shell."""

import sys
from pathlib import Path
from collections import defaultdict
from functools import cache

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage72"))
from completion import symbol, two_site, completion  # noqa: E402
from two_site import G, A, O, L, I, R, combine, lift, rotation_op, z_and_cov_op  # noqa: E402

legs = L.LEGS
p = [x["p"][:2] for x in legs]
V = [x["V"][:2] for x in legs]
lb = legs[0]["L"][2:]
letters = "CDEGH"


def last(table):
    return {k: v for k, v in table.items() if k.endswith("B")}


def divide(rows):
    """Separate one copy of i p wedge lambda by division, keeping the remainder."""
    out, rest = {}, {}
    elin = I * (p[0][0] * lb[1] - p[0][1] * lb[0])
    for word, x in rows.items():
        # Account for every higher power of p_00 as well.
        a = sp.expand(x).coeff(lb[1])
        q = sp.expand((a - a.xreplace({p[0][0]: 0})) / (I * p[0][0]))
        r = sp.expand(x - q * elin)
        assert not q.has(*lb)
        if q:
            out[word] = q
        if r:
            rest[word] = r
    return out, rest


def complete(q, n):
    """Polarize the nonlinear [V,lambda] in E on n output legs."""
    out = defaultdict(int)
    assert n <= 5
    for j in range(1, n):
        spectator = [i for i in range(1, n) if i != j]
        rename = str.maketrans(
            letters[1 : n - 1], "".join(letters[i] for i in spectator)
        )
        fields = {
            x: y
            for i, h in enumerate(spectator, 1)
            for key in (V, p)
            for x, y in zip(key[i], key[h], strict=True)
        }
        fields.update({x: x + y for x, y in zip(p[0], p[j], strict=True)})
        omega = V[j][0] * lb[1] - V[j][1] * lb[0]
        for word, coeff in q.items():
            w = word.translate(rename)
            z = coeff.xreplace(fields) * omega
            out[w.replace("C", letters[j] + "C")] += z
            out[w.replace("C", "C" + letters[j])] -= z
    return combine((1, out))


@cache
def target(word, b, n):
    op = [lift(word, b), O.scale(G.pairs_P(word, b), R(1, 4))]
    if word != "0":
        op += [z_and_cov_op(word, b), O.scale(rotation_op(word, b), -1)]
    return last(symbol(O.add(*op), n))


def reduce_order(y, word, b, n, previous):
    residue = combine((1, y), (-1, target(word, b, n)), (-1, complete(previous, n)))
    return divide(residue)


def lower(word, b):
    x, y = A.files(word, b)
    q = {}
    for n, fam in enumerate((x, y), 2):
        rows = last(two_site(fam))
        q, r = reduce_order(rows, word, b, n, q)
        assert not r, str(r)[:240]
    return q


def test0():
    q = {}
    for n in range(2, 5):
        # Test the algorithm against the known off-shell completion itself.
        e = last(symbol(completion(), n))
        q, r = divide(combine((1, e), (-1, complete(q, n))))
        assert not r, str(r)[:240]
    assert not q


if __name__ == "__main__":
    test0()
    for name in ("0", "A", "B"):
        print(name, len(lower(name, 0)))
