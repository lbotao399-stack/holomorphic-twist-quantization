"""Potential vertex and open arm currents directly from the sterile chiral action."""

from pathlib import Path
import sys
from functools import lru_cache
from itertools import permutations
from math import prod

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "stage66"))
from spinor import (
    ordinary,
    breaking,
    auxiliary,
    parameters,
    block,
    Y2,
    I,
    sqrt2,
    sp,
    zeros,
    Matrix,
    eye,
    tensor,
    physical,
    sterile,
    pg,
    A,
    L,
    det,
    bar,
    pair,
    weight,
    species,
    cart,
    assert_zero,
)
from action import dotted, sg, Y1, column, uncut, cut
from scalar import Scalar, clean


def central():
    # Restore the two assignments of the scalar or spinor pair in Wbar.
    ts = next(v for v in A["verts"] if v.name == "W_P").terms
    p, q, r = map(parameters, "pqr")
    mat = zeros(4)
    F = 0
    for t in ts:
        if t.name == "Wb_Fpp":
            F = 2 * weight(t, t.entries[0])[1]
        if t.name == "Wb_ppp":
            for item in t.entries:
                (i, j), value = weight(t, item)
                mat[i, j] += value
                mat[j, i] -= value
    variations = []
    for t in A["DS3"].terms:
        names = list(map(species, t.slots))
        if sorted(names) != ["P", "Sb", "Sb"]:
            continue
        ((x, y, word),) = t.bilinears
        assert not word and "c" in (x, y)
        (k,) = t.mom_slots
        row = zeros(1, 4)
        for a, b in permutations((p, q)):
            it = iter((a, b))
            m = [r if z == "P" else next(it) for z in names]
            for item in t.entries:
                (i, j), value = weight(t, item)
                row[i] += value * cart(m[k])[j]
        variations.append(clean(row))
    assert len(variations) == 3 and all(any(row) for row in variations)
    total = clean(sum(variations, zeros(1, 4)))
    assert any(total)
    assert_zero(total.xreplace(dict(zip(r, -p - q, strict=True))))
    assert F == 1 and mat[2, 3] == -1 and mat[3, 2] == 1
    return F, tensor(mat, eye(4))


F, YB = central()


def turn(p, k, spin, V, w):
    # The odd conversion at the arm carries an additional minus on its marked row.
    # w is the ordinary ghost coefficient. Keep both kinetic orders.
    s = p - k
    X, Z = ordinary(k)
    P, T = physical(-s), sterile(-s)
    a, b, m = breaking()
    sub = dict(zip([*a, *b], [*k, *(-s)], strict=True))
    return (
        sp.expand((X * Y2 * spin.T)[0]),
        clean(-X * pg(V) * P),
        clean(-w * Z * m["ZP", "P"].xreplace(sub) * P),
        clean(-w * X * m["P", "ZP"].xreplace(sub) * T),
    )


def local():
    p, k = map(parameters, "pk")
    j = Matrix(sp.symbols("j0:2"))
    V = I * bar(j, -p[4:, 0] / 2)
    s = p - k
    w, left, m1, m2 = turn(p, k, I * L(p) / 2, V, 1)
    assert not sp.expand(w + I * det(p, k) / sqrt2)
    assert_zero(left + dotted(block(s)) * det(k, j))
    assert_zero(m1 + dotted(block(s)) * pair(k, k))
    assert_zero(m2 + dotted(block(k)) * pair(s, s))
    print(
        "Three bar-W variations cancel at conserved momentum, auxiliary coefficient 1"
    )
    print("Ghost conversion: gauge mark and both sterile kinetic placements separately")
    X, Z = ordinary(k)
    assert not sp.expand(F * auxiliary(k, Z) - I * sqrt2 * pair(k, k))
    assert not sp.expand((X * YB * dotted(j).T)[0] - det(k, j))
    print("Dotted Yukawa and auxiliary junctions with the incoming spinor")
    v = uncut(k)
    assert not sp.expand(sg(p, -s, v) - sqrt2 * w)
    assert_zero(I * sqrt2 * dotted(j) * pg(v) * physical(-s) - sqrt2 * left)
    op = cut(k) * Y1 * physical(-s)
    ds = column(p, k, v) * physical(-s) + column(p, k, v, "ZP") * sterile(-s)
    assert_zero(op - sqrt2 * m1)
    assert_zero(ds - sqrt2 * m2)
    print("Scalar and converted currents coincide after the factor 1/sqrt(2)")


class Arm(Scalar):
    """Sites numbered in the order tip to centre here."""

    def __init__(self, tip, qs):
        super().__init__(tip, tip, qs)
        self.converted = lru_cache(None)(self.converted)
        self.path = lru_cache(None)(self.path)

    def path(self, seq):
        if not seq:
            return self.c, sp.S.One, zeros(2, 1)
        p, w, z = self.path(seq[:-1])
        k = self.momentum(seq[-1])
        s = p - k
        a = self.reduced(seq[-1])
        # z is the weighted numerator w*j_p. No division by det(p,k).
        j = -(det(k, z) + w * pair(k, k)) * block(s) - w * pair(s, s) * block(k)
        return s, sp.expand(-I * a * w * det(p, k)), clean(-I * a * j)

    def converted(self, seq, pos):
        if pos == seq[-1]:
            p, spin, V = self.left(seq[:-1])
            q, w, _ = self.path(seq[:-1])
            assert q == p
            k = self.momentum(pos)
            wt, op, m1, m2 = turn(p, k, spin, V, w)
            return p - k, wt, op, zeros(1, 16), m1, m2
        p, w, op, ds, m1, m2 = self.converted(seq[:-1], pos)
        k, v, E = self.spokes(seq[-1])
        s = p - k
        P, T = physical(-s), sterile(-s)
        R = pg(v) * P
        old = op * R + w * E * Y1 * P
        new = ds * R + w * (column(p, k, v) * P + column(p, k, v, "ZP") * T)
        return (
            s,
            sp.expand(w * sg(p, -s, v)),
            *(clean(z) for z in (old, new, m1 * R, m2 * R)),
        )

    def verify(self, seq, pos):
        q, w, j = self.path(seq)
        if pos is None:
            p, a, L1, L2 = self.right(seq)
            m = zeros(1, 16)
            rows = (L1, L2, m, m)
        else:
            p, a, *rows = self.converted(seq, pos)
            w, j = w / sqrt2, j / sqrt2
        assert p == q and not sp.expand(w - a)
        assert_zero(sum(rows, zeros(1, 16)) - I * sqrt2 * dotted(j))
        assert not sp.expand(det(q, j) + w * pair(q, q))
        return q, w, rows


def centre(q0, arms):
    # Evaluate each mark with all the other arms ordinary.
    X, Z = ordinary(q0)
    ans = [F * auxiliary(q0, Z) * prod(w for _, w, _ in arms)] + [0] * 4
    for i, (_, _, rows) in enumerate(arms):
        wt = prod(w for k, (_, w, _) in enumerate(arms) if k != i)
        for k, row in enumerate(rows, 1):
            ans[k] += wt * (X * YB * row.T)[0]
    return tuple(sp.expand(z) for z in ans)


if __name__ == "__main__":
    local()
