"""Open chiral line in the ordinary gauge. Central breaking from Stage 26 slots."""

import sys
from pathlib import Path
from functools import cache

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage65"))
from endpoint import legs, xi
from action import (
    A,
    sp,
    I,
    Matrix,
    eye,
    zeros,
    tensor,
    sqrt2,
    u,
    weight,
    species,
    cart,
    slash,
    cut,
    uncut,
    physical,
    sterile,
    pg,
    column,
    vector,
    linear,
    Y2,
    assert_zero,
    pair,
    det,
    bar,
    L,
)
from vertices import parameters


def block(x):
    return x[:2, 0]


def ordinary(q):
    return xi * physical(q), xi * sterile(q)


def extras(s, z):
    return tensor(Matrix([0, 0, *z]), -I * slash(s) * u.T)


def variation(p, k):
    return column(k - p, k, uncut(k), "ZP")


@cache
def breaking():
    # Incoming momenta on the two matter slots are -q, s. Set r = q-s
    # on the ghost. Read the DB vertex in the order psi(in), psi(out).
    q, s = parameters("q"), parameters("s")
    raw = {}
    for t in A["DB"].terms:
        if not t.entries:
            continue
        names = list(map(species, t.slots))
        ((a, b, word),) = t.bilinears
        h = names.index("c")
        assert sorted((a, b, h)) == [0, 1, 2]
        for start, end, flip in ((a, b, 1), (b, a, -1)):
            order = [start, h, end]
            sign = -(
                (-1) ** sum(i > j for j0, j in enumerate(order) for i in order[:j0])
            )
            momenta = {start: -q, end: s, h: q - s}
            # Move the input to the contracted slot, then read the two outputs
            # as c and psi. The sign includes the reversal of the Wick pair.
            if word:
                ((m, label),) = t.hat_mom
                assert word == [label]
                mat = slash(momenta[m]) * flip
            else:
                mat = eye(4)
            key = (names[start], names[end])
            value = raw.setdefault(key, zeros(16))
            for item in t.entries:
                indices, coeff = weight(t, item)
                x, y = indices[:2]
                if flip < 0:
                    x, y = y, x
                for j, k in enumerate(t.mom_slots):
                    coeff *= cart(momenta[k])[indices[j + 2]]
                value[4 * x : 4 * x + 4, 4 * y : 4 * y + 4] += sign * coeff * mat
    return q, s, {k: v.applyfunc(sp.expand) for k, v in raw.items()}


def db(q, s, X, Z, Y, T):
    p, t, m = breaking()
    sub = dict(zip([*p, *t], [*q, *s], strict=True))
    return tuple(
        (left * m[key].xreplace(sub) * right)[0]
        for key, left, right in [(("ZP", "P"), Z, Y), (("P", "ZP"), X, T)]
    )


def auxiliary(q, Z):
    row = linear("DS2", {"F": q, "ZP": -q}, "ZP")
    return (row * Z.T)[0]


def vertex():
    q, s, m = breaking()
    assert_zero(m["P", "P"])
    r = q - s
    z = Matrix(sp.symbols("z0:2"))
    v = Matrix(sp.symbols("v0:2"))
    X, Z = ordinary(q)
    B = sp.Symbol("B")
    Y = xi.T + B * tensor(eye(4)[:, 1], u.T)
    T = extras(s, z)
    h1, h2 = db(q, s, X, Z, Y, T)
    assert_zero(Matrix([[h1 - pair(q, q), h2 + pair(s, s) * det(q, z)]]))
    # A three-odd-leg cut with no sterile leg. Keep the individual broken
    # tensors before identifying the four-dimensional spinor factors.
    vals = []
    for t in A["DS3"].terms:
        if list(map(species, t.slots)) != ["P", "G", "P"] or not t.entries:
            continue
        hats = [X.T, I * L(r).T / 2, Y]

        def get(i, labels):
            if i == "c":
                return u.T
            j = labels[i]
            return hats[i][4 * j : 4 * j + 4, :]

        term = 0
        for item in t.entries:
            labels, coeff = weight(t, item)
            for a, b, word in t.bilinears:
                assert not word
                coeff *= (get(a, labels).T * get(b, labels))[0]
            term += coeff
        vals.append(sp.expand(term))
    assert len(vals) == 2 and all(vals) and sum(vals) == 0
    print("Physical DB block and three-spinor sum vanish, both Fierz rows nonzero")
    print(
        "Mixed DB blocks = H(q), -H(s) det(q,z), independent of second spinor component"
    )
    assert_zero(linear("DS2", {"F": q, "P": -q}, "P"))
    assert_zero(linear("DS2", {"F": q, "ZP": -q}, "ZP")[:, 4:8] - sqrt2 * u * slash(q))
    assert_zero(linear("DS3", {"F": q, "P": -q - r, "vector": r}, "P", s))
    assert_zero(linear("DS3", {"F": q, "Sb": -q - r, "G": r}, "G"))
    assert_zero(Matrix([[auxiliary(q, Z) - I * sqrt2 * h1]]))
    print("F, auxiliary line and gauge dual reproduce i sqrt(2) H(q)")
    # At an outer endpoint s is physical, so the sterile column vanishes.
    assert_zero(Matrix([[(X * pg(I * bar(v, -r[4:, 0] / 2)) * Y)[0] + det(v, q)]]))
    assert_zero(Matrix([[(X * Y2 * (I * L(r) / 2).T)[0] - I * sqrt2 * det(s, r) / 2]]))
    print("Two gauge and Yukawa junction signs on independent plus momenta")


def recurrence():
    p, k = parameters("p"), parameters("k")
    z = Matrix(sp.symbols("z0:2"))
    s = p - k
    d = det(p, k)
    v = uncut(k)
    X, Z = ordinary(p)
    for P in (physical, sterile):
        assert_zero(X * pg(v) * P(p + k) - I * d * xi * P(p + k))
    assert_zero(X * Y2 * cut(k).T)
    assert_zero(vector(p, k, v) * X.T)
    # This insertion uses the Z slot reached from the previous step.
    assert_zero(
        variation(p, k) * extras(p, z) - Matrix([[sqrt2 * pair(p, p) * det(k, z)]])
    )
    Y = xi.T + sp.Symbol("B") * tensor(eye(4)[:, 1], u.T)
    P = physical(s) * pg(v) * Y
    assert_zero(P[:4, :] - I * d * u.T)
    assert_zero(P[8:, :])
    assert_zero(sterile(s) * pg(v) * Y - I * extras(s, block(k)))
    assert_zero(column(-s, k, v) * Y)
    assert_zero(cut(k) * legs(v)[0][1] + Matrix([[sqrt2 * pair(k, k)]]))
    print("Physical and sterile input transport, vanishing marked input merger")
    print("Output transport, new mark and incoming sterile contribution")
    # Iterate the determinant equation without identifying momenta or hats.
    a = sp.Symbol("A")
    jp = a * block(p) - pair(p, p) * z
    num = -(det(k, jp) + pair(k, k)) * block(s) - pair(s, s) * block(k)
    assert_zero(
        num
        - (a * d + pair(p, p) * det(k, z) - pair(k, k)) * block(s)
        + pair(s, s) * block(k)
    )
    print("Projected output recurrence = vector recurrence")


if __name__ == "__main__":
    vertex()
    recurrence()
