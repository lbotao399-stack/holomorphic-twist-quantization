"""Read the four-dimensional and hatted coefficients before reducing any tree."""

import sys
from pathlib import Path
from itertools import product
import sympy as sp
from sympy import Matrix, Rational, sqrt, I, eye, zeros

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root), str(root / "stage62")]
from vertices import (
    H,
    external,
    slash,
    prop,
    L,
    cut,
    uncut,
    det,
    dot,
    pair,
    bar,
    assert_zero,
    tensor,
)
from stage52.vertices import vertices, MM, INVERSE

A = vertices()
u = external
sqrt2 = sqrt(2)


def species(s):
    if s.f == "L":
        return MM.species(s)
    return "H" if s.hat else s.f


def terms(key, slots):
    for t in A[key].terms:
        names = tuple(map(species, t.slots))
        if sorted(names) == sorted(slots):
            yield t, names


def cart(row):
    return INVERSE * row[:4, 0]


def weight(t, item):
    indices, c, imag = item
    return indices, Rational(c, 1 << t.shift) * I ** int(imag) * sqrt2**t.power


def linear(key, momenta, spinor, v=None, details=False):
    """One spinor leg, any scalar legs, at most one vector leg."""
    out = {}
    for typ in ("V", "H") if v is not None else (None,):
        fields = dict(momenta)
        if typ:
            fields[typ] = fields.pop("vector")
        for t, names in terms(key, tuple(fields)):
            assert names.count(spinor) == 1
            a = names.index(spinor)
            ((i, j, word),) = t.bilinears
            assert (i, j) in (("c", a), (a, "c"))
            labels = sorted(
                {h for _, h in t.hat_mom}
                | set(word)
                | {s.label for s in t.slots if s.hat}
            )
            row = out.setdefault(t.name, zeros(1, 16))
            m = [cart(fields[name]) for name in names]
            axes = [k for k, s in enumerate(t.slots) if s.axis()]
            assert set(axes) == ({a, names.index("V")} if typ == "V" else {a})
            for hats in product(range(2), repeat=len(labels)):
                h = dict(zip(labels, hats))
                b = eye(4)
                for label in word:
                    b = b * H[h[label]]
                test = u * (b if i == "c" else b.T)
                coef = 1
                for k, label in t.hat_mom:
                    coef *= fields[names[k]][4 + h[label]]
                if typ == "H":
                    coef *= v[4 + h[t.slots[names.index("H")].label]]
                for item in t.entries:
                    idx, z = weight(t, item)
                    z *= coef
                    if typ == "V":
                        z *= cart(v)[idx[axes.index(names.index("V"))]]
                    for pos, k in enumerate(t.mom_slots):
                        z *= m[k][idx[len(axes) + pos]]
                    ell = idx[axes.index(a)] * 4
                    row[:, ell : ell + 4] += z * test
    return out if details else sum(out.values(), zeros(1, 16)).applyfunc(sp.expand)


def quadratic(p, z="P"):
    return linear("DS2", {"Sb": p, z: -p}, z)


def current(p):
    return (quadratic(p) * physical(-p) + quadratic(p, "ZP") * sterile(-p)).applyfunc(
        sp.expand
    )


def physical(p):
    return prop(Matrix([*p[:4, 0], 0, 0]))


def sterile(p):
    return prop(Matrix([0, 0, 0, 0, *p[4:, 0]]))


def cubic(r, s):
    return linear("DS3", {"G": r, "Sb": s, "S": -r - s}, "G")


def vector(p, k, v):
    return linear("DS3", {"S": -p, "P": p + k, "vector": -k}, "P", v)


def column(p, k, v, z="P"):
    return linear("DS3", {"Sb": p, z: k - p, "vector": -k}, z, v)


def ordinary(name):
    (v,) = [v for v in A["verts"] if v.name == name + "_P"]
    return v.terms


def yukawa(name):
    (t,) = ordinary(name)
    assert t.bilinears == [(1, 2, [])] if name == "Y1" else t.bilinears == [(0, 1, [])]
    m = zeros(4)
    for item in t.entries:
        (a, b), c = weight(t, item)
        m[a, b] += c
    return tensor(m, eye(4))


Y1 = yukawa("Y1")
Y2 = yukawa("Y2")


def sg(x, z, v):
    # x is the incoming momentum on the barred field, z on the unbarred.
    scalar = 0
    for t in ordinary("sg"):
        if t.hat_mom:
            ((k, h),) = t.hat_mom
            assert h == t.slots[1].label
            (item,) = t.entries
            scalar += weight(t, item)[1] * pair((x, None, z)[k], v)
        else:
            (k,) = t.mom_slots
            for item in t.entries:
                (i, j), a = weight(t, item)
                scalar += a * cart(v)[i] * cart((x, None, z)[k])[j]
    return sp.expand(scalar)


def pg(v):
    (t,) = ordinary("Pg")
    assert t.bilinears == [(0, 2, [])]
    m = zeros(4)
    for item in t.entries:
        (a, i, b), z = weight(t, item)
        m[a, b] += z * cart(v)[i]
    return tensor(m.applyfunc(sp.expand), eye(4))


def dotted(j):
    return tensor(Matrix([[0, 0, *j]]), u)


def local():
    r, s, k = (Matrix(sp.symbols(name + "0:6")) for name in "rsk")
    v = uncut(k)
    j = Matrix(sp.symbols("j0:2"))
    t = r - k
    d = det(r, k)
    # Both pieces are nonzero prior to the chirality sum.
    assert_zero(quadratic(r) - I * sqrt2 * pair(r, r) * tensor(eye(4)[1, :], u))
    assert_zero(
        quadratic(r, "ZP") - sqrt2 * tensor(Matrix([[0, 0, r[3], -r[2]]]), u * slash(r))
    )
    assert_zero(current(r))
    assert_zero(cubic(r, s) + 2 * tensor(eye(4)[1, :], u * slash(s)))
    assert_zero(cubic(r, s) * L(r).T * I / 2 + Matrix([[pair(r, s)]]))
    assert_zero(vector(r, k, v) + cut(k) * Y2)
    assert any(vector(r, k, v))
    assert_zero(column(r, k, v))
    assert_zero(
        column(r, k, v, "ZP")
        - I * sqrt2 * tensor(Matrix([[0, 0, -k[1], k[0]]]), u * slash(t))
    )
    assert_zero(
        column(r, k, v, "ZP") * sterile(-t) + sqrt2 * pair(t, t) * dotted(k[:2, 0])
    )
    print("physical and sterile quadratic defects cancel on a physical rail")
    print("incoming marked scalar and cubic defect cancel before propagation")
    print("central defect = -hat(r).hat(s), outgoing sterile numerator retained")
    assert_zero(Matrix([[sg(r, s, k) - I * dot(s - r, k)]]))
    assert_zero(Matrix([[sg(r, k - r, v) + I * d, sg(r + k, -r, v) + I * d]]))
    assert_zero(dotted(j) * pg(v) * physical(-t) - I * det(k, j) * dotted(t[:2, 0]))
    assert_zero(cut(k) * Y1 * physical(-t) + sqrt2 * pair(k, k) * dotted(t[:2, 0]))
    result = I * sqrt2 * dotted(j) * pg(v) * physical(-t) + cut(k) * Y1 * physical(-t)
    result += column(r, k, v) * physical(-t) + column(r, k, v, "ZP") * sterile(-t)
    expected = -(det(k, j) + pair(k, k)) * t[:2, 0] - pair(t, t) * k[:2, 0]
    assert_zero(result - sqrt2 * dotted(expected))
    assert_zero(I * sqrt2 * dotted(j) * Y2 * (I * L(r) / 2).T - Matrix([[det(j, r)]]))
    J = bar(j, -r[4:, 0] / 2)
    assert_zero(Matrix([[sg(s, -r - s, I * J) - dot(r, J) - det(j, s) + pair(r, s)]]))
    print("four scalar terms and both chiral Yukawa couplings verified")
    print(
        "outgoing numerator agrees with the marked vector recurrence in both dotted slots"
    )


if __name__ == "__main__":
    local()
