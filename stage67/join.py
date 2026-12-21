"""Join a scalar source to the second ghost arm, or merge the two matter inputs."""

import sys
from pathlib import Path
from functools import lru_cache
from math import prod
from random import Random
from itertools import permutations

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "stage66"))
from chains import Spinor, orientation, kernel, forest, canonical, b, c, leaves, clean
from spinor import (
    Matrix,
    I,
    sqrt2,
    sp,
    block,
    Y2,
    physical,
    sterile,
    pg,
    db,
    u,
    ordinary,
    column,
    bar,
    L,
    parameters,
    assert_zero,
    pair,
    det,
    extras,
)
from action import sg, cubic, vector, prop, eye, Y1
from scalar import sign
from vertices import mix, fermion

sys.path.append(str(root / "stage63"))
from joint import defect, effective


def conversion(p, k, L, V):
    s = p - k
    col = Y2 * L.T
    return (
        s,
        clean(physical(s) * col),
        clean(sterile(s) * col),
        sg(-s, -k, V),
        sp.expand((cubic(p, -s) * L.T)[0]),
    )


def local():
    p, k = parameters("p"), parameters("k")
    v = Matrix(sp.symbols("v0:2"))
    h = I * bar(v, -p[4:, 0] / 2)
    s, Y, T, op, ds = conversion(p, k, I * L(p) / 2, h)
    d = det(p, k)
    assert_zero(Y[:4, 0] - I * d * u.T / sqrt2)
    assert_zero(Y[8:, 0])
    assert_zero(T - I * extras(s, block(p)) / sqrt2)
    assert_zero(
        Matrix(
            [
                [
                    ds - pair(p, s),
                    op
                    + ds
                    + det(k, v)
                    - pair(p, p)
                    + 2 * pair(p, k)
                    - (det(p, v) + pair(p, p)) / 2,
                ]
            ]
        )
    )
    num = -(det(k, v) + pair(k, k)) * block(s) - pair(s, s) * block(k)
    check = (op + ds) * block(s) - pair(s, s) * block(p) - num
    assert_zero(check - (det(p, v) + pair(p, p)) * block(s) / 2)
    print("Converted sterile column uses p at the old end and not k")
    print("Marked scalar plus action gives the vector after imposing transversality")
    X, _ = ordinary(p)
    for i in range(6):
        assert_zero(vector(k, -p - k, eye(6)[:, i]) * X.T)
    U = X * Y2
    assert_zero(U * mix.T)
    G = U * prop(p + k)
    assert_zero(G[:, :4] + sqrt2 * det(p, k) * u)
    assert not sp.expand(effective(0, G) - I * det(p, k) / sqrt2)
    print("Merged input becomes a gaugino with effective weight i det(p,k)/sqrt(2)")


class Two(Spinor):
    def __init__(self, *args):
        super().__init__(*args)
        self.other = Spinor(self.c, self.b, self.qs)
        for name in ("linked", "merged"):
            setattr(self, name, lru_cache(None)(getattr(self, name)))

    def linked(self, arm, site):
        if site in leaves(arm[-1]):
            p, L, V = self.other.left(arm[:-1])
            return conversion(p, self.momentum(arm[-1]), L, V)
        p, Y, T, m, h = self.linked(arm[:-1], site)
        k, v, E = self.spokes(arm[-1])
        s = p - k
        q = pg(v) * Y
        step = sg(-s, p, v)
        extra = (column(-s, k, v) * Y + column(-s, k, v, "ZP") * T)[0]
        return (
            s,
            clean(physical(s) * q),
            clean(sterile(s) * q),
            sp.expand(m * step + (E * Y1 * Y)[0]),
            sp.expand(h * step + extra),
        )

    def merged(self, t, i, l):
        x, y = t
        if i in leaves(y):
            x, y = y, x
        if l in leaves(x):
            return (
                self.merged(x, i, l)
                * fermion(self.branch(y, None))
                * prop(self.momentum(t))
            )
        X, _ = self.source(x, i)
        return X * Y2 * prop(self.momentum(t)) * self.middle(y, l)

    def parts(self, f, i, l):
        (j,) = [j for j, t in enumerate(f) if i in leaves(t)]
        (k,) = [k for k, t in enumerate(f) if l in leaves(t)]
        assert j <= k
        r, L, V = self.left(f[:j])
        q = self.momentum(f[j])
        if j == k:
            s, R, W = self.other.left(f[:j:-1])
            assert s + r == q
            x = self.merged(f[j], i, l)
            return (
                -(x * fermion(V) * R.T)[0],
                -(x * fermion(W) * L.T)[0],
                sum(defect(L, x, R)),
                0,
                0,
                0,
                0,
            )
        X, Z = self.source(f[j], i)
        g, h = self.ghost(f[:j])
        s, Y, T, m, d = self.linked(f[:j:-1], l)
        assert s + r == q
        t = self.middle(f[k], l)
        a0, a1 = db(q, s, X, Z, Y, T)
        y = (X * Y2 * L.T)[0]
        return tuple(
            t * z
            for z in (
                (X * pg(V) * Y)[0],
                -y * m,
                -y * d,
                a0 * g,
                a0 * h,
                a1 * g,
                a1 * h,
            )
        )

    def verify(self, f, i, l):
        (j,) = [j for j, t in enumerate(f) if i in leaves(t)]
        (k,) = [k for k, t in enumerate(f) if l in leaves(t)]
        rails = [self.b]
        for t in f:
            rails.append(rails[-1] - self.momentum(t))
        v = tuple(map(sp.expand, self.parts(f, i, l)))
        # In a single branch take the matter-first colour order at
        # the common gauge merger, as in merged().  Its sign depends
        # only on the position of the incoming spinor and the scalar
        # subtree below the merger.
        fac = orientation(f[j], i) * (-1) ** (len(f) - 1 - k)
        if j == k:
            x = f[j]
            while True:
                a, d = x
                if i in leaves(d):
                    a, d = d, a
                if l in leaves(d):
                    break
                x = a
            fac *= sign(d, l)
        else:
            fac *= -sign(f[k], l)
        rhs = fac * kernel(rails) * prod(self.reduced(t) for t in f) / sqrt2
        assert not sp.expand(sum(v) - rhs), (i, l, f, fac, v, rhs)
        return v


def pairs(f):
    for j, x in enumerate(f):
        for i in leaves(x):
            for t in f[j:]:
                for l in leaves(t):
                    if l != i:
                        yield i, l


def symbolic():
    for n in range(1, 4):
        qs = [parameters(t) for t in "xyz"[:n]]
        qs.append(b + c - sum(qs, 0 * b))
        w = Two(b, c, qs)
        f = tuple(range(n + 1))
        vs = [w.verify(f, i, l) for i, l in pairs(f)]
        print(
            n,
            "loops, symbolic pairs",
            len(vs),
            "operator, rigid, gauge nonzero",
            *(
                sum(bool(sum(v[block])) for v in vs)
                for block in (slice(2), slice(2, 3), slice(3, None))
            ),
            flush=True,
        )


def distinct():
    rng = Random(675)
    for n in range(1, 6):
        x, y = 2 * b - 3 * c, 4 * b + 5 * c
        qs = [Matrix([rng.randrange(-11, 12) for _ in range(6)]) for _ in range(n)]
        qs.append(x + y - sum(qs, 0 * x))
        w = Two(x, y, qs)
        counts = [0] * 5
        order = tuple(range(n + 1))
        for seq in permutations(order) if n <= 3 else (order,):
            for f in forest(seq):
                if n <= 3 and not all(map(canonical, f)):
                    continue
                counts[0] += 1
                for i, l in pairs(f):
                    v = w.verify(f, i, l)
                    counts[1] += 1
                    counts[2] += int(any(i in leaves(t) and l in leaves(t) for t in f))
                    counts[3] += bool(sum(v[3:]))
                    counts[4] += bool(sum(v))
        print(n, "loops, trees / pairs / merged / gauge / total", *counts, flush=True)


if __name__ == "__main__":
    local()
    symbolic()
    distinct()
