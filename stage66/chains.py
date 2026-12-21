"""Test each position of the fermion and all attachments as actual matrix products."""

from functools import lru_cache
from math import prod
from itertools import permutations
from random import Random

from spinor import (
    I,
    sqrt2,
    sp,
    Matrix,
    zeros,
    xi,
    db,
    auxiliary,
    legs,
    Y2,
    parameters,
    sterile,
    physical,
    pg,
    column,
    vector,
)
from scalar import Scalar, b, c, kernel, canonical, leaves, forest, clean
from action import sg
from vertices import mix, insert, fermion


def orientation(tree, position):
    if isinstance(tree, int):
        return 1
    x, y = tree
    return (
        orientation(x, position) if position in leaves(x) else -orientation(y, position)
    )


class Spinor(Scalar):
    def __init__(self, *args):
        super().__init__(*args)
        for name in ("ghost", "source", "ending", "gauge_dual"):
            setattr(self, name, lru_cache(None)(getattr(self, name)))

    def ghost(self, arm):
        if not arm:
            return (1, 0)
        p, L, _ = self.left(arm[:-1])
        k, v, _ = self.spokes(arm[-1])
        direct, change = self.ghost(arm[:-1])
        T = insert(v, p, k)
        return (
            sp.expand(direct * T),
            sp.expand(change * T - (L * fermion(v) * mix.T)[0]),
        )

    def source(self, tree, position):
        p = self.momentum(tree)
        if isinstance(tree, int):
            return xi * physical(p), xi * sterile(p)
        x, y = tree
        if position in leaves(y):
            x, y = y, x
        r = self.momentum(x)
        X, _ = self.source(x, position)
        k, v, E = self.spokes(y)
        assert not sp.expand((X * Y2 * E.T)[0])
        assert not sp.expand((vector(r, k, v) * X.T)[0])
        return clean(X * pg(v) * physical(p)), clean(X * pg(v) * sterile(p))

    def ending(self, arm, dual=False):
        if not arm:
            assert not dual
            return self.c, xi.T, zeros(16, 1), 0, 0
        p, Y, T, old, ds = self.ending(arm[:-1], dual and len(arm) > 1)
        k, v, E = self.spokes(arm[-1])
        s = p - k
        if len(arm) == 1:
            chain, yukawa = legs(v)[int(dual)]
        else:
            chain, yukawa = pg(v) * Y, legs(v)[0][1] * Y[0]
        step = sg(-s, p, v)
        act = (column(-s, k, v) * Y)[0] + (column(-s, k, v, "ZP") * T)[0]
        assert not dual or len(arm) != 1 or act == 0
        return (
            s,
            clean(physical(s) * chain),
            clean(sterile(s) * chain),
            sp.expand(old * step + (E * yukawa)[0]),
            sp.expand(ds * step + act),
        )

    def gauge_dual(self, p, Z):
        return auxiliary(Matrix(p), Matrix([Z]))

    def evaluate(self, f, position, dual=False):
        (j,) = [j for j, t in enumerate(f) if position in leaves(t)]
        r, L, V = self.left(f[:j])
        ghost, mixed = self.ghost(f[:j])
        q = self.momentum(f[j])
        X, Z = self.source(f[j], position)
        if dual and j == len(f) - 1:
            a = (X * legs(V)[1][0])[0]
            z = self.gauge_dual(tuple(q), tuple(Z))
            return tuple(map(sp.expand, (a, 0, 0, z * ghost, z * mixed, 0, 0)))
        s, Y, T, old, ds = self.ending(f[:j:-1], dual)
        assert q == r + s
        h1, h2 = db(q, s, X, Z, Y, T)
        y = (X * Y2 * L.T)[0]
        return tuple(
            map(
                sp.expand,
                (
                    (X * pg(V) * Y)[0],
                    -y * old,
                    -y * ds,
                    h1 * ghost,
                    h1 * mixed,
                    h2 * ghost,
                    h2 * mixed,
                ),
            )
        )

    def verify(self, f, position):
        (j,) = [j for j, t in enumerate(f) if position in leaves(t)]
        rails = [self.b]
        for t in f:
            rails.append(rails[-1] - self.momentum(t))
        expected = (
            -orientation(f[j], position)
            * kernel(rails)
            * prod(self.reduced(t) for t in f)
        )
        parts = self.evaluate(f, position)
        assert not sp.expand(sum(parts) - expected), (position, f, parts, expected)
        dual = self.evaluate(f, position, True)
        assert all(not sp.expand(x - I * sqrt2 * y) for x, y in zip(dual, parts))
        return parts


def symbolic():
    for n in range(1, 4):
        qs = [parameters(x) for x in "xyz"[:n]]
        qs.append(b + c - sum(qs, zeros(6, 1)))
        w = Spinor(b, c, qs)
        vals = [w.verify(tuple(range(n + 1)), pos) for pos in range(n + 1)]
        print(
            "symbolic",
            n,
            "loops, seven nonzero insertion counts",
            *(sum(x != 0 for x in group) for group in zip(*vals)),
            flush=True,
        )


def trees():
    rng = Random(660)
    for n in range(1, 6):
        x, y = 2 * b - 3 * c, 4 * b + 5 * c
        qs = [Matrix([rng.randrange(-9, 10) for _ in range(6)]) for _ in range(n)]
        qs.append(x + y - sum(qs, zeros(6, 1)))
        w = Spinor(x, y, qs)
        counts = [0] * 5
        order = tuple(range(n + 1))
        for seq in permutations(order) if n <= 3 else (order,):
            for f in forest(seq):
                if n <= 3 and not all(map(canonical, f)):
                    continue
                counts[0] += 1
                for pos in order:
                    v = w.verify(f, pos)
                    counts[1] += 1
                    counts[2] += bool(sum(v[3:]))
                    counts[3] += bool(v[2])
                    counts[4] += bool(sum(v))
        print(
            "rational",
            n,
            "loops, trees / placements / DB / DS / total",
            *counts,
            flush=True,
        )


if __name__ == "__main__":
    symbolic()
    trees()
