"""Scalar beside any number of curvatures. No division by a momentum minor."""

from functools import lru_cache
from itertools import permutations
from math import prod
from random import Random

from action import (
    I,
    L,
    Matrix,
    zeros,
    prop,
    sp,
    sg,
    pg,
    physical,
    sterile,
    column,
    vector,
    cubic,
    Y1,
    Y2,
)
from vertices import conversion, fermion, parameters
from trees import Wick, kernel, leaves, forest, canonical, b, c, three_fast


def clean(row):
    return row.applyfunc(sp.expand)


def sign(tree, pos):
    # Relative to the cubic gauge ordering used by Wick.reduced.
    if isinstance(tree, int):
        return 1
    x, y = tree
    return -sign(x, pos) if pos in leaves(x) else sign(y, pos)


class Scalar(Wick):
    def __init__(self, *args):
        super().__init__(*args)
        for key in ("spokes", "left", "right", "middle", "central"):
            setattr(self, key, lru_cache(None)(getattr(self, key)))
        self.cancellations = 0

    def spokes(self, t):
        return (
            self.momentum(t),
            self.branch(t, None),
            sum((self.branch(t, i) for i in leaves(t)), zeros(1, 16)),
        )

    def left(self, arm):
        if not arm:
            return self.b, I * L(self.b) / 2, zeros(6, 1)
        r, spin, V = self.left(arm[:-1])
        k, v, E = self.spokes(arm[-1])
        return (
            r - k,
            clean(spin * fermion(v) * prop(k - r)),
            clean(three_fast(r, k, V, v) + conversion(spin, E)),
        )

    def right(self, arm):
        if not arm:
            return self.c, 1, zeros(1, 16), zeros(1, 16)
        r, w, op, ds = self.right(arm[:-1])
        k, v, E = self.spokes(arm[-1])
        t = r - k
        # Barred field of momentum r. A propagator with momentum -t
        # connects the new insertion to the next vertex of the arm.
        P = physical(-t)
        Z = sterile(-t)
        op = op * pg(v) * P + w * E * Y1 * P
        ds = ds * pg(v) * P + w * (column(r, k, v) * P + column(r, k, v, "ZP") * Z)
        return t, sp.expand(w * sg(r, -t, v)), clean(op), clean(ds)

    def middle(self, tree, pos):
        if isinstance(tree, int):
            assert tree == pos
            return 1
        x, y = tree
        if pos in leaves(y):
            x, y = y, x
        p = self.momentum(x)
        k, v, E = self.spokes(y)
        # The two rows vanish in sum before the matter propagator.
        op = E * Y2
        ds = vector(p, k, v)
        assert not any(clean(op + ds))
        self.cancellations += bool(any(clean(op)))
        return sp.expand(self.middle(x, pos) * sg(p + k, -p, v))

    def central(self, r, s):
        return cubic(Matrix(r), Matrix(s))

    def evaluate(self, f, pos):
        (j,) = [i for i, t in enumerate(f) if pos in leaves(t)]
        r, spin, V = self.left(f[:j])
        s, w, Y, D = self.right(f[:j:-1])
        q = self.momentum(f[j])
        assert r + s == q
        a = self.middle(f[j], pos)
        rows = [
            w * sg(s, -q, V),
            (Y * Y2 * spin.T)[0],
            (D * Y2 * spin.T)[0],
            w * (self.central(tuple(r), tuple(s)) * spin.T)[0],
        ]
        return tuple(sp.expand(a * x) for x in rows)

    def check_scalar(self, f, pos):
        (j,) = [i for i, t in enumerate(f) if pos in leaves(t)]
        rails = [self.b]
        for t in f:
            rails.append(rails[-1] - self.momentum(t))
        rhs = kernel(rails) * prod(self.reduced(t) for t in f)
        rhs *= sign(f[j], pos) * (-1) ** (len(f) - 1 - j)
        values = self.evaluate(f, pos)
        diff = sp.expand(sum(values) - rhs)
        assert diff == 0, (f, pos, diff)
        return values


def symbolic():
    for n in range(1, 4):
        qs = [parameters(name) for name in "pqr"[:n]]
        qs.append(b + c - sum(qs, zeros(6, 1)))
        W = Scalar(b, c, qs)
        counts = [0] * 4
        for pos in range(n + 1):
            values = W.check_scalar(tuple(range(n + 1)), pos)
            for j, v in enumerate(values):
                counts[j] += int(v != 0)
        print(
            "symbolic",
            n,
            "loops",
            n + 1,
            "placements, nonzero left / right / sterile / central",
            *counts,
            flush=True,
        )


def distinct():
    rng = Random(641)
    for n in range(1, 6):
        x, y = 2 * b - 3 * c, 4 * b + 5 * c
        qs = [Matrix([rng.randrange(-7, 8) for _ in range(6)]) for _ in range(n)]
        qs.append(x + y - sum(qs, zeros(6, 1)))
        W = Scalar(x, y, qs)
        counts = [0] * 5
        orders = permutations(range(n + 1)) if n <= 3 else (tuple(range(n + 1)),)
        for order in orders:
            for f in forest(order):
                if n <= 3 and not all(map(canonical, f)):
                    continue
                counts[0] += 1
                for pos in range(n + 1):
                    parts = W.check_scalar(f, pos)
                    counts[1] += 1
                    counts[2] += int(parts[2] != 0)
                    counts[3] += int(parts[3] != 0)
                    counts[4] += int(sum(parts) != 0)
        print(
            "rational",
            n,
            "loops, trees / placements / sterile / central / total nonzero",
            *counts,
            "cancelled input merges",
            W.cancellations,
            flush=True,
        )


if __name__ == "__main__":
    symbolic()
    distinct()
