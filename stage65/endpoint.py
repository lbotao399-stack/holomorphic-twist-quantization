"""Evaluate the field and auxiliary-antifield ends of the ordinary matter path."""

import sys
from pathlib import Path
from itertools import permutations
from math import prod
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage64"))
from scalar import Scalar, b, c, canonical, forest, kernel
from action import (
    sp,
    I,
    Matrix,
    zeros,
    sqrt2,
    u,
    tensor,
    cart,
    Y1,
    pg,
    column,
    uncut,
    dotted,
    cut,
    det,
    pair,
    assert_zero,
)
from vertices import xi, parameters
from stage52.vertices import CM, setup


def read_duals():
    # See Stage 52 setup.  Separate the powers of sqrt(2) before using them.
    def convert(k):
        setup(k)
        result = {}
        for term in CM.R_susy_Fb("P"):
            if term.order:
                t = term.tensor
                assert (t.real == t.real.astype(int)).all()
                assert (t.imag == t.imag.astype(int)).all()
                z = Matrix(t.real.astype(int)) + I * Matrix(t.imag.astype(int))
                result[term.name] = z
        return result["RFb_nl_bar"], result["RFb_yuk"]

    v, y = convert(1)
    assert convert(-1) == (-v, y) and convert(2) == (2 * v, y)
    setup(1)
    return sqrt2 * v, tensor(y, u.T)


dual_vector, dual_yukawa = read_duals()


def legs(v):
    return (
        (pg(v) * xi.T, Y1 * xi.T),
        (tensor(dual_vector.T * cart(v), u.T), dual_yukawa),
    )


def local():
    v, k = parameters("v"), parameters("k")
    j = Matrix(sp.symbols("j0:2"))
    ordinary, dual = legs(v)
    for x, y in zip(ordinary, dual):
        assert_zero(y - I * sqrt2 * x)
    (x, y), _ = legs(uncut(k))
    assert_zero(I * sqrt2 * dotted(j) * x + Matrix([[sqrt2 * det(k, j)]]))
    assert_zero(cut(k) * y + Matrix([[sqrt2 * pair(k, k)]]))
    assert_zero(column(v, k, uncut(k)) * xi.T)
    print("Both dual vertices = i sqrt(2) times the physical column for arbitrary V")
    print("Old mark, last mark, last rigid variation on psi+ verified separately")


class Matter(Scalar):
    def ends(self, f):
        # Stage 64's right arm starts at self.c. Here this is the scalar end.
        r, w, old, ds = self.right(f[:-1])
        k, v, new = self.spokes(f[-1])
        assert r - k == -self.b
        result = []
        for x, y in legs(v):
            result.append(
                tuple(
                    sp.expand(z) for z in ((old * x)[0], (ds * x)[0], w * (new * y)[0])
                )
            )
        assert all(not sp.expand(y - I * sqrt2 * x) for x, y in zip(*result))
        return result[0]

    def verify(self, f):
        rails = [self.c]
        for t in f:
            rails.append(rails[-1] - self.momentum(t))
        rhs = sqrt2 * kernel(rails) * prod(self.reduced(t) for t in f)
        pieces = self.ends(f)
        assert not sp.expand(sum(pieces) - rhs), (f, pieces, rhs)
        return pieces


def symbolic():
    for n in range(1, 4):
        qs = [parameters(letter) for letter in "xyz"[:n]]
        qs.append(b + c - sum(qs, zeros(6, 1)))
        w = Matter(c, b, qs)
        values = w.verify(tuple(range(n + 1)))
        assert all(values)
        print(
            "symbolic", n, "loops, earlier operator, sterile and last cuts all nonzero"
        )


def rational():
    rng = Random(6502)
    for n in range(1, 6):
        x, y = 2 * b - 3 * c, 4 * b + 5 * c
        qs = [Matrix([rng.randrange(-7, 8) for _ in range(6)]) for _ in range(n)]
        qs.append(x + y - sum(qs, zeros(6, 1)))
        w = Matter(y, x, qs)
        counts = [0] * 5
        order = tuple(range(n + 1))
        for seq in permutations(order) if n <= 4 else (order,):
            for f in forest(seq):
                if n <= 4 and not all(map(canonical, f)):
                    continue
                vals = w.verify(f)
                counts[0] += 1
                for i, z in enumerate((*vals, sum(vals)), 1):
                    counts[i] += bool(z)
        print(
            "rational",
            n,
            "loops, trees / old / sterile / last / total",
            *counts,
            flush=True,
        )


if __name__ == "__main__":
    local()
    symbolic()
    rational()
