"""Orthogonal multiplet with its actual d-dimensional Majorana kinetic term."""

from collections import Counter
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage52"))
from compare import ALL_CHANNELS
import vertices as V
from vertices import MM, CM, B, GC as GC
import loop


def variation(slot):
    out = MM.R_of(slot)
    if MM.species(slot) != "P":
        return out
    for action in out:
        for item in action.slots:
            if item.f in ("S", "Sb", "F", "Fb"):
                item.sp = "P"

        def matrix(f):
            if f[0] == "d":
                return f
            row, gauge, col = f
            assert row == "OUT"
            return ("r", "P", gauge, row, col)

        action.col = [matrix(f) for f in action.col]
    return out


def action(t, include_free=False):
    old = V.setup(t)
    # Scalar and Yukawa vertices, auxiliary action and ghosts unchanged.
    pg = MM.fermion_gluon("P")
    for item in pg:
        assert list(item.colour) == [("x", "y", "z")]
        item.colour = [("r", "P", "y", "x", "z")]
    verts = old["verts"]
    assert verts[3].name == "Pg_P"
    verts[3] = B.Vertex("Pg_P", pg, 1)
    quad = MM.kinetic_spinor("G") + MM.DD()
    matter = MM.kinetic_spinor("P") + CM.kinetic_phi("P") + CM.FbF("P")
    cubic = [
        item
        for k, row in enumerate(verts)
        if k != 2 and row.order == 1
        for item in row.terms
    ]
    delta = CM.delta(
        quad + matter,
        cubic,
        variation,
        quad_lin=matter if include_free else (),
        threshold=None,
    )

    def group(name, arity):
        return B.Vertex(
            name,
            [
                B.Term(
                    u.slots,
                    u.tensor,
                    u.mom_slots,
                    u.hat_mom,
                    u.bilinears,
                    u.colour,
                    u.name,
                    0,
                )
                for u in delta
                if len(u.slots) == arity
            ],
            arity - 2,
        )

    return dict(
        verts=verts,
        MIX=old["MIX"],
        DS2=group("DeltaS2", 2),
        DS3=group("DeltaS3", 3),
        DB=B.Vertex("DeltaB", [], 1),
    )


@cache
def vertices(include_free=False):
    data = [action(t, include_free) for t in (1, -1, 2)]
    V.setup(1)
    for vertices in zip(*(V.blocks(v) for v in data), strict=True):
        for a, b, c in zip(*(v.terms for v in vertices), strict=True):
            a.power = V.classify(a, b, c)
            a.shift, a.entries = V.dyadic(a)
    return data[0]


def branches(a, b):
    assert a.f != "L" or MM.species(a) == MM.species(b)
    return (0, 1) if a.f == "L" else (0,)


def calculate(x, y, include_free=False):
    stats = Counter()
    acc = loop.sweep(
        x,
        y,
        ALL_CHANNELS,
        stats,
        action=lambda: vertices(include_free),
        branch_rule=branches,
    )
    return acc, stats
