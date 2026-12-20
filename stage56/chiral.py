"""Single chiral Majorana, reference pairing kept explicit, two gauge continuations."""

from collections import Counter
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage55"))
from majorana import V, CM, B, MM, branches, loop, ALL_CHANNELS
from free import sum_terms

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage36" / "ch3_1_4"))
import majmodel as MA

ROOT = Path(__file__).resolve().parents[1]


def action(t):
    old = V.setup(t)
    verts = old["verts"]
    assert verts[3].name == "Pg_P"
    pg = MA.gauge_P("P", hat_gluon=True)
    verts[3] = B.Vertex("Pg_P", pg, 1)
    quad = MM.kinetic_spinor("G") + MM.DD()
    matter = MA.kinetic_P("P") + CM.kinetic_phi("P") + CM.FbF("P")
    cubic = [
        item
        for k, row in enumerate(verts)
        if k != 2 and row.order == 1
        for item in row.terms
    ]
    ds = CM.delta(
        quad + matter, cubic, MA.make_R_susy(), quad_lin=matter, threshold=None
    )
    db = CM.delta(MA.kinetic_P("P"), pg, CM.R_brst, keep=(3,), threshold=None)

    def block(terms, name, arity):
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
                for u in terms
                if len(u.slots) == arity
            ],
            arity - 2,
        )

    return dict(
        verts=verts,
        MIX=old["MIX"],
        DS2=block(ds, "DeltaS2", 2),
        DS3=block(ds, "DeltaS3", 3),
        DB=block(db, "DeltaB", 3),
    )


@cache
def vertices():
    data = [action(t) for t in (1, -1, 2)]
    V.setup(1)
    for group in zip(*(V.blocks(v) for v in data), strict=True):
        for a, b, c in zip(*(v.terms for v in group), strict=True):
            a.power = V.classify(a, b, c)
            a.shift, a.entries = V.dyadic(a)
    return data[0]


def tag(label, terms):
    gluon = sum(int("Pg_P_hat" in t.name) for t in terms)
    variations = [
        v
        for t in terms
        for v in ("RP_hat", "RP_nl_hat", "RFb_hat")
        if ":" + v + "]" in t.name
    ]
    assert gluon <= 2 and len(variations) <= 1
    return (label, gluon, variations[0] if variations else "")


def calculate(x, y):
    counts = Counter()
    d = loop.sweep(
        x, y, ALL_CHANNELS, counts, action=vertices, branch_rule=branches, classify=tag
    )
    return d, counts


if __name__ == "__main__":
    for key in ("DS2", "DS3", "DB"):
        terms = vertices()[key].terms
        print(key, len(terms), sorted(Counter(tag(key, [t]) for t in terms).items()))
    count, n, bad = sum_terms(vertices()["DS2"].terms)
    assert (count, n, bad) == (70, 20, {})
    print("free entries", count, "coefficients", n, "all zero")
