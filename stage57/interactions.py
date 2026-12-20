"""Marked composite, its classical variation and all degree-three interactions."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product, permutations
from pathlib import Path
import sys
import cycle
from cycle import V, MD, B, MM
from chiral import MA, action

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage35/ch03_explicit"))
import mext


def quartic(cubic, quartic_terms, transform):
    out = []
    for terms, order in ((cubic, 1), (quartic_terms, 0)):
        for t in terms:
            for i, s in enumerate(t.slots):
                for r in transform(s):
                    if r.order == order:
                        out.extend(MM.substitute(t, i, r, "left"))
    return [
        B.Term(
            t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0
        )
        for t in out
        if t.tensor.any()
    ]


def build(t):
    raw = action(t)
    vs = raw["verts"]
    vs.append(B.Vertex("4g", [MM.retag(t) for t in mext.four_gluon().terms], 2))
    cubic = [t for v in vs if v.order == 1 and v.name != "gh" for t in v.terms]
    quad = [t for v in vs if v.order == 2 for t in v.terms]
    ds = quartic(cubic, quad, MA.make_R_susy())
    pg = [t for t in cubic if t.name == "Pg_P_hat"]
    assert len(pg) == 1
    db = quartic(pg, [], MA.R_brst)
    assert all(any(s.hat for s in t.slots) for t in db)
    # The barred P-P-V variation cancels by the representation property.
    fam = V.CR.family("phib:P", "f")
    op = [
        B.Vertex(k, [u for u in fam[k].terms if "D[" not in u.name], 0)
        for k in ("O", "E")
    ]
    # K_S times the left derivative of the matter action in the gaugino EOM.
    (y1,) = [u for v in vs if v.name == "Y1_P" for u in v.terms]
    assert [s.f for s in y1.slots] == ["Sb", "L", "L"] and MD.KS == 1
    assert list(y1.colour) == [("r", "P", "y", "x", "z")]
    current = B.Term(
        [MM.SSlot("Sb", "u", sp="P"), y1.slots[0], y1.slots[2]],
        MD.KS * y1.tensor[V.CV.L_MINUS, :],
        bilinears=[("c", 2, [])],
        colour=[("d", "A", "u"), ("r", "P", "B", "x", "z")],
        name="s0O",
        order=1,
    )
    return [
        *vs,
        raw["DS3"],
        raw["DB"],
        B.Vertex("DS4", ds, 2),
        B.Vertex("DB4", db, 2),
        raw["MIX"],
        *op,
        B.Vertex("J", [current], 0),
    ]


@cache
def blocks():
    data = [build(t) for t in (1, -1, 2)]
    V.setup(1)
    for v in zip(*data, strict=True):
        for a, b, c in zip(*(q.terms for q in v), strict=True):
            a.power = V.classify(a, b, c)
            a.shift, a.entries = V.dyadic(a)
    return {v.name: v for v in data[0]}


def sequences(order, source):
    d = blocks()
    ordinary = [
        d[k]
        for k in (
            "gg",
            "3g",
            "gh",
            "Pg_P",
            "sg_P",
            "sea_P",
            "Dt_P",
            "Y1_P",
            "Y2_P",
            "W_P",
            "4g",
        )
    ]
    variations = [d[k] for k in ("DeltaS3", "DeltaB", "DS4", "DB4")]
    for count in range(order + 1):
        for base in product(ordinary, repeat=count):
            cost = sum(v.order for v in base)
            for ins in variations if source == "O" else [None]:
                total = cost + (ins.order if ins else 0)
                if order - total not in {t.order for t in d[source].terms}:
                    continue
                for j in range(count + 1 if ins else 1):
                    seq = list(base[:j]) + ([ins] if ins else []) + list(base[j:])
                    if seq:
                        yield seq
                    if ins and ins.name in ("DeltaB", "DB4"):
                        for i in range(len(seq) + 1):
                            yield seq[:i] + [d["mix"]] + seq[i:]


def tag(terms, legs, assign):
    h = sum("Pg_P_hat" in s.name for s in terms)
    spectator = next((s for (i, s), j in assign.items() if i == 0 and j == 0), -1)
    return h, spectator


def graphs(order, fields, kind, stats, linear=False):
    d = blocks()
    ext = [(f, j, "CDEF"[j]) for j, f in enumerate(fields)]
    out = defaultdict(Q)
    for root in kind:
        for seq in sequences(order, root):
            stats["sequences"] += 1
            r = cycle.run(d[root], seq, ext, order, stats, linear=linear, tagger=tag)
            if r:
                stats["nonempty"] += 1
            for (t, *k), v in r.items():
                label = (root, tuple(s.name for s in seq), *t)
                out[(label, *k)] += v
    return {k: v for k, v in out.items() if v}


def loops(root, names, fields, order, linear=False, branch_rule=cycle.branches):
    d = blocks()
    ext = [(f, j, "CDEF"[j]) for j, f in enumerate(fields)]
    out = defaultdict(Q)
    for seq in permutations([d[name] for name in names]):
        r = cycle.run(
            d[root],
            seq,
            ext,
            order,
            Counter(),
            linear=linear,
            branch_rule=branch_rule,
            tagger=tag,
        )
        for k, v in r.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}
