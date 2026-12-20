"""Controls for the varied operator, the unvaried source and every finite ring."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from pathlib import Path
import json
import sympy as sp
from interactions import blocks, graphs, sequences
from cycle import coeffs, run
from ward import amplitude


def source():
    d = blocks()
    fields = ("SbP", "L", "c")
    ext = [(f, j, "CDE"[j]) for j, f in enumerate(fields)]
    found = defaultdict(int)
    counts = Counter()
    for k in [
        name
        for name, v in d.items()
        if v.order == 1 and name not in ("DeltaB", "DeltaS3")
    ] + [None]:
        for seq in permutations([d[k], d["DeltaB"]] if k else [d["DB4"]]):
            data = run(d["J"], list(seq), ext, 3, counts, linear=True)
            assert not coeffs(data, 0)
            if k != "Y2_P":
                assert not coeffs(data)
            for (tag, net, axes, mom), v in coeffs(data).items():
                found[net, axes, mom] += v
    expected = defaultdict(int)
    for (tag, net, axes, mom), v in coeffs(amplitude("source", "D")).items():
        expected[net, axes, mom] += v
    assert found == expected
    print(
        "J gauge insertion",
        dict(sorted(counts.items())),
        "only the two orders of DB and Y2",
    )
    for fields in (("SbP", "c"), ("SbP", "V", "c")):
        counts = Counter()
        ext = [(f, j, "CDE"[j]) for j, f in enumerate(fields)]
        order = len(fields)
        for seq in sequences(order, "O"):
            if not any(q.name in ("DeltaB", "DB4") for q in seq) or d["mix"] in seq:
                continue
            run(d["O"], seq, ext, order, counts, linear=True)
        assert counts["wick"] == 0
        print("O gauge insertion", fields, "no admissible cycle")


@cache
def value(ck):
    """Adjoint using the alternating three-tensor. Fixed C,D,E correspond to 3,2,1."""
    fixed = dict(C=2, D=1, E=0)
    factors, ds = ck
    fs = [(v[3], v[2], v[4]) if v[0] == "r" else v for v in factors]
    assert all(len(v) == 3 for v in fs)
    dummy = sorted({u for f in fs + list(ds) for u in f} - set(fixed))
    total = 0
    for vals in product(range(3), repeat=len(dummy)):
        d = dict(fixed, **dict(zip(dummy, vals)))
        if d.get("A") != d.get("B") or any(d[a] != d[b] for a, b in ds):
            continue
        total += sp.prod(sp.LeviCivita(*(d[u] for u in f)) for f in fs)
    return total


def weights():
    a = defaultdict(int)
    groups = defaultdict(int)
    for (tag, c, axes, mom), v in coeffs(
        graphs(3, ("SbP", "L", "V"), "OE", Counter())
    ).items():
        if axes != (0, 3, 0):
            continue
        assert tag[2] == 0
        k = (
            ("D" if tag[0] == "O" else "E")
            + ":"
            + ">".join(tag[1]).replace("DeltaS3", "DS[g]")
        )
        ratio = -v * value(c) / 4
        a[k] += ratio
        groups[tag[0], len(tag[1]), tag[3]] += ratio
    assert len(a) == 23 and sum(a.values()) == sp.Rational(5, 4)
    for k, v in sorted(a.items()):
        print(k, v)
    assert groups["E", 2, 0] == sp.Rational(5, 8)
    print(
        "source",
        sum(x for k, x in a.items() if k.startswith("E:")),
        "action",
        sum(x for k, x in a.items() if k.startswith("D:")),
        "total",
        sum(a.values()),
    )
    # Only this last regression reads the rounded archives. All values above are exact.
    for choice in "AH":
        p = (
            Path(__file__).resolve().parents[1]
            / "stage36"
            / "ch3_1_4"
            / "out"
            / ("g3kappa_" + choice + ".json")
        )
        old = json.loads(p.read_text(), parse_float=Fraction)["per diagram"]
        assert old.keys() == a.keys()
        for k, v in a.items():
            assert round(Fraction(v), 10) == old[k][0] and old[k][1] == 0
        print("archive", choice, "all 23 printed values")


if __name__ == "__main__":
    source()
    weights()
