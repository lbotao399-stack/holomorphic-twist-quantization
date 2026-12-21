"""The first derivative at g^4 and g^5, with a separate V f series."""

from collections import defaultdict
from itertools import permutations
from pathlib import Path
import json
import sys

from moments import integrate, data, H, ROOT

sys.path.insert(0, str(ROOT / "stage72"))
from completion import connected, symbols
from two_site import trees, combine


def projected(dataset, jets, n):
    """Sum the two-site part with *one* fixed external ordering of the vectors."""
    acc = defaultdict(int)
    graphs = integrate(dataset, jets)
    for part in ("E", "D0"):
        for label, row in graphs[part].items():
            for colour, vals in row.items():
                key = H.L.ck_load(colour)
                assert vals["pole"] == "0"
                if connected(key):
                    acc[key] += symbols(vals["fin"])
    return combine((1, trees.reduce_colours(acc)))


def symmetric(table, n):
    d = defaultdict(int)
    colours = "DEGH"[: n - 1]
    for perm in permutations(range(1, n)):
        swap = str.maketrans(colours, "".join(colours[j - 1] for j in perm))
        mapping = {
            x: y
            for j, dest in enumerate(perm, 1)
            for k in ("V", "p")
            for x, y in zip(H.L.LEGS[j][k], H.L.LEGS[dest][k], strict=True)
        }
        for name, val in table.items():
            # The free Lie word is uniquely fixed by its coefficients ending at B.
            if name.endswith("B"):
                d[name.translate(swap)] += val.xreplace(mapping)
    return combine((1, d))


def test(pair, b, order, dest=None):
    bound = 4 if pair == "ff" else 2
    constant = order == bound + 1
    if pair == "Vf":
        constant = order == 3
    t = data(pair, b, order, unique=True, constant=constant)
    assert not data(pair, b, order, True, unique=True, constant=constant)
    jets = {"0": ((), ())} if not constant or pair != "ff" else {}
    if pair == "ff":
        jets.update(A=((b,), ()), B=((), (b,)))
    out = {}
    for name, placement in jets.items():
        rows = projected(t, placement, order)
        y = symmetric(rows, order)
        free = set().union(*(v.free_symbols for v in y.values()))
        if constant:
            assert not free & {x for slot in H.L.LEGS for x in slot["p"]}
        print(
            pair,
            b,
            order,
            name,
            len(rows),
            len(y),
            "colour rows",
            sum(len(v.as_ordered_terms()) for v in y.values()),
            "monomials",
            flush=True,
        )
        out[name] = y
        if dest:
            p = Path(dest) / f"{pair}{b}_{order}{name}.json"
            p.write_text(
                json.dumps({k: str(v) for k, v in y.items()}, sort_keys=True) + "\n"
            )
    return out


if __name__ == "__main__":
    dest = sys.argv[1] if len(sys.argv) > 1 else None
    for pair, order in (("Vf", 3), ("ff", 3), ("ff", 4), ("ff", 5)):
        test(pair, 0, order, dest)
