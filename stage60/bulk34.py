"""Regenerate the symmetrized primitive of the one-loop gauge logarithm."""

import json
from pathlib import Path
import sys

import sympy as sp

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "stage34/gauge_family"))
from bulk_post import E, Exact, HX, OUT, dump, parse, reflect, show  # noqa: E402


def run():
    data = json.loads((OUT / "bulksig_matter.json").read_text())
    md = E.GenModes(
        {
            "p1": (0, 1, 0),
            "k1": (1, 0, 0),
            "k1x": (1, 0, 0),
            "k2": (1, -1, 0),
            "k2x": (1, -1, 0),
        }
    )
    space = md.S
    solver = HX.HoloSolver(md, ["p1", "-p1"])
    target = parse(md, data["delta_A_S_log(L/eps)[all]"], part="any")
    raw, cls, ok = solver.primitive(target)
    xi = space.clean(
        space.scale(Exact.const(sp.Rational(1, 2)), space.add(raw, reflect(md, raw)))
    )
    difference = space.clean(space.sub(solver.M(xi), target))
    assert ok and not cls and not difference
    assert not space.clean(space.sub(reflect(md, xi), xi))
    rows = show(md, xi)
    fields = sorted({label.split("(")[0] for row in rows for label in row["fields"]})
    dump(
        OUT / "bulk_AS_primitive.json",
        {
            "delta A_S = M(Xi), Xi (symmetrized)": rows,
            "fields": fields,
            "class": show(md, cls),
            "exact": not difference,
        },
    )
    print(
        "symmetrized primitive",
        len(rows),
        "terms",
        len(fields),
        "field types, zero residual",
    )


if __name__ == "__main__":
    run()
