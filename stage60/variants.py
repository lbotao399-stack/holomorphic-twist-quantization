"""Separate the sigma-independent insertion numerators from the E-line terms."""

import sys
from itertools import product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage34/gauge_family"))
import op_sigma as op  # noqa: E402


def evaluate(y, theory):
    md = op.OpModes(op.MODES)
    S = md.S
    sectors = op.E.SECTORS_ALL if theory == "matter" else ("pure_gauge", "gauge_matter")
    specs, edges, omodes, ext = op.layout("T", {2})
    integrator = op.E.Integrator(op.SE.shifts_of(md, edges))
    by = {(tag, flag): {} for tag in (2, 3) for flag in (0, 1)}
    vertices = {}
    for a, b, c, d in product(range(2), repeat=4):
        for name, colour in {
            "k1": (a, b),
            "k1x": (a, b),
            "k3": (a, b),
            "k3x": (a, b),
            "k2": (c, d),
            "k2x": (c, d),
            "p1": (0, 1),
            "p2": (1, 0),
            "p0": (0, 0),
        }.items():
            md.set_colour(name, colour)
        word = md.operator("g", "", y, "", *omodes)
        if S.parity(word):
            word = S.mul({(md.eta,): op.Exact.const(1)}, word)
        verts = [word]
        for typ, modes in specs:
            key = (typ, tuple(modes), tuple(md.colour[m] for m in modes))
            if key not in vertices:
                vertices[key] = (
                    op.E.vertex(md, modes, sectors)
                    if typ == "I"
                    else op.dsusy_vertex(md, *modes)
                )
            verts.append(vertices[key])
        if not all(verts):
            continue
        for tag in (2, 3):
            for choice in product(("G0p", "E"), repeat=3):
                types = list(choice)
                types.insert(tag - 1, "G0p")
                f = op.E.keep_external(
                    md, op.chain(md, verts, edges, types, tag - 1, cache=None), ext
                )
                where = tag, int("E" in choice)
                by[where] = S.add(
                    by[where],
                    S.scale(op.Exact.const(-((op.SIG - 1) ** choice.count("E"))), f),
                )
        op.SE._DG_CACHE.clear()
        op.SE._ES_CACHE.clear()
    result = {}
    for (tag, flag), v in by.items():
        p = S.clean(v)
        out = {}
        for label, fn in [("fin", integrator.cut_fin), ("div", integrator.cut_div)]:
            val = op.E.integrate_poly(S, p, lambda q: fn(q, tag))
            out[label] = op.show_sym(md, op.clean_sym(val))
        result[str(tag) + " E=" + str(flag)] = {"raw": len(p), "outputs": out}
        print(
            y,
            theory,
            tag,
            flag,
            len(p),
            {k: len(v) for k, v in out.items()},
            flush=True,
        )
    return result


if __name__ == "__main__":
    result = {k: evaluate(k, t) for k, t in [("be", "gauge"), ("g", "matter")]}
    (Path(__file__).parent / "variants.json").write_text(
        json.dumps(result, indent=1) + "\n"
    )
