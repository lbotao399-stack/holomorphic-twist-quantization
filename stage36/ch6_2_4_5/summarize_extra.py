#!/usr/bin/env python3
"""Stage 36: summaries of the per-graph pole runs (out/pg_*.json) and the Konishi runs with W, Wbar."""
import json, glob
from pathlib import Path
import sympy as sp
HERE = Path(__file__).resolve().parent
LOC = {"I": sp.I, "sqrt": sp.sqrt, "g": sp.Symbol("g"), "y": sp.Symbol("y"), "ybar": sp.Symbol("ybar")}
lines = []
for f in sorted(glob.glob(str(HERE / "out" / "pg_*_gauge_B.json"))):
    r = json.load(open(f))
    X, dX, Y, dY = r["pair"]
    for gauge in ("G0", "GS"):
        gs = [g for g in r["graphs"] if g["gauge"] == gauge]
        withpole = {k: [g for g in gs if g.get(f"eps^-{k}")] for k in (1, 2, 3)}
        # sum of each pole order over all graphs of each cut line
        sums = {}
        for g in gs:
            for k in (1, 2, 3):
                for e in g.get(f"eps^-{k}", []):
                    key = (g["cut"], k, tuple(e["fields"]))
                    sums[key] = sp.expand(sums.get(key, 0) + sp.sympify(e["coefficient"], locals=LOC))
        nz = {k: v for k, v in sums.items() if v != 0}
        # physical graphs: merge Lorentz / spinor components of each leg end (V0..V3 -> V, dot+/- -> one letter)
        import re as _re
        def merge(n):
            n = _re.sub(r"^V[0-3]", "V", n)
            return n.replace("_dot+", "").replace("_dot-", "")
        phys = {}
        for g in gs:
            key0 = (g["cut"],) + tuple(merge(x) for ln in ("line1", "line2", "line3") for x in g["legs"][ln])
            for k in (1, 2, 3):
                for e in g.get(f"eps^-{k}", []):
                    key = key0 + (k, tuple(e["fields"]))
                    phys[key] = sp.expand(phys.get(key, 0) + sp.sympify(e["coefficient"], locals=LOC))
        phys_nz = sorted({kk[:7] for kk, v in phys.items() if v != 0})
        nphys = len({(g["cut"],) + tuple(merge(x) for ln in ("line1", "line2", "line3") for x in g["legs"][ln]) for g in gs})
        desc = ", ".join(f"{len(v)} graphs with 1/eps^{k}" for k, v in withpole.items() if v) or "no graph with a pole"
        ex = ""
        for k in (2, 1):
            if withpole[k]:
                g = withpole[k][0]
                ex = (f"; e.g. cut {g['cut']}, lines {g['legs']['line1']} / {g['legs']['line2']} / {g['legs']['line3']}: "
                      f"1/eps^{k} = {g[f'eps^-{k}'][0]['coefficient']} x {' '.join(g[f'eps^-{k}'][0]['fields'])}")
                break
        lines.append(f"({X}{dX}, {Y}{dY}) {gauge}: {len(gs)} component graphs ({nphys} physical graphs), {desc}; "
                     f"poles after merging the components of each line: {'none' if not phys_nz else str(len(phys_nz)) + ' physical graphs keep a pole'}; "
                     f"sum over the graphs of each cut line {'= 0' if not nz else '!= 0'}{ex}")
(HERE / "out" / "pg_summary.md").write_text(("on the single-attachment graph-by-graph runs (open colour, `ch62_pergraph.py`, "
    "species on every leg end): " + " | ".join(lines)) if lines else "pending")
print("\n".join(lines))
