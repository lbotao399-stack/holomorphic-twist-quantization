#!/usr/bin/env python3
"""Stage 35: per-graph classes for letters with derivatives and for the gaugino letter (pergraph.py outputs).

Class of a graph = engine projector pi on both output legs, holomorphic momenta (bp, cp), as a polynomial
(no assumption on its momentum structure).  Writes out/general_<tag>.json with, per graph, the rational and
log(3/2) parts of the class, the per-gauge totals, and the checks class(G0) = class(GS), no log(3/2) in classes.
Library: graph_classes(path) -> (r, rows, totals).
"""
from pathlib import Path
import json, sys
import sympy as sp

import aggregate as A
import analyze_pairs as AP

HERE = Path(__file__).resolve().parent


def graph_classes(path):
    r, gs = A.load(path)
    rows, totals = [], {}
    for gr in gs:
        gauge = gr["key"][0]
        polys = AP.to_engine_poly(gr["terms"])
        cl = {}
        for part in ("rat", "log"):
            for k, v in AP.classify(polys[part]).items():
                cl.setdefault(" ".join(k), {"rat": 0, "log": 0})[part] = sp.factor(v)
        rows.append({"key": gr["key"], "desc": A.describe_key(gr["key"]), "class": cl,
                     "raw_has_log32": any(A.L32 in v.free_symbols for v in gr["terms"].values())})
        for k, d in cl.items():
            for part in ("rat", "log"):
                totals[(gauge, k, part)] = sp.expand(totals.get((gauge, k, part), 0) + d[part])
    return r, rows, totals


if __name__ == "__main__":
    for path in sys.argv[1:]:
        r, rows, totals = graph_classes(path)
        keys = {k for (_, k, _) in totals}
        same = all(sp.expand(totals.get(("G0", k, p), 0) - totals.get(("GS", k, p), 0)) == 0 for k in keys for p in ("rat", "log"))
        nolog = all(sp.expand(totals.get((g, k, "log"), 0)) == 0 for k in keys for g in ("G0", "GS"))
        tag = Path(path).stem.replace("pg_", "")
        out = {"pair": r["pair"], "theory": r["theory"], "class_G0_equals_GS": same, "class_free_of_log32": nolog,
               "totals": {f"{g} {k} {p}": str(sp.factor(v)) for (g, k, p), v in totals.items() if v != 0},
               "graphs": [{"desc": x["desc"], "raw_has_log32": x["raw_has_log32"],
                           "class": {k: {p: str(v) for p, v in d.items()} for k, d in x["class"].items()}} for x in rows]}
        (HERE / "out" / f"general_{tag}.json").write_text(json.dumps(out, indent=1) + "\n")
        print("==", tag, "G0=GS:", same, "no log:", nolog)
        print("   totals:", out["totals"])
        for x in sorted(out["graphs"], key=lambda z: z["desc"]):
            print("   ", x["desc"], x["class"])
