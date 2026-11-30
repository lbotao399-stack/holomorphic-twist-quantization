#!/usr/bin/env python3
"""Summarize out/scan_d*.json: for each diagram, word and gauge, the cut lines whose projected numerator is non-zero
at the generic holomorphic point, and the fan check G0 == GS pointwise.  Writes out/scan_summary.json."""
from pathlib import Path
import json, glob
import sympy as sp

OUT = Path(__file__).resolve().parent / "out"
summary = {}
for p in sorted(glob.glob(str(OUT / "scan_d*.json"))):
    r = json.load(open(p))
    d = {}
    vals = {}
    for tag, row in r["rows"].items():
        word, key, cut = [s.strip() for s in tag.split("|")]
        vals[(word, key, cut)] = row["class / eps(b,c)^2 (s=1)"]
        d.setdefault(word, {}).setdefault(key, [])
        if row["class / eps(b,c)^2 (s=1)"]:
            d[word][key].append(cut.replace("cut ", ""))
    same = {}
    for (word, key, cut), v in vals.items():
        if key == "G0":
            w = vals.get((word, "GS", cut))
            if w is not None:
                ok = set(v) == set(w) and all(sp.expand(sp.sympify(v[k]) - sp.sympify(w[k])) == 0 for k in v)
                same.setdefault(word, []).append(ok)
    summary[r["diagram"]] = {"index": r["index"], "non-zero cuts": d,
                             "G0 == GS at the point, all cuts": {w: all(s) for w, s in same.items()}}
json.dump(summary, open(OUT / "scan_summary.json", "w"), indent=1)
for k, v in summary.items():
    print(v["index"], k)
    for w, kk in v["non-zero cuts"].items():
        print("   ", w, kk, " G0==GS:", v["G0 == GS at the point, all cuts"].get(w))
