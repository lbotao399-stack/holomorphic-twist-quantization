#!/usr/bin/env python3
"""Cross-check: the m = n = 0 run of run_pat.py reproduces stage36 out/ff_offshell.json (g3_LVV) graph by graph."""
import json, sympy as sp
import lib38 as T
L = T.L
a = json.load(open(T.OUT / "g3_-_-.json"))["E"]
b = json.load(open(T.S36 / "out" / "ff_offshell.json"))["g3_LVV"]
# labels differ only by the derivative suffixes (none here)
print("labels equal:", sorted(a) == sorted(b), len(a), len(b))
bad = 0
for lab in b:
    for ck, v in b[lab].items():
        w = a.get(lab, {}).get(ck)
        if w is None or sp.expand(sp.sympify(v["fin"]) - sp.sympify(w["fin"])) != 0 or sp.expand(sp.sympify(v["pole"]) - sp.sympify(w["pole"])) != 0:
            bad += 1
    for ck in a.get(lab, {}):
        if ck not in b[lab]:
            bad += 1
print("graph-by-graph mismatches:", bad)
json.dump(dict(labels_equal=sorted(a) == sorted(b), n_graphs=len(a), mismatches=bad), open(T.OUT / "chk_00.json", "w"), indent=1)
