#!/usr/bin/env python3
"""Stage 34 / complex_rep: collect the comparison summaries (out/compare_*.json) and the W-dependence totals into
markdown tables for the README.  Usage: python3 summarize.py > out/summary.md"""
import glob, json
from pathlib import Path

import cr_engine as CE

LET = {"c": "c", "b": "fhat", "g": "phibar", "be": "psihat_+", "lb1": "lambdabar_1", "lb2": "lambdabar_2"}


def name(pair):
    X, dX, Y, dY = pair
    f = lambda L, d: ("d_" + d + " " if d else "") + LET[L]
    return f"({f(X, dX)}, {f(Y, dY)})"


rows = []
for p in sorted(glob.glob(str(CE.OUT / "compare_*.json"))):
    d = json.load(open(p))
    s = d["summary"]
    grp = Path(p).name.split("_")[1]
    rows.append((grp, name(d["pair"]), s))
print("| theory | pair | configs | nonzero predicted | agree G0 | agree GS | class G0 = GS | class log(3/2)-free | "
      "no 1/eps | quartic bubbles 0 | W (y) in class | y in raw | 2->1 cut | non-0-form class |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for grp, n, s in rows:
    print(f"| {grp} | {n} | {s['configs']} | {s['nonzero predictions']} | {s['agree G0']} | {s['agree GS']} | "
          f"{s['class(G0) == class(GS)']} | {s['class log(3/2) free']} | {s['no 1/eps']} | {s['quartic bubbles zero']} | "
          f"{s['W (y) in class']} | {s['y in raw (chain level)']} | {s['2->1 cut outputs']} | {s['non-zero-form class outputs']} |")
tot = {k: sum(s[k] for _, _, s in rows) for k in rows[0][2]} if rows else {}
print()
print("totals:", json.dumps(tot))
