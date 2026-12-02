#!/usr/bin/env python3
"""Stage 34 / complex_rep: LaTeX table of the per-pair comparison (from out/compare_*.json) -> pairs_table.tex"""
import glob, json
from pathlib import Path

import cr_engine as CE

TEXL = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+", "lb1": r"\bar{\lambda}_{\dot{+}}",
        "lb2": r"\bar{\lambda}_{\dot{-}}"}
ORDER = ["g,be", "be,g", "be,be", "g,g", "g,b", "b,g", "be,b", "b,be", "c,b", "b,c", "b,b", "c,c", "c,g", "g,c",
         "c,be", "be,c"]


def lab(L, d):
    s = TEXL[L]
    return (r"\partial_{+\dot{" + ("+" if d == "1" else "-") + "}}" + s) if d else s


rows = []
for p in sorted(glob.glob(str(CE.OUT / "compare_*.json"))):
    d = json.load(open(p))
    X, dX, Y, dY = d["pair"]
    tag = Path(p).name.split("_")[1]
    rows.append((tag, X, dX, Y, dY, d["summary"]))


def key(r):
    tag, X, dX, Y, dY, s = r
    k = f"{X},{Y}"
    return (tag != "NG2NT3", dX + dY != "", ORDER.index(k) if k in ORDER else 99, X, Y)


rows.sort(key=key)
out = [r"\begin{tabular}{@{}l l r r c c c c@{}}", r"\toprule",
       r"theory & pair $(\mathcal{X}, \mathcal{Y})$ & comp. & $\neq 0$ & $\Qstd$ & $\Qsplit$ & no $\log\tfrac{3}{2}$, no $1/\eps$ & no $y$ in class \\",
       r"\midrule"]
for tag, X, dX, Y, dY, s in rows:
    th = {"NG2NT3": r"$\mathfrak{u}(2)$", "NG3NT4su": r"$\mathfrak{su}(3)$", "NG2NT3su": r"$\mathfrak{su}(2)$",
          "NG3NT4": r"$\mathfrak{u}(3)$"}.get(tag, tag)
    c = s["configs"]
    ok = lambda k: r"\checkmark" if s[k] == c else f"{s[k]}/{c}"
    clean = r"\checkmark" if (s["class log(3/2) free"] == c and s["no 1/eps"] == c) else "--"
    out.append(f"{th} & $({lab(X, dX)},\\,{lab(Y, dY)})$ & {c} & {s['nonzero predictions']} & {ok('agree G0')} & "
               f"{ok('agree GS')} & {clean} & {r'\checkmark' if s['W (y) in class'] == 0 else s['W (y) in class']} \\\\")
out += [r"\bottomrule", r"\end{tabular}"]
(CE.HERE / "pairs_table.tex").write_text("\n".join(out) + "\n")
print("\n".join(out))
