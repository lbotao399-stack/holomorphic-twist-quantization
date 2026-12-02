#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- reconciliation of the C135 per-graph weights (out/pairs/*.json) with the stage35/ch06_explicit
per-graph weights (C111 engine, SYM + adjoint chiral multiplet, W = y tr phi^3/3; out/analysis_*_matter_B.json).

Weights are ratios class(graph)/line, hence independent of C111 vs C135 (g -> -g flips whole kernel lines, never a
ratio).  Mapping of graph labels:
  * stage35 names letters by species (bar_phi, psibar^dd, lambda_-^dd, ...), uncut operator legs by the BPS letter
    (phibar, psihat, fhat), and in Q_std writes the ghost line through the slice-shifted antighost (c-cprime): our
    unshifted lines c-V^dd and c-D^dd both map to c-cprime (eq:Psi-t-shifts);
  * stage35 does not split by vertex, so our graphs with the same mapped key are summed.
Writes out/reconcile_stage35.json.
"""
import json, glob
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
S35 = HERE.parents[1] / "stage35" / "ch06_explicit" / "out"
BPSMAP = {"c": "c", "phib": "g", "psihat": "be", "fhat": "b"}
OPNAME = {"c": "c", "phib": "phibar", "psihat": "psihat", "fhat": "fhat"}
CUTNAME = {"phib": "bar_phi", "psi+": "psi_+", "Fbd": "bar_F^dd", "V": "V", "lam-d": "lambda_-^dd", "c": "c"}
VNAME = {"phi": "phi", "phid": "phi^dd", "phib": "bar_phi", "phibd": "bar_phi^dd", "psib": "psibar",
         "psibd": "psibar^dd", "psi+": "psi_+", "psi+d": "psi_+^dd", "psi-": "psi_-", "psi-d": "psi_-^dd",
         "Fb": "bar_F", "Fbd": "bar_F^dd", "F": "F", "Fd": "F^dd", "V": "V", "Vd": "V^dd", "D": "D", "Dd": "D^dd",
         "c": "c", "cd": "c^dd", "cp": "cprime", "lam-": "lambda_-", "lam+": "lambda_+", "lam-d": "lambda_-^dd",
         "lam+d": "lambda_+^dd", "lb": "lbar", "lbd": "lbar^dd"}
L = sp.Symbol("L")


def my_key(g, gauge, X, Y):
    l = g["letters"]
    m = g["cut_line"]
    L1 = [CUTNAME[l["X"]] if m == 1 else OPNAME[X], VNAME[l["V1_line1"]]]
    L2 = [VNAME[l["V1_line2"]], VNAME[l["V2_line2"]]]
    L3 = [VNAME[l["V2_line3"]], CUTNAME[l["Y"]] if m == 3 else OPNAME[Y]]
    if gauge == "G0":
        for LL in (L1, L2, L3):
            # uncut ghost lines into V^dd / D^dd are the antighost c' on the gauge slice
            if "c" in LL and ("V^dd" in LL or "D^dd" in LL):
                cut_here = (LL is L1 and m == 1) or (LL is L2 and m == 2) or (LL is L3 and m == 3)
                if not cut_here:
                    i = LL.index("V^dd") if "V^dd" in LL else LL.index("D^dd")
                    LL[i] = "cprime"
    return (gauge, m) + tuple(L1 + L2 + L3)


def parse_w(s):
    if s in (None, "0", "not proportional to this line"):
        return (sp.Integer(0), sp.Integer(0)) if s == "0" else None
    e = sp.sympify(s)
    return (sp.nsimplify(e.subs(L, 0)), sp.nsimplify(sp.expand(e).coeff(L)))


def main():
    out = {}
    tot_ok, tot = 0, 0
    for f in sorted((HERE / "out" / "pairs").glob("*.json")):
        d = json.loads(f.read_text())
        X, Y = d["pair"]
        s35f = S35 / f"analysis_{BPSMAP[X]}_{BPSMAP[Y]}_matter_B.json"
        if not s35f.exists():
            continue
        s35 = json.loads(s35f.read_text())
        lines = [ln.split(":")[0] for ln in d["Khol_lines (order of the weight lists)"]]
        # line labels in stage35 form "Z1(p1) Z2(p2)"
        lab35 = []
        for ln in lines:
            z1, z2 = ln.split()
            lab35.append(f"{BPSMAP[z1.split('(')[0]]}(p1) {BPSMAP[z2.split('(')[0]]}(p2)")
        mine = {}
        for fam, gauge, key in (("t", "G0", "Q_std_weights"), ("tp", "GS", "Q_split_weights")):
            for g in d["families"][fam]["graphs"]:
                ws = g.get(key)
                if ws is None or ws == "0":
                    continue
                if isinstance(ws, str):
                    mine.setdefault(my_key(g, gauge, X, Y), {})["_undecomposed"] = ws
                    continue
                k = my_key(g, gauge, X, Y)
                for lab, w in zip(lab35, ws):
                    pw = parse_w(w)
                    if pw is None or (pw[0] == 0 and pw[1] == 0):
                        continue
                    a = mine.setdefault(k, {}).get(lab, (0, 0))
                    mine[k][lab] = (sp.nsimplify(a[0] + pw[0]), sp.nsimplify(a[1] + pw[1]))
        theirs = {}
        for g in s35["graphs"]:
            k = tuple(g["key"][:2]) + tuple(g["key"][2:])
            for lab, w in g["weight"].items():
                lab2 = lab.replace(" eta", "")
                a = theirs.setdefault(k, {}).get(lab2, (0, 0))
                theirs[k][lab2] = (sp.nsimplify(a[0] + sp.sympify(w["rat"])), sp.nsimplify(a[1] + sp.sympify(w["log"])))
        rows = []
        keys = sorted(set(mine) | set(theirs), key=str)
        ok_all = True
        for k in keys:
            a = {l: v for l, v in mine.get(k, {}).items() if v != (0, 0)}
            b = {l: v for l, v in theirs.get(k, {}).items() if v != (0, 0)}
            ok = {l: (sp.simplify(v[0]), sp.simplify(v[1])) for l, v in a.items()} == \
                 {l: (sp.simplify(v[0]), sp.simplify(v[1])) for l, v in b.items()}
            ok_all &= ok
            rows.append({"key": " | ".join(map(str, k)), "C135 (this folder)": {l: f"{v[0]} + ({v[1]}) log(3/2)" for l, v in a.items()},
                         "stage35 (C111 engine)": {l: f"{v[0]} + ({v[1]}) log(3/2)" for l, v in b.items()}, "agree": ok})
        out[f"{X},{Y}"] = {"all_agree": ok_all, "rows": rows}
        tot += 1
        tot_ok += ok_all
        print(X, Y, "all graphs agree:", ok_all, " (", len(keys), "mapped graphs )")
    out["_summary"] = f"{tot_ok}/{tot} pairs agree graph by graph"
    print(out["_summary"])
    (HERE / "out" / "reconcile_stage35.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
