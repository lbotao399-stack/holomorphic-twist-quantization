#!/usr/bin/env python3
"""Stage 35: table of the one-loop counterterms pair by pair, both gauges.

Standard gauge: stage31/oneloop/out/analysis_ops.json (traced two-letter operators, gl(2) adjoint benchmark with
W = y tr phi^3/3, Wbar = ybar tr phibar^3/3): field content of (QBV+dsusy)A_O, {A_S, O}_0, A_P, their coupling orders,
and the locks (L') (with the 2->1 variation), (D), (K) = {F_1, O}_0 = 0.
Split gauge: out/ct_GS/op_*.json (A_O, B_O, 2->1 logs), out/ct_GS/s0ct_*.json (A_P, B_P),
out/ct_GS/step0_bubbles_gauge.json (bulk A_S, B_S at W = Wbar = 0) when present.
Writes tex/ct_rows.tex and prints a summary.
"""
from pathlib import Path
import json, re, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S31 = ROOT / "stage31" / "oneloop" / "out"
GS = HERE / "out" / "ct_GS"
SPC = {"V0": "V", "V1": "V", "V2": "V", "V3": "V", "bar_lambda_dot+": r"\bar{\lambda}", "bar_lambda_dot-": r"\bar{\lambda}",
       "c": r"\ghc", "bar_phi": r"\bar{\phi}", "psi_+": r"\psi_+", "bar_F^ddagger": r"\bar{F}^\ddagger", "F": "F",
       "lambda_-^ddagger": r"\lambda^{\ddagger -}", "phi": r"\phi", "psi_-": r"\psi_-", "D": "D", "lambda_+^ddagger": r"\lambda^{\ddagger +}"}
LET = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+"}


def content(entries):
    out, orders = set(), set()
    g, y, yb = sp.symbols("g y ybar")
    for e in entries:
        f = [x.split("(")[0] for x in e["fields"] if x != "eta"]
        out.add(r"\,".join(SPC.get(x, x) for x in f))
        c = sp.sympify(e["coefficient"], locals={"I": sp.I, "sqrt": sp.sqrt, "g": g, "y": y, "ybar": yb,
                                                  **{f"b{i}": sp.Symbol(f"b{i}") for i in range(4)},
                                                  **{f"c{i}": sp.Symbol(f"c{i}") for i in range(4)}})
        for t in sp.Add.make_args(sp.expand(c)):
            orders.add((sp.degree(t, g), sp.degree(t, y), sp.degree(t, yb)))
    names = {(2, 0, 0): "g^2", (0, 1, 1): r"W\Wb", (1, 0, 1): r"g\Wb", (1, 1, 0): "gW"}
    return sorted(out), sorted(names.get(o, str(o)) for o in orders)


def cell(entries):
    if not entries:
        return "$0$"
    c, o = content(entries)
    return ", ".join(f"${x}$" for x in c) + " (" + ", ".join(f"${x}$" for x in o) + ")"


def main():
    A = json.loads((S31 / "analysis_ops.json").read_text())
    rows = []
    for a in A:
        X, dX, Y, dY = a["pair"]
        if a["theory"] != "matter" or dX or dY:
            continue
        chk = a["checks"]
        lock = chk["(L') full log lock M(A_O) - {A_S,O} = A_P  [(s_0O)^CT = A_P log eps]"] and chk["(D) 1/eps lock -M(B_O) + {B_S,O} = div(cut)"] and chk["(K) {F_1, O} = 0"]
        gsop = GS / f"op_{X}_{Y}_matter.json"
        gss0 = GS / f"s0ct_{X}_{Y}_matter.json"
        gs_ao = json.loads(gsop.read_text())["unmarked_log(L/eps)_A_O"] if gsop.exists() else None
        gs_ap = json.loads(gss0.read_text())["(s0O)_log(L/eps)_A_P"] if gss0.exists() else None
        rows.append((X, Y, a["M(A_O)"], a["{A_S,O}"], a["A_P"], lock, a["B_O terms"], gs_ao, gs_ap))
    lines = []
    for X, Y, mao, aso, ap, lock, nbo, gao, gap in sorted(rows):
        g1 = "--" if gao is None else ("$0$" if not gao else cell(gao))
        g2 = "--" if gap is None else ("$0$" if not gap else cell(gap))
        lines.append(f"$\\tr({LET[X]}\\,{LET[Y]})$ & {cell(mao)} & {cell(aso)} & {cell(ap)} & {'yes' if lock else 'NO'} & {g1} & {g2} \\\\")
        print(X, Y, "lock", lock, "B_O", nbo, "GS A_O", None if gao is None else len(gao), "GS A_P", None if gap is None else len(gap))
    (HERE / "tex" / "ct_rows.tex").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
