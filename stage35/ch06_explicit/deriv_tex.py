#!/usr/bin/env python3
"""Stage 35: LaTeX table of graph densities for letters with derivatives and for the gaugino letter.

density(Gamma) := class(Gamma) / (i^n kappa_0), with kappa_0 the split-gauge class total of the derivative-free
pair (coefficient of the two-site structure) and n the number of derivatives (the gaugino letter lbar_adot counts as
one derivative with the factor 1/2 of pi(lbar) = 1/2 d c in these variables).  The sum over the graphs of one gauge
is then the R_1 average of the letter momenta, e.g. <(1 - r_1) p_1 + (1 - r_1 - r_2) p_2>_{R_1} = (2 p_1 + p_2)/3.
Momenta: bp_a -> p_{1,+a}, cp_a -> p_{2,+a}.  Each split-gauge entry is also compared with the sector integral of
fan_check.py (column 'sector').
"""
from pathlib import Path
import json, sys
import sympy as sp

import aggregate as A
import analyze_general as AG
import gen_tex as GT
import fan_check as FC

HERE = Path(__file__).resolve().parent
P1 = sp.symbols("P1_1 P1_2")
P2 = sp.symbols("P2_1 P2_2")


def to_p(e):
    return sp.expand(e.subs({A.bp[0]: P1[0], A.bp[1]: P1[1], A.cp[0]: P2[0], A.cp[1]: P2[1]}, simultaneous=True))


def ptex(e):
    s = sp.latex(sp.factor(e)) if e != 0 else "0"
    for a in (1, 2):
        s = s.replace(f"P_{{1 {a}}}", f"p_{{1,+\\dot{{{a}}}}}").replace(f"P_{{2 {a}}}", f"p_{{2,+\\dot{{{a}}}}}")
    return "$" + s + "$"


def run(path, base, nder, factor=1):
    r, rows, totals = AG.graph_classes(HERE / path)
    r0, rows0, totals0 = AG.graph_classes(HERE / base)
    X, dX, Y, dY = r["pair"]
    k = [kk for (g, kk, p) in totals0 if g == "GS"][0]
    kappa0 = totals0[("GS", k, "rat")] / AG.WEDGE if False else sp.simplify(totals0[("GS", k, "rat")] / (A.bp[0] * A.cp[1] - A.bp[1] * A.cp[0]))
    norm = (sp.I ** nder) * kappa0 * factor * (A.bp[0] * A.cp[1] - A.bp[1] * A.cp[0])
    f = FC.density(dX if X not in ("l1", "l2") else X[1], dY)
    an_rows = [{"key": tuple(x["key"])} for x in rows]
    out = []
    for gauge in ("G0", "GS"):
        tot = {"rat": 0, "log": 0}
        for x in sorted([x for x in rows if x["key"][0] == gauge], key=lambda z: str(z["key"])):
            d = x["class"].get(k, {"rat": 0, "log": 0})
            rat = to_p(sp.simplify(d["rat"] / norm)); lg = to_p(sp.simplify(d["log"] / norm))
            tot["rat"] += rat; tot["log"] += lg
            sec = ""
            if gauge == "GS" and X not in ("l1", "l2"):
                row0 = [y for y in rows0 if y["key"] == x["key"]][0]
                w0 = sp.simplify(row0["class"][k]["rat"] / totals0[("GS", k, "rat")])
                sec = to_p(sp.expand(w0 * FC.sector_avg(f, x["key"][1])))
            name = GT.graph_name({"key": x["key"]}, [{"key": tuple(y["key"])} for y in rows])
            out.append((gauge, name, rat, lg, sec))
        out.append((gauge, "sum", sp.expand(tot["rat"]), sp.expand(tot["log"]), ""))
    return r["pair"], out


if __name__ == "__main__":
    lines = []
    for spec in sys.argv[1:]:
        path, base, nder, fac = spec.split(":")
        pair, out = run(path, base, int(nder), sp.Rational(fac))
        lines.append(f"% {pair}")
        for gauge, name, rat, lg, sec in out:
            ok = "" if sec == "" else ("ok" if sp.expand(sec - rat) == 0 and lg == 0 else "MISMATCH")
            val = ptex(rat) if lg == 0 else ptex(rat)[:-1] + " + \\big(" + ptex(lg)[1:-1] + "\\big)\\log\\tfrac{3}{2}$"
            lines.append(f"{'std' if gauge == 'G0' else 'split'} & {name} & {val} & {ok} \\\\")
            print(pair, gauge, name, rat, lg, ok)
    (HERE / "tex" / "deriv_rows.tex").write_text("\n".join(lines) + "\n")
