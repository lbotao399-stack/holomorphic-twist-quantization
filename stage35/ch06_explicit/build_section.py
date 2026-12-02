#!/usr/bin/env python3
"""Stage 35: assemble the ch06 section 'Every pair of letters graph by graph' from tex/allpairs_template.tex,
the generated tables and atlases (gen_tex.py), the raw decomposition (raw_decomp.json) and the extra templates.
Placeholders:
  %%TABLE2:X,Y:X2,Y2:label:caption%%   two tables stacked in one table environment
  %%TABLE1:X,Y:label:caption%%         one table
  %%ATLAS:X,Y[+X2,Y2]:label:caption%%  TikZ graph atlas (figure)
  %%RAWDECOMP:X,Y%%                    aligned display of the raw standard-gauge graphs
Writes tex/allpairs_section.tex.
"""
from pathlib import Path
import json, re, sys
import sympy as sp

import gen_tex as GT

HERE = Path(__file__).resolve().parent
TEX = HERE / "tex"
ATLAS_STYLE = ("x=1cm, y=1cm, olbl/.style={font=\\fontsize{5.4}{6.2}\\selectfont}, "
               "glbl/.style={font=\\fontsize{6.6}{7.4}\\selectfont}, "
               "blbl/.style={font=\\scriptsize\\bfseries, anchor=west}")


def table_body(X, Y):
    return (TEX / f"table_{X}_{Y}.tex").read_text().strip()


def pair_tex(X, Y):
    L = {"c": r"\ghc^A", "b": r"\fhat{}_A", "g": r"\bar{\phi}_I", "be": r"\hat{\psi}_+{}^I"}
    L2 = {"c": r"\ghc^B", "b": r"\fhat{}_B", "g": r"\bar{\phi}_J", "be": r"\hat{\psi}_+{}^J"}
    return f"$({L[X]}, {L2[Y]})$"


def one_table(body, cap, label):
    return "\n".join(["\\begin{table}[H]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{2.6pt}",
                      "\\renewcommand{\\arraystretch}{1.06}", body, f"\\caption{{{cap}}}", f"\\label{{{label}}}", "\\end{table}"])


def table2(spec):
    a, b, label, cap = spec.split("|", 3)
    (X, Y), (X2, Y2) = a.split(","), b.split(",")
    if (X2, Y2) == (Y, X):
        cap2 = (f"The mirror pair {pair_tex(X2, Y2)} graph by graph, with the same conventions as Table~\\ref{{{label}}}; "
                f"its graphs are the reflections of those of {pair_tex(X, Y)}.")
    else:
        cap2 = f"The pair {pair_tex(X2, Y2)} graph by graph, with the same conventions as Table~\\ref{{{label}}}."
    if (X2, Y2) == (Y, X):
        lead = f"Table~\\ref{{{label}-mirror}} lists the mirror pair {pair_tex(X2, Y2)}."
    else:
        lead = f"Table~\\ref{{{label}-mirror}} lists the pair {pair_tex(X2, Y2)}."
    lead0 = f"Table~\\ref{{{label}}} lists the graphs of {pair_tex(X, Y)} with their weights."
    return lead0 + "\n\n" + one_table(table_body(X, Y), cap, label) + "\n\n" + lead + "\n\n" + one_table(table_body(X2, Y2), cap2, label + "-mirror")


def table1(spec):
    a, label, cap = spec.split("|", 2)
    X, Y = a.split(",")
    if X == Y == "b":
        return (f"Table~\\ref{{{label}}} lists the standard-gauge graphs of the curvature pair with their weights.\n\n" +
                one_table((TEX / "table_b_b_std.tex").read_text().strip(), cap + " Standard gauge.", label) + "\n\n" +
                f"Table~\\ref{{{label}-split}} lists the split-gauge graphs of the curvature pair.\n\n" +
                one_table((TEX / "table_b_b_split.tex").read_text().strip(),
                          f"The curvature pair in the split gauge, continuing Table~\\ref{{{label}}}.", label + "-split"))
    out = ["\\begin{table}[H]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{2.6pt}",
           "\\renewcommand{\\arraystretch}{1.12}", table_body(X, Y),
           f"\\caption{{{cap}}}", f"\\label{{{label}}}", "\\end{table}"]
    return "\n".join(out)


def atlas_pair(X, Y, y0, gauges=("G0", "GS")):
    """TikZ scopes for one pair; returns (code, next y)"""
    tag = f"{X}_{Y}_matter_B"
    an = json.loads((HERE / "out" / f"analysis_{tag}.json").read_text())
    r, info = GT.raw_graph_info(HERE / "out" / f"pg_{tag}.json")
    rows = an["graphs"]
    for x in rows:
        x["key"] = tuple(x["key"])
    rows.sort(key=lambda x: (x["key"][0], x["key"][1], str(x["key"])))
    GT.SAME_LETTERS = (X == Y)
    code = []
    y = y0
    per_row = 6
    for gauge, title in (("G0", r"$\Qstd$"), ("GS", r"$\Qsplit$")):
        if gauge not in gauges:
            continue
        gr = [x for x in rows if x["key"][0] == gauge]
        if not gr:
            continue
        code.append(f"\\node[blbl] at (-0.05,{y + 0.55:.2f}) {{{title}: {pair_tex(X, Y)}}};")
        for j, x in enumerate(gr):
            col, rw = j % per_row, j // per_row
            code.append(GT.tikz_graph(x, info[x["key"]], col * 2.70, y - 1.45 - rw * 2.05, GT.graph_name(x, rows)))
        y = y - 1.45 - ((len(gr) - 1) // per_row) * 2.05 - 1.85
    return "\n".join(code), y


def atlas(spec):
    a, label, cap = spec.split("|", 2)
    code, y = [], 0.0
    for pr in a.split("+"):
        gauges = ("G0", "GS")
        if "@" in pr:
            pr, gg = pr.split("@")
            gauges = (gg,)
        X, Y = pr.split(",")
        c, y = atlas_pair(X, Y, y, gauges)
        code.append(c)
    return "\n".join(["\\begin{figure}[H]", "\\centering", f"\\begin{{tikzpicture}}[{ATLAS_STYLE}]"] + code +
                     ["\\end{tikzpicture}", f"\\caption{{{cap}}}", f"\\label{{{label}}}", "\\end{figure}"])


BASIS_TEX = {"E": r"(\partial_{+\dot{a}}\ghc)(\partial_+{}^{\dot{a}}\ghc)", "B_cl": r"(\partial_{+\dot{a}}\ghc)(-2\bar{\lambda}^{\dot{a}})",
             "B'_cl": r"\ghc\,(-2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})", "B_lc": r"(-2\bar{\lambda}_{\dot{a}})(\partial_+{}^{\dot{a}}\ghc)",
             "B'_lc": r"(2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})\,\ghc", "B_ll": r"(-2\bar{\lambda}_{\dot{a}})(-2\bar{\lambda}^{\dot{a}})"}


def coef_tex(rat, lg):
    rat, lg = sp.nsimplify(rat), sp.nsimplify(lg)
    w = GT.weight_tex({"rat": rat, "log": lg}).strip("$")
    if rat != 0 and lg != 0:
        return f"\\big({w}\\big)"
    return w


def rawdecomp(spec):
    X, Y = spec.split(",")
    data = json.loads((HERE / "out" / "raw_decomp.json").read_text())
    key = f"out/pg_{X}_{Y}_matter_B.json"
    rows = data[key]
    an = json.loads((HERE / "out" / f"analysis_{X}_{Y}_matter_B.json").read_text())
    allrows = [{"key": tuple(x["key"])} for x in an["graphs"]]
    desc2key = {GTdesc(x["key"]): x["key"] for x in allrows}
    GT.SAME_LETTERS = (X == Y)
    lines = ["\\begin{equation}\\label{eq:cf-std-raw}", "\\begin{aligned}"]
    for rrow in rows:
        k = desc2key[rrow["graph"]]
        name = GT.graph_name({"key": k}, allrows).strip("$")
        coeffs = rrow["coefficients"]
        names = sorted(set(coeffs.get("rat", {})) | set(coeffs.get("log", {})), key=lambda n: list(BASIS_TEX).index(n))
        terms = []
        for n in names:
            c = coef_tex(coeffs.get("rat", {}).get(n, 0), coeffs.get("log", {}).get(n, 0))
            if c.startswith("-"):
                terms.append(f"- {c[1:]}\\,{BASIS_TEX[n]}" if c != "-1" else f"- {BASIS_TEX[n]}")
            else:
                terms.append(f"+ {c}\\,{BASIS_TEX[n]}")
        body = " ".join(terms).lstrip("+ ")
        lines.append(f"\\mathcal{{A}}({name}) &= {body},\\\\")
    lines[-1] = lines[-1].rstrip("\\").rstrip(",") + "."
    lines += ["\\end{aligned}", "\\end{equation}"]
    return "\n".join(lines)


def GTdesc(k):
    import aggregate as A
    return A.describe_key(k)


FIELD_TEX = {"V0": "V", "V1": "V", "V2": "V", "V3": "V", "c": r"\ghc", "bar_lambda_dot+": r"\bar{\lambda}",
             "bar_lambda_dot-": r"\bar{\lambda}", "bar_phi": r"\bar{\phi}", "psi_+": r"\psi_+", "bar_F^ddagger": r"\bar{F}^\ddagger",
             "lambda_-^ddagger": r"\lambda^{\ddagger -}", "F": "F", "psi_-": r"\psi_-", "phi": r"\phi", "D": "D"}


def fields_tex(lst):
    out = set()
    for f in lst:
        parts = [x.split("(")[0] for x in f.split() if x != "eta"]
        out.add(r"\,".join(FIELD_TEX.get(x, x) for x in parts))
    return "$" + r",\ ".join(sorted(out)) + "$" if out else "$0$"


def transport_table():
    T = json.loads((HERE / "out" / "transport.json").read_text())
    L = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+", "l1": r"\bar{\lambda}_{\dot{1}}", "l2": r"\bar{\lambda}_{\dot{2}}"}
    rows = []
    for t in T:
        X, Y = t["pair"][0], t["pair"][2]
        ok = all(t[k] for k in ("M R_std = 0 (rat)", "M R_split = 0 (rat)", "pi pi (R_std - R_split) = 0 (rat)",
                                "R_std - R_split = M U (rat)", "M R_std = 0 (log)", "M R_split = 0 (log)",
                                "pi pi (R_std - R_split) = 0 (log)", "R_std - R_split = M U (log)"))
        assert ok, t["pair"]
        rows.append(f"$({L[X]}, {L[Y]})$ & {fields_tex(t['U fields (rat)'])} & {fields_tex(t['U fields (log)'])} \\\\")
    out = ["\\begin{table}[H]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
           "\\begin{tabularx}{\\textwidth}{@{}l X X@{}}", "\\toprule",
           r"pair & fields of $U_{\mathcal{X}\mathcal{Y}}$, rational part & fields of $U_{\mathcal{X}\mathcal{Y}}$, part in $\log\frac{3}{2}$ \\", "\\midrule"]
    out += rows
    out += ["\\bottomrule", "\\end{tabularx}",
            r"\caption{The transport primitive $U_{\mathcal{X}\mathcal{Y}}$ of Proposition~\ref{prop:all-pairs-graphs}(4), $R^{\mathrm{std}} - R^{\mathrm{split}} = (\QBV+\dsusy)U_{\mathcal{X}\mathcal{Y}}$, pair by pair: the fields at the two outputs ($V$ stands for all components $V_\mu$). Pairs with $0$ in both columns have equal raw outputs in the two gauges.}",
            "\\label{tab:pairs-transport}", "\\end{table}"]
    return "\n".join(out)


def deriv_table():
    lines = (TEX / "deriv_rows.tex").read_text().splitlines()
    heads = {"['c', '1', 'b', '']": r"$(\partial_{+\dot{1}}\ghc^A, \fhat{}_B)$", "['l1', '', 'b', '']": r"$(\bar{\lambda}_{\dot{1}}{}^A, \fhat{}_B)$",
             "['g', '', 'be', '1']": r"$(\bar{\phi}_I, \partial_{+\dot{1}}\hat{\psi}_+{}^J)$", "['g', '', 'be', '12']": r"$(\bar{\phi}_I, \partial_{+\dot{1}}\partial_{+\dot{2}}\hat{\psi}_+{}^J)$"}
    blocks, cur = [], None
    for l in lines:
        if l.startswith("%"):
            cur = [l[2:], []]
            blocks.append(cur)
            continue
        g, name, val, ok = [x.strip() for x in l.rstrip("\\ ").split("&")]
        g = r"$\Qstd$" if g == "std" else r"$\Qsplit$"
        ok = "yes" if ok == "ok" else ""
        val = val.replace(r"\frac", r"\tfrac")
        cur[1].append(f"{g} & {name} & {val} & {ok} \\\\")
    def table(bl, label, cap):
        out = ["\\begin{table}[H]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
               "\\renewcommand{\\arraystretch}{1.08}",
               "\\begin{tabularx}{\\textwidth}{@{}l l X c@{}}", "\\toprule",
               r"gauge & graph & density $D_\Gamma$ & \eqref{eq:sector-derivative-rule} \\"]
        for head, rows in bl:
            out += ["\\midrule", f"\\multicolumn{{4}}{{@{{}}l}}{{{heads[head]}}} \\\\"] + rows
        out += ["\\bottomrule", "\\end{tabularx}", f"\\caption{{{cap}}}", f"\\label{{{label}}}", "\\end{table}"]
        return "\n".join(out)
    cap1 = (r"Graph densities $D_\Gamma$ with $\mathcal{A}(\Gamma) = D_\Gamma\,\ii^n\,\mathcal{K}_{\mathcal{X}\mathcal{Y}}$ for a derivative on the ghost letter and for the gaugino letter, in both gauges ($p_{1,+\dot{a}}$, $p_{2,+\dot{a}}$: momenta of the outputs at $x_1$, $x_2$). Last column: the split entry equals the sector integral~\eqref{eq:sector-derivative-rule}. The sums are the averages over $R_1$ of the shifted momenta~\eqref{eq:shifted-letter-momenta}.")
    cap2 = r"Graph densities, as in Table~\ref{tab:pairs-deriv}, for one and two derivatives on $\hat{\psi}_+$ in the Yukawa--BRST pair."
    lead = r"Table~\ref{tab:pairs-deriv-matter} continues with one and two derivatives on $\hat{\psi}_+$."
    return table(blocks[:2], "tab:pairs-deriv", cap1) + "\n\n" + lead + "\n\n" + table(blocks[2:], "tab:pairs-deriv-matter", cap2)


def ct_table():
    rows = (TEX / "ct_rows.tex").read_text().strip()
    out = ["\\begin{table}[H]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{2.5pt}",
           "\\renewcommand{\\arraystretch}{1.15}",
           "\\begin{tabularx}{\\textwidth}{@{}l X X X c c c@{}}", "\\toprule",
           r"operator & $(\QBV+\dsusy)A_{\mathcal{O}}$ & $\{A_S, \mathcal{O}\}_0$ & $A_P$ & \eqref{eq:three-ct-two-leg} & $A_{\mathcal{O}}^{\mathrm{split}}$ & $A_P^{\mathrm{split}}$ \\", "\\midrule",
           rows, "\\bottomrule", "\\end{tabularx}",
           r"\caption{The logarithmic counterterms of the two-letter operators $\tr(\mathcal{X}\mathcal{Y})$ in the adjoint benchmark with $W$ and $\Wb$, pair by pair: the output fields of each term of~\eqref{eq:three-ct-two-leg} in $\Qstd$, with their coupling orders, and the operator counterterm and the counterterm of $s_0\mathcal{O}$ in $\Qsplit$ (--: not evaluated). The relation~\eqref{eq:three-ct-two-leg} holds on every pair with the three terms computed from independent graphs; every $1/\eps$ coefficient vanishes.}",
           "\\label{tab:pairs-ct}", "\\end{table}"]
    return "\n".join(out)


def covd_table():
    import glob
    L = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+"}
    rows = []
    order = ["g b", "b g", "g be", "be g", "c b", "b c", "be b", "b be", "be be", "b b"]
    for pr in order:
        X, Y = pr.split()
        cells = []
        res = {}
        for key in ("GS", "G0"):
            f = HERE / "out" / f"covd_{X}_{Y}_A_{key}.json"
            if not f.exists() and (X, Y, key) == ("g", "b", "G0"):
                f = HERE.parents[1] / "stage24" / "covd_check_A_G0.json"   # same program, same pair (stage24 run)
            if not f.exists():
                res[key] = None
                continue
            r = json.loads(f.read_text())
            allzero, vminus0, haslog = True, True, False
            for posn, d in r["positions"].items():
                for g_name, gd in d["graphs"].items():
                    for k, v in gd["terms"].items():
                        if sp.sympify(v, locals={"log3_2": sp.Symbol("log3_2")}) != 0:
                            allzero = False
                        if "log3_2" in v:
                            haslog = True
                for EE, c in d["comparison"].items():
                    vals = [sp.sympify(x, locals={"log3_2": sp.Symbol("log3_2")}) for x in c["graphs: V+1, V+2, V-1, V-2"]]
                    if vals[2] != 0 or vals[3] != 0:
                        vminus0 = False
            res[key] = (allzero, vminus0, haslog, r["ALL EQUAL (graphs = covariant completion)"], r["calibration: order-g^2 triangle = D eps(b,c)"])
        if res.get("GS") is None and res.get("G0") is None:
            continue
        gs = res.get("GS"); g0 = res.get("G0")
        yn = lambda b: "yes" if b else "no"
        rows.append(f"$({L[X]}, {L[Y]})$ & " + (yn(gs[0]) if gs else "--") + " & " +
                    (" & ".join([yn(g0[1]), yn(g0[2]), yn(g0[3])]) if g0 else "-- & -- & --") + " \\\\")
    out = ["\\begin{table}[H]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
           "\\begin{tabular}{@{}l c c c c@{}}", "\\toprule",
           r"pair & $\Qsplit$: every graph $0$ & $\Qstd$: $V_{-\dot{a}}$ parts $0$ & $\Qstd$: $\log\frac{3}{2}$ present & $\Qstd$: naive $\partial\mapsto\nabla$ \\",
           "\\midrule"] + rows + ["\\bottomrule", "\\end{tabular}",
           r"\caption{The graphs of order $g^3$ with one external gauge field $V_\mu$ and two projected output letters, on one pair of each class (--: not evaluated): boxes with $V_\mu$ at each of the three positions along the loop, triangles with a quartic vertex, and on $\fhat$ the triangle of $f_{++}^{(2)}$, each with the cut on every line, evaluated exactly at rational momenta. The last column records whether the standard-gauge sum equals the naive covariant completion of the raw output of order $g^2$.}",
           "\\label{tab:pairs-covd}", "\\end{table}"]
    return "\n".join(out)


def build():
    s = (TEX / "allpairs_template.tex").read_text()
    for extra in ("allpairs_template2.tex", "allpairs_template3.tex"):
        if (TEX / extra).exists():
            s += "\n" + (TEX / extra).read_text()
    def repl(m):
        kind, spec = m.group(1), m.group(2)
        return {"TABLE2": table2, "TABLE1": table1, "ATLAS": atlas, "RAWDECOMP": rawdecomp}[kind](spec)
    s = re.sub(r"%%(TABLE2|TABLE1|ATLAS|RAWDECOMP):(.*?)%%", repl, s, flags=re.S)
    s = s.replace("%%TRANSPORT%%", transport_table()).replace("%%DERIV%%", deriv_table()).replace("%%CT%%", ct_table()).replace("%%COVD%%", covd_table())
    s = s.replace(r"\dot{1}", r"\dot{+}").replace(r"\dot{2}", r"\dot{-}")   # article convention: dotted index values +, -
    (TEX / "allpairs_section.tex").write_text(s)
    print("written", len(s), "chars")


if __name__ == "__main__":
    build()
