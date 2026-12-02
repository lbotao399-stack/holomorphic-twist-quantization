#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- per-graph Q_std / Q_split weight tables from out/pairs/*.json (LaTeX rows for the fragment
and Markdown for the README).  A weight w is class(graph)/line of 1/4 K_hol (eq:all-16-general) with
L = log(3/2); every line's weights sum to 1 and the L-parts to 0.
"""
import json, sys
from pathlib import Path
import sympy as sp
HERE = Path(__file__).resolve().parent
TEX = {"c": r"\ghc", "cd": r"\ghc^\ddagger", "cp": r"\ghc'", "D": "D", "Dd": r"D^\ddagger", "V": "V",
       "Vd": r"V^\ddagger", "lam+": r"\lambda_+", "lam-": r"\lambda_-", "lam+d": r"\lambda^{\ddagger+}",
       "lam-d": r"\lambda^{\ddagger-}", "lb": r"\bar{\lambda}", "lbd": r"\bar{\lambda}^\ddagger", "phi": r"\phi",
       "phid": r"\phi^\ddagger", "phib": r"\bar{\phi}", "phibd": r"\bar{\phi}^\ddagger", "psib": r"\bar{\psi}",
       "psibd": r"\bar{\psi}^\ddagger", "psi+": r"\psi_+", "psi+d": r"\psi^{\ddagger+}", "psi-": r"\psi_-",
       "psi-d": r"\psi^{\ddagger-}", "Fb": r"\bar{F}", "Fbd": r"\bar{F}^\ddagger", "F": "F", "Fd": r"F^\ddagger"}
VTX = {"VVV": "VVV", "lbVlam": r"\bar{\lambda}V\lambda", "phibVphi": r"\bar{\phi}V\phi", "psibVpsi": r"\bar{\psi}V\psi",
       "Yuk_phiblampsi": r"\bar{\phi}\lambda\psi", "Yuk_psiblbphi": r"\bar{\psi}\bar{\lambda}\phi", "Dphibphi": r"D\bar{\phi}\phi",
       "W_Fphiphi": r"WF\phi\phi", "W_phipsipsi": r"W\phi\psi\psi", "Wb_Fbphibphib": r"\Wb\bar{F}\bar{\phi}\bar{\phi}",
       "Wb_phibpsibpsib": r"\Wb\bar{\phi}\bar{\psi}\bar{\psi}", "BV_VcVd": r"V\ghc V^\ddagger",
       "BV_VVlamd": r"VV\lambda^\ddagger", "BV_clamlamd": r"\ghc\lambda\lambda^\ddagger", "BV_clblbd": r"\ghc\bar{\lambda}\bar{\lambda}^\ddagger",
       "BV_VlbDd": r"V\bar{\lambda}D^\ddagger", "BV_cDDd": r"\ghc DD^\ddagger", "BV_cccd": r"\ghc\ghc\ghc^\ddagger",
       "BV_cphiphid": r"\ghc\phi\phi^\ddagger", "BV_cpsipsid": r"\ghc\psi\psi^\ddagger", "BV_cFFd": r"\ghc FF^\ddagger",
       "BV_cphibphibd": r"\ghc\bar{\phi}\bar{\phi}^\ddagger", "BV_Vphibpsibd": r"V\bar{\phi}\bar{\psi}^\ddagger",
       "BV_cpsibpsibd": r"\ghc\bar{\psi}\bar{\psi}^\ddagger", "BV_VpsibFbd": r"V\bar{\psi}\bar{F}^\ddagger",
       "BV_lamphibFbd": r"\lambda_-\bar{\phi}\bar{F}^\ddagger", "BV_cFbFbd": r"\ghc\bar{F}\bar{F}^\ddagger"}
L = sp.Symbol("L")


def wtex(s):
    if s in ("0", None):
        return "0"
    e = sp.sympify(s)
    r, l = sp.nsimplify(e.subs(L, 0)), sp.nsimplify(sp.expand(e).coeff(L))
    parts = []
    if r != 0:
        parts.append(sp.latex(r))
    if l != 0:
        lt = sp.latex(l)
        parts.append(("+" if not lt.startswith("-") and parts else "") + (lt if l not in (1, -1) else ("-" if l == -1 else "")) + r"\log\tfrac{3}{2}")
    return "".join(parts) if parts else "0"


def rows(pair, gauge):
    d = json.loads((HERE / "out" / "pairs" / f"{pair[0]}__{pair[1]}.json").read_text())
    fam, key = ("t", "Q_std_weights") if gauge == "std" else ("tp", "Q_split_weights")
    lines = d["Khol_lines (order of the weight lists)"]
    out = []
    tot = [[0, 0] for _ in lines]
    for g in d["families"][fam]["graphs"]:
        ws = g.get(key)
        if ws in (None, "0") or isinstance(ws, str):
            if isinstance(ws, str) and ws != "0":
                out.append((g, None))
            continue
        if all(w == "0" for w in ws):
            continue
        out.append((g, ws))
        for i, w in enumerate(ws):
            e = sp.sympify(w)
            tot[i][0] += e.subs(L, 0)
            tot[i][1] += sp.expand(e).coeff(L)
    return lines, out, tot


def latex_table(pair, gauge):
    lines, rs, tot = rows(pair, gauge)
    hdr = " & ".join([r"cut", r"lines $\mathcal{O}I_1\,|\,I_1I_2\,|\,I_2\mathcal{O}$", "vertices $I_1, I_2$"] +
                     [f"line {i + 1}" for i in range(len(lines))])
    body = []
    for g, ws in rs:
        l = g["letters"]
        T = lambda k: "{" + TEX[k] + "}"
        cell = (f"${T(l['X'])}{T(l['V1_line1'])}\\,|\\,{T(l['V1_line2'])}{T(l['V2_line2'])}\\,|\\,"
                f"{T(l['V2_line3'])}{T(l['Y'])}$")
        vt = f"${VTX[g['vertices'][0]]},\\ {VTX[g['vertices'][1]]}$"
        wcells = [f"${wtex(w)}$" for w in ws] if ws else ["(several lines)"] * len(lines)
        body.append(" & ".join([str(g["cut_line"]), cell, vt] + wcells) + r" \\")
    sums = " & ".join(["", "", "sum"] + [f"${wtex(str(t[0] + t[1] * L))}$" for t in tot]) + r" \\"
    return hdr, body, sums, lines


def md_table(pair, gauge):
    lines, rs, tot = rows(pair, gauge)
    md = ["| cut | lines O-I1 / I1-I2 / I2-O | vertices | " + " | ".join(f"w(line {i + 1})" for i in range(len(lines))) + " |",
          "|---|---|---|" + "---|" * len(lines)]
    for g, ws in rs:
        l = g["letters"]
        md.append(f"| {g['cut_line']} | {l['X']}-{l['V1_line1']} / {l['V1_line2']}-{l['V2_line2']} / "
                  f"{l['V2_line3']}-{l['Y']} | {g['vertices'][0]}, {g['vertices'][1]} | " +
                  " | ".join(str(w) for w in (ws or ["?"] * len(lines))) + " |")
    md.append("| | | **sum** | " + " | ".join(str(sp.nsimplify(t[0] + t[1] * L)) for t in tot) + " |")
    return "\n".join(md), lines


if __name__ == "__main__":
    pairs = [("phib", "psihat"), ("c", "fhat"), ("phib", "fhat"), ("psihat", "fhat"), ("psihat", "psihat"), ("fhat", "fhat")]
    allmd = []
    alltex = {}
    for p in pairs:
        for gauge in ("std", "split"):
            md, lines = md_table(p, gauge)
            allmd.append(f"#### ({p[0]}, {p[1]}) in Q_{gauge}\nlines: " + "; ".join(lines) + "\n\n" + md + "\n")
            alltex[f"{p[0]},{p[1]},{gauge}"] = latex_table(p, gauge)
    (HERE / "out" / "graph_tables.md").write_text("\n".join(allmd))
    (HERE / "out" / "graph_tables_tex.json").write_text(json.dumps(alltex, indent=1))
    print("\n".join(allmd)[:6000])
