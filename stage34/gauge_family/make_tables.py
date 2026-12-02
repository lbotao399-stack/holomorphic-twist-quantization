#!/usr/bin/env python3
"""LaTeX tables (tab_logs.tex, tab_pairs.tex, tab_transport.tex) and out/digest.json from the analysis outputs."""
import json
import re
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
SIG = sp.Symbol("sigma")
LET = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+"}
ORDER = ["c_c", "c_g", "c_be", "c_b", "g_g", "g_be", "be_be", "b_g", "b_be", "b_b",
         "c1_c2", "c1_c", "c1_g", "c1_be", "c1_b", "g1_be", "g_be1"]


def letter(n, d):
    s = LET[n]
    if d:
        return r"\partial_{+\dot{%s}}%s" % ("+" if d == "1" else "-", s)
    return s


def tag(p):
    X, dX, Y, dY = p
    return f"{X}{dX}_{Y}{dY}"


def pair_tex(p):
    X, dX, Y, dY = p
    return f"${letter(X, dX)}\\,{letter(Y, dY)}$"


def tex_poly(s):
    e = sp.factor(sp.sympify(s, locals={"sigma": SIG}))
    return sp.latex(e).replace("\\sigma", "\\sigma")


def fmt_sigma(e):
    """write a polynomial in sigma as (1 - sigma) times a factor when possible"""
    e = sp.expand(e)
    q, r = sp.div(e, 1 - SIG, SIG)
    if r == 0:
        q = sp.factor(q)
        if q == 1:
            return r"1 - \sigma"
        if q.is_number:
            return sp.latex(q) + r"\,(1 - \sigma)"
        return r"(1 - \sigma)\," + "(" + sp.latex(sp.expand(q)) + ")"
    return sp.latex(e)


def logs_table(logs, overrides):
    rows = []
    for t in ORDER:
        r = logs.get(t)
        if r is None:
            continue
        w = r["W=Wbar=0"]
        y = r["y, ybar"]
        if w["multiplicative"]:
            n = sp.sympify(w["r(sigma)"], locals={"sigma": SIG}) if w["r(sigma)"] else 0
            g = sp.Symbol("g")
            rr = sp.expand(n / g ** 2 / 4) if n != 0 else 0
            cell = overrides.get(t + "#cell", "0" if rr == 0 else f"${fmt_sigma(rr)}$")
            struct = overrides.get(t, r"$-\mathsf{T}_{\mathcal{X}\mathcal{Y}}$" if rr != 0 else "--")
        else:
            cell, struct = overrides.get(t + "#cell", "mixing (Table~\\ref{tab:gf-mixing})"), overrides.get(t, "see text")
        same = (w["r(sigma)"] == y["r(sigma)"]) and (w["multiplicative"] == y["multiplicative"])
        rows.append(f"{pair_tex(r['pair'])} & {cell} & {struct} & {'none' if same else 'yes'} \\\\")
    body = "\n".join(rows)
    return r"""\begin{table}[H]
\centering
\renewcommand{\arraystretch}{1.25}
\footnotesize
\begin{tabular}{@{}l c c c@{}}
\toprule
pair $\mathcal{X}\mathcal{Y}$ & $r_{\mathcal{X}\mathcal{Y}}(\sigma)$ & colour tensor & extra $\sigma$-dependence from $W, \Wb$ \\
\midrule
""" + body + r"""
\bottomrule
\end{tabular}
\caption{The $\sigma$-dependent logarithm~\eqref{eq:gf-log-form} of the operator counterterm on every pair, with the exchange tensor $\mathsf{T}_{\mathcal{X}\mathcal{Y}}$ of Section~\ref{subsec:gf-logs}; on a gauge-invariant pair $-\mathsf{T}_{\mathcal{X}\mathcal{Y}} = C_2$ of the letters' representation. The $1/\eps$ parts and the outputs with one field are independent of $\sigma$ on every pair.}
\label{tab:gf-logs}
\end{table}
"""


def pairs_table(an):
    rows = []
    seen = set()
    for r in an:
        t = tag(r["pair"])
        if t in seen or r["restriction"] != "y, ybar formal":
            continue
        seen.add(t)
        c = r["checks"]
        ok = all(v for v in c.values())
        dAO = "yes" if r["delta A_O (sigma part)"] else "0"
        dAP = "yes" if r["delta A_P"] else "0"
        dAS = "yes" if r["delta {A_S, O}"] else "0"
        ds1 = "yes" if r.get("delta s_1 nonzero") else "0"
        if t == "b_b":
            ok_txt = "locks hold; closure with $s_1(s_0\\mathcal{O})$"
        else:
            ok_txt = "all hold" if ok else "see data"
        rows.append(f"{pair_tex(r['pair'])} & {dAO} & {dAS} & {dAP} & {ds1} & {ok_txt} \\\\")
    return r"""\begin{table}[H]
\centering
\renewcommand{\arraystretch}{1.2}
\footnotesize
\begin{tabular}{@{}l c c c c c@{}}
\toprule
pair & $\sigma$-part of $\mathcal{O}_1^{\mathrm{CT}}$ & of $\{S_{\mathrm{int},1}^{\mathrm{CT}}, \mathcal{O}\}_0$ & of $(s_0\mathcal{O})_1^{\mathrm{CT}}$ & of $s_1\mathcal{O}$ & checks \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\caption{Which of the four objects of Lemma~\ref{lem:composite-ct-trio} depend on $\sigma$, on the output with two fields, with $W, \Wb$ arbitrary (the entries are the same at $W = \Wb = 0$). Checks: the relation~\eqref{eq:three-ct-div-lock} at $\log\eps$ and $1/\eps$ for all $\sigma$ and for the $\sigma$-parts, closure of $s_1^\sigma\mathcal{O}$, vanishing class of $s_1^\sigma\mathcal{O} - s_1^1\mathcal{O}$ with a local primitive, and a class free of $\sigma$ and of $\log\frac{3}{2}, \log\frac{4}{3}$.}
\label{tab:gf-pairs}
\end{table}
"""


OPTEX = {"O": r"\mathcal{O}", "tr(phibar psihat) [Konishi]": r"\tr(\bar{\phi}\hat{\psi}_+)",
         "tr(phibar phibar)": r"\tr(\bar{\phi}\bar{\phi})", "tr(c c)": r"\tr(\ghc\ghc)", "tr(c fhat)": r"\tr(\ghc\fhat)",
         "tr(V_+adot d_+^adot c)": r"\tr(V_{+\dot{a}}\partial_+{}^{\dot{a}}\ghc)",
         "tr((d_+^adot V_+adot) c)": r"\tr((\partial_+{}^{\dot{a}}V_{+\dot{a}})\ghc)",
         "tr(V_+adot lbar^adot)": r"\tr(V_{+\dot{a}}\bar{\lambda}^{\dot{a}})",
         "tr(V_+adot V_+^adot)": r"\tr(V_{+\dot{a}}V_+{}^{\dot{a}})",
         "tr(V_+adot d_+^adot bar_phi)": r"\tr(V_{+\dot{a}}\partial_+{}^{\dot{a}}\bar{\phi})",
         "tr((d_+^adot V_+adot) bar_phi)": r"\tr((\partial_+{}^{\dot{a}}V_{+\dot{a}})\bar{\phi})",
         "tr(V_+adot d_+^adot psihat)": r"\tr(V_{+\dot{a}}\partial_+{}^{\dot{a}}\hat{\psi}_+)",
         "tr((d_+^adot V_+adot) psihat)": r"\tr((\partial_+{}^{\dot{a}}V_{+\dot{a}})\hat{\psi}_+)",
         "tr(V_+adot d_+^adot lambda_-^ddagger)": r"\tr(V_{+\dot{a}}\partial_+{}^{\dot{a}}\lambda_-^\ddagger)",
         "tr((d_+^adot V_+adot) lambda_-^ddagger)": r"\tr((\partial_+{}^{\dot{a}}V_{+\dot{a}})\lambda_-^\ddagger)",
         "tr(V_+adot d_+^adot c) [D1 on 1st]": r"\tr((\partial_{+\dot{+}}V_{+\dot{a}})\partial_+{}^{\dot{a}}\ghc)",
         "tr(V_+adot d_+^adot c) [D1 on 2nd]": r"\tr(V_{+\dot{a}}\partial_+{}^{\dot{a}}\partial_{+\dot{+}}\ghc)",
         "tr(V_+adot lbar^adot) [D1 on 1st]": r"\tr((\partial_{+\dot{+}}V_{+\dot{a}})\bar{\lambda}^{\dot{a}})",
         "tr(V_+adot lbar^adot) [D1 on 2nd]": r"\tr(V_{+\dot{a}}\partial_{+\dot{+}}\bar{\lambda}^{\dot{a}})",
         "tr((d_+^adot V_+adot) D1 c)": r"\tr((\partial_+{}^{\dot{a}}V_{+\dot{a}})\partial_{+\dot{+}}\ghc)",
         "tr(D1(d_+^adot V_+adot) c)": r"\tr((\partial_{+\dot{+}}\partial_+{}^{\dot{a}}V_{+\dot{a}})\ghc)",
         "tr(D1phibar psihat) [Konishi tower]": r"\tr((\partial_{+\dot{+}}\bar{\phi})\hat{\psi}_+)",
         "tr(phibar D1psihat) [Konishi tower]": r"\tr(\bar{\phi}\,\partial_{+\dot{+}}\hat{\psi}_+)"}


def optex(n):
    if n in OPTEX:
        return OPTEX[n]
    return r"\texttt{" + n.replace("_", r"\_").replace("^", r"\^{}") + "}"


def ii_tex(t):
    """the imaginary unit as the article macro"""
    return re.sub(r"(?<![\\a-zA-Z])i(?![a-zA-Z])", lambda m: "\\ii", t)


def coef_tex(x):
    e = sp.sympify(x, locals={"sigma": SIG, "g": sp.Symbol("g")})
    e = sp.factor(sp.expand(e / sp.Symbol("g") ** 2))
    return ii_tex(sp.latex(e))


def combo_tex(fit):
    """sum of coefficient * operator as one LaTeX expression with correct signs"""
    terms = []
    for n, x in fit.items():
        e = sp.sympify(x, locals={"sigma": SIG, "g": sp.Symbol("g")})
        e = sp.factor(sp.expand(e / sp.Symbol("g") ** 2))
        c = ii_tex(sp.latex(e))
        if c.startswith("-"):
            terms.append(("-", c[1:].strip(), optex(n)))
        else:
            terms.append(("+", c, optex(n)))
    out = ""
    for k, (sg, c, o) in enumerate(terms):
        c = "" if c == "1" else c
        out += (("-" if sg == "-" else "") if k == 0 else (" - " if sg == "-" else " + ")) + f"{c}\\,{o}"
    return "$" + out + "$"


def fit_tables():
    tf = {}
    for p in sorted(OUT.glob("transport_fit_*.json")):
        tf.update(json.load(open(p)))
    mix, tra = [], []
    for key, v in tf.items():
        p = key.split(":")
        p = (p + ["", "", "", ""])[:4]
        lg = v.get("logs", {}).get("y", {}).get("fit", {})
        if lg:
            terms = combo_tex(lg)
            mix.append(f"{pair_tex(p)} & {terms} \\\\")
        for part, d in v.get("U", {}).items():
            if isinstance(d, dict) and d.get("fit"):
                lab = {"rat": "rational", "log3_2": r"$\log\frac{3}{2}$", "log4_3": r"$\log\frac{4}{3}$",
                       "log2": r"$\log 2$", "log5_4": r"$\log\frac{5}{4}$"}[part]
                terms = combo_tex(d["fit"])
                tra.append(f"{pair_tex(p)} & {lab} & {terms} \\\\")
    head = lambda cols: r"\begin{table}[H]" + "\n" + r"\centering\renewcommand{\arraystretch}{1.25}\footnotesize" + "\n" + r"\begin{tabularx}{\linewidth}{@{}" + cols + r"@{}}\toprule" + "\n"
    mix_t = head("l X") + r"pair & $\sigma$-dependent logarithm $\delta A_{\mathcal{O}}$ (units $\frac{g^2}{16\pi^2}$, adjoint benchmark) \\ \midrule" + "\n" + "\n".join(mix) + "\n" + r"""\bottomrule\end{tabularx}
\caption{The $\sigma$-dependent part $\delta A_{\mathcal{O}}$ of the logarithm~\eqref{eq:gf-log-form} of $\mathcal{O}_1^{\mathrm{CT}}$ on the pairs where it is not a multiple of $\mathcal{O}$, decomposed into named two-field operators, in the normalization of the traced operators of the adjoint benchmark ($\mathfrak{gl}(2)$, where $C_2(\fg) = C_2(\cR) = T(\cR) = 4$). The multiple of $\mathcal{O}$ carries the exchange tensor of Table~\ref{tab:gf-logs}; the mixing of a pair with $\fhat$ into $\tr(\bar{\phi}\hat{\psi}_+)$ or $\tr((\partial_{+\dot{+}}\bar{\phi})\hat{\psi}_+)$ comes from the matter loop and carries $\kappa^{AB}t_At_B = C_2(\cR)$; on $\bar{\phi}\,\partial_{+\dot{+}}\hat{\psi}_+$ the second operator is the other member of the derivative tower of $\mathcal{O}_{\mathrm{Kon}}$, and the two rows of the tower add up to $4(1 - \sigma)\,\partial_{+\dot{+}}\mathcal{O}_{\mathrm{Kon}}$. Rows $\partial_{+\dot{+}}\bar{\phi}\,\hat{\psi}_+$ and $\bar{\phi}\,\partial_{+\dot{+}}\hat{\psi}_+$: gauge theory, $W = \Wb = 0$.}
\label{tab:gf-mixing}
\end{table}
"""
    tra_t = head("l l X") + r"pair & part & $U_\sigma\mathcal{O}$ (units $\frac{g^2}{16\pi^2}$, adjoint benchmark) \\ \midrule" + "\n" + "\n".join(tra) + "\n" + r"""\bottomrule\end{tabularx}
\caption{The local transport $U_\sigma\mathcal{O}$ of~\eqref{eq:gf-transport-form} and Theorem~\ref{thm:gf-transport}, $s_1^\sigma\mathcal{O} - s_1^1\mathcal{O} = (\QBV+\dsusy)U_\sigma\mathcal{O}$, symmetrized in the two output fields, on the pairs where $s_1\mathcal{O}$ depends on $\sigma$; on every other pair $U_\sigma\mathcal{O} = 0$. Each transcendental part is a primitive by itself.}
\label{tab:gf-transport}
\end{table}
"""
    return mix_t, tra_t


def main():
    logs = {tag(r["pair"]): r for r in json.load(open(OUT / "logs_table.json")) if r.get("rep", "adjoint") == "adjoint"}
    over = json.load(open(HERE / "table_overrides.json")) if (HERE / "table_overrides.json").exists() else {}
    (HERE / "tab_logs.tex").write_text(logs_table(logs, over))
    an = json.load(open(OUT / "analysis_sigma.json")) if (OUT / "analysis_sigma.json").exists() else []
    if an:
        (HERE / "tab_pairs.tex").write_text(pairs_table(an))
    mix_t, tra_t = fit_tables()
    (HERE / "tab_mixing.tex").write_text(mix_t)
    (HERE / "tab_transport.tex").write_text(tra_t)
    print((HERE / "tab_logs.tex").read_text())


if __name__ == "__main__":
    main()
