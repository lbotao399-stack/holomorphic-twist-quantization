#!/usr/bin/env python3
"""Stage 34 / abelian: LaTeX tables for abelian_computation.tex from out/analysis.json, out/article_compare.json,
out/dictionary.json.  Writes abelian_tables.tex and out/summary.json."""
from pathlib import Path
import json
import sympy as sp

import ab_analysis as AA

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
A = json.load(open(OUT / "analysis.json"))
C = json.load(open(OUT / "article_compare.json"))
D = json.load(open(OUT / "dictionary.json"))
LET = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar\phi", "be": r"\hat\psi_+"}
TYPE = {}
import ab_dictionary as AD  # noqa: E402
for k, (nt, nc, nw) in AD.COUNTS.items():
    TYPE[k] = "gauge line" if nc else ("$\\Wb$ vertex" if nw else "matter line")


def tex(x):
    return sp.latex(sp.nsimplify(sp.sympify(x)))


rows = []
summ = {"pairs": {}, "models": {}}
for key, v in C["per pair and channel"].items():
    X, Y, E1, E2 = key.split()
    lam = v["lambda (engine = lambda * article * EPSBC)"]
    rec = {"lambda": lam, "consistent": v["one constant fits all configurations and models"],
           "rows": v["rows"], "nonzero": v["nonzero rows"], "models": v["models"]}
    summ["pairs"][key] = rec
    if isinstance(lam, str) and lam not in ("article and engine zero", "MISMATCH"):
        rows.append((X, Y, E1, E2, lam, TYPE.get((X, Y, E1, E2), ""), v["rows"], v["nonzero rows"], ",".join(v["models"])))
allpairs = {}
for m in AA.MODELS:
    for k, r in A["(A) model totals and checks"][m].items():
        X, Y, cfg = k.split()
        allpairs.setdefault((X, Y), []).append(bool(r["s_1 class G0 (units 1/16pi^2, engine letters)"]))
zero_pairs = sorted(p for p, v in allpairs.items() if not any(v))
summ_zero = {" ".join(p): len(allpairs[p]) for p in zero_pairs}
for m in AA.MODELS:
    tab = A["(A) model totals and checks"][m]
    summ["models"][m] = {"runs": len(tab), "all checks pass": A["(A) model totals and checks"][m + " all checks pass"],
                         "nonzero classes": sum(1 for r in tab.values() if r["s_1 class G0 (units 1/16pi^2, engine letters)"])}
summ["all (pair, channel) consistent with one lambda"] = C["all (pair, channel) consistent"]
summ["dictionary"] = {k: v for k, v in D.items() if k != "equations used"}
summ["pairs identically zero (model-config rows)"] = summ_zero
summ["colour locality"] = A["(B) all local"]
summ["W decouples (no y in any class)"] = A["(A') chiral superpotential W decouples: no y in any class"]
(OUT / "summary.json").write_text(json.dumps(summ, indent=1, default=str) + "\n")

L = []
L.append(r"\begin{table}[H]\centering\footnotesize\renewcommand{\arraystretch}{1.2}")
L.append(r"\begin{tabular}{@{}llllrl@{}}\toprule")
L.append(r"\textbf{Pair} & \textbf{Output at $(p_1, p_2)$} & \textbf{Internal line} & $\lambda$ & \textbf{rows (nonzero)} & \textbf{models} \\ \midrule")
for X, Y, E1, E2, lam, typ, n, nz, models in sorted(rows):
    L.append(f"${LET[X]}\\,{LET[Y]}$ & ${LET[E1]}\\,{LET[E2]}$ & {typ} & ${tex(lam)}$ & {n} ({nz}) & {models.replace('full2', 'gl(2)').replace('full3', 'gl(3)').replace('su2u1', 'su(2)+u(1)').replace('u1sq', 'u(1)\\textsuperscript{2}').replace('u1', 'u(1)')} \\\\")
L.append(r"\bottomrule\end{tabular}")
L.append(r"\caption{Heat-kernel class of $s_1$ on the single attachment $\mathcal{X}(k_1)\mathcal{Y}(-k_3)$ in $\Qstd$, compared with the printed kernel~\eqref{eq:all-16-general} evaluated with the colour tensors of each model's gauge algebra: engine class $= \lambda\times(\text{printed term})\times(p_{1,+\dot 1}p_{2,+\dot 2} - p_{1,+\dot 2}p_{2,+\dot 1})$ with one $\lambda$ per row of this table across all configurations and all models (units $1/16\pi^2$, engine letters). The pairs " +
         ", ".join(f"$({LET[a]},{LET[b]})$" for a, b in zero_pairs) + r" vanish in every model and configuration, as printed.}")
L.append(r"\label{ab:tab-lambda}")
L.append(r"\end{table}")
L.append("")
L.append(r"\begin{table}[H]\centering\footnotesize\renewcommand{\arraystretch}{1.2}")
L.append(r"\begin{tabular}{@{}lrrc@{}}\toprule")
L.append(r"\textbf{Model} & \textbf{runs} & \textbf{nonzero} & \textbf{checks (A)} \\ \midrule")
names = {"full2": r"$\mathfrak{gl}(2)$", "u1": r"$\mathfrak{u}(1)\oplus\mathfrak{u}(1)_{\mathrm{tr}}$ (charges $\pm1$, two singlets)",
         "full3": r"$\mathfrak{gl}(3)$", "su2u1": r"$\mathfrak{su}(2)\oplus\mathfrak{u}(1)\oplus\mathfrak{u}(1)_{\mathrm{tr}}$",
         "u1sq": r"$\mathfrak{u}(1)^2\oplus\mathfrak{u}(1)_{\mathrm{tr}}$ (kinetic mixing: Cartan matrix of $\mathfrak{sl}(3)$)"}
for m, s in summ["models"].items():
    if s["runs"]:
        L.append(f"{names[m]} & {s['runs']} & {s['nonzero classes']} & {'yes' if s['all checks pass'] else 'NO'} \\\\")
L.append(r"\bottomrule\end{tabular}")
L.append(r"\caption{Consistency of the reductive truncations over every letter pair and configuration of each model: number of (pair, configuration) runs valid for the model, number with a nonzero class, and the checks (A): class in $\Qstd$ equal to the class in $\Qsplit$ (where both were run), no $\log\frac32$ in the class, no $\frac{1}{\eps}$ in the raw output, quartic and $2\to1$ bubbles zero.}")
L.append(r"\label{ab:tab-checks}")
L.append(r"\end{table}")
(HERE / "abelian_tables.tex").write_text("\n".join(L) + "\n")
print(json.dumps({k: v for k, v in summ.items() if k != "pairs"}, indent=1, default=str))
