#!/usr/bin/env python3
"""Audit item Ch6-1: the open-index Konishi operator O_I^J = phibar_I psihat_+^J across the covariant family.

Input: the open-colour runs of cr_sigma.py (gl(2) with R = 2 + 2bar + 1 in gl(3); O_I^J = phibar_{I2} psihat_{2J}):
  out/opsig_g_be_matter_open<IJ>_out<KL>.json     operator graphs, outputs phibar_{K2}(p1) psihat_{2L}(p2)
  out/opsig_g_be_matter_open<IJ>_gauge<CE>.json   operator graphs, outputs at gauge colours C (p1), E (p2)
  out/s0sig_g_be_matter_open<IJ>_*.json           graphs of s_0 O_I^J (two-field output)
Everything is the sigma-dependent part (graphs(sigma) - graphs(1)), exact in sigma, units g^2/16pi^2, engine (C111)
conventions; every quantity below is even in g, so it holds verbatim in C135.

Checks and results (written to out/ch61_open.json):
  1. delta A_O(O_I^J) on the output phibar_K psihat^L: the coefficient c_{IJ}^{KL}(sigma) of O_K^L; fitted to
     alpha (identity structure delta_I^K delta_L^J) from (IJ,KL) = (01,01) and beta (trace structure
     delta_I^J delta_L^K) from (00,11); (00,00) must equal alpha + beta.  The exchange tensor
     kappa^{AB} (t_A)^K_I (t_B)^J_L of gl(N) on the doublet is the trace structure (Fierz), so the prediction is
     alpha = 0, beta = 1 - sigma.
  2. no sigma-dependent 1/eps, 1/eps^2, cut graph (finite or 1/eps), one-field output, insertion graph; the graphs
     that carry sigma are the uncut V-D exchange triangles only (numerator keys listed).
  3. delta (s_0 O)^CT = 0 on the two-field output; M delta A_O = 0; so the sigma-part of eq:three-ct-div-lock on the
     two-field output reads 0 = 0 - 0 (delta {A_S, O} = 0 there: delta A_S has no conjugate of phibar, psi_+, Fbar^dd).
  4. gauge outputs (ghost and gaugino, the outputs of Theta_std): no sigma-dependence at all.
"""
import glob, json
from pathlib import Path
import sympy as sp

import sigma_engine as SE
import holo_exact as HX
from sigma_engine import E, Exact, OUT, SIG
from op_sigma import OpModes, MODES
from analysis_sigma import parse

md = OpModes(MODES)
S = md.S
ETA = {(md.eta,): Exact.const(1)}
SIGMA = sp.Symbol("sigma")


def component():
    """the engine monomials of O_K^L at the outputs: eta * phibar(p1) * psihat(p2)"""
    return S.mul(ETA, S.mul(md.letter("g", "p1", ""), md.letter("be", "p2", "")))


def ratio(A, O):
    if not A:
        return sp.Integer(0), True
    r = None
    for m, c in O.items():
        a = A.get(m)
        if a is None:
            return None, False
        q = sp.simplify(a.sym() / c.sym())
        if r is None:
            r = q
        elif sp.simplify(q - r) != 0:
            return None, False
    return sp.factor(r.subs(SIG, SIGMA) / sp.Symbol("g") ** 2), not (set(A) - set(O))


def nonempty(d, skip=("delta_A_O_log[D]", "delta_A_O_log[all]")):
    return {k: len(v) for k, v in d.items() if isinstance(v, list) and v and k.startswith(("delta", "2to1"))
            and k not in skip}


def main():
    res = {"operator": "O_I^J = phibar_{I2} psihat_{2J} (gl(2), R = 2 + 2bar + 1 in gl(3))", "op": {}, "s0": {},
           "gauge_outputs": {}}
    O = component()
    hs = HX.HoloSolver(md, ["p1", "p2"])
    coef = {}
    for p in sorted(glob.glob(str(OUT / "opsig_g_be_matter_open*_out*.json"))):
        d = json.load(open(p))
        tag = Path(p).stem.split("matter_")[1]
        A = parse(md, d["delta_A_O_log[all]"], part="any")
        A_I = parse(md, d["delta_A_O_log[I]"], part="any")
        r, only = ratio(A, O)
        MA = S.clean(hs.M(A)) if A else {}
        coef[tag] = r
        res["op"][tag] = {"delta A_O / O_K^L (units g^2/16pi^2)": str(r), "delta A_O is a multiple of O_K^L": only,
                          "insertion graphs (class I) in the log": len(A_I),
                          "other nonzero sigma-parts": nonempty(d),
                          "numerator keys": d["numerator_terms"],
                          "M delta A_O": SE.show(md, MA), "seconds": d["seconds"]}
        print(tag, res["op"][tag]["delta A_O / O_K^L (units g^2/16pi^2)"], only, nonempty(d), list(d["numerator_terms"]), flush=True)
    for p in sorted(glob.glob(str(OUT / "opsig_g_be_matter_open*_gauge*.json"))):
        d = json.load(open(p))
        tag = Path(p).stem.split("matter_")[1]
        res["gauge_outputs"][tag] = {"nonzero sigma-parts": nonempty(d, skip=()), "numerator keys": d["numerator_terms"]}
        print(tag, res["gauge_outputs"][tag], flush=True)
    for p in sorted(glob.glob(str(OUT / "s0sig_g_be_matter_open*.json"))):
        d = json.load(open(p))
        tag = Path(p).stem.split("matter_")[1]
        res["s0"][tag] = {"nonzero sigma-parts": nonempty(d, skip=()), "numerator keys": d["numerator_terms"],
                          "P monomials": d["P monomials (no insertion, summed over colours)"], "seconds": d["seconds"]}
        print("s0", tag, res["s0"][tag], flush=True)
    a = coef.get("open01_out01")
    b = coef.get("open00_out11")
    ab = coef.get("open00_out00")
    fit = {"alpha (identity structure)": str(a), "beta (trace structure)": str(b)}
    if a is not None and b is not None and ab is not None:
        fit["(00,00) = alpha + beta"] = bool(sp.simplify(ab - a - b) == 0)
        fit["prediction alpha = 0, beta = 1 - sigma"] = bool(sp.simplify(a) == 0 and sp.simplify(b - (1 - SIGMA)) == 0)
    res["tensor fit"] = fit
    print(fit)
    SE.dump(OUT / "ch61_open.json", res)
    write_table(res)


def idx(t):
    """engine colour index 0, 1 -> article index 1, 2"""
    return str(int(t) + 1)


def write_table(res):
    rows = []
    for tag, v in res["op"].items():
        ij, kl = tag.replace("open", "").split("_out")
        r = sp.sympify(v["delta A_O / O_K^L (units g^2/16pi^2)"].replace("sigma", "s")).subs(sp.Symbol("s"), SIGMA)
        cell = "0" if r == 0 else ("1 - \\sigma" if sp.simplify(r - (1 - SIGMA)) == 0 else sp.latex(sp.factor(r)))
        s0 = [k for k in res["s0"] if k.startswith(f"open{ij}_out{kl}")]
        s0c = ("0" if not res["s0"][s0[0]]["nonzero sigma-parts"] else "see data") if s0 else "--"
        other = "none" if not v["other nonzero sigma-parts"] and not v["insertion graphs (class I) in the log"] else "see data"
        rows.append(f"$\\mathcal{{O}}_{{\\mathrm{{Kon}},{idx(ij[0])}}}{{}}^{idx(ij[1])}$ & "
                    f"$\\bar{{\\phi}}_{idx(kl[0])}\\hat{{\\psi}}_+{{}}^{idx(kl[1])}$ & ${cell}$ & {other} & {s0c} \\\\")
    for tag, v in res["gauge_outputs"].items():
        ij, ce = tag.replace("open", "").split("_gauge")
        s0 = [k for k in res["s0"] if k.startswith(f"open{ij}_gauge{ce}")]
        s0c = ("0" if not res["s0"][s0[0]]["nonzero sigma-parts"] else "see data") if s0 else "--"
        other = "none" if not v["nonzero sigma-parts"] else "see data"
        rows.append(f"$\\mathcal{{O}}_{{\\mathrm{{Kon}},{idx(ij[0])}}}{{}}^{idx(ij[1])}$ & ghost and gaugino outputs, "
                    f"colours $E_{{{idx(ce[0])}{idx(ce[1])}}}, E_{{{idx(ce[2])}{idx(ce[3])}}}$ & $0$ & {other} & {s0c} \\\\")
    tex = r"""\begin{table}[H]
\centering\renewcommand{\arraystretch}{1.25}\footnotesize
\begin{tabularx}{\linewidth}{@{}l X c c c@{}}\toprule
operator & output & $\log(\eps\mu^2)$ coefficient & other graphs & $(s_0\mathcal{O})_1^{\mathrm{CT}}$ \\ \midrule
""" + "\n".join(rows) + r"""
\bottomrule\end{tabularx}
\caption{The colour-open Konishi operator on the gauge theory $\mathfrak{gl}(2)$ with $\cR = \mathbf{2} \oplus \bar{\mathbf{2}} \oplus \mathbf{1}$ (doublet components, units $\frac{g^2}{16\pi^2}$), every $\sigma$-dependent graph of Figure~\ref{fig:gf-graphs} evaluated exactly with $\sigma$ kept as a variable. Every column is the $\sigma$-dependent part. Third column: the coefficient of the output component of $\mathcal{O}_{\mathrm{Kon}}$ in $\mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},\sigma}{}^J - \mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},1}{}^J$; the prediction of~\eqref{eq:gf-open-ct} is $(1 - \sigma)\,\delta^J{}_I\,\delta^N{}_L$. Fourth column: $1/\eps$ and $1/\eps^2$ parts, cut graphs (finite and $1/\eps$), graphs with a two-point vertex of $\SsusyBV$ and outputs with one field.}
\label{tab:gf-open-konishi}
\end{table}
"""
    (Path(__file__).resolve().parent / "tab_open_konishi.tex").write_text(tex)


if __name__ == "__main__":
    main()
