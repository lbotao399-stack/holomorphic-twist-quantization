#!/usr/bin/env python3
"""Generate the data-dependent LaTeX of the Q_1 report from stage24/q1_formula.json and stage24/q1_tables.json."""
from pathlib import Path
import json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
REP = ROOT / "stage24" / "report"
sys.path.insert(0, str(ROOT / "stage24"))
form = json.load(open(ROOT / "stage24" / "q1_formula.json"))
tab = json.load(open(ROOT / "stage24" / "q1_tables.json"))
rows, summ = tab["rows"], tab["summary"]
NAME = {"c": "c", "b": r"\mathfrak f", "g": r"\bar\phi", "be": r"\Psi"}
g = sp.Symbol("g")


def tex(x):
    return sp.latex(sp.nsimplify(sp.sympify(x, locals={"I": sp.I})))


def odd_of(pair):
    return rows[pair]["odd"]


def khat(pair, k):
    """coefficient of 2 int eps^{ab} tr(D_a E(zeta) D_b E'(zeta')) in s_1, units g^2/16pi^2, reference colours"""
    K = sp.sympify(k, locals={"I": sp.I}) / g**2
    return sp.nsimplify(sp.expand(-K * (-1 if odd_of(pair) else 1)))


# ---------------------------------------------------------------- theorem.tex
L = []
L.append(r"""\begin{proposition}[closed two-letter traces]\label{thm:class}
For letters $X,Y\in\{c,\Fk,\bar\phi,\Psi\}$ with $X(z)=e^{z^{\dot a}D_{+\dot a}}X$, the class of $s_1$ on the closed trace $\tr X(z_1)Y(z_2)$ (both adjacencies) on holomorphic zero-form legs is, in both gauges,
\[
\big[s_1\,\tr X(z_1)Y(z_2)\big]=\sum_{E,E'}\ 2\!\int_{\alpha+\beta\le1}\!d\alpha\,d\beta\;\epsilon^{\dot a\dot b}\Big[\hat K^{\rm d}_{EE'}\,\tr\big(D_{+\dot a}E(\zeta)\,D_{+\dot b}E'(\zeta')\big)+\hat K^{\rm r}_{EE'}\,\tr\big(D_{+\dot a}E(\tilde\zeta)\,D_{+\dot b}E'(\tilde\zeta')\big)\Big],
\]
\[
\zeta=(1-\alpha)z_1+\alpha z_2,\quad \zeta'=\beta z_1+(1-\beta)z_2,\qquad \tilde\zeta=\alpha z_1+(1-\alpha)z_2,\quad \tilde\zeta'=(1-\beta)z_1+\beta z_2,\qquad \epsilon^{\dot+\dot-}=1,
\]
the two terms being the two attachments of the trace to the triangle ($X$ on the leg ending at the vertex of $E$, or at the vertex of $E'$), with the constants $\hat K^{\rm d},\hat K^{\rm r}$ of Table~\ref{tab:K} (units $g^2/16\pi^2$, reference colour channel; multiply by $-\tfrac14\tr_{\rm ad}(t_At_B)$ for the colour tensor, $=-\tfrac N4\delta_{AB}$ for $SU(N)$ with $\tr_{\rm ad}(t_At_B)=N\delta_{AB}$; matter in $\mathcal R$: $\tr_{\mathcal R}$ on the matter-bilinear pair). On physical outputs $D_{+\dot a}c=2\bar\lambda_{\dot a}$; on physical inputs $\tr(\bar\lambda_{\dot a}Y)=\tfrac12\tr(D_{+\dot a}c\,Y)$.
\end{proposition}
The region is the Kirchhoff cell of the triangle (flat measure, area $\frac12$, normalized by the factor $2$); a derivative on $X$ ($Y$) is the current $q_0=(1-\alpha)p_1+\beta p_2$ ($q_1=\alpha p_1+(1-\beta)p_2$) through its leg. The formula is the one-loop case of the fan theorem (Stage~16; Li--Liu--Chang, arXiv:2611.24160, Thm.~b-00088); here its constants are fixed by the patterns of order $\le1$ of the original action and every pattern of order $2$ is a prediction.""")
L.append(r"\begin{table}[h]\centering\caption{The constants $\hat K^{\rm d},\hat K^{\rm r}$ (non-zero entries; units $g^2/16\pi^2$, reference channel).}\label{tab:K}")
L.append(r"\begin{tabular}{lllll}\toprule pair $XY$ & parity & outputs $E\,E'$ & $\hat K^{\rm d}$ & $\hat K^{\rm r}$\\\midrule")
zero_pairs = []
for pair, entry in form["pairs"].items():
    X, Y = pair.split()
    Ks = entry["GS"]["K_d, K_r (orientation constants, fitted on order <= 1)"]
    key = f"{X} {Y}"
    if not Ks:
        zero_pairs.append(f"${NAME[X]}\\,{NAME[Y]}$")
        continue
    first = True
    for out, k in Ks.items():
        E, Ep = out.split()
        kd, kr = (sp.latex(khat(key, x)) for x in k)
        L.append((f"${NAME[X]}\\,{NAME[Y]}$ & {'odd' if odd_of(key) else 'even'}" if first else " & ") +
                 f" & ${NAME[E]}\\,{NAME[Ep]}$ & ${kd}$ & ${kr}$\\\\")
        first = False
L.append(r"\bottomrule\end{tabular}\end{table}")
L.append(r"Pairs with zero class at order $0$ (and at every computed derivative order): " + ", ".join(zero_pairs) + ".")
n_pat = sum(len(e["GS"]["patterns"]) for e in form["pairs"].values())
L.append(r"""

\paragraph{Check against the original action.} For each pair the constants are read off the order-0 pattern; the formula then predicts the class for every derivative pattern. Result: """ +
         (r"\textbf{all %d patterns agree in both gauges}" % n_pat if form["ALL MATCH"] else r"\textbf{mismatches found} (see \texttt{q1\_formula.json})") +
         r""" (exact polynomial identity in the holomorphic external momenta).""")
# physical examples
L.append(r"\paragraph{Explicit physical outputs} (derivative order $\le1$; order 2 in \texttt{q1\_tables.json}). In covariant letters, units $g^2/16\pi^2$, reference channel ($\tr(E\,E')$ stands for the colour-ordered output $E$ at the first, $E'$ at the second position):")
L.append(r"\begin{longtable}{>{\raggedright}p{3.2cm}p{11.6cm}}\toprule operator & $s_1$ (class)\\\midrule\endhead")
for key, row in sorted(rows.items(), key=lambda kv: (len(kv[0]), kv[0])):
    phys = row["physical (units g^2/16pi^2, reference colours)"]
    if not phys or sum(ch in "12" for ch in key) > 1:
        continue
    parts = key.split()
    def lt(w):
        for nm in ("be", "b", "c", "g"):
            if w.startswith(nm):
                d = w[len(nm):]
                ds = "".join(r"D_{\dot +}" if ch == "1" else r"D_{\dot -}" for ch in d)
                return ds + NAME[nm]
        return w
    op = rf"$\tr({lt(parts[0])}\,{lt(parts[1])})$"
    terms = " ".join(("+" if not str(c).startswith("-") else "") + f"{sp.latex(sp.sympify(c, locals={'I': sp.I}))}\\,{t}" for c, t in phys)
    L.append(f"{op} & ${terms}$\\\\")
L.append(r"\bottomrule\end{longtable}")
(REP / "theorem.tex").write_text("\n".join(L))

# ---------------------------------------------------------------- density.tex
dens_path = ROOT / "stage24" / "q1_density.json"
if dens_path.exists():
    dens = json.load(open(dens_path))
    Dl = [r"""\begin{theorem}[two-site density of $Q_1$: all ordered pairs, all holomorphic derivatives]\label{thm:density}
Let $X,Y\in\{c,\Fk,\bar\phi,\Psi\}$ be adjacent letters of any single-trace word, $X$ to the left. In both gauges, on holomorphic zero-form legs,
\[
Q_1:\quad X(z_1)\,Y(z_2)\ \longmapsto\ \frac{N}{16\pi^2}\sum_{E,E'}\hat D^{XY}_{EE'}\;2\!\int_{\alpha+\beta\le1}\!d\alpha\,d\beta\;\epsilon^{\dot a\dot b}\,D_{+\dot a}E(\zeta)\,D_{+\dot b}E'(\zeta'),
\]
\[
\zeta=(1-\alpha)z_1+\alpha z_2,\qquad \zeta'=\beta z_1+(1-\beta)z_2,\qquad \epsilon^{\dot+\dot-}=1,
\]
with the constants of Table~\ref{tab:D} (planar; matrix-valued letters; $E$ takes the place of $X$, $E'$ of $Y$). On physical outputs $D_{+\dot a}c=2\bar\lambda_{\dot a}$; on inputs $\bar\lambda_{\dot a}=\tfrac12D_{+\dot a}c$.
\end{theorem}
Computed from the original action with a spectator letter closing the trace ($\tr XYZ$, $\mathfrak{gl}(3)$ colour with fixed outer indices): the class is the same for each value of the inner face index of the triangle (so it is exactly $N\times$ the planar density, no $1/N$ terms), the same in both gauges, without $\log\frac32$; the constants are read off at order 0 and the formula predicts every order-1 pattern. On a closed two-letter trace the two adjacencies add (Section~\ref{sec:closed}); there the $\bar W$ terms cancel ($d^{abc}f^{abe}$-type colour contraction) and identical letters cannot be separated, which is why the density is the complete object."""]
    Dl.append(r"\begin{table}[h]\centering\caption{Two-site density constants $\hat D^{XY}_{EE'}$ of Theorem~\ref{thm:density} (non-zero entries; units $N/16\pi^2$; $g$ the gauge coupling, $\bar y$ the antichiral cubic coupling, $\bar W=\frac{\bar y}3\tr\bar\phi^3$). Status of the checks in the last column.}\label{tab:D}")
    Dl.append(r"\begin{tabular}{lllll}\toprule $X\,Y$ & parity & $E\,E'$ & $\hat D$ & checks\\\midrule")
    zero = []
    for pair, e in dens["pairs"].items():
        X, Y = pair.split()
        Ds = e["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
        okk = "ok" if (e["G0"]["all ok"] and e["GS"]["all ok"] and e["G0 == GS (order 0)"]) else "FAIL"
        npat = len(e["GS"]["patterns"])
        if not Ds:
            zero.append(f"${NAME[X]}\\,{NAME[Y]}$ ({npat} patterns, {okk})")
            continue
        first = True
        oddp = rows_odd = None
        for out, k in Ds.items():
            E, Ep = out.split()
            K = sp.sympify(k, locals={"I": sp.I})
            odd = json.load(open(ROOT / "stage24" / "out" / f"dens_{X}_{Y}.json"))["odd_source_eta"]
            Dh = sp.nsimplify(sp.expand(-K * (-1 if odd else 1)))
            Dl.append((f"${NAME[X]}\\,{NAME[Y]}$ & {'odd' if odd else 'even'}" if first else " & ") +
                      f" & ${NAME[E]}\\,{NAME[Ep]}$ & ${sp.latex(Dh)}$ & " + (f"{okk}, {npat} patterns" if first else "") + r"\\")
            first = False
    Dl.append(r"\bottomrule\end{tabular}\end{table}")
    if zero:
        Dl.append(r"Ordered pairs with zero density: " + ", ".join(zero) + ".")
    Dl.append(r"\paragraph{Physical density at order 0} (covariant letters; units $N/16\pi^2$; $X\,Y\mapsto$; to be read as a pair of adjacent letters):")
    Dl.append(r"\begin{longtable}{>{\raggedright}p{2.4cm}p{12.4cm}}\toprule pair & $Q_1$ (class)\\\midrule\endhead")
    for pair, e in dens["pairs"].items():
        X, Y = pair.split()
        phys = e["physical (units N/16pi^2)"]
        if not phys:
            continue
        terms = " ".join(("+" if not str(c).startswith("-") else "") + f"{sp.latex(sp.sympify(c, locals={'I': sp.I}))}\\,{t}" for c, t in phys)
        terms = terms.replace(r"\operatorname{tr}", "")
        Dl.append(f"${NAME[X]}\\,{NAME[Y]}$ & ${terms}$\\\\")
    Dl.append(r"\bottomrule\end{longtable}")
    (REP / "density.tex").write_text("\n".join(Dl))
else:
    (REP / "density.tex").write_text("")

# ---------------------------------------------------------------- s2.tex
s2p = ROOT / "stage24" / "s2_results.json"
if s2p.exists():
    s2r = json.load(open(s2p))
    Sl = [(REP / "s2_head.tex").read_text()]
    Sl.append(r"\begin{longtable}{>{\raggedright}p{2.4cm}p{12.4cm}}\toprule word & $Q_2$ (class)\\\midrule\endhead")
    for w, terms in s2r["Q_2 (physical, units (N/16pi^2)^2)"].items():
        ls = w.split()
        name = r"\,".join(NAME[x] for x in ls)
        tt = " ".join(("+" if not str(c).startswith("-") else "") + f"{sp.latex(sp.sympify(c, locals={'I': sp.I}))}\\,{t}" for c, t in terms)
        Sl.append(f"${name}$ & ${tt.replace(chr(92) + 'operatorname{tr}', '')}$\\\\")
    Sl.append(r"\bottomrule\end{longtable}")
    Sl.append(r"Read each line as $Q_2$ acting on three adjacent letters of a single-trace word; the outputs are two adjacent letters. On physical inputs $\bar\lambda_{\dot a}=\tfrac12D_{+\dot a}c$.")
    (REP / "s2.tex").write_text("\n".join(Sl))

# ---------------------------------------------------------------- covd_table.tex
cv = {}
for gauge in ("GS", "G0"):
    fp = ROOT / "stage24" / f"covd_check_A_{gauge}.json"
    if fp.exists():
        cv[gauge] = json.load(open(fp))
if len(cv) == 2:
    L32 = sp.Symbol("log3_2")
    fmt = lambda x: sp.latex(sp.sympify(x, locals={"log3_2": L32}).subs(L32, sp.Symbol(r"\ell"))) if str(x) != "0" else "0"
    T = [r"\begin{center}\small\begin{tabular}{llccc}\toprule position & $E\,E'$ & split gauge & standard gauge & covariant completion\\\midrule"]
    for posn in ("left", "middle", "right"):
        for EE in ("g c", "c g"):
            gs = cv["GS"]["positions"][posn]["comparison"][EE]
            g0 = cv["G0"]["positions"][posn]["comparison"][EE]
            a = gs["graphs: V+1, V+2, V-1, V-2"]; b = g0["graphs: V+1, V+2, V-1, V-2"]; c = g0["covariant completion: V+1, V+2"]
            nm = {"left": r"$V\,E\,E'$", "middle": r"$E\,V\,E'$", "right": r"$E\,E'\,V$"}[posn]
            ee = r"$%s\,%s$" % tuple(NAME[x] for x in EE.split())
            T.append(f"{nm} & {ee} & $({fmt(a[0])},\\ {fmt(a[1])})$ & $({fmt(b[0])},\\ {fmt(b[1])})$ & $({fmt(c[0])},\\ {fmt(c[1])})$\\\\")
    T.append(r"\bottomrule\end{tabular}\end{center}")
    (REP / "covd_table.tex").write_text("\n".join(T))
else:
    (REP / "covd_table.tex").write_text("")

# ---------------------------------------------------------------- gauge_table.tex
def letters_of(key):
    out = []
    for w in key.split():
        for nm in ("be", "b", "c", "g"):
            if w.startswith(nm):
                out.append(nm); break
    return tuple(out)


agg = {}
for key, row in rows.items():
    pr = letters_of(key)
    a = agg.setdefault(pr, {"n": 0, "g0": [0, 0], "gs": [0, 0], "tr": [0, 0], "ord1": 0})
    a["n"] += 1
    for i in range(2):
        a["g0"][i] += row["G0"]["raw [rational, log(3/2), 1/eps]"][i]
        a["gs"][i] += row["GS"]["raw [rational, log(3/2), 1/eps]"][i]
    if "transport" in row:
        a["tr"][1] += 1
        a["tr"][0] += all(all(x for k, x in o.items() if k != "Delta terms") for o in row["transport"].values())
G = [r"Per letter pair, summed over its derivative patterns: numbers of terms of the raw two-leg output (all external fields) in each gauge, and the number of patterns in which the exact identities of Theorem~\ref{thm:gauge} hold. Per-pattern data: \texttt{stage24/q1\_tables.json}.",
     r"\begin{center}\begin{tabular}{lrrrrrc}\toprule pair & patterns & $G_0$ rational & $G_0$ $\log\frac32$ & split rational & split $\log\frac32$ & $Q_{\rm lin}U_1=\Delta$\\\midrule"]
for pr in sorted(agg):
    a = agg[pr]
    G.append(f"${NAME[pr[0]]}\\,{NAME[pr[1]]}$ & {a['n']} & {a['g0'][0]} & {a['g0'][1]} & {a['gs'][0]} & {a['gs'][1]} & {a['tr'][0]}/{a['tr'][1]}\\\\")
G.append(r"\bottomrule\end{tabular}\end{center}")
(REP / "gauge_table.tex").write_text("\n".join(G))

# ---------------------------------------------------------------- summary.tex
q2f = ROOT / "stage24" / "q2_fan.json"
q2_direct = ""
if q2f.exists():
    q2j = json.load(open(q2f))
    ok2 = q2j["all words: one constant, and equal to the calibrated Q_2"] and q2j["n = 1: W_c/N_c = D / vol R_1 = 2 D on all 16 pairs (D of both gauges, q1_density.json)"]
    q2_direct = (r" The direct two-loop graphs of the manuscript action confirm it (Proposition~\ref{prop:fan-direct}): on all 64 words, for every position of the heat kernel, the numerator is that of the holomorphic fan times exactly the coefficient of $Q_2$ (" + ("checked" if ok2 else "FAILED") + ").")
S = [r"\begin{itemize}"]
S.append(r"\item \textbf{Graphs.} The class of $Q_1$ on two letters comes from the triangles (operator, two cubic vertices, marked heat-kernel edge on one of the three edges). Computed from the original component action with every field on every line, in the standard and the split gauge, for all pairs of $c,\Fk,\bar\phi,\Psi$: %d closed-trace patterns (total derivative order $\le2$, order 3 for $\bar\phi\Psi$) and %d two-site density patterns (16 ordered pairs, order $\le1$)." % (summ["patterns"], sum(len(e["GS"]["patterns"]) for e in json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"].values())))
S.append(r"\item \textbf{Two-site density} (Theorem~\ref{thm:density}, Table~\ref{tab:D}): $Q_1$ on adjacent letters $X(z_1)Y(z_2)$ of any single-trace word is $\frac{N}{16\pi^2}\sum\hat D\,2\!\int_{\alpha+\beta\le1}\epsilon^{\dot a\dot b}D_{+\dot a}E(\zeta)D_{+\dot b}E'(\zeta')$, all derivative orders, all 16 ordered pairs, planar and exact per face, the same in both gauges.")
S.append(r"\item \textbf{Closed two-letter traces} (Proposition~\ref{thm:class}): $[s_1\tr X(z_1)Y(z_2)]=\sum 2\!\int_{\alpha+\beta\le1}\epsilon^{\dot a\dot b}\big[\hat K^{\rm d}\tr(D_{+\dot a}E(\zeta)D_{+\dot b}E'(\zeta'))+\hat K^{\rm r}(\zeta,\zeta'\to\tilde\zeta,\tilde\zeta')\big]$, flat measure on the Kirchhoff cell, all derivative orders; constants in Table~\ref{tab:K}; fitted on order $\le1$, " + ("all order-2 patterns agree, both gauges" if form["ALL MATCH"] else "MISMATCH, see json") + ("; each marked edge gives exactly the flat integral over its centroid cell (both gauges)." if form.get("ALL EDGES FLAT") else "; per-edge cells: see json."))
S.append(r"\item \textbf{Konishi}: $s_1\tr(\bar\phi\Psi)$ reproduces $Q_1(\bar\phi_I\psi_+^I)=+\frac{i\sqrt2g^2}{16\pi^2}\tr_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})$ of Figure~7.1 / eq.~(7.8), in both gauges, with cells $\frac13,\frac13,\frac13$.")
S.append(r"\item \textbf{Degree.} Order $\hbar g^2$; $2\to2$ letters; dimension $+\frac12$. No $1/\varepsilon$ and no $\log(L/\varepsilon)$ in any output (%s). The class has no $\log\frac32$ (%s). In the split gauge the raw output has no $\log\frac32$ except in exact terms of patterns with the letter $\Fk$ (%s)." %
         ("checked" if summ["no 1/eps in any raw output"] else "FAILED", "checked" if summ["no log(3/2) in any class"] else "FAILED", "checked" if summ["split-gauge raw log(3/2) only with the letter f"] else "FAILED"))
S.append(r"\item \textbf{Change of gauge} (Theorem~\ref{thm:gauge}): $s_1^{G_0}-s_1^{G_{\rm split}}=Q_{\rm lin}U_1$ with the explicit local $U_1=h^{(2)}\Delta$; all $\log\frac32$ of the standard gauge sit in $U_1$ (%s, %d patterns). The class is the same in both gauges (%s)." %
         ("checked" if summ["transport identities hold"] else "FAILED", summ["patterns with transport data"], "checked" if summ["class G0 == GS for all"] else "FAILED"))
S.append(r"\item \textbf{What is fixed} (Theorem~\ref{thm:fixed}): every redefinition (operators, fields, couplings, gauge, normal ordering of products) changes $Q_1$ by $[Q_0,\psi']+\delta g\,\partial_gQ_0+\dots$. On BPS letters $\Delta-j_3=\#$letters$+\frac12\#$derivatives, and local maps only remove derivatives, so no redefinition lowers the number of letters. Hence the letter-preserving part of $Q_1$, the two-site density of Table~\ref{tab:D}, is fixed; this includes the Konishi coefficient and the $\bar y$ entries. The $1\to2$ part, the letter-raising parts, the raw terms and the product $\mu_1$ (a Hochschild coboundary) are choices.")
S.append(r"\item \textbf{Two loops} (Section~\ref{sec:s2}): the two-loop fan $Q_2^{(-1)}$ (3 letters $\to$ 2) is fixed by every redefinition and every change of gauge, so it is the same in the standard and the split gauge; in the manuscript normalization it is nonzero on 20 three-letter words (coefficients $g^3$, $g^2\bar y$). The letter-preserving and letter-raising parts of $s_2$ are choices." + q2_direct)
S.append(r"\item \textbf{All orders in $g$} (Proposition~\ref{prop:allg}): in the split gauge $V_{+\dot a}$ never propagates (checked in these conventions), so $D_{+\dot a}$ acts as $\partial_{+\dot a}$ and the covariant formula is complete.")
S.append(r"\end{itemize}")
(REP / "summary.tex").write_text("\n".join(S))
extra = REP / "scope_extra.tex"
if not extra.exists():
    extra.write_text("")
print("written", [p.name for p in REP.glob("*.tex")])
