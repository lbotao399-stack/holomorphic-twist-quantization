#!/usr/bin/env python3
"""Generate the data-dependent LaTeX of the Q_1 report from stage24/q1_formula.json and stage24/q1_tables.json."""
from pathlib import Path
import json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
REP = ROOT / "stage24" / "report"
sys.path.insert(0, str(ROOT / "stage24"))
import q1_analyze as QA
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

# ---------------------------------------------------------------- paths_tables.tex (Feynman rules along the paths)
fpj = ROOT / "stage24" / "feynman_paths.json"
if fpj.exists():
    fp = json.load(open(fpj))
    FN = {"V0": "V_0", "V1": "V_1", "V2": "V_2", "V3": "V_3", "lambda_+": r"\lambda_+", "lambda_-": r"\lambda_-",
          "bar_lambda_dot+": r"\bar\lambda_{\dot+}", "bar_lambda_dot-": r"\bar\lambda_{\dot-}", "D": "D", "c": "c",
          "cprime": "c'", "Bprime": "B'", "phi": r"\phi", "psi_+": r"\psi_+", "psi_-": r"\psi_-", "F": "F",
          "bar_phi": r"\bar\phi", "bar_psi_dot+": r"\bar\psi_{\dot+}", "bar_psi_dot-": r"\bar\psi_{\dot-}", "bar_F": r"\bar F"}
    def fname(n):
        base = n.replace("^ddagger", "")
        s_ = FN.get(base, base)
        if n.endswith("^ddagger"):
            s_ = s_ + r"^{\ddagger}" if "_" not in s_ else s_.replace("_", r"^{\ddagger}_", 1)
        return s_
    kp_, km_ = sp.symbols("k_p1 k_p2"), sp.symbols("k_m1 k_m2")
    KREN = {kp_[0]: sp.Symbol(r"k_{+\dot1}"), kp_[1]: sp.Symbol(r"k_{+\dot2}"), km_[0]: sp.Symbol(r"k_{-\dot1}"), km_[1]: sp.Symbol(r"k_{-\dot2}")}
    def kl(v):
        e = sp.sympify(v, locals={"I": sp.I, "k_p1": kp_[0], "k_p2": kp_[1], "k_m1": km_[0], "k_m2": km_[1]})
        return sp.latex(sp.factor(e.subs(KREN, simultaneous=True)))
    PT = []
    chk = fp["checks"]
    CHK = {"Pi^2 = Pi": r"\Pi^2=\Pi", "[M,Pi] = 0": r"[M,\Pi]=0", "H = GH": r"H=\Pi G_0\Pi", "[M,h] = 1 - Pi": r"[M,h]=1-\Pi",
           "G0 = H + X + A0": r"G_0=H+X+A_0", "GS = H + Ah": r"G_{\rm split}=H+A_h", "leg 1: G_t^2 = 0": r"G_t^2=0\ (t\in[0,1])",
           "leg 1: [M,G_t] = q^2": r"[M,G_t]=q^2\ (t\in[0,1])", "leg 2: G_t^2 = 0": r"G_t^2=0\ (t\in[1,2])",
           "leg 2: [M,G_t] = q^2": r"[M,G_t]=q^2\ (t\in[1,2])", "t': [M,G'] = q^2 - t' q^2 (1-Pi)": r"[M,G'_{t'}]=q^2-t'q^2(1-\Pi)",
           "t': G'^2 = 0": r"G_{t'}'^2=0"}
    allok = all(all(v.values()) for v in chk.values())
    PT.append(r"\paragraph{Checks of the path data} (\texttt{feynman\_paths.py}; exact, symbolic in $q$ and in the path parameter, both blocks): " +
              ", ".join(f"${CHK[k]}$" for k in chk["vector"]) + ("; all hold." if allok else "; FAILED."))
    PT.append(r"\begin{longtable}{>{$}l<{$}>{$}l<{$}>{$}l<{$}>{$}l<{$}}\toprule \text{piece} & x_a & x_b & \langle x_a(k)\,x_b(-k)\rangle\\\midrule\endhead")
    pname = {"H": r"H", "X": r"X", "A0": r"A_0", "Ah": r"A_h", "heat": r"K\ (\text{marked})"}
    for blk in ("vector", "chiral"):
        PT.append(r"\multicolumn{4}{l}{\textit{%s block}}\\" % blk)
        for pc in ("heat", "H", "X", "A0", "Ah"):
            for a, b, v in fp["line rules"][f"{blk} {pc}"]:
                PT.append(f"{pname[pc]} & {fname(a)} & {fname(b)} & {kl(v)}\\\\")
    PT.append(r"\bottomrule\end{longtable}")
    (REP / "paths_lines.tex").write_text("\n".join(PT))
    # amplitude table: Konishi triangle by pieces
    bsy, csy = sp.symbols("b0:4"), sp.symbols("c0:4")
    bp_, bm_, cp_, cm_ = sp.symbols("bp1 bp2"), sp.symbols("bm1 bm2"), sp.symbols("cp1 cp2"), sp.symbols("cm1 cm2")
    def spin_sub(V, pl, mi):
        eqs = [sp.Eq(pl[a], sum(QA.SIG[mu][0, a] * V[mu] for mu in range(4))) for a in range(2)] + \
              [sp.Eq(mi[a], sum(QA.SIG[mu][1, a] * V[mu] for mu in range(4))) for a in range(2)]
        return sp.solve(eqs, V, dict=True)[0]
    SS = {**spin_sub(bsy, bp_, bm_), **spin_sub(csy, cp_, cm_)}
    REN = {bp_[0]: sp.Symbol(r"b_{+\dot1}"), bp_[1]: sp.Symbol(r"b_{+\dot2}"), bm_[0]: sp.Symbol(r"b_{-\dot1}"), bm_[1]: sp.Symbol(r"b_{-\dot2}"),
           cp_[0]: sp.Symbol(r"c_{+\dot1}"), cp_[1]: sp.Symbol(r"c_{+\dot2}"), cm_[0]: sp.Symbol(r"c_{-\dot1}"), cm_[1]: sp.Symbol(r"c_{-\dot2}")}
    def al(v):
        e = sp.sympify(v, locals={"I": sp.I})
        e = sp.expand(e.subs(SS, simultaneous=True)).subs(REN, simultaneous=True)
        return sp.latex(sp.factor(e))
    AT = [r"\begin{longtable}{>{$}l<{$}>{$}l<{$}>{$}l<{$}p{7.6cm}}\toprule \text{marked} & \text{pieces} & E\,E' & coefficient (rational part; $\ell=\log\frac32$ part)\\\midrule\endhead"]
    for key, v in fp["Konishi triangle by pieces"].items():
        mk, pcs = key.split(" | ")
        pcs = pcs.replace("A0", "A_0").replace("Ah", "A_h").replace("e1", "e_1").replace("e2", "e_2").replace("e3", "e_3")
        first = True
        terms = {}
        for part, lab in (("raw rational", ""), ("raw log(3/2)", r"\ell")):
            for x in v[part]:
                f = [fn for fn in x["fields"] if fn != "eta"]
                kk = r"\,".join(fname(fn.split("(")[0]) + "(" + fn.split("(")[1] for fn in f)
                terms.setdefault(kk, []).append((lab, al(x["coefficient"])))
        for kk, lst in terms.items():
            coef = " + ".join((f"\\big({c}\\big){lab}" if lab else c) for lab, c in lst)
            AT.append(f"{('e_' + mk[1]) if first else ''} & {pcs.replace(', ', ',\\ ') if first else ''} & {kk} & ${coef}$\\\\")
            first = False
        AT.append(r"\midrule")
    AT.append(r"\bottomrule\end{longtable}")
    (REP / "paths_amplitudes.tex").write_text("\n".join(AT))
    fsum = fp["summary"]
    ok_cls = all(x["class independent of the path parameter"] for x in fsum.values())
    ok_num = all(x["projected numerator independent of the path parameter"] for x in fsum.values())
    cls_vals = {x["class"].get("c c") for x in fsum.values()}
    (REP / "paths_summary.tex").write_text(
        r"Along both legs of the $t$-path and along the $t'$-path, for each marked edge: the class is independent of the path parameter (%s), "
        r"the integrand on projected holomorphic legs is independent of it pointwise in $q$ (%s), and the class of each marked edge is the same "
        r"number, $%s\,\epsilon(b,c)\,c\,c$ (%s)." % ("checked" if ok_cls else "FAILED", "checked" if ok_num else "FAILED",
        "-\\tfrac{\\sqrt2 i}{12}g^2" if cls_vals == {"-sqrt(2)*I*bp1*cp2*g**2/12 + sqrt(2)*I*bp2*cp1*g**2/12"} else "(see json)",
        "one value for all 9 entries" if len(cls_vals) == 1 else "DIFFERENT VALUES"))
else:
    for nm in ("paths_lines.tex", "paths_amplitudes.tex", "paths_summary.tex"):
        (REP / nm).write_text("")

# ---------------------------------------------------------------- fanpaths_table.tex
fpa = ROOT / "stage24" / "fan_paths.json"
if fpa.exists():
    fa = json.load(open(fpa))
    LOCs = {"I": sp.I, "g": sp.Symbol("g"), "ybar": sp.Symbol("ybar")}
    T = [r"\begin{center}\refstepcounter{table}\label{tab:fanpaths}\small\begin{tabular}{p{2.9cm}lp{3.0cm}p{5.4cm}c}\toprule",
         r"word & loops & weights in $W_c/N_c$ (5 marked edges $\times$ 2 passes) & $W_c/N_c$ (coefficient of $\eta$) & $=$ direct\\\midrule"]
    for key, row in fa["linear letters"].items():
        nn, w = key.split(" ", 1)
        vals = {}
        wts = set()
        for rr in row["rows"].values():
            wts |= set(rr["weights appearing"])
            for k, v in rr["W/N"].items():
                vals[k] = v
        nm = r"\,".join(NAME[x] for x in w.split())
        vv = ", ".join(f"${NAME[k.split()[0]]}\\,{NAME[k.split()[1]]}$: ${sp.latex(sp.sympify(v, locals=LOCs))}$" for k, v in sorted(vals.items())) or "$0$"
        T.append(f"${nm}$ & {nn[2:]} & {'none' if not wts else ', '.join(sorted(wts))} & {vv} & {'yes' if row['no weight anywhere, equal to the direct constant'] else 'NO'}\\\\")
    T.append(r"\midrule")
    for key, row in fa["quadratic part of f"].items():
        w = key.split(",")[0]
        nm = r"\,".join(NAME[x] for x in w.split())
        wx = sorted({x for rr in row["rows"].values() for x in rr["weights in pass X"]})
        T.append(f"${nm}$, $\\Fk$ quadratic on the last letter & 2 & pass A: zero; pass X: only through $X$ ({len(wx)} weights) & every term has an external $V$; zero for $t\\ge1$ and along $t'$ & {'yes' if row['zero for t in [1,2] and along t' + chr(39)] and row['pass X: every term has an X weight and an external V'] else 'NO'}\\\\")
    T.append(r"\bottomrule\end{tabular}\\[2pt] Table~\thetable: the fan with a formal weight on every piece of every line (\texttt{fan\_paths.py}, \texttt{fan\_paths\_analyze.py}). ``Direct'' is the split-gauge constant of \texttt{q2\_fan.py}; at one loop the value is $2D$.\end{center}")
    (REP / "fanpaths_table.tex").write_text("\n".join(T))
else:
    (REP / "fanpaths_table.tex").write_text("")

# ---------------------------------------------------------------- qn_n3_table.tex, n5_summary.tex
qnj = ROOT / "stage24" / "qn_closed.json"
if qnj.exists():
    qn = json.load(open(qnj))
    T = [r"\begin{longtable}{>{$}l<{$}p{12.4cm}}\toprule \text{word} & $(S M S M S M S)_{EE'}$\\\midrule\endhead"]
    for w, ent in qn["Bhat_3 (all non-zero words)"].items():
        nm = r"\,".join(NAME[x] for x in w.split())
        vv = ",\\quad ".join(f"${NAME[k.split()[0]]}\\,{NAME[k.split()[1]]}$: ${sp.latex(sp.sympify(v, locals={'I': sp.I, 'g': g, 'ybar': sp.Symbol('ybar')}))}$" for k, v in ent.items())
        T.append(f"{nm} & {vv}\\\\")
    T.append(r"\bottomrule\end{longtable}")
    (REP / "qn_n3_table.tex").write_text("\n".join(T))
else:
    (REP / "qn_n3_table.tex").write_text("")
n5 = [json.load(open(f)) for f in sorted((ROOT / "stage24" / "out").glob("fan_wick_n5_*.json"))]
if n5:
    ok_same = all(x["same C for all 11 positions"] for x in n5)
    ok_b = all(x["C equals B_5 (coefficient +1)"] for x in n5)
    nz = sum(1 for x in n5 if x["C"])
    (REP / "n5_summary.tex").write_text(
        f"{len(n5)} words ({nz} with $B_5\\neq0$, {len(n5) - nz} with $B_5=0$), all eleven positions of the heat kernel: "
        f"the same $C$ for every position ({'all' if ok_same else 'NOT all'}) and $C=B_5$ ({'all' if ok_b else 'NOT all'}).")
else:
    (REP / "n5_summary.tex").write_text("(not run).")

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
S.append(r"\item \textbf{Every $Q_n$} (Section~\ref{sec:alln}): $Q_n=(N/16\pi^2)^n\sum(S_{X_0}MS_{X_1}M\cdots MS_{X_n})_{EE'}\int_{R_n}(\epsilon\,D_+\otimes D_+)^nE(\zeta)E'(\zeta')$, with $S_X$ the tree-level $Q_0$ on letters and one one-loop pairing $M$ (Theorem~\ref{thm:closed-all-n}). The letter structure is proved for every $n$ (factorization and induction, Proposition~\ref{prop:Bn}); the split-to-twisted step is proved for this action from exact certificates (Table~\ref{tab:certs}); the formula is checked against all $n=1$ densities, all direct two-loop graphs, and five-loop Wick contraction.")
S.append(r"\item \textbf{All orders in $g$} (Proposition~\ref{prop:allg}): in the split gauge $V_{+\dot a}$ never propagates (checked in these conventions), so $D_{+\dot a}$ acts as $\partial_{+\dot a}$ and the covariant formula is complete.")
S.append(r"\end{itemize}")
(REP / "summary.tex").write_text("\n".join(S))
extra = REP / "scope_extra.tex"
if not extra.exists():
    extra.write_text("")
print("written", [p.name for p in REP.glob("*.tex")])
