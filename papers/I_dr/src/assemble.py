#!/usr/bin/env python3
"""Assemble the section files of Paper I from templates.

A template line '%%SRC <tag> <a> <b>' is replaced by lines a..b (1-based, inclusive) of the
corresponding source file of article_rewrite/ (read only), so that every display, table and
figure copied from the extended article keeps its verified values character by character.
Afterwards the substitutions below retarget pointers that leave Paper I (companion papers,
dropped figures and remarks).
"""
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE.parent
SRC = PAPER.parent.parent / "article_rewrite"
FILES = {"ch02": "ch02_symmetry.tex", "ch03": "ch03_dr.tex", "appa": "appendix_a_conventions.tex",
         "appb": "appendix_b_two_loop.tex", "ch07b": "ch07b_two_loop.tex"}
CACHE = {k: (SRC / v).read_text(encoding="utf-8").split("\n") for k, v in FILES.items()}

GLOBAL_SUBS = [
    ('The explicit matrices also satisfy, entry by entry, the completeness relation',
     'The explicit matrices satisfy the completeness relation'),
    ('used repeatedly for the gauge-field components',
     'used for the gauge-field components'),
    ('Letters are then matrix valued, gauge-invariant words are traces of products of letters, and classes are quoted per planar single-trace colour face, with $p_1, p_2$ the incoming momenta of the two output letters.',
     'Letters are then matrix valued, words are traces of products of letters, and classes are quoted per planar colour face, with $p_1, p_2$ the incoming momenta of the output letters.'),
    (' On a plane wave $\\ee^{\\ii q_\\mu x^\\mu}$ the derivatives $(\\partial_{+\\dot{+}},\\partial_{+\\dot{-}}; \\partial_{-\\dot{+}},\\partial_{-\\dot{-}})$ act by $(k_{+\\dot{+}}, k_{+\\dot{-}}; k_{-\\dot{+}}, k_{-\\dot{-}}) = (q_0+\\ii q_3, \\ii q_1+q_2; \\ii q_1-q_2, q_0-\\ii q_3)$, that is, by $k_{a\\dot{a}} = \\ii(\\sigma^\\mu)_{a\\dot{a}}q_\\mu$.',
     ' On a plane wave $\\ee^{\\ii q_\\mu x^\\mu}$ the derivative $\\partial_{a\\dot{a}}$ acts by $k_{a\\dot{a}} = \\ii(\\sigma^\\mu)_{a\\dot{a}}q_\\mu$.'),
    (r" $\otimes$ is the operator; the crimson double-rail cut is the $d$-dimensional antibracket $\{S_d, \mathcal{O}\}_d$, the Dirac delta $\delta^{(d)}(x-y)$ ending on the hat vertex of $\{S_d, \fhat{}_A\}_d$ in~\eqref{eq:bmhv-Ef}; the purple dashed line ending in a dot is the external supersymmetry ghost $\xi$; solid arrowed lines are gauginos, coiled lines gluons, the red square is the local counterterm vertex $-T(\gamma)$ of a one-loop subgraph $\gamma$, and small arrows give the direction of the labelled momenta. (a)~Theta graph: the two arcs through the external-leg vertices carry the auxiliary mass $m$, and the middle arc $k-\ell$ is massless and free of external momentum. (b)~Figure-eight topology with the quartic gluon vertex; all lines carry the mass $m$. (c)~Counterterm graph",
     r" Line styles as in Figure~\ref{fig:bmhv-composite}; red square, the counterterm vertex $-T(\gamma)$ of a one-loop subgraph $\gamma$; small arrows, the directions of the labelled momenta. (a)~Theta graph, outer arcs of mass $m$; (b)~figure-eight graph with the quartic gluon vertex, all lines of mass $m$; (c)~counterterm graph"),
    (r"The graph classes being fixed, the proposition records the letter-lowering class. It is stated for", r"The class is stated for"),
    (r"Chapter~\ref{sec:one-loop} recovers every entry from the holomorphic twist (Proposition~\ref{prop:allentries}).",
     r"Paper~II recovers every entry from the heat-kernel regularization and the holomorphic twist (Proposition~\IIref{prop:allentries})."),
    (r"as in Proposition~\ref{prop:allentries}", r"as in Paper~II, Proposition~\IIref{prop:allentries}"),
    (r" (Lemma~\ref{lem:app-sym-split})", r""),
    (r"Appendix~\ref{app:two-loop} develops this covariantization in full.",
     r"Paper~III develops this covariantization to all loops (Proposition~\IIIref{prop:connection})."),
    (r"computed in Proposition~\ref{prop:gauge-dressing}", r"computed in Paper~II, Section~\IIref{subsec:three-leg-dressing}"),
    (r"(Remark~\ref{rem:bmhv-general})", r"(see the end of Section~\ref{sec:general})"),
    (r"the four graphs of Figure~\ref{fig:bmhv-psif-box-36} have", r"the four graphs of the box (b4) have"),
    (r"with the hat-gluon coupling of Remark~\ref{rem:bmhv-hat-gluon-variant}", r"with the hat-gluon coupling of Lemma~\ref{lem:bmhv-general}(c)"),
    (r" (Figure~\ref{fig:bmhv-nonbps-phi})", r""),
    (r"\eqref{eq:app-lift-rule}", r"\eqref{eq:bmhv-lift}"),
    (r", as Subsection~\ref{app:sym-story} predicts", r" predicted by the all-loop fan formula of Paper~III (Corollary~\IIIref{cor:physn}); since the class is computed here directly, the agreement holds without the open grading item"),
    (r" Finite counterterms and changes of representative leave the separated-point $3 \to 2$ kernel unchanged (Proposition~\ref{prop:letter-grading-invariance}(3)).", r""),
    (r"This is the two-loop fan of Proposition~\ref{prop:sn-fan}", r"This is the two-loop fan of Paper~II (Theorem~\IIref{thm:q2-general})"),
    (r"\eqref{eq:Vplus-soldering}", r"\eqref{eq:bmhv-letters}"),
    (r"\eqref{eq:dil-quantum-dim}--\eqref{eq:dil-composite-ward-expanded}", r"\eqref{eq:dil-quantum-dim}"),
    (r"in~\eqref{eq:bmhv-frontal-xi1}--\eqref{eq:bmhv-xi2-antifield-defect}", r"in Section~\ref{subsec:bmhv-frontal-qme}"),
    (r" The gauge-covariant derivative $\nabla_\mu$ is distinct from the flat scalar Laplacian $-\nabla^2 := -\delta^{\mu\nu}\partial_\mu\partial_\nu$, which carries no gauge field.", r""),
    (r"The second relation follows from the first by $(\bar{\sigma}_\mu)^{\dot{b}b} = \varepsilon^{\dot{b}\dot{c}}\varepsilon^{bd}(\sigma_\mu)_{d\dot{c}}$ together with $\varepsilon_{ad}\varepsilon^{bd} = -\delta_a{}^b$ and $\varepsilon_{\dot{a}\dot{c}}\varepsilon^{\dot{b}\dot{c}} = -\delta_{\dot{a}}{}^{\dot{b}}$. At $a = b = +$ it gives", r"At $a = b = +$ the second relation gives"),
    (r"requiring~\eqref{eq:bmhv-stot-frontal-expand}--\eqref{eq:bmhv-xi2-antifield-defect} to vanish", r"requiring the one-loop master equation of Section~\ref{subsec:bmhv-frontal-qme} to hold"),
    (r"s_1\big(s_0\mathcal{W}_{\dot{a}}\big) = \{\delta S_1, s_0\mathcal{W}_{\dot{a}}\} = 0.", r"s_1\big(s_0\mathcal{W}_{\dot{a}}\big) = \{\delta S_1, s_0\mathcal{W}_{\dot{a}}\} = 0,"),
    (r"\label{fig:bmhv-matter-pure}", r"\label{fig:bmhv-matter-pure}\label{fig:konishi-combined}"),
    (r" and Table~\ref{tab:bmhv-classes}", r""),
    (r"(Proposition~\ref{prop:bmhv-glue-explicit})", r"(Section~\ref{subsec:bmhv-g3-explicit})"),
    (r"in Proposition~\ref{prop:bmhv-glue-explicit}(3)", r"in Section~\ref{subsec:bmhv-g3-explicit}"),
    (r" and Table~\ref{tab:bmhv-extV}", r""),
    (r"evaluated in~\eqref{eq:bmhv-deriv-integrand}--\eqref{eq:bmhv-deriv-box}", r"evaluated in~\eqref{eq:bmhv-deriv-gg}--\eqref{eq:bmhv-deriv-box}"),
    (r" and $\mathcal{O}_1 = 0$ (Figure~\ref{fig:bmhv-nonbps}):", r" and $\mathcal{O}_1 = 0$:"),
    (r"the $\mathcal{O}(\xi^2)$ box of Figure~\ref{fig:bmhv-nonbps}(b) gives", r"the $\mathcal{O}(\xi^2)$ box of $S_{\lambda\ghc'}$ and $\Delta_0$ gives"),
    (r"On $\lambda_+{}^A$ (Figure~\ref{fig:bmhv-nonbps}(a)),", r"On $\lambda_+{}^A$,"),
    (r"Summing the two orientations of Figure~\ref{fig:bmhv-nonbps}(b)", r"Summing the two orientations of this box"),
    (r"; all contributing graphs are drawn in Figure~\ref{fig:sym-brst-ward}", r""),
    (r"carrying the cut~\eqref{eq:dil-one-loop-cut}", r"carrying the cut"),
    (r"the tree-level counterterm bracket~\eqref{eq:dil-tree-ct} into", r"the tree-level counterterm bracket into"),
    (r"Chapter~\ref{sec:twist-map}", r"Paper~III"),
    (r"Chapters~\ref{sec:symmetry} and~\ref{sec:dr} use", r"Sections~\ref{sec:symmetry}--\ref{sec:general} use"),
    (r"width=0.98\linewidth]{fig_", r"width=0.86\linewidth]{fig_"),
    (r"width=0.98\textwidth]{fig_", r"width=0.86\textwidth]{fig_"),
    (r"width=0.99\textwidth]{fig_", r"width=0.88\textwidth]{fig_"),
    (r" and tabulated in Table~\ref{tab:bmhv-vlam-classes},", r","),
    (r" (Table~\ref{tab:bmhv-vlam-classes})", r""),
    (r", listed one by one in Table~\ref{tab:bmhv-split-density},", r""),
    (r"(order $g^3$: the families of Figure~\ref{fig:bmhv-g3-families})", r"(order $g^3$: the five graph families)"),
    (r", with Feynman rule~\eqref{eq:xi-lam-cp-vertex},", r","),
    (r"the barred generators $\bar{\gamma}^\mu$ are the four-dimensional $\gamma^\mu$ of~\eqref{eq:tree-spinor-conventions}", r"the barred generators $\bar{\gamma}^\mu$ are the four-dimensional $\gamma^\mu$ of Appendix~\ref{app:conventions}"),
    (r"(the four-dimensional $\gamma^\mu$ of~\eqref{eq:tree-spinor-conventions})", r"(the four-dimensional $\gamma^\mu$ of Appendix~\ref{app:conventions})"),
    (r"gives the structure recorded in Table~\ref{tab:bmhv-twoloop}:", r"gives:"),
    (r"which is why the body computes $Q_n$ for $n \ge 2$ through the holomorphic fan.", r"which is why the general $Q_n$ for $n \ge 2$ is computed through the fan in Papers~II and~III."),
    (r"reduced by~\eqref{eq:bmhv-colour-rules}", r"reduced by the colour rules of Section~\ref{subsec:bmhv-majorana}"),
    (r" and Table~\ref{tab:bmhv-deriv-values}", r""),
    (r"self-energy bubbles~\eqref{eq:bmhv-vv-four}", r"self-energy bubbles"),
    (r"width=0.86\linewidth]{fig_", r"width=0.8\linewidth]{fig_"),
    (r"width=0.86\textwidth]{fig_", r"width=0.8\textwidth]{fig_"),
    (r"Whenever $\kappa^{\cR}_{(ABC)} := \frac{1}{2}\tr_{\cR}(t_A\{t_B, t_C\}) = 0$,", r"Whenever the cubic anomaly $\frac{1}{2}\tr_{\cR}(t_A\{t_B, t_C\})$ vanishes,"),
    (r", the holomorphic $(2,0)$-form $\Omega := 2\,\dd x^{+\dot{+}}\wedge\dd x^{+\dot{-}}$, and the Dolbeault operator $\dbar := \dd x^{-\dot{a}}\frac{\partial}{\partial x^{-\dot{a}}} = \frac{1}{2}\dd x^-_{\dot{a}}\partial_-{}^{\dot{a}}$ with $\dd x^-_{\dot{a}} := \varepsilon_{\dot{a}\dot{b}}\dd x^{-\dot{b}}$.", r"."),
    (r"or $\hat{\partial}\ghc'$; the barred loop momenta left in the numerator", r"or $\hat{\partial}\ghc'$. The barred loop momenta left in the numerator"),
    ("(Figure~\\ref{fig:bmhv-feynman-cell}).\n\\begin{enumerate}[label=(\\alph*),leftmargin=*]\n  \\item Every contributing", "(Figure~\\ref{fig:bmhv-feynman-cell}).\n\n\\begin{enumerate}[label=(\\alph*),leftmargin=*]\n  \\item Every contributing"),
    (r"\begin{figure}[H]", r"\begin{figure}[!htb]"),
]


# Sign and hbar corrections of Section 3 (2026-12-09). Evidence: papers/I_dr_axiomatic/checks/README.md
# (DRED minus DREG gives a - b = -g^2 C_2/24pi^2; bulk_defect_ddagger.py; antifield_defect.py; the
# T/G residues cancel at d = 4). article_rewrite/ is read only, so the corrections are applied here.
# Each pair must match exactly once in the assembled paper; main() stops otherwise.
SIGN_FIXES = [
    # lambda lambda D^ddagger term of Delta_0: the reader's order of the two odd bilinears
    (r"- \ii g C^A{}_{BC}\big(\bar{\xi}\gamma_5\gamma^M\lambda^C\big)\big(\bar{\xi}\gamma_M\lambda^B\big)\,D^\ddagger_A",
     r"- \ii g C^A{}_{BC}\big(\bar{\xi}\gamma_M\lambda^B\big)\big(\bar{\xi}\gamma_5\gamma^M\lambda^C\big)\,D^\ddagger_A"),
    # one-loop BRST Ward identity: a one-loop correction to an hbar propagator carries hbar^2
    (r"\delta\big\langle V_\mu{}^A(p)\,\ghc'_B(-p)\big\rangle_{\mathrm{1\text{-}loop}} &= \hbar\delta^A{}_B p_\mu",
     r"\delta\big\langle V_\mu{}^A(p)\,\ghc'_B(-p)\big\rangle_{\mathrm{1\text{-}loop}} &= \hbar^2\delta^A{}_B p_\mu"),
    (r"The trees~\eqref{eq:tree-feynman-failure}--\eqref{eq:tree-brst-rescue} cancel.",
     r"The trees~\eqref{eq:tree-feynman-failure}--\eqref{eq:tree-brst-rescue} cancel, so $K_i = \hbar K_i^{(1)} + \mathcal{O}(\hbar^2)$."),
    # T and G pole residues in (K_1, K_2): T = (3/2, 1/2) = -G
    (r"pole residues $+\frac{3}{2}, +\frac{3}{2}$ in $K_1, K_2$",
     r"pole residues $+\frac{3}{2}, +\frac{1}{2}$ in $K_1, K_2$"),
    (r"opposite residues $-\frac{3}{2}, -\frac{3}{2}$",
     r"opposite residues $-\frac{3}{2}, -\frac{1}{2}$"),
    (r"The pure-$Q_\xi$ classes (pole $+\frac{3}{2}$); (G1a)--(G3b) the BRST--$S_{\lambda\ghc'}$ ghost-mixing classes (pole $-\frac{3}{2}$);",
     r"The pure-$Q_\xi$ classes (poles $+\frac{3}{2}, +\frac{1}{2}$ in $K_1, K_2$); (G1a)--(G3b) the BRST--$S_{\lambda\ghc'}$ ghost-mixing classes (poles $-\frac{3}{2}, -\frac{1}{2}$);"),
    # restoring counterterm: a - b = -g^2 C_2/24pi^2; the counterterm insertion is hbar^2 (b - a)/p^2
    (r"($a - b = \frac{g^2 C_2(\fg)}{24\pi^2}$).}",
     r"($a - b = -\frac{g^2 C_2(\fg)}{24\pi^2}$).}"),
    (r"leaves the finite local QME defect $-\frac{g^2 C_2(\fg)}{24\pi^2}\int",
     r"leaves the finite local QME defect $+\hbar\frac{g^2 C_2(\fg)}{24\pi^2}\int"),
    (r"a - b = \frac{g^2 C_2(\fg)}{24\pi^2},",
     r"a - b = -\frac{g^2 C_2(\fg)}{24\pi^2},"),
    (r"for instance $a = +\frac{g^2C_2(\fg)}{24\pi^2}$, $b = 0$,",
     r"for instance $a = -\frac{g^2C_2(\fg)}{24\pi^2}$, $b = 0$,"),
    (r"contributes $+\hbar\delta^{AB}\frac{a-b}{p^2}",
     r"contributes $+\hbar^2\delta^{AB}\frac{b-a}{p^2}"),
    # xi^1 subgraphs of the master equation, cancelled by hbar{S, delta S^part}
    (r"sum to $-\hbar\frac{g^2C_2(\fg)}{24\pi^2}\{S, S_V\}$",
     r"sum to $+\hbar\frac{g^2C_2(\fg)}{24\pi^2}\{S, S_V\}$"),
    # xi^2 antifield defect: relative sign +1
    (r"\Big(\bar{\xi}\gamma_5\slashed{\nabla}\lambda^A - (\bar{\xi}\bar{\gamma}^\mu\xi)\nabla_\mu D^\ddagger_A\Big)",
     r"\Big(\bar{\xi}\gamma_5\slashed{\nabla}\lambda^A + (\bar{\xi}\bar{\gamma}^\mu\xi)\nabla_\mu D^\ddagger_A\Big)"),
    # particular restoring counterterm and the general (a, b)
    (r"\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}} = \hbar\frac{g^2 C_2(\fg)}{24\pi^2}S_V",
     r"\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}} = -\hbar\frac{g^2 C_2(\fg)}{24\pi^2}S_V"),
    (r"a = -2z_V + \frac{g^2 C_2(\fg)}{24\pi^2},",
     r"a = -2z_V - \frac{g^2 C_2(\fg)}{24\pi^2},"),
    (r"a + b = -4z_g + \frac{g^2 C_2(\fg)}{24\pi^2}",
     r"a + b = -4z_g - \frac{g^2 C_2(\fg)}{24\pi^2}"),
    # BMHV lift (author comment 2026-12-09): s_0 lives at d = 4; its d-dimensional representative is a choice of lift,
    # and {S_d, D^A}_d differs from the lift of s_0 D^A by an evanescent hat term (zero on four-dimensional legs)
    (r"Projecting external spinors along a fixed unit vector $s_{0,\hat{\alpha}} \in \widehat{\mathcal{S}}$ makes every local operator unambiguous and fixes the $d$-dimensional bracket on each letter.",
     r"Projecting external spinors along a fixed unit vector $s_{0,\hat{\alpha}} \in \widehat{\mathcal{S}}$ chooses a $d$-dimensional lift $\mathcal{O}\mapsto\mathcal{O}^\sharp$ of every local operator. The differential $s_0$ acts on four-dimensional operators only, so the representative $(s_0\mathcal{O})^\sharp$ is part of the choice, and the lemma lists the lift defects $\{S_d,\mathcal{O}^\sharp\}_d-(s_0\mathcal{O})^\sharp$; below, $s_0X$ on the right of a $d$-dimensional bracket stands for $(s_0X)^\sharp$."),
    (r"$\{S_d, V_{-\dot{a}}{}^A\}_d = s_0V_{-\dot{a}}{}^A$ and $\{S_d, D^A\}_d = s_0D^A$;",
     r"$\{S_d, V_{-\dot{a}}{}^A\}_d = s_0V_{-\dot{a}}{}^A$, while $\{S_d, D^A\}_d - s_0D^A = \bar{\xi}\gamma_5\hat{\gamma}^m(\hat{\nabla}_m\lambda)^A$ is evanescent, with vanishing tree insertions on four-dimensional legs (the lift $(s_0D^A)^\sharp := \{S_d, D^A\}_d$ removes it);"),
    (r"has the same product form, which gives~(b).",
     r"has the same product form, which gives~(b) for the first four letters; for $D^A$ the hat part $\bar{\xi}\gamma_5\hat{\gamma}^m(\hat{\nabla}_m\lambda)^A$ of the $D^\ddagger$ vertex remains, and it carries $\hat{p}$ or $\hat{V}$, both zero on external legs."),
]
FIX_HITS = [0] * len(SIGN_FIXES)


# Tall aligned displays that may break across pages: rewritten as one align environment whose
# last row carries the equation number and the label (rows and values unchanged).
BREAKABLE = ["eq:bmhv-mixed-matter-diag"]


def make_breakable(s: str, label: str) -> str:
    head = "\\begin{equation}\\label{" + label + "}\n\\begin{aligned}\n"
    tail = "\n\\end{aligned}\n\\end{equation}"
    i = s.find(head)
    if i < 0:
        return s
    j = s.find(tail, i)
    rows = s[i + len(head):j].split("\\\\\n")
    body = "\\notag\\\\\n".join(rows[:-1]) + "\\notag\\\\\n" + rows[-1] + "\\label{" + label + "}"
    return s[:i] + "\\begin{align}\n" + body + "\n\\end{align}" + s[j + len(tail):]


def expand(text: str) -> str:
    out = []
    for line in text.split("\n"):
        m = re.match(r"\s*%%SRC (\w+) (\d+) (\d+)\s*$", line)
        if m:
            tag, a, b = m.group(1), int(m.group(2)), int(m.group(3))
            out.extend(CACHE[tag][a - 1:b])
        else:
            out.append(line)
    s = "\n".join(out)
    for old, new in GLOBAL_SUBS:
        s = s.replace(old, new)
    for label in BREAKABLE:
        s = make_breakable(s, label)
    for i, (old, new) in enumerate(SIGN_FIXES):
        FIX_HITS[i] += s.count(old)
        s = s.replace(old, new)
    return s


def main() -> None:
    out = {PAPER / (tpl.stem + ".tex"): expand(tpl.read_text(encoding="utf-8"))
           for tpl in sorted(HERE.glob("*.tpl"))}
    bad = [(n, old[:70]) for n, (old, _) in zip(FIX_HITS, SIGN_FIXES) if n != 1]
    if bad:
        raise SystemExit("sign fixes not matched exactly once: " + repr(bad))
    for dst, text in out.items():
        dst.write_text(text, encoding="utf-8")
        print(f"wrote {dst.name}")
    print(f"sign fixes applied: {len(SIGN_FIXES)}")


if __name__ == "__main__":
    main()
