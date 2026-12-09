# 1 Introduction

The quantum supercharge on renormalized composites is $Q_\hbar = Q_0 + \hbar Q_1 + \hbar^2 Q_2 + \cdots$.

At one loop the Konishi operator $\bar{\phi}_I\psi_+{}^I$ produces $\operatorname{tr}\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}$ [11, 12], giving chiral-ring relations [4].

In $\mathcal{N}=4$ Yang–Mills the corrected cohomology counts the protected spectrum [5, 3].

Fix $Q_-$ with $Q_-^2 = 0$.

For $\mathcal{N}=1$ data $\mathfrak{g}$, $\mathcal{R}$, $(W, \overline{W})$, physical graphs determine $Q_1$ and $Q_2$ and their gauge and scheme dependence.

The source-linear renormalized Batalin–Vilkovisky (BV) master equation defines the loop corrections $s_1, s_2, \dots$ to $s_0$. The supersymmetry-ghost-linear part of $s_n$ gives $Q_n$ [1, 14].

Section 2 derives the identity.

## 1.1 Obstacles and the strategy

(i) *The gauge fixing breaks supersymmetry.*

In Lorenz–Feynman gauge $\partial^\mu V_\mu = 0$, the gauge fermion $\Psi_{\mathrm{gf}}$ contains the antighost $\mathfrak{c}'_A$ and auxiliary field $B'_A$. Its variation under $\delta_{\mathrm{susy}}$ is nonzero,

$$
\Psi_{\mathrm{gf}} = -\int\mathrm{d}^4x\,\mathfrak{c}'_A\big(\partial^\mu V_\mu{}^A + \tfrac{1}{2}\kappa^{AB}B'_B\big),\qquad \delta_{\mathrm{susy}}\Psi_{\mathrm{gf}} \neq 0,
$$

so free vector-multiplet propagators violate the supersymmetry Ward identity and gauge-dependent terms enter the loop corrections.

(ii) *Ultraviolet regulators break supersymmetry or locality.*

Dimensional regularization breaks the four-dimensional Clifford identities used by supersymmetry. Momentum cutoffs break gauge invariance. Eliminating fields introduces inverse Laplacians $(-\nabla^2)^{-1}$.

(iii) *Every answer is defined up to redefinitions.*

Finite action and operator counterterms, gauge choices and renormalization schemes change $s_1, s_2$. Both $\overline{W}$ and $W = (\overline{W})^\dagger$ occur in individual diagrams.

Use Costello’s BV proper-time regulator [6, 7].

Proper time in $[\varepsilon, L]$ gives the regulated inverse on off-shell modes. The master equation holds at scale $L$.

Each graph for $s_n$ has one subtracted kernel $\mathrm{e}^{-\varepsilon k^2} - 1$ localizing its loop at short distance.

Three affine gauge segments connect Lorenz–Feynman gauge, supersymmetry-preserving standard gauge and split gauge with nonpropagating non-BPS fields. Transport acts by local redefinitions.

> **Overview of principal results**

(1) *The one-loop correction from cut graphs.*

Cut graphs and three counterterms cancel the one-loop divergences for $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$. Every cut is free of cutoff logarithms (§3).

(2) *The colour-open Konishi operator.*

The standard-gauge logarithm is exact. Both gauges give $\frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}$ (§5).

(3) *All pairs of letters.*

The all-jet simplex kernel and its gluon covariantization agree with dimensional regularization (§6).

(4) *Every freedom.*

Gauge transport and counterterm shifts preserve the induced one-loop differential, including superpotential mixing and Abelian sectors (§7).

(5) *Two loops.*

Five cuts tile the fan chamber. Bubbles and quartics vanish on three letters (§8).

(6) *$\mathcal{N}=4$ super Yang–Mills theory.*

Three adjoints with $W = g\,\varepsilon_{ijk}\operatorname{tr}\Phi^i[\Phi^j,\Phi^k]$ realize $\mathfrak{psl}(4|4)$. A lifting identity relates the Konishi class of $Q_1$ to $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$. The heat-kernel coefficient is half the anomalous dimension (§9).

Paper I [26] gives the BMHV $\gamma_5$ calculation.

Paper III [27] compares the physical and holomorphic differentials on $\mathbb{C}^2$ to all orders.

![**Figure 1.1.** Calculations and companion papers (dashed arrows).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-overview.png)

Section 2 defines the Ward identity and BPS pages.

Section 3 derives the proper-time cut.

Section 4 fixes the off-shell Feynman rules.

Applications cover Konishi (§5), pairs (§6), gauge transport (§7), two loops (§8) and $\mathcal{N}=4$ symmetry (§9).

Conventions appear in Appendix A.
