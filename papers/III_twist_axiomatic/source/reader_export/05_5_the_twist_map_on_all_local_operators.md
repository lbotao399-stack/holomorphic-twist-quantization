# 5 The twist map on all local operators

At every loop order the domain contains all $\mathscr{E}$-jet polynomials, including non-BPS fields, ghosts and antifields.

Point operators $\mathcal{F}$ and integrals $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})$ [§2.1] complete $\hbar$-adically to $\mathcal{F}[[\hbar]]$, $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$, with holomorphic counterparts $\mathcal{F}_{\mathrm{hol}}$, $\mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}})$.

The $J\,\delta^{(4)}(y-x)$ source with $J^2 = 0$ inserts $A \in \mathcal{F}$ at $x$ as $A_R(x)[L]$ [(2.2)]. Constant sources insert integrals.

> **Definition 5.1** (The regularized quantum twist map on quantizations and on all local operators).

Quantize in $Q^{\mathrm{GF}}_{\mathrm{std}}$ (§3.1) with $S_{\mathrm{int}}$ defined from cutoff $\varepsilon$ at scale $L > 0$.

(1) *On quantizations.*

Modulo $\hbar^{n+1}$ [2.3(3)], $\mathcal{T}_{\mathrm{twist}} : \mathscr{T}^{(n)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}(\mathscr{E}, S_{\mathrm{susy}}^{(2)} + S_{\mathrm{int}}) \to \mathscr{T}^{(n)}_{\bar{\partial}^*}(\mathscr{E}_{\mathrm{hol}}, S_{\mathrm{hol,int}})$ dresses by $\Xi_L$ in (3.23), absorbing $S_{\mathrm{susy}}^{(2)}$ by (3.24), transports by $S_{\mathrm{int}}[L] \mapsto S_{\mathrm{split}}[L]$ along $Q^{\mathrm{GF}}_{\mathrm{std}} \xrightarrow{t} Q^{\mathrm{GF}}_{\mathrm{mid}} \xrightarrow{t'} Q^{\mathrm{GF}}_{\mathrm{split}}$ [3.8(2)], then applies Gaussian pushforward [3.11].

$$
\Xi_L := \operatorname{id}_{\mathscr{E}} + \mathcal{K}_L\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}} ,\qquad \Xi_\infty\psi_+{}^I = \hat{\psi}_+{}^I,\quad \Xi_\infty f^{(1)}_{++}{}^A = \hat{f}_{++}^{(1)A}, \tag{3.23}
$$

$$
\Xi_L\Big(\mathrm{e}^{+S_{\mathrm{susy}}^{(2)}/\hbar}\mathcal{S}_L^{(Q_{\mathrm{BV}})}\big(S_{\mathrm{susy}}^{(2)} + \mathcal{V}\big)\Big) = \mathcal{S}_L^{(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})}\big(Z_{\mathrm{dress}}(\mathcal{V})\big),\qquad Z_{\mathrm{dress}}^{\mathrm{min}} = \operatorname{id} ; \tag{3.24}
$$

Integrate the contractible fields to obtain the effective interaction.

$$
\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})[L] := -\hbar\log\Bigl(\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}}\mathrm{e}^{-S_{\mathrm{split}}[L]/\hbar}\Bigr)
  = -\hbar\log\Bigl(\lim_{\varepsilon\to 0^+}\mathrm{e}^{\hbar\partial_{P^{\mathrm{hol}}(\varepsilon,L)}}\pi\bigl(\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(\varepsilon,\infty)}}\mathrm{e}^{-S_{\mathrm{split}}^B(\varepsilon)/\hbar}\bigr)\Bigr). \tag{5.1}
$$

(2) *On local operators.*

For $\mathcal{O} \in \mathcal{F}[[\hbar]]$ or $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ and every $L > 0$, extract the source-linear coefficient to insert $\mathcal{T}_{\mathrm{twist},\hbar}\mathcal{O}$,

$$
\mathcal{T}_{\mathrm{twist}}\big(S_{\mathrm{int}} + J\,\mathcal{O}\big)[L] = \mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})[L] + J\,\big(\mathcal{T}_{\mathrm{twist},\hbar}\mathcal{O}\big)^{\mathrm{hol}}_R[L]\qquad \text{modulo } J^2 . \tag{5.2}
$$

On insertions it factors as [§S.4.1]

$$
\mathcal{T}_{\mathrm{twist},\hbar} = \mathcal{T}_{\mathrm{push},\hbar}\circ\mathcal{T}_{\mathrm{path}}\circ Z_{\mathrm{dress}},\qquad
  \big(\mathcal{T}_{\mathrm{push},\hbar}\mathcal{O}\big)_R[L]\,\mathrm{e}^{-S_{\mathrm{push}}[L]/\hbar} = \pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}}\big(\mathcal{O}_R[L]\,\mathrm{e}^{-S_{\mathrm{split}}[L]/\hbar}\big), \tag{5.3}
$$

with $S_{\mathrm{push}} := \mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})$.

Dressing $\mathcal{O}$ shifts fields by antifields, vanishing as $\varepsilon \to 0^+$. Thus $Z_{\mathrm{dress}}$ is identity in MS, otherwise finite $Z_{\mathrm{scheme}}$ [3.7].

The ordered exponential (3.27) uses $u_t$ on both segments. Join $\mathcal{O}$ by one marked $P'_t$ or cut $-R_t(\varepsilon)$ and add the $J^{\mathrm{loc}}_t$ bracket.

Join $\mathcal{O}$ and $S_{\mathrm{split}}[L]$ by contacts $K_LP_{\mathrm{ac},0}$, then project leaves by $\pi$.

(3) *Quantum contraction data.*

Perturb $\iota_\infty$, $P_{\mathrm{ac},\infty}$ of (3.14) by $\hat{s}^{\mathrm{phys}} - s$ relative to $\mathcal{T}_{\mathrm{twist},\hbar}$. Section $\iota_{\infty,\hbar}$ and homotopy $P_{\mathrm{ac},\infty,\hbar}$ of (4.13) give $(\iota_{\infty,\hbar}, \mathcal{T}_{\mathrm{twist},\hbar}, P_{\mathrm{ac},\infty,\hbar})$.

$$
\begin{gathered}
\iota_\infty := \big(\operatorname{id} + P_{\mathrm{ac},0}^{\mathrm{poly}} s_{\mathrm{int}}\big)^{-1}\iota_{\mathrm{alg}},\qquad P_{\mathrm{ac},\infty} := P_{\mathrm{ac},0}^{\mathrm{poly}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1},\\
\pi_\infty := \pi_{\mathrm{alg}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1} : \mathscr{O}_{\mathrm{loc}}(\mathscr{E}) \to \mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}),\qquad
\pi_\infty\circ s = s_{\mathrm{hol}}\circ\pi_\infty .
\end{gathered} \tag{3.14}
$$

$$
\iota_{\infty,\hbar} := \iota_{\infty,\hbar}^{\mathrm{HPL}}\big(\mathcal{T}_{\mathrm{twist},\hbar}\,\iota_{\infty,\hbar}^{\mathrm{HPL}}\big)^{-1},\qquad
P_{\mathrm{ac},\infty,\hbar} := \big(\operatorname{id} - \iota_{\infty,\hbar}\mathcal{T}_{\mathrm{twist},\hbar}\big)P_{\mathrm{ac},\infty,\hbar}^{\mathrm{HPL}}. \tag{4.13}
$$

Section 4 constructs the standard-gauge action. Along $\sigma$ from $Q^{\mathrm{GF}}_{\mathrm{LF}}$ only $Q_{\mathrm{BV}}$ is fixed. One-loop pair transport [51, 7.3] lies beyond 3.8.

> **Example 5.2** (The twist of the Konishi composite).

Figure 5.1 applies (5.3) to $\mathcal{O} = \bar{\phi}_I\hat{\psi}_+{}^I$ with antifield in $\hat{\psi}_+{}^I = \psi_+{}^I - \mathrm{i}\sqrt{2}\bar{F}^{\ddagger I}$. At $\hbar^0$ multiplicativity and 3.4 give

$$
\mathcal{T}_{\mathrm{twist},\hbar}\big(\bar{\phi}_I\hat{\psi}_+{}^I\big) = \pi_\infty\big(\bar{\phi}_I\hat{\psi}_+{}^I\big) + \mathcal{O}(\hbar) = \mathrm{i}\sqrt{2}\,\gamma^{(0)}_I\beta^{(0)I} + \mathcal{O}(\hbar). \tag{5.4}
$$

![**Figure 5.1.** (a) $S_{\rm susy}^{(2)}$ changes the $\psi_+$ leg into $\bar F^\ddagger$. (b) Gauge transport marks one edge by $P'_t$. (c) Pushforward contracts $K_LP_{\rm ac,0}$ and projects the leaves with $\pi$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-twist-three-stages.png)

> **Figure 5.1(a). Dressing the fermion leg.**

$$
\Xi_\infty\psi_+{}^I=\psi_+{}^I-\mathrm i\sqrt2\,\bar F^{\ddagger I}=\hat\psi_+{}^I,\qquad \Xi_{0}=\operatorname{id}.
$$

The quadratic supersymmetry vertex carries a zero-momentum ghost and leaves spectator $\bar\phi_I$.

> **Figure 5.1(b). One marked transport line.**

$$
\begin{aligned}
P'_t(\varepsilon,L;k)&=Q_t^{\rm GF}\,\mathrm dG\int_\varepsilon^L\ell\,\mathrm e^{-\ell k^2}\,\mathrm d\ell,\qquad \mathrm dG=Q_1^{\rm GF}-Q_0^{\rm GF},\\
[Q_{\rm BV}+\delta_{\rm susy},P'_t]&=\partial_tP_t+R_t(\varepsilon)-R_t(L),\qquad [\mathcal T_{\rm path}]_{\hbar}=-\int_0^1u_{1,t}\,\mathrm dt.
\end{aligned}
$$

The $\mathrm dt$ component marks an edge or endpoint cut. Transport fixes local $u_{1,t}$.

> **Figure 5.1(c). Contact contraction and external projections.**

$$
\begin{aligned}
P_{\mathrm{ac}}(L,\infty)(x,y)&=K_L(x,y)P_{\mathrm{ac},0},\\
\pi_\infty(\bar\phi_I)\,\pi_\infty(\hat\psi_+{}^I)&=\gamma_I^{(0)}\mathrm i\sqrt2\,\beta^{(0)I}.
\end{aligned}
$$

Line two gives tree-level (5.4). Loops require transport and contact graphs.

Under 4.6 take compact reductive $\mathfrak{g}$, $R$-charges $r_I \in (0,2)$, $\kappa^{\mathcal{R}}_{(ABC)} = 0$ and $F$-equivariant $S_{\mathrm{int}}$ at matched $\overline{W}(\hbar) = \overline{W} + \hbar\overline{W}_1 + \cdots$, $\overline{W}_n \in \mkern1.5mu\mathcal{W}_R^F$. Write $\hat{s}^{\mathrm{hol}} := \hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))$.

> **Theorem 5.3** (The twist on all local operators: induced maps).

(1) *Quantizations.*

For $1 \le n \le \infty$, weak equivalence $\mathcal{T}_{\mathrm{twist}}$, $\mathscr{T}^{(n)}_{Q^{\mathrm{GF}}_{\mathrm{std}}} \to \mathscr{T}^{(n)}_{\bar{\partial}^*}$ maps $[O_{n+1}]$ by $\pi_\infty$ and matches $\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})$, $S_{\mathrm{hol,int}}(\overline{W}(\hbar))$ by $\mathrm{e}^{-\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})[L]/\hbar} - \mathrm{e}^{-S_{\mathrm{hol,int}}(\overline{W}(\hbar))[L]/\hbar} \in \operatorname{im}(\bar{\partial} - \hbar\Delta^{\mathrm{hol}}_L)$. The coupling $\overline{W}(\hbar)$ is unique modulo $\exp(\hbar\mathfrak{f}^F[[\hbar]])$ and BV homotopy, with Abelian data [4.6(2)].

(2) *Operators and cohomology.*

On $\mathcal{F}[[\hbar]] \to \mathcal{F}_{\mathrm{hol}}[[\hbar]]$ and $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]] \to \mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}})[[\hbar]]$ the filtered quasi-isomorphism $\mathcal{T}_{\mathrm{twist},\hbar} = \pi_\infty + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{T}^{(n)}_{\mathrm{twist}}$ satisfies

$$
\begin{gathered}
  \mathcal{T}_{\mathrm{twist},\hbar}\hat{s}^{\mathrm{phys}} = \hat{s}^{\mathrm{hol}}\mathcal{T}_{\mathrm{twist},\hbar},\qquad
  \hat{s}^{\mathrm{phys}}\iota_{\infty,\hbar} = \iota_{\infty,\hbar}\hat{s}^{\mathrm{hol}},\qquad
  \mathcal{T}_{\mathrm{twist},\hbar}\iota_{\infty,\hbar} = \operatorname{id},\\
  \mathcal{T}_{\mathrm{twist},\hbar}P_{\mathrm{ac},\infty,\hbar} = 0,\qquad
  \hat{s}^{\mathrm{phys}}P_{\mathrm{ac},\infty,\hbar} + P_{\mathrm{ac},\infty,\hbar}\hat{s}^{\mathrm{phys}} = \operatorname{id} - \iota_{\infty,\hbar}\mathcal{T}_{\mathrm{twist},\hbar} .
  \end{gathered} \tag{5.5}
$$

(3) *Pages.*

At each $r \ge 1$ the leading map $\pi_\infty$ on representatives gives

$$
\big(\mathrm{BPS}_r^{\mathrm{phys}}, d_r^{\mathrm{phys}}\big) \xrightarrow{\ \cong\ } \big(\mathrm{BPS}_r^{\mathrm{hol}}(\overline{W}(\hbar)), d_r^{\mathrm{hol}}(\overline{W}(\hbar))\big),\qquad [x_0] \mapsto [\pi_\infty x_0] . \tag{5.6}
$$

(4) *Independence.*

On representatives every operator prescription, transport homotopy and finite counterterm gives $\pi_\infty$.

Pages depend on $\overline{W}(\hbar)$ modulo $\exp(\hbar\mathfrak{f}^F[[\hbar]])$ and field redefinitions. Antichiral counterterms impose $\overline{W}(\hbar) = \overline{W}$.

Source renormalization $Z$ and precomposition $dZ_{S_{\mathrm{int}}}$ [4.8(2)] give

$$
\mathcal{T}_{\mathrm{twist},\hbar} \mapsto \mathcal{T}_{\mathrm{twist},\hbar}Z,\qquad
  \mathcal{T}_{\mathrm{twist},\hbar}\,dZ_{S_{\mathrm{int}}} = \pi_\infty .
$$

(5) *Ring.*

The ring maps $H^\bullet(\mathcal{F}[[\hbar]], \hat{s}^{\mathrm{phys}}) \cong H^\bullet(\mathcal{F}_{\mathrm{hol}}[[\hbar]], \hat{s}^{\mathrm{hol}})$, $(\mathrm{BPS}_r, \cdot) \cong (\mathrm{BPS}^{\mathrm{hol}}_r(\overline{W}(\hbar)), \cdot)$ intertwine $d_r$.

(6) *Deformations.*

Integrated degrees $0$, $-1$, $1$ give deformations, symmetries, obstructions. For semisimple $\mathfrak{g}$ the groups in $-1$, $0$ are $\operatorname{Stab}_\mathfrak{f}(\overline{W})$, $\mkern1.5mu\mathcal{W}_R/(\mathfrak{f}\cdot\overline{W})$ [(4.10)].

$$
H^{-1}\big(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big) \cong \operatorname{Stab}_{\mathfrak{f}}(\overline{W}),\qquad
H^{0}\big(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big) \cong \mkern1.5mu\mathcal{W}_R \big/ (\mathfrak{f} \cdot \overline{W}), \tag{4.10}
$$

For formal ghost the first-order deformation kernel at $\xi = 1$ is $\xi$-torsion modulo each $\hbar$-power.

(7) *Physical supercharge.*

Under 4.9, gauge-invariant operators without bare ghosts obey the Noether identity $Q_\hbar\,\Pi_{\mathrm{comp},\hbar} = \Pi_{\mathrm{comp},\hbar}\,\hat{s}^{\mathrm{hol}}$ with $\Pi_{\mathrm{comp},\hbar} = \pi_{\mathrm{BRST},\infty}\iota_{\infty,\hbar}$.

> *Proof.*

(1) is Theorem 4.5(1) with Theorem 4.6(2).

(2) By 4.7(1) the leading quasi-isomorphism is $\pi_\infty$. For point and integrated operators use (9.2), 7.4(1), respectively. For $\iota_{\infty,\hbar}$, $P_{\mathrm{ac},\infty,\hbar}$ use (9.2).

$$
\hat{s}P_\hbar + P_\hbar\hat{s} = \operatorname{id} - \iota_\hbar\mathcal{T} \tag{9.2}
$$

(3) The leading coefficient $\mathcal{T}_{\mathrm{twist},\hbar}(x_0 + \hbar x_1 + \cdots) = \pi_\infty x_0 + \mathcal{O}(\hbar)$ induces the page isomorphisms [4.7(1), S.4.2].

(4) Use $\pi_\infty$ by (3), 4.14(1–3) for $\overline{W}(\hbar)$, 4.16(2) for scale, (4.11) for renormalization and 4.8(2) for sources.

$$
\hat{s}' = Z^{-1}\hat{s}\,Z, \tag{4.11}
$$

(5) follows from Theorem 9.8 and the auxiliary pairs of Lemma S.9.12.

(6) is Theorem 7.4(1)–(2) with Theorem 4.6(1).

(7) is (4.16) of Theorem 4.9(2).

*The first two orders.*

> At $\hbar^0$ tree projection [4.7] acts by (3.16), extended by 4.8(1),

$$
\begin{aligned}
\pi_\infty(\bar{\phi}_I) &= \gamma^{(0)}_I, &\quad
\pi_\infty(\hat{\psi}_+{}^I) &= \mathrm{i}\sqrt{2}\,\beta^{(0)I}, &\quad
\pi_\infty(\hat{f}_{++}{}^A) &= -4\kappa^{AB}\mathfrak{b}^{(0)}_B, &\quad
\pi_\infty(\bar{\lambda}_{\dot{a}}{}^A) &= -\tfrac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^{(0)A},\\
\pi_\infty(\phi^I) &= 0, &\quad
\pi_\infty(\psi_-{}^I) &= 0, &\quad
\pi_\infty(V_{+\dot{a}}{}^A) &= 0, &\quad
\pi_\infty(\nabla_{+\dot{a}}X) &= \partial_{+\dot{a}}\bigl(\pi_\infty X\bigr),
\end{aligned} \tag{3.16}
$$

$$
\mathcal{T}^{(0)}_{\mathrm{twist}} = \pi_\infty,\qquad
\pi_\infty\big(\nabla_{+\dot{a}_1}\cdots\nabla_{+\dot{a}_k}X\big) = \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\big(\pi_\infty X\big),\qquad
\pi_\infty f_{++}{}^A = 0 . \tag{5.7}
$$

The non-BPS letters and antifields

$$
\pi_\infty(\Phi) = 0\qquad\text{for}\qquad \Phi \in \big\{\phi^I,\, \psi_-{}^I,\, V_{+\dot{a}}{}^A,\, \lambda_+{}^A,\, \mathfrak{c}'_A;\; \psi^{\ddagger -}{}_I,\, F^\ddagger_I,\, \bar{\lambda}^{\ddagger\dot{a}}{}_A,\, D^\ddagger_A,\, B'^{\ddagger A}\big\} \tag{5.8}
$$

vanish under $\pi$. Since $P_{\mathrm{ac},0}$ kills all except $\psi_-$, (3.15) terminates [§S.4.3].

Multiplicativity kills these monomials at $\hbar^0$, and to all orders in prescription 4.8(2).

An $s$-closed $x_0$ with $[\pi_\infty x_0] = 0$ admits the quantum-exact completion $\hat{s}^{\mathrm{phys}}F_0$ (Theorem 4.7(2)).

At order $\hbar$, (5.3) and (3.27) give

$$
\mathcal{T}^{(1)}_{\mathrm{twist}} = \mathcal{T}^{(1)}_{\mathrm{push}} - \pi_\infty\big(U_1^{(t)} + U_1^{(t')}\big) + \pi_\infty Z^{(1)}_{\mathrm{dress}},\qquad
\pi_\infty s_1^{\mathrm{phys}} - s_1^{\mathrm{hol}}\pi_\infty = s_{\mathrm{hol}}\mathcal{T}^{(1)}_{\mathrm{twist}} - \mathcal{T}^{(1)}_{\mathrm{twist}}s , \tag{5.9}
$$

Here $U_1^{(t)} = \int_0^1u_{1,t}\,\mathrm{d} t$ integrates each segment, $\mathcal{T}^{(1)}_{\mathrm{push}}$ sums one-loop contacts [(5.3)] and $Z^{(1)}_{\mathrm{dress}} = 0$ in MS. For the second equality use 4.7(2).

Prescription 4.8(2) gives $\mathcal{T}^{(1)}_{\mathrm{twist}} = 0$, with $Z_1 = -\iota_\infty\mathcal{T}^{(1)}_{\mathrm{twist}}$ in the original prescription.

In MS, $J^{\mathrm{loc}}_{1,t}$ [3.9] and contact graphs $\mathcal{T}_{\mathrm{push},\hbar}$ remain open for $\mathcal{T}^{(1)}_{\mathrm{twist}}$. Neither enters the pages. On cohomology $x_0 + \hbar x_1 + \cdots$ has order-$\hbar$ coefficient $\pi_\infty x_1 + \mathcal{T}^{(1)}_{\mathrm{twist}}x_0$ [§S.4.4].
