# 7 Deformations of general $\mathcal{N}=1$ theories and their image under the twist

Effective $\mathcal{N}=1$ deformations include Kähler, derivative and gauge-kinetic $\tau_{AB}(\Phi)$ terms [14, Ch. 2].

## 7.1 Deformations of a quantization and the loop corrections

For $S_{\mathrm{int}}$, the Ward identity $\hat{s}_L(X_R[L]) = (\hat{s}X)_R[L]$ defines $\hat{s} = s + \hbar s_1 + \hbar^2s_2 + \cdots$ on $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ [51, Proposition 3.5].

> **Definition 7.1** (Deformations of a quantization).

With even ghost-number-zero $J$ over $\mathbb{C}[J]/(J^2)$, $\delta S = \delta S_0 + \hbar\,\delta S_1 + \hbar^2\delta S_2 + \cdots \in \mathscr{O}_{\mathrm{loc}}^0(\mathscr{E})[[\hbar]]$ deforms $S_{\mathrm{int}}$ if $S_{\mathrm{int}}[L] + J\,(\delta S)_R[L]$ solves the QME for all $L > 0$ [51, Definition 3.4].

Homotopy over $\mathbb{C}[J]/(J^2)$ constant modulo $J$ defines equivalence.

Solving $\hat{s}\,\delta S = 0$ modulo $\hat{s}\Psi$ gives $H^0(\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]], \hat{s})$ [S.6.1].

Fröb’s recursion [21, eq. (222), Figure 7.1],

$$
s\,\delta S_0 = 0,\qquad
s\,\delta S_k = -\sum_{\substack{m\in\{1,\dots,k\}\\\mathrm{loop\ corrections}}}s_m\,\delta S_{k-m}\qquad(k \ge 1). \tag{7.1}
$$

![**Figure 7.1.** $s,s_1,s_2$ raise ghost number from zero to one in (7.1). The obstruction is $d_r[\delta S_0]$ (Theorem 7.2).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-dfm-hierarchy.png)

On $\hbar$-adic pages $(E_r, d_r)$ [51, Definition 2.2], an $r$-cycle $\delta S_0$ admits $\delta S_0 + \cdots + \hbar^{r-1}\delta S_{r-1}$ with $\hat{s}$-image of order $\hbar^r$ and obstruction $d_r[\delta S_0] = [s_r\,\delta S_0 + \cdots + s_1\,\delta S_{r-1}] \in E_r^1$.

For the quadratic obstruction see Theorem 8.5.

> **Theorem 7.2** (Obstructions to deformations are page differentials).

Take $\delta S_0 \in \mathscr{O}_{\mathrm{loc}}^0(\mathscr{E})$ with $s\,\delta S_0 = 0$.

(1) $\delta S_1, \dots, \delta S_N$ solve (7.1) through $\hbar^N$, $N \ge 1$, precisely for an $(N+1)$-cycle $\delta S_0$.

The $r$-to-$(r+1)$ obstruction is $d_r[\delta S_0] \in E_r^1$, allowing lower-coefficient changes.

(2) Lifts of $\delta S_0$ through $\hbar^N$ first differ at $k$ by an $s$-cocycle in $\mathscr{O}_{\mathrm{loc}}^0(\mathscr{E})$.

For difference $s\Psi_k$, subtract $\hat{s}(\hbar^k\Psi_k)$ to agree through $\hbar^k$.

(3) The quotients $\mathcal{D}_N$, $(\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]/\hbar^{N+1}, \hat{s})$, give

$$
0 \to {\varprojlim_N}^1 H^{-1}(\mathcal{D}_N, \hat{s}) \to H^0\big(\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]], \hat{s}\big) \to \varprojlim_N H^0(\mathcal{D}_N, \hat{s}) \to 0 . \tag{7.2}
$$

> *Proof.*

(1) Through $\hbar^N$, $\hat{s}(\delta S_0 + \cdots + \hbar^N\delta S_N) \in \hbar^{N+1}\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ defines an $(N+1)$-cycle.

At an $r$-cycle, $s\,\delta S_r = -(s_r\,\delta S_0 + \cdots + s_1\,\delta S_{r-1})$ requires $s$-exactness modulo $r$-boundaries from $r$-cycle changes [40, §5.4].

(2) Subtraction gives $s$-closure, and $\hat{s}(\hbar^k\Psi_k) = \hbar^ks\Psi_k + \mathcal{O}(\hbar^{k+1})$ removes exact discrepancies.

(3) $\mathcal{D}_{N+1} \to \mathcal{D}_N$ is surjective. Mittag-Leffler gives (7.2) [40, §3.5].

$$
0 \to {\varprojlim_N}^1 H^{-1}(\mathcal{D}_N, \hat{s}) \to H^0\big(\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]], \hat{s}\big) \to \varprojlim_N H^0(\mathcal{D}_N, \hat{s}) \to 0 . \tag{7.2}
$$

Finite counterterms satisfy (1) [S.6.2].

## 7.2 The constant ghost of $Q_-$ and the classical deformations

Keep the ghost $\xi^-$ of $Q_-$ formal as $\xi$ [4.4].

For gauge-invariant $S_{\mathrm{phys}}$ on the off-shell multiplets, $Q_-$-invariant modulo total derivatives [5, §§9(a), 10(i)],

$$
S_\xi = S_{\mathrm{phys}} + \int_{\mathbb{R}^4}\mathrm{d}^4x\,\big((s_{\mathrm{BRST}} + \xi Q_-)\varphi^\Lambda\big)\varphi^\ddagger_\Lambda,\qquad
s_\xi = \{S_\xi, -\} = s_{\mathrm{BRST}} + \xi\,Q_-, \tag{7.3}
$$

with $s_\xi^2 = 0$ by $\{Q_-, Q_-\} = 0$.

$\xi$-torsion means annihilation by a power of $\xi$ [1, 30].

Multiplication by $\xi^{-k}$ on degree-$k$ $X^{(k)}$ intertwines $s$ and $\xi^{-1}s_\xi$. Specialization at $\xi = 1$ kills precisely $\xi$-torsion [S.6.3].

Half-superspace gives $\xi\int\mathrm{d}^4x\int\mathrm{d}^4\theta\,K = s_\xi(-\int\mathrm{d}^4x\int\mathrm{d}\theta^+\mathrm{d}^2\bar{\theta}\,K)$ (Appendix A.3, Figure 7.2(a)).

![**Figure 7.2.** (a) The marked field–antifield contraction gives $s_\xi(-\Psi_{K,F})=\xi\,\delta S$ in (7.4). (b) The antichiral letters project to $\gamma$ and $-\tfrac12\partial_+\mathfrak c$ in (7.5).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-dfm-torsion.png)

> **Figure 7.2(a). Single BV contraction.**

With zero-momentum ghost $\xi$, contract the antifield of $\xi(Q_-\varphi)\varphi^\ddagger$ with one field of $-\Psi_{K,F}$.

$$
s_\xi(-\Psi_{K,F})=-\xi Q_-\Psi_{K,F}=\xi\,\delta S\quad\text{modulo total derivatives}.
$$

> **Figure 7.2(b). Antichiral vertex.**

By (3.16), $\bar\phi_I$ maps to $\gamma_I$ and $\bar\lambda_{\dot a}{}^A$ to $-\tfrac12\partial_{+\dot a}\mathfrak c^A$.

$$
P(\bar\phi,\bar\lambda)\ \longmapsto\ -\!\int_{\mathbb C^2}\Omega\wedge\Big[P\!\left(\gamma,-\tfrac12\partial_+\mathfrak c\right)\Big]_{(0,2)}.
$$

> **Theorem 7.3** (Classical deformations and $Q_-$-exactness).

Assume compact $\mathfrak{g}$, linear matter and $S_\xi$ of (7.3).

(1) $D$- and chiral $F$-term torsion.

Take gauge-invariant superfields $K$ (in covariant jets of $\Phi$, $\bar{\Phi}\mathrm{e}^{+2gV}$, $\mathcal{W}_a$, $\bar{\mathcal{W}}_{\dot{a}}$) and chiral $F$.

For $\delta S = \int\mathrm{d}^4x\,(\int\mathrm{d}^4\theta\,K + \int\mathrm{d}^2\theta\,F)$,

$$
\xi\,\delta S = s_\xi\big(-\Psi_{K,F}\big),\qquad
  \Psi_{K,F} := \int_{\mathbb{R}^4}\mathrm{d}^4x\,\Big[\int\mathrm{d}\theta^+\mathrm{d}^2\bar{\theta}\,K + \int\mathrm{d}\theta^+F\Big]_{\theta^-=0,\,\mathrm{WZ}} ; \tag{7.4}
$$

Thus $[\delta S]$ is $\xi$-torsion. At $\xi = 1$, $\delta S = s(-\Psi_{K,F})$.

(2) Antichiral $F$-terms.

For formal invariant $P(\bar{\Phi}, \bar{\mathcal{W}}_{\dot{a}})$ in undifferentiated antichiral fields, $\delta S = \int\mathrm{d}^4x\int\mathrm{d}^2\bar{\theta}\,P$ is $s_\xi$-closed. In $S(\xi)$ [3.1] set $\xi = 1$ and use Dolbeault fields $\gamma_I$ [(3.5)],

$$
\begin{aligned}
  \mathfrak{c}^A &= \mathfrak{c}^{(0)A} + \tfrac{1}{2}\mathrm{d} x^-_{\dot{a}}V_-{}^{A\dot{a}} - \tfrac{\mathrm{i}}{4}\mathrm{d}^2x^-\,\lambda_-{}^A,&
  \mathfrak{b}_A &= \mathfrak{b}^{(0)}_A + \tfrac{1}{4}\mathrm{d} x^-_{\dot{a}}V^{\ddagger -\dot{a}}_{A,\mathrm{new}} - \tfrac{1}{8}\mathrm{d}^2x^-\,\mathfrak{c}^\ddagger_{A,\mathrm{new}},\\
  \gamma_I &= \bar{\phi}_I - \tfrac{1}{2\sqrt{2}}\mathrm{d} x^-_{\dot{a}}\bar{\psi}^{\dot{a}}{}_I + \tfrac{1}{8}\mathrm{d}^2x^-\,\bar{F}_I,&
  \beta^I &= \beta^{(0)I} - \tfrac{1}{2\sqrt{2}}\mathrm{d} x^-_{\dot{a}}\bar{\psi}^{\ddagger\dot{a}I}_{\mathrm{new}} - \tfrac{1}{8}\mathrm{d}^2x^-\,\bar{\phi}^{\ddagger I}_{\mathrm{new}},
  \end{aligned} \tag{3.5}
$$

$$
\pi_\infty[\delta S] = \Big[-\int_{\mathbb{C}^2}\Omega\wedge\big[P\big(\gamma, -\tfrac{1}{2}\partial_+\mathfrak{c}\big)\big]_{(0,2)}\Big]. \tag{7.5}
$$

(3) Full supersymmetry.

For semisimple $\mathfrak{g}$ fix $S_{\mathrm{phys}}$ [Definition 3.1].

Lorentz-invariant first-order full $\mathcal{N}=1$ super-Poincaré deformations modulo field redefinitions are [5, eq. (7.6), §7m)]

$$
\mathcal{L} = D^2\big[A_1(\phi, \lambda) + \bar{D}^2B_1\big] + \bar{D}^2\big[\bar{A}_2(\bar{\phi}, \bar{\lambda}) + D^2\bar{B}_2\big], \tag{7.6}
$$

Invariant Lorentz scalars $A_1$, $\bar{A}_2$ use undifferentiated scalars and gauginos, $B_1$, $\bar{B}_2$ all covariant jets.

After restriction to $\xi^-$ only $\bar{D}^2\bar{A}_2$ survives $\xi$-torsion. Its image is $-\int_{\mathbb{C}^2}\Omega\wedge[\bar{A}_2(\gamma, -\frac{1}{2}\partial_+\mathfrak{c})]_{(0,2)}$.

> *Proof sketch.*

(1) No antifields and gauge invariance of $\Psi_{K,F}$ give $s_\xi\Psi_{K,F} = \xi Q_-\Psi_{K,F} = -\xi\,\delta S$.

(2) Use $D_-P = 0$ and Proposition 3.4 with [29, §3], giving (7.5) with the sign of (3.6).

$$
\pi_\infty[\delta S] = \Big[-\int_{\mathbb{C}^2}\Omega\wedge\big[P\big(\gamma, -\tfrac{1}{2}\partial_+\mathfrak{c}\big)\big]_{(0,2)}\Big]. \tag{7.5}
$$

$$
S_{\mathrm{hol,int}} := \int_{\mathbb{C}^2}\Omega\wedge\Bigl[+\tfrac{g}{2}C^A{}_{BC}\mathfrak{b}_A\mathfrak{c}^B\mathfrak{c}^C + \mathrm{i} g\mathfrak{c}^A(t_A)^J{}_I\gamma_J\beta^I - \overline{W}(\gamma)\Bigr]_{(0,2)}, \tag{3.6}
$$

(3) Apply (1),(2) to [5, §§7, 10].

Proof in §S.6.3.

Kähler, higher-derivative $D$, chiral superpotentials and $\tau_{AB}(\Phi)$ are torsion. Antichiral $\delta\overline{W}$ gives $-\int\Omega\wedge[\delta\overline{W}(\gamma)]_{(0,2)}$ [S.6.1].

## 7.3 The twist of the deformation complex

For a gauge-invariant formal $\overline{W}(\gamma, -\frac{1}{2}\partial_+\mathfrak{c})$ in undifferentiated $\gamma_I$ and $\partial_{+\dot{a}}\mathfrak{c}^A$ the action

$$
S_{\mathrm{hol}}[\overline{W}] = \int_{\mathbb{C}^2}\Omega\wedge\Big[\mathfrak{b}_A\bar{\partial}\mathfrak{c}^A + (\bar{\partial}\gamma_I)\beta^I + \tfrac{g}{2}C^A{}_{BC}\mathfrak{b}_A\mathfrak{c}^B\mathfrak{c}^C + \mathrm{i} g\,\mathfrak{c}^A(t_A)^J{}_I\gamma_J\beta^I - \overline{W}\big(\gamma, -\tfrac{1}{2}\partial_+\mathfrak{c}\big)\Big]_{(0,2)} \tag{7.7}
$$

extends Proposition 3.2. Write $\hat{s}^{\mathrm{hol}}$ for its counterterm-free quantum differential.

Along $(\mathfrak{b}, \beta)$ to $(\mathfrak{c}, \gamma)$, potentials have out-degree zero, other vertices one (Figure 4.1).

Every connected potential graph is a tree.

Thus $S_{\mathrm{hol}}[\overline{W}]$ has only $\overline{W}$-independent one-loop corrections.

Potentials satisfy $\hat{s}^{\mathrm{hol}}\int\Omega\wedge[P]_{(0,2)} = 0$, hence $d_r = 0$. At out-degree one, $M$ satisfies $\hat{s}^{\mathrm{hol}}M = s_{\mathrm{hol}} M + \hbar\,s_1^{\mathrm{hol}}M$ [S.6.4].

> **Theorem 7.4** (Deformation complexes of the physical and holomorphic theories).

Fix $S_{\mathrm{int}}$ quantizing $S(\xi_0)$, matched to the counterterm-free holomorphic action at $\overline{W}(\hbar)$ [Theorem 4.7].

(1) On integrals $\mathcal{T}_{\mathrm{twist},\hbar} = \pi_\infty + \mathcal{O}(\hbar)$ intertwines $\hat{s}^{\mathrm{phys}}$, $\hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))$ and identifies $H(\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]], \hat{s}^{\mathrm{phys}}) \cong H(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}})[[\hbar]], \hat{s}^{\mathrm{hol}}(\overline{W}(\hbar)))$ and all pages $(E_r, d_r)$.

The degrees for deformations, symmetries and obstructions are zero, $-1$ and $1$.

(2) For formal $\xi$, specialization at $\xi = 1$ has $\xi$-torsion kernel modulo every $\hbar$-power.

Classical limit [Theorem 7.3].

(3) At $\xi = 1$ the $\xi$-torsion and antichiral $F$-term deformations $\delta S_0$ extend in $S_{\mathrm{int}}$ to all $\hbar$-orders. Every $d_r[\delta S_0]$ vanishes.

For formal $\xi$ the obstructions are $\xi$-torsion.

> *Proof.*

(1) With constant source [4.7(1)], $\pi_\infty$ induces $H(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}), s) \cong H(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}})$ [4.5, Step 3]. Its cone is $\hbar$-adically acyclic.

(2) At $\xi = 1$ use the torsion criterion modulo $\hbar^{N+1}$ [S.6.3].

(3) Torsion $\delta S_0$ is $s\Psi_0$ at $\xi = 1$. Its lift is $\hat{s}\Psi_0$.

An antichiral $F$-term gives closed $x$. Lift $x$ to $X = X_0 + \hbar X_1 + \cdots$ by (1). Since $\pi_\infty$ injects on $H^0$,

$$
X_0 - \delta S_0 = s\Psi_0,\qquad \hat{s}^{\mathrm{phys}}\big(X - \hat{s}^{\mathrm{phys}}\Psi_0\big) = 0,\qquad X - \hat{s}^{\mathrm{phys}}\Psi_0 = \delta S_0 + \mathcal{O}(\hbar).
$$

Inverting $\xi$ gives the pages at $\xi = 1$.

Deformations (7.6) extend. Modulo constants, $P(\gamma)$ gives the Jacobian ring for quasi-homogeneous $\overline{W}$ [S.6.5, S.6.6].

## 7.4 Field redefinitions and couplings that move by a homotopy

For gauge-equivariant $u_I(\gamma)$ the generator of $\gamma_I \mapsto \gamma_I + \epsilon\,u_I(\gamma)$ is

$$
\mathcal{M}(u) := -\int_{\mathbb{C}^2}\Omega\wedge\big[u_I(\gamma)\,\beta^I\big]_{(0,2)}, \tag{7.8}
$$

For linear $u_I = m^J{}_I\gamma_J$ this is (4.9), with at most one-loop corrections.

> **Proposition 7.5** (Holomorphic field redefinitions).

(1) For gauge-equivariant $u$ and $\overline{W}$ of (7.7), $s_{\mathrm{hol}}\mathcal{M}(u) = -\int\Omega\wedge[u_I\,\partial^I\overline{W}]_{(0,2)}$, $\hat{s}^{\mathrm{hol}}\mathcal{M}(u) = s_{\mathrm{hol}}\mathcal{M}(u) + \hbar\,s_1^{\mathrm{hol}}\mathcal{M}(u)$. The matter loop through $\mathcal{M}(u)$ is $\overline{W}$-independent.

(2) For $m \in \mathfrak{f}$ and $\overline{W}(\hbar) \in \overline{W} + \hbar\mkern1.5mu\mathcal{W}_R[[\hbar]]$ in Theorem 4.6 the counterterm-free quantization at $\overline{W}(\hbar)$ gives

$$
\hat{s}^{\mathrm{hol}}\big(\overline{W}(\hbar)\big)\,\mathcal{M}(m) = -\int_{\mathbb{C}^2}\Omega\wedge\big[\big(m\cdot\overline{W}(\hbar)\big)(\gamma)\big]_{(0,2)} \tag{7.9}
$$

Thus the flavour shift $\overline{W}(\hbar) \mapsto \overline{W}(\hbar) + \epsilon\,m\cdot\overline{W}(\hbar)$ is anomaly-free and $\hat{s}^{\mathrm{hol}}$-exact.

> *Proof sketch.*

For linear $u$, out-degree counts leave only a multiple of $\int\Omega\wedge[\kappa''_{AB}\varepsilon^{\dot{a}\dot{b}}\partial_{+\dot{a}}\mathfrak{c}^A\partial_{+\dot{b}}\mathfrak{c}^B]_{(0,2)} = 0$ [S.7.1].

Proof in §S.6.7.

This proves Theorem 4.6(2). Nonlinear $u$ can be anomalous [S.6.10].

Finite torsion $X$ without quadratic part preserves $(\mathrm{BPS}_r, d_r)$ by $S(\xi_0) + tX = \exp(t\{\Psi_{K,F}, -\})S(\xi_0)$. Quartic Kähler $\frac{1}{4M^2}(\bar{\Phi}\mathrm{e}^{+2gV}\Phi)^2$ yields $M$-independent $Q_n$ [S.6.12].

## 7.5 Abelian gauge factors

For $\mathfrak{g} = \mathfrak{g}_{\mathrm{ss}} \oplus \mathfrak{a}$ the $\mathfrak{u}(1)$ generators $e_a$ act by commuting $t_a = t(e_a)$ in $\mathfrak{f}$, with kernel $\mathfrak{a}_0 \subset \mathfrak{a}$ of $t$.

> By (3.2) and Table 3.1,

$$
S(\xi) = S_{\mathrm{phys}} + \int_{\mathbb{R}^4}\mathrm{d}^4x\,\mathcal{L}_{\mathrm{BV}}(\xi),\qquad
\mathcal{L}_{\mathrm{BV}}(\xi) = \big(s_{\mathrm{BRST}}\varphi^\Lambda + \xi^aQ_a\varphi^\Lambda\big)\,\varphi^\ddagger_\Lambda , \tag{3.2}
$$

$$
s_\xi\lambda_+{}^a = \xi\big(-D^a + \mathrm{i} f_{+-}{}^a\big),\qquad s_\xi\mathfrak{c}^a = 0,\qquad
f_{+-}{}^a = \tfrac{1}{2}\big(\partial_{+\dot{a}}V_-{}^{\dot{a}a} + \partial_{-\dot{a}}V_+{}^{\dot{a}a}\big)\ \ \text{(a total derivative)}. \tag{7.10}
$$

> **Proposition 7.6** (Fayet–Iliopoulos terms and kinetic mixing).

(1) For $\zeta \in \mathfrak{a}^*$, $\xi\,\zeta_a\int\mathrm{d}^4x\,D^a = s_\xi\big(-\zeta_a\int\mathrm{d}^4x\,\lambda_+{}^a\big)$ modulo total derivatives. At $\xi = 1$, $\lambda^{\ddagger+}{}_a \mapsto \lambda^{\ddagger+}{}_a - \zeta_a$ trivializes the twisted class.

(2) Replacing Abelian $\kappa_{AB}$ in (3.3) by constant symmetric $\chi_{ab}$ gives $\xi$-torsion kinetic mixing. The twist retains $t_a$.

$$
\begin{aligned}
S_{\mathrm{phys}} = \int\!\mathrm{d}^4x\,\bigg[&\int\!\mathrm{d}^4\theta\;\bar{\Phi}_I\big(\mathrm{e}^{+2gV}\big)^I{}_J\Phi^J + \int\!\mathrm{d}^2\theta\,\Big(-\tfrac{1}{4}\kappa_{AB}\mathcal{W}^{aA}\mathcal{W}_a{}^B + W(\Phi)\Big)\\
&+ \int\!\mathrm{d}^2\bar{\theta}\,\Big(-\tfrac{1}{4}\kappa_{AB}\bar{\mathcal{W}}_{\dot{a}}{}^A\bar{\mathcal{W}}^{\dot{a}B} + \overline{W}(\bar{\Phi})\Big)\bigg],
\end{aligned} \tag{3.3}
$$

> *Proof.*

(1) The $\lambda^{\ddagger+}{}_a$ coefficient is $s\lambda_+{}^a$. The shift adds $-\zeta_a\int s\lambda_+{}^a$.

(2) Modulo the topological density, antichiral and chiral $F$-terms coincide. (3.6) omits the kinetic matrix.

> **Theorem 7.7** (Admissible deformation cohomology for reductive $\mathfrak{g}$).

Assume compact reductive $\mathfrak{g} = \mathfrak{g}_{\mathrm{ss}} \oplus \mathfrak{a}$ and $r_I \in (0,2)$.

In degrees $k \le 0$ the admissible $H^k(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}})$ (§4.2) are

$$
\begin{aligned}
H^{-2} &\cong \mathfrak{a}_0,\qquad
H^{-1} \cong \operatorname{Hom}(\mathfrak{a}, \mathfrak{a}_0) \oplus \operatorname{Stab}_\mathfrak{f}(\overline{W})/t(\mathfrak{a}),\\
H^{0} &\cong \mkern1.5mu\mathcal{W}_R/(\mathfrak{f}\cdot\overline{W}) \;\oplus\; \operatorname{Hom}(\mathfrak{a}, \mathfrak{f})^{\overline{W}}/\big(t\circ\operatorname{End}(\mathfrak{a})\big) \;\oplus\; \operatorname{Hom}(\Lambda^2\mathfrak{a}, \mathfrak{a}_0),
\end{aligned} \tag{7.11}
$$

Here $\operatorname{Hom}(\mathfrak{a}, \mathfrak{f})^{\overline{W}}$ consists of $\tau$ with $\tau(e_a)\cdot\overline{W} = 0$ for each $a$.

Representatives are $\int\Omega\wedge[v^a\mathfrak{b}_a]_{(0,2)}$ with $v \in \mathfrak{a}_0$, then $\mathcal{G}(\mu) + \mathcal{M}(m)$, then $\int\Omega\wedge[P(\gamma)]_{(0,2)}$ (potentials), $\int\Omega\wedge[\tau_{a,I}{}^J\mathfrak{c}^a\gamma_J\beta^I]_{(0,2)}$ (charges), $\int\Omega\wedge[\lambda^c{}_{ab}\mathfrak{b}_c\mathfrak{c}^a\mathfrak{c}^b]_{(0,2)}$ (free-factor brackets).

For $\mathfrak{a} = 0$ recover (4.10).

> *Proof sketch.*

In Theorem 4.6(1) use [S.7.8]. Closure gives $t(v) = 0$, $t\circ\mu = 0$, $t\circ\lambda = 0$, $\tau(e_a)\cdot\overline{W} = 0$.

Proof in §S.6.9 and note.

Flavour-current obstructions [5, §7].

> **Remark 7.8** (Charge deformations and the matched data).

The Abelian matched data are $(\overline{W}(\hbar), \tau(\hbar), \lambda(\hbar))$ [Theorem 4.6(2), (7.11)].

The out-degree-one charge vertex differentiates $\kappa^\mathcal{R}_{(ABC)}$ along $t \mapsto t + \epsilon\tau$ in the obstruction wheel [4.5(2)].

For $\mathfrak{u}(1)$ with $(S, \phi_+, \phi_-)$, charges $(0, 1, -1)$ and $\overline{W} = \bar{S}\bar{\phi}_+\bar{\phi}_-$, the generator $\tau = (-2, 1, 1)$ has one-loop anomaly $3(q_S^2\tau_S + q_+^2\tau_+ + q_-^2\tau_-) = 6$ [repository note].

Graph-generated charges and nonmarginal Abelian couplings remain open (§7.6).

## 7.6 Further calculations

Nonmarginal potentials, nonrenormalizable bases and the triangle [12, eq. (3.14)] remain open [S.6.10].
