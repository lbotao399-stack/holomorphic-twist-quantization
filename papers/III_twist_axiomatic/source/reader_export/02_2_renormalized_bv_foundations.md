# 2 Renormalized BV foundations

The source $\varphi^\ddagger_\Lambda$ couples to the variation of $\varphi^\Lambda$ [14, 16]. The master equation yields Ward and Schwinger–Dyson identities [51, §2].

See [51, §3] for the finite-scale construction.

## 2.1 Functionals, BV operators at proper time $L$, and effective interactions

On $\mathbb{R}^4$ take graded BV fields $\Phi = (\varphi^\Lambda, \varphi^\ddagger_\Lambda)$ in $\mathscr{E}$, functionals $\mathscr{O}(\mathscr{E})$, point polynomials $\mathcal{F}$ in jets of $\Phi$ and integrals $\mathscr{O}_{\mathrm{loc}}(\mathscr{E}) \subset \mathscr{O}(\mathscr{E})$ [1, §4].

On the gauge-fixing Lagrangian, the degree-$-1$ BV-skew $Q^{\mathrm{GF}}$ satisfies $(Q^{\mathrm{GF}})^2 = 0$, $[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}] = H = -\nabla^2$. The quadratic $S_{\mathrm{free}}$ generates $Q_{\mathrm{BV}} := \{S_{\mathrm{free}}, -\}$ [51, eq. 3.2].

The antibracket pairs fields and antifields. At proper time $L$ the BV Laplacian [29, §3.1], propagator and Wick operator $\partial_{P(\varepsilon,L)}$ are

$$
\begin{gathered}
\{F, G\} := \int\mathrm{d}^4x\,\Big(\frac{\delta_r F}{\delta\varphi^\ddagger_\Lambda}\frac{\delta_l G}{\delta\varphi^\Lambda} - \frac{\delta_r F}{\delta\varphi^\Lambda}\frac{\delta_l G}{\delta\varphi^\ddagger_\Lambda}\Big),\qquad
P(\varepsilon,L) := \int_\varepsilon^LQ^{\mathrm{GF}} K_\tau\,\mathrm{d}\tau,\\
\Delta_L := \sum_{\substack{\Lambda\\\mathrm{coords}}}(-1)^{|\varphi^\Lambda|+1}\!\int\!\mathrm{d}^4x\,\mathrm{d}^4y\,\frac{\mathrm{e}^{-|x-y|^2/(4L)}}{(4\pi L)^2}\frac{\delta_l}{\delta\varphi^\Lambda(x)}\frac{\delta_l}{\delta\varphi^\ddagger_\Lambda(y)},\quad
\partial_{P(\varepsilon,L)} := \frac{1}{2}\int_\varepsilon^L\big(Q^{\mathrm{GF}}\Delta_\tau + \Delta_\tau Q^{\mathrm{GF}}\big)\,\mathrm{d}\tau,
\end{gathered} \tag{2.1}
$$

with $\{F, G\}_L := (-1)^{|F|}(\Delta_L(FG) - (\Delta_L F)G - (-1)^{|F|}F\,\Delta_L G)$, cutoff $\varepsilon \to 0^+$, Wilsonian scale $L$, and the heat kernel $K_\tau := \mathrm{e}^{-\tau H}\Omega_{\mathrm{BV}}$.

By $Q_{\mathrm{BV}} P(\varepsilon,L) + P(\varepsilon,L)Q_{\mathrm{BV}} = \mathrm{e}^{-\varepsilon H} - \mathrm{e}^{-LH}$ the discarded fields contract. Section 3 perturbs this contraction [17].

> **Lemma 2.1** (BV–RG intertwining).

For $0

> *Proof sketch.*

$[Q_{\mathrm{BV}}, [Q^{\mathrm{GF}}, \Delta_\tau]] = [H, \Delta_\tau] = 2\,\partial_\tau\Delta_\tau$ integrates over $[\varepsilon, L]$, and the constant-coefficient $\partial_{P(\varepsilon,L)}$ exponentiates [51, Proposition 3.2].

Proof in §S.1.1.

At scale $L$ the connected Wick sum $\mathcal{W}(P, \mathcal{V}) := -\hbar\log(\mathrm{e}^{\hbar\partial_{P}}\mathrm{e}^{-\mathcal{V}/\hbar})$ solves the QME [14, Chs. 2, 5].

> **Definition 2.2** (Effective BV interaction family).

An effective family $\{S_{\mathrm{int}}[L]\}_{L>0}$ in $\mathscr{O}(\mathscr{E})[[\hbar]]$ has no constant or linear part modulo $\hbar$. Require $S_{\mathrm{int}}[L'] = \mathcal{W}(P(L,L'), S_{\mathrm{int}}[L])$ for $L

Over the pro-nilpotent dg algebra $(\mathbb{A}, \mathrm{d}_{\mathbb{A}})$ the QME uses $Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}}$, allowing $J$ with $J^2 = 0$. Parametrix $\mathcal{G}$ inverts $-\nabla^2$ up to a smooth and compactly supported error [51, Input 3.3].

> **Input 2.3** (Local counterterms, parametrices, and obstructions [14, Chs.⁠ 2, 5], [16, §7.2, §8.2, Ch. 14]).

(1) For local $\mathcal{V} \in \mathscr{O}_{\mathrm{loc}}(\mathscr{E})\otimes\mathbb{A}[[\hbar]]$ without constant or linear terms modulo $\hbar$ and the nilpotent ideal of $\mathbb{A}$, a unique purely singular local counterterm $\mathcal{V}^{\mathrm{CT}}(\varepsilon)$ makes $S_{\mathrm{int}}[L;\mathcal{V}] := \lim_{\varepsilon\to 0^+}\mathcal{W}(P(\varepsilon,L), \mathcal{V} - \mathcal{V}^{\mathrm{CT}}(\varepsilon))$ converge for every $L > 0$.

(2) For $\mathcal{G}$, $P(\mathcal{G}) := \frac{1}{2}(Q^{\mathrm{GF}}_x + Q^{\mathrm{GF}}_y)\mathcal{G}\,\mathbf{1}_{\mathrm{BV}}$, scale-$L$ theories correspond to parametrix families $S_{\mathrm{int}}[L] = \mathcal{W}(P(0,L) - P(\mathcal{G}), S_{\mathrm{int}}[\mathcal{G}])$. Loop-$\ell$ arity-$m$ coefficients have support on chains of at most $3\ell + m$ steps in $\operatorname{Supp}(\mathcal{G})$.

(3) Modulo $\hbar^{n+1}$ over $\Omega^*(\Delta^k)\otimes\mathbb{A}$, $-(Q_{\mathrm{BV}} - \hbar\Delta_L)\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar} = (\hbar^nO_{n+1}[L] + \mathcal{O}(\hbar^{n+1}))\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar}$ tends at $L \to 0^+$ to the local $s := Q_{\mathrm{BV}} + \{S_{\mathrm{int,cl}}, -\}$-cocycle $O_{n+1} \in \mathscr{O}_{\mathrm{loc}}^1(\mathscr{E})$. The lift exists iff $[O_{n+1}] = 0$ in $H^1(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}), s)$. The homotopy fibres are governed by $H^0$ and $H^{-1}$.

Finite counterterms enforce the QME for $S_{\mathrm{int}}[L] := S_{\mathrm{int}}[L;S_{\mathrm{int}}]$.

Differentiate the interaction at $J$, $J^2 = 0$ for the renormalized insertion and scale-$L$ differential [51, Definition 3.4].

$$
\mathcal{O}_R[L] := \partial_J S_{\mathrm{int}}\big[L;\, S_{\mathrm{int}} + J\mathcal{O}\big]\big|_{J=0},\qquad
\hat{s}_L := Q_{\mathrm{BV}} + \{S_{\mathrm{int}}[L], -\}_L - \hbar\Delta_L,\qquad \hat{s}_L^2 = 0, \tag{2.2}
$$

Its anomalous variation enters the single-insertion Ward identity [6, 7].

> **Proposition 2.4** (Source-linear anomalous Master Ward identity [51, Proposition 3.5]).

Each prescription determines a unique local differential $\hat{s} = s + \sum_{\substack{n \ge 1\\\mathrm{loop\ orders}}}\hbar^n s_n$ on $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ satisfying $\hat{s}^2 = 0$ and

$$
\hat{s}_L\big(\mathcal{O}_R[L]\big) = \big(\hat{s}\,\mathcal{O}\big)_R[L]\qquad\text{for all } L > 0. \tag{2.3}
$$

Couple $J'$ with $\mathrm{d}_{\mathbb{A}}J' = \pm J$ to $\hat{s}_L\mathcal{O}_R[L]$ [51, eq. 3.16]. By 2.3(3) the first order-$\hbar^n$ defect is local. Its subtracted $\mathcal{O}$-coefficient determines $s_1, s_2, \dots$ [51, §3.4].

The $\xi$ coefficient of $\hat{s}$ gives $Q_\hbar$ [51, Definition 2.1]. Localizing the source gives $\hat{s}$ on $\mathcal{F}[[\hbar]]$.

> **Definition 2.5** (BPS pages [51, Definition 2.2]).

The $\hbar$-adic spectral sequence $(\mathrm{BPS}_r, d_r)$ of $(\mathcal{F}[[\hbar]], \hat{s})$ [40, §5.4] has pages

$$
\mathrm{BPS}_1 := H^\bullet(\mathcal{F}, s),\qquad \mathrm{BPS}_{r+1} = H(\mathrm{BPS}_r, d_r),\qquad
d_r[\mathcal{O}] := \big[s_r\mathcal{O} + s_{r-1}\mathcal{O}_1 + \cdots + s_1\mathcal{O}_{r-1}\big], \tag{2.4}
$$

for any $\mathcal{O}_k \in \mathcal{F}$ with $\hat{s}(\mathcal{O} + \hbar\mathcal{O}_1 + \cdots + \hbar^{r-1}\mathcal{O}_{r-1}) \in \hbar^r\mathcal{F}[[\hbar]]$; in particular $d_1 = [s_1]$.

Nonzero $d_r[\mathcal{O}] = [\mathcal{B}]$ lifts $([\mathcal{O}], [\mathcal{B}])$ at $r$ loops. Redefinitions of $s_n$ preserve the pages of $\hat{s}$ [2.6].

## 2.2 Prescription changes and the Stückelberg–Petermann group

> **Background Card: The Stückelberg–Petermann group [ZK:21-bv-paqft]**

Each prescription assigns $\mathcal{S}_L(\mathcal{V}) := \mathrm{e}^{-S_{\mathrm{int}}[L;\mathcal{V}]/\hbar}$ to every local interaction [38, 24, 7, 34].

In $\mathscr{R}$, maps $Z(\mathcal{V}) = \mathcal{V} + \mathcal{O}(\hbar)$ on $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ satisfy $Z(0) = 0$ and have diagonal Taylor kernels [38, 7]. Relation $\widetilde{\mathcal{S}}_L = \mathcal{S}_L\circ Z$ fixes a unique $Z \in \mathscr{R}$. At $J^2 = 0$, $Z(\mathcal{V} + J\mathcal{O}) = Z(\mathcal{V}) + J\,dZ_{\mathcal{V}}(\mathcal{O})$ with local invertible $dZ_{\mathcal{V}} = \operatorname{id} + \mathcal{O}(\hbar)$.

At $Z(S_{\mathrm{int}}) = S_{\mathrm{int}}$, $\widetilde{\mathcal{O}}_{\widetilde{R}}[L] = (dZ_{S_{\mathrm{int}}}(\mathcal{O}))_R[L]$ conjugates the differential by the Ward identity.

> **Proposition 2.6** (Prescription-change covariance of $\hat{s}$).

Under $\widetilde{\mathcal{S}}_L = \mathcal{S}_L \circ Z$ with $Z \in \mathscr{R}$, $Z(S_{\mathrm{int}}) = S_{\mathrm{int}}$, the differential of $\widetilde{\mathcal{S}}_L$ becomes $\widetilde{\hat{s}} = (dZ_{S_{\mathrm{int}}})^{-1}\,\hat{s}\,dZ_{S_{\mathrm{int}}}$. The induced $dZ_{S_{\mathrm{int}}}$ identifies pages $(\mathrm{BPS}_r, d_r)_{r\ge 1}$, fixing $\mathrm{BPS}_1$.

> *Proof.*

By 2.4 and $(dZ_{S_{\mathrm{int}}}\widetilde{\hat{s}}\,\mathcal{O})_R[L] = \hat{s}_L\widetilde{\mathcal{O}}_{\widetilde{R}}[L] = (\hat{s}\,dZ_{S_{\mathrm{int}}}\mathcal{O})_R[L]$, injectivity of $\mathcal{O} \mapsto \mathcal{O}_R[L]$ gives conjugation. Since $dZ_{S_{\mathrm{int}}} = \operatorname{id} + \mathcal{O}(\hbar)$ fixes $\mathrm{BPS}_1$, induct on $r$.

With local $Z\mathcal{O} := \mathcal{O} + \sum_{\substack{k\ge 1\\\mathrm{loops}}}\hbar^k\mathcal{O}_k$, a finite redefinition gives $dZ_{S_{\mathrm{int}}}$. Writing $\mathcal{O}\mapsto\mathcal{O}_k$ as $(A)_k$ on $A$ determines $s_n$ modulo commutators with $s$ and lower orders [51, eq. 2.9],

$$
\hat{s}' = Z^{-1}\hat{s}\,Z,\qquad
s'_n\mathcal{O} = s_n\mathcal{O} + s\mathcal{O}_n - (s\mathcal{O})_n\quad\text{if } \mathcal{O}_k = 0 \text{ for } k < n . \tag{2.5}
$$

## 2.3 Counterterm decoupling and the one-loop bracket

At fixed $L$ the second-order part of $s_1$ is independent of action counterterms.

Summing rooted trees gives the classical field map and Jacobian,

$$
\Phi_L = \Phi + P(0,L)\,\partial S_{\mathrm{int}}(\Phi_L),\qquad
G_L := \frac{\partial\Phi_L}{\partial\Phi} = \big(\operatorname{id} - P(0,L)\,\partial^2 S_{\mathrm{int}}(\Phi_L)\big)^{-1}, \tag{2.6}
$$

and the tree part of the insertion is $\mathcal{O}(\Phi_L)$.

The $K_L$ cut meets $\mathcal{O}$ or a single branch. Figure 2.1(c) inserts the one-loop interaction.

Pull both terms back by the tree map,

$$
\widetilde{K}_L := \big((G_L\otimes G_L)K_L\big)\circ\Phi_L^{-1},\qquad
\Delta_{\widetilde{K}_L}\mathcal{O} := \tfrac{1}{2}\big\langle\widetilde{K}_L, \partial^2\mathcal{O}\big\rangle,\qquad
S_1^{(0)} := S_{\mathrm{int},1}[L]\circ\Phi_L^{-1}, \tag{2.7}
$$

The one-loop Koszul bracket of $s_1$ is

$$
\langle\mathcal{X}, \mathcal{Y}\rangle_1 := s_1(\mathcal{X}\mathcal{Y}) - (s_1\mathcal{X})\,\mathcal{Y} - (-1)^{|\mathcal{X}|}\,\mathcal{X}\,(s_1\mathcal{Y}). \tag{2.8}
$$

![**Figure 2.1.** At $\mathcal O$ the cut $K_L$ joins branches (a) or lies within one (b). Black lines carry $P(0,L)$. Panel (c) inserts $S_1^{(0)}$ of (2.7).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-s1-classes.png)

> **Figure 2.1(a). A cut through the composite insertion.**

Each end of $K_L$ reaches one derivative of $\mathcal O$ through $G_L$.

$$
-\tfrac12\big\langle K_L,(G_L\otimes G_L)^*\partial^2\mathcal O(\Phi_L)\big\rangle\circ\Phi_L^{-1}=-\Delta_{\widetilde K_L}\mathcal O.
$$

> **Figure 2.1(b). A cut internal to a tree branch.**

Cutting one branch contracts the Hessian of $\Phi_L$.

$$
\begin{aligned}
\partial^2(\mathcal O\circ\Phi_L)&=(G_L\otimes G_L)^*\partial^2\mathcal O(\Phi_L)+\partial\mathcal O(\Phi_L)\,\partial^2\Phi_L,\\
\left.-\Delta_L(\mathcal O\circ\Phi_L)\right|_{\rm one\ branch}&=-\tfrac12\big\langle K_L,\partial\mathcal O(\Phi_L)\,\partial^2\Phi_L\big\rangle.
\end{aligned}
$$

The QME combines this contraction and the tree-map correction into $s_0\mathcal O_1^{(L)}-\mathcal O_1^{(L)}s_0$.

> **Figure 2.1(c). One-loop action vertex.**

$$
\{S_1^{(0)},\mathcal X\mathcal Y\}-\{S_1^{(0)},\mathcal X\}\mathcal Y-(-1)^{|\mathcal X|}\mathcal X\{S_1^{(0)},\mathcal Y\}=0.
$$

The unpolarized $\{S_1^{(0)},\mathcal O\}$ includes finite action counterterms.

The first-order $\{S_1^{(0)}, -\}$ has zero bracket. The $\Delta_{\widetilde{K}_L}$ cut joins one letter each of $\mathcal{X}$ and $\mathcal{Y}$.

For QME-compatible counterterm vertices and every $L > 0$, the tree identities [S.1.1] give [S.1.2]

$$
s_1\mathcal{O} = \big\{S_1^{(0)},\, \mathcal{O}\big\} - \Delta_{\widetilde{K}_L}\mathcal{O} + s_0\big(\mathcal{O}_1^{(L)}(\mathcal{O})\big) - \mathcal{O}_1^{(L)}(s_0\mathcal{O}),
$$

with a local operator redefinition $\mathcal{O}_1^{(L)}$.

> At $\hbar$ action counterterms enter $s_1$ by $\{S_1^{(0)}, -\}$. Modulo $s_0$-commutators, (2.8) equals $-\langle\partial\mathcal{X}, \widetilde{K}_L\,\partial\mathcal{Y}\rangle$ since these commutators are $s_0$-exact on $s_0$-cocycles.

$$
\langle\mathcal{X}, \mathcal{Y}\rangle_1 := s_1(\mathcal{X}\mathcal{Y}) - (s_1\mathcal{X})\,\mathcal{Y} - (-1)^{|\mathcal{X}|}\,\mathcal{X}\,(s_1\mathcal{Y}). \tag{2.8}
$$

For closed $\hbar\,\delta S_1$ only its antichiral potential contributes $d_1' = d_1 + [\{\delta S_1, -\}]$ [4.11].

Compare BMHV [50, §6] and split heat kernels [§3] on $\mathcal{F}$, assuming $(\hat{s}_{\mathcal{S}}\mathcal{O})_{\mathcal{S}} = \hat{s}_{\mathrm{eff}}(\mathcal{O}_{\mathcal{S}})$ with $\hat{s}_{\mathrm{eff}} = \hat{s}_L$ or the sourced $d$-dimensional master equation [50, Theorem 4.5].

> **Input 2.7** (Main theorem of renormalization [38, 7, 33, 24] and dimensional regularization [26, 19]).

In fixed gauge, Epstein–Glaser locality for $S$ gives $\widetilde{\mathcal{S}} = \mathcal{S} \circ Z$ for unique local $Z = \operatorname{id} + \mathcal{O}(\hbar) \in \mathscr{R}$.

Scalar position-space minimal subtraction obeys these axioms [26, 19]. BMHV assumes Input 2.7 [50, §3].

> **Definition 2.8** (Renormalized BV canonical transformation).

A renormalized canonical transformation from $(\mathcal{S}, S)$ to $(\mathcal{S}', S')$ is filtered $T = T_0 + \hbar T_1 + \cdots : \mathcal{F}[[\hbar]] \to \mathcal{F}'[[\hbar]]$ with $\hat{s}_{\mathcal{S}'}T = T\hat{s}_{\mathcal{S}}$, graded-algebra isomorphism $T_0$ and possible closed shift $\delta S = \hbar\,\delta S_1 + \mathcal{O}(\hbar^2)$.

> **Proposition 2.9** (Three sources of renormalized BV canonical transformations).

(1) *Prescription changes.* For $\widetilde{\mathcal{S}} = \mathcal{S} \circ Z$ ($Z \in \mathscr{R}$) with $Z(S) = S + \hbar\,\delta S_1 + \mathcal{O}(\hbar^2)$, $dZ_S(\mathcal{O}) = \mathcal{O} + \hbar\mathcal{O}_1 + \mathcal{O}(\hbar^2)$, write $\mathcal{O} \mapsto \mathcal{O}_1$ as $(A)_1$ on $A$,

$$
\begin{align}
\hat{s}_{\widetilde{\mathcal{S}}}[S] &= (dZ_S)^{-1}\,\hat{s}_{\mathcal{S}}[Z(S)]\,dZ_S, \tag{2.9} \\
\widetilde{s}_1\mathcal{O} &= s_1\mathcal{O} + \big\{\delta S_1,\, \mathcal{O}\big\} + s\mathcal{O}_1 - (s\mathcal{O})_1,\qquad s\,\delta S_1 = 0 . \tag{2.10}
\end{align}
$$

(2) For local degree-$-1$ $\Psi$, compose $\mathrm{e}^{\{\Psi, -\}}$ with the map of Input 2.7. Absorbing the Jacobian gives $T_0 = \mathrm{e}^{\{\Psi, -\}}$ and the shift in (1).

(3) Gauge transport [3.8] and twist $\mathcal{T}_{\mathrm{twist},\hbar}$ [4.7] intertwine differentials with multiplicative $T_0$ at $\overline{W}$ matched to $\overline{W}(\hbar)$ [4.6, 4.7].

> *Proof.*

(1) $\mathcal{O}_{\widetilde{\mathcal{S}},S} = (dZ_S\mathcal{O})_{\mathcal{S},Z(S)}$ gives (2.9). By S.1.2(4), (2.10) holds and $\hat{s}^2 = 0$ implies $s\,\delta S_1 = 0$.

$$
\begin{align}
\hat{s}_{\widetilde{\mathcal{S}}}[S] &= (dZ_S)^{-1}\,\hat{s}_{\mathcal{S}}[Z(S)]\,dZ_S, \tag{2.9} \\
\widetilde{s}_1\mathcal{O} &= s_1\mathcal{O} + \big\{\delta S_1,\, \mathcal{O}\big\} + s\mathcal{O}_1 - (s\mathcal{O})_1,\qquad s\,\delta S_1 = 0 . \tag{2.10}
\end{align}
$$

(2) $\{\Psi, -\}$ is a derivation.

(3) is Theorems 3.8 and 4.7(1).

Equation (2.8) holds throughout $\mathcal{F}$ with open colour.

> **Theorem 2.10** (Transformation law of the one-loop Koszul bracket).

Let $T = T_0 + \hbar T_1 + \cdots$ intertwine $(\mathcal{S}, S)$, $(\mathcal{S}', S')$ with $\hat{s}_{\mathcal{S}'}T = T\hat{s}_{\mathcal{S}}$ and multiplicative $T_0$ [2.9(3)]. Denote the finite product contact by $K_{T_1}(\mathcal{X},\mathcal{Y}) := T_1(\mathcal{X}\mathcal{Y}) - T_1(\mathcal{X})\,T_0(\mathcal{Y}) - T_0(\mathcal{X})\,T_1(\mathcal{Y})$.

The brackets of $s_1$ and $s'_1$ obey, for all $\mathcal{X}, \mathcal{Y} \in \mathcal{F}$,

$$
\begin{gathered}
\langle T_0\mathcal{X},\, T_0\mathcal{Y}\rangle'_1 = T_0\langle\mathcal{X}, \mathcal{Y}\rangle_1 - [s, K_{T_1}](\mathcal{X},\mathcal{Y}),\\
[s, K_{T_1}](\mathcal{X},\mathcal{Y}) := s'K_{T_1}(\mathcal{X},\mathcal{Y}) - K_{T_1}(s\mathcal{X},\mathcal{Y}) - (-1)^{|\mathcal{X}|}K_{T_1}(\mathcal{X},s\mathcal{Y}),
\end{gathered} \tag{2.11}
$$

that is $\langle-,-\rangle'_1 = (T_0\circ\langle-,-\rangle_1 - [s, K_{T_1}])\circ(T_0^{-1}\otimes T_0^{-1})$ for invertible $T_0$, and on $\mathrm{BPS}_1 = H^\bullet(\mathcal{F}, s)$

$$
d'_1\,[T_0] = [T_0]\,d_1 . \tag{2.12}
$$

The shift $\delta S_1$ in ($s\,\delta S_1 = 0$) adds the derivation $D = \{\delta S_1, -\}$ to $s'_1$, vanishing in (2.11). Its unshifted contribution to $d'_1$ is $[D]$ on $\mathrm{BPS}_1$, zero for $\delta S = 0$.

At matched action a gauge or prescription change conjugates the one-loop differential. An action shift adds $[D]$. For $\mathbb{C}^2$ see §3.

> *Proof.*

*Step 1.*

The orders $\hbar^0$ and $\hbar^1$ of $\hat{s}'T = T\hat{s}$ read

$$
s'T_0 = T_0s,\qquad s'_1T_0 + s'T_1 = T_0s_1 + T_1s .
$$

*Step 2.*

In $\langle T_0\mathcal{X}, T_0\mathcal{Y}\rangle'_1$ apply Step 1 to $\mathcal{X}\mathcal{Y}$, $\mathcal{X}$, $\mathcal{Y}$. Multiplicative $T_0$ sends $T_0s_1$ to $T_0\langle\mathcal{X},\mathcal{Y}\rangle_1$. Leibniz for $s$, $s'$ sends $T_1s$ to $K_{T_1}(s\mathcal{X},\mathcal{Y}) + (-1)^{|\mathcal{X}|}K_{T_1}(\mathcal{X},s\mathcal{Y}) + R$ and $-s'T_1$ to $-s'K_{T_1}(\mathcal{X},\mathcal{Y}) - R$. Cancelling $R = T_0(s\mathcal{X})\,T_1\mathcal{Y} + (-1)^{|\mathcal{X}|}T_1\mathcal{X}\,T_0(s\mathcal{Y})$ gives (2.11) [S.1.4].

$$
\begin{gathered}
\langle T_0\mathcal{X},\, T_0\mathcal{Y}\rangle'_1 = T_0\langle\mathcal{X}, \mathcal{Y}\rangle_1 - [s, K_{T_1}](\mathcal{X},\mathcal{Y}),\\
[s, K_{T_1}](\mathcal{X},\mathcal{Y}) := s'K_{T_1}(\mathcal{X},\mathcal{Y}) - K_{T_1}(s\mathcal{X},\mathcal{Y}) - (-1)^{|\mathcal{X}|}K_{T_1}(\mathcal{X},s\mathcal{Y}),
\end{gathered} \tag{2.11}
$$

*Step 3.*

For $s\mathcal{X} = 0$, $s'_1T_0\mathcal{X} = T_0s_1\mathcal{X} - s'(T_1\mathcal{X})$ gives (2.12) on classes. The twist induces $T_0$ by 4.7(1).

$$
d'_1\,[T_0] = [T_0]\,d_1 . \tag{2.12}
$$

By (2.9), $\hbar\{\delta S_1, -\}$ adds a derivation to $\hat{s}_{\mathcal{S}'}[S']$. Its bracket vanishes. Since $s\,\delta S_1 = 0$, it commutes with $s$ and descends to $[D]$.

$$
\begin{align}
\hat{s}_{\widetilde{\mathcal{S}}}[S] &= (dZ_S)^{-1}\,\hat{s}_{\mathcal{S}}[Z(S)]\,dZ_S, \tag{2.9} \\
\widetilde{s}_1\mathcal{O} &= s_1\mathcal{O} + \big\{\delta S_1,\, \mathcal{O}\big\} + s\mathcal{O}_1 - (s\mathcal{O})_1,\qquad s\,\delta S_1 = 0 . \tag{2.10}
\end{align}
$$

For $s$-closed $\mathcal{X}, \mathcal{Y}$ the bracket is $s$-exact. Hence $d_1$ is a derivation on $\mathrm{BPS}_1$.

> **Lemma 2.11** (The one-loop differential on words of letters).

Use the heat kernel on open-colour words, moving $s_1$, $\mathcal{X}_i$, $\mathcal{X}_j$ forward with Koszul sign.

$$
s_1(\mathcal{X}_1\cdots\mathcal{X}_m)
= \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{single\ letters}}}\pm\,\mathcal{X}_1\cdots s_1(\mathcal{X}_i)\cdots\mathcal{X}_m
+ \sum_{\substack{1 \le i < j \le m\\\mathrm{letter\ pairs}}}\pm\,\langle\mathcal{X}_i, \mathcal{X}_j\rangle_1\,\mathcal{X}_1\cdots\widehat{\mathcal{X}_i}\cdots\widehat{\mathcal{X}_j}\cdots\mathcal{X}_m, \tag{2.13}
$$

and $d_1[w] = [s_1w]$ for $s$-closed polynomials $w$ in the letters.

At $g^2$, $g\overline{W}$ expand $\mathcal{X}(x')\,\mathcal{Y}(x'')$ for all jets. One-letter graphs carry spectator $\delta$. The connected pair is $\langle\mathcal{X}, \mathcal{Y}\rangle_1$ [50, Theorem 6.4, 51, Proposition 6.2].

> *Proof.*

Order at most two for $s_1$ [51, §8] makes $\langle\mathcal{X},-\rangle_1$ a derivation. Induct on $m$ in (2.8) for (2.13) using [50, Theorem 6.4].

$$
\langle\mathcal{X}, \mathcal{Y}\rangle_1 := s_1(\mathcal{X}\mathcal{Y}) - (s_1\mathcal{X})\,\mathcal{Y} - (-1)^{|\mathcal{X}|}\,\mathcal{X}\,(s_1\mathcal{Y}). \tag{2.8}
$$

$$
s_1(\mathcal{X}_1\cdots\mathcal{X}_m)
= \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{single\ letters}}}\pm\,\mathcal{X}_1\cdots s_1(\mathcal{X}_i)\cdots\mathcal{X}_m
+ \sum_{\substack{1 \le i < j \le m\\\mathrm{letter\ pairs}}}\pm\,\langle\mathcal{X}_i, \mathcal{X}_j\rangle_1\,\mathcal{X}_1\cdots\widehat{\mathcal{X}_i}\cdots\widehat{\mathcal{X}_j}\cdots\mathcal{X}_m, \tag{2.13}
$$

Under [4], $d_1$ shifts by $\{\delta S_1, -\}$, vanishing on $\mathrm{BPS}_1$ for $\delta S_1 = sF_1$. BMHV gives the holomorphic pages at $\overline{W}(\hbar)$ [S.1.3].

The completed-fermion $\hat{\psi}_+{}^I := \psi_+{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I}$ bracket $\langle\bar{\phi}_I, \hat{\psi}_+{}^I\rangle_1$ yields the Konishi anomaly [27, 28, 12].

> **Proposition 2.12** (The Konishi coefficient in the literature normalization).

In Appendix A conventions, assume representation $\mathcal{R}$ with $\operatorname{tr}_\mathcal{R}(t_At_B) = T(\mathcal{R})\,\kappa_{AB}$. The differential $\hat{s} = s + \hbar s_1 + \mathcal{O}(\hbar^2)$ of Definition 3.1 satisfies

$$
\hat{s}\big(\bar{\phi}_I\hat{\psi}_+{}^I\big) = -\mathrm{i}\sqrt{2}\,\Big(\bar{\phi}_I\,\partial^I\overline{W}(\bar{\phi}) - \frac{\hbar g^2}{16\pi^2}\,\operatorname{tr}_\mathcal{R}\big(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}\big)\Big) + \hbar\,\mathcal{O}(\overline{W}) + \mathcal{O}(\hbar^2), \tag{2.14}
$$

where $\hbar\,\mathcal{O}(\overline{W})$ collects order-$\hbar$ superpotential terms, including the $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})$-exact graph shift $\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}$ with free supercharge $\delta_{\mathrm{susy}}$ [51, Proposition 5.2].

In $\hat{s}$-cohomology the Weyl-fermion coefficient is

$$
\big[\bar{\Phi}_I\,\partial^I\overline{W}(\bar{\Phi})\big] = 2T(\mathcal{R})\,[\bar{S}] = -\frac{\hbar g^2\,T(\mathcal{R})}{4\pi^2}\,[\bar{\mathcal{K}}] = \frac{\hbar g^2}{16\pi^2}\,\big[\operatorname{tr}_\mathcal{R}\big(\bar{\mathcal{W}}_{\dot{a}}\bar{\mathcal{W}}^{\dot{a}}\big)\big],
\qquad \bar{\mathcal{K}} := -\tfrac{1}{4}\kappa_{AB}\bar{\mathcal{W}}_{\dot{a}}{}^A\bar{\mathcal{W}}^{\dot{a}B}, \tag{2.15}
$$

with antichiral gauge-kinetic density $\bar{\mathcal{K}}$ from §3.

> *Proof sketch.*

At tree level gauge rotations of ghost $\mathfrak{c}^A$ cancel.

Trace [51, Proposition 5.2], use $\operatorname{vol}(R_1) = \frac{1}{2}$ [50, (5.16)] and solder by $\partial_{+\dot{a}}\mathfrak{c} \mapsto -2\bar{\lambda}_{\dot{a}}$. Theorem 2.10 fixes the class. Conjugating $[\Phi\,\partial W] = 2T(\mathcal{R})[S]$ [12, (3.4)] gives (2.15).

$$
\big[\bar{\Phi}_I\,\partial^I\overline{W}(\bar{\Phi})\big] = 2T(\mathcal{R})\,[\bar{S}] = -\frac{\hbar g^2\,T(\mathcal{R})}{4\pi^2}\,[\bar{\mathcal{K}}] = \frac{\hbar g^2}{16\pi^2}\,\big[\operatorname{tr}_\mathcal{R}\big(\bar{\mathcal{W}}_{\dot{a}}\bar{\mathcal{W}}^{\dot{a}}\big)\big],
\qquad \bar{\mathcal{K}} := -\tfrac{1}{4}\kappa_{AB}\bar{\mathcal{W}}_{\dot{a}}{}^A\bar{\mathcal{W}}^{\dot{a}B}, \tag{2.15}
$$

Proof and comparison with [11] in §§S.1.4, S.1.6 and the normalization computation.
