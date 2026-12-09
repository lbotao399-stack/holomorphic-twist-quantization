# 3 The quantum twist map

At finite cutoff the $\hbar$-adic twist takes four-dimensional $\mathcal{N}=1$ on $\mathbb{R}^4$ to the holomorphic theory on $\mathbb{C}^2$.

A classical canonical map splits holomorphic $BF$–$\beta\gamma$ from contractible pairs. Quantum mechanically shift fields and antifields, transport $Q^{\mathrm{GF}}$, then integrate the pairs (§5).

Use the ghost $\mathfrak{c}^A$, $\nabla_\mu = \partial_\mu - \mathrm{i} gV_\mu$, $s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A$, $Q_- = \xi_0{}^aQ_a$ with $\xi_0{}^a = \delta^a{}_-$ and holomorphic coordinates $z^{\dot{a}} = x^{+\dot{a}}$ [Appendix A, 50, §3].

For $\mathrm{d} x^-_{\dot{a}} := \varepsilon_{\dot{a}\dot{b}}\,\mathrm{d} x^{-\dot{b}}$ the volume form $\Omega$ and Dolbeault operator $\bar{\partial}$ are

$$
\Omega := 2\,\mathrm{d} x^{+\dot{+}}\wedge\mathrm{d} x^{+\dot{-}},\qquad
\bar{\partial} := \tfrac{1}{2}\mathrm{d} x^-_{\dot{a}}\partial_-{}^{\dot{a}},\qquad
-\nabla^2 = \partial_{+\dot{a}}\partial_-{}^{\dot{a}},\qquad
\Omega\wedge\mathrm{d} x^{-\dot{+}}\wedge\mathrm{d} x^{-\dot{-}} = -8\,\mathrm{d}^4x , \tag{3.1}
$$

By Proposition A.1, $V_{+\dot{a}}$ and $\bar{\lambda}_{\dot{a}} + \frac{1}{2}\nabla_{+\dot{a}}\mathfrak{c}$ contract while $V_{-\dot{a}}$ survives: $(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\,\bar{\lambda}_{\dot{a}}{}^A$, $Q_-V_{-\dot{a}}{}^A = 0$.

The four-parameter path in $[0,1]$ starts at $Q^{\mathrm{GF}}_{\mathrm{LF}}$ [51, §3.1].

$$
Q^{\mathrm{GF}}_{\mathrm{LF}}\ \xrightarrow{\ \textcolor{#a3271f}{\sigma}\ }\ \text{standard gauge}\ \xrightarrow{\ \textcolor{#a3271f}{t}\ }\ \text{intermediate gauge}\ \xrightarrow{\ \textcolor{#a3271f}{t'}\ }\ \text{split gauge}\ \xrightarrow{\ \textcolor{#a3271f}{t''}\ }\ \text{holomorphic theory} .
$$

Along $\sigma$ impose commutation with $Q_-$ [§3.1]. Decouple non-BPS fields along $t$, $t'$ [§§3.2–3.3] and integrate them along $t''$ at $L$ [§3.4, Figure 3.1].

![**Figure 3.1.** Gluon and ghost lines vanish at the intermediate gauge. The $VD$ line vanishes at $\sigma=0$ and for $t'=1$. At $t''=1$ the contact localizes, leaving Dolbeault propagators.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-sec3-gauge-path.png)

> **Figure 3.1. Mixed line and contact line.**

Momenta $k,-k$ enter the $D,V_\mu$ ends, respectively.

$$
\begin{aligned}
\langle V_\mu^A(-k)D^B(k)\rangle_{\sigma}&=-\sigma\kappa^{AB}k_\mu\int_\varepsilon^L\mathrm d\tau\,\mathrm e^{-\tau k^2},\\
k^2\mathcal D_{\varepsilon,L}(k)&=\mathrm e^{-\varepsilon k^2}-\mathrm e^{-Lk^2}.
\end{aligned}
$$

At the endpoint $K_\varepsilon(x,y)P_{\mathrm{ac},0}$ tends distributionally to $\delta^{(4)}(x-y)P_{\mathrm{ac},0}$.

## 3.1 The BV master action and the classical twist

For $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$ take compact $\mathfrak{g}$ with invariant metric $\kappa_{AB}$, unitary matter $\mathcal{R}$ and renormalizable potentials $W$, $\overline{W}$. The BV space $\mathscr{E}$ contains

$$
\varphi^\Lambda \in \big\{V_\mu{}^A,\, \lambda_a{}^A,\, \bar{\lambda}_{\dot{a}}{}^A,\, D^A,\, \mathfrak{c}^A,\, \mathfrak{c}'_A,\, B'_A;\; \phi^I,\, \psi_a{}^I,\, F^I,\, \bar{\phi}_I,\, \bar{\psi}_{\dot{a}I},\, \bar{F}_I\big\}
$$

and antifields $\varphi^\ddagger_\Lambda$. Local polynomials and integrals give $\mathcal{F}$, $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})$ [§2.1].

> **Definition 3.1** (Off-shell $4\mathrm{D}$ $\mathcal{N}=1$ BV master action [41, Chs.⁠ 26–27], [29, §3.1]).

The commuting ghost $\xi^a \in S_+$ couples to antifields on $\mathscr{E}$. At weight $\mathrm{e}^{-S(\xi)/\hbar}$, the action satisfies $\{S(\xi), S(\xi)\} = 0$ and generates $s_\xi := \{S(\xi), -\}$.

$$
S(\xi) = S_{\mathrm{phys}} + \int_{\mathbb{R}^4}\mathrm{d}^4x\,\mathcal{L}_{\mathrm{BV}}(\xi),\qquad
\mathcal{L}_{\mathrm{BV}}(\xi) = \big(s_{\mathrm{BRST}}\varphi^\Lambda + \xi^aQ_a\varphi^\Lambda\big)\,\varphi^\ddagger_\Lambda , \tag{3.2}
$$

Here $s_{\mathrm{BRST}}$ is BRST [($s_{\mathrm{BRST}}\mathfrak{c}^A = \frac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C$), ($s_{\mathrm{BRST}}\mathfrak{c}'_A = B'_A$)] and $Q_a$ off-shell supersymmetry in Wess–Zumino gauge.

The physical action, with $W \in (\operatorname{Sym}^{\le 3}\mathcal{R}^*)^\mathfrak{g}$, $\overline{W} \in (\operatorname{Sym}^{\le 3}\mathcal{R})^\mathfrak{g}$ and $\mathcal{L}_{\overline{W}} = -\bar{F}_I\partial^I\overline{W} + \frac{1}{2}\partial^I\partial^J\overline{W}\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J$ its $\overline{W}$-part, is

$$
\begin{aligned}
S_{\mathrm{phys}} = \int\!\mathrm{d}^4x\,\bigg[&\int\!\mathrm{d}^4\theta\;\bar{\Phi}_I\big(\mathrm{e}^{+2gV}\big)^I{}_J\Phi^J + \int\!\mathrm{d}^2\theta\,\Big(-\tfrac{1}{4}\kappa_{AB}\mathcal{W}^{aA}\mathcal{W}_a{}^B + W(\Phi)\Big)\\
&+ \int\!\mathrm{d}^2\bar{\theta}\,\Big(-\tfrac{1}{4}\kappa_{AB}\bar{\mathcal{W}}_{\dot{a}}{}^A\bar{\mathcal{W}}^{\dot{a}B} + \overline{W}(\bar{\Phi})\Big)\bigg],
\end{aligned} \tag{3.3}
$$

with component densities [51, Definition 4.1].

With $\mathcal{L}_W + \mathcal{L}_{\overline{W}}$ in the interaction, $S$ at $\xi_0$ splits canonically,

$$
S(\varphi,\varphi^\ddagger; \xi_0) = S_{\mathrm{free}} + S_{\mathrm{susy}}^{(2)} + S_{\mathrm{int}},\qquad
Q_{\mathrm{BV}} := \{S_{\mathrm{free}}, -\},\qquad
\delta_{\mathrm{susy}} := \{S_{\mathrm{susy}}^{(2)}, -\}, \tag{3.4}
$$

where $S_{\mathrm{free}} = S(0)|_{g=W=\overline{W}=0}$ and $S_{\mathrm{susy}}^{(2)} = S(\xi_0)|_{g=W=\overline{W}=0} - S_{\mathrm{free}}$ obey $Q_{\mathrm{BV}}^2 = Q_{\mathrm{BV}}\delta_{\mathrm{susy}} + \delta_{\mathrm{susy}}Q_{\mathrm{BV}} = \delta_{\mathrm{susy}}^2 = 0$.

For cubic $W, \overline{W}$ of $R$-charges $\pm 2$, $S(\xi_0)$ has twisted degree $\mathrm{tdeg} := \mathrm{gh} - R = 0$ and weight $\mathrm{wt} := \Delta_{\mathrm{can}} + \frac{1}{2}R + \mathrm{tdeg} = 4$.

On fields $s_{\xi_0} = s_{\mathrm{BRST}} + Q_-$, with free terms $Q_{\mathrm{BV}}$ and free supercharge $\delta_{\mathrm{susy}}$.

> Modulo $\frac{1}{8}\kappa_{AB}\varepsilon^{\mu\nu\rho\sigma}f_{\mu\nu}{}^A f_{\rho\sigma}{}^B$, (3.3) consists of chiral $\mathrm{d}^2\theta$ integrals except $\int\mathrm{d}^2\bar{\theta}\,\overline{W}$. Keeping $\int\mathrm{d}\theta^+$ gives a primitive for their $Q_-$-variation [15, 37, 20, 9, 29].

$$
\begin{aligned}
S_{\mathrm{phys}} = \int\!\mathrm{d}^4x\,\bigg[&\int\!\mathrm{d}^4\theta\;\bar{\Phi}_I\big(\mathrm{e}^{+2gV}\big)^I{}_J\Phi^J + \int\!\mathrm{d}^2\theta\,\Big(-\tfrac{1}{4}\kappa_{AB}\mathcal{W}^{aA}\mathcal{W}_a{}^B + W(\Phi)\Big)\\
&+ \int\!\mathrm{d}^2\bar{\theta}\,\Big(-\tfrac{1}{4}\kappa_{AB}\bar{\mathcal{W}}_{\dot{a}}{}^A\bar{\mathcal{W}}^{\dot{a}B} + \overline{W}(\bar{\Phi})\Big)\bigg],
\end{aligned} \tag{3.3}
$$

> **Proposition 3.2** (Review of the classical BV canonical twist to holomorphic $BF$–$\beta\gamma$ theory [29, §3.1–§3.2]).

The gauge-invariant degree-$(-1)$ functional $\Psi_{\mathrm{tw}}$ on $\mathscr{E}|_{\mathfrak{c}'=B'=0}$ [S.2.1] satisfies $(s_{\mathrm{BRST}} + Q_-)\Psi_{\mathrm{tw}} = -S_{\mathrm{phys}} + \int\mathcal{L}_{\overline{W}}$ modulo the topological density.

Shift antifields by $\Psi_{\mathrm{tw}}$ and apply Table 3.1 for $S_{\mathrm{hol}} + S_{\mathcal{T}}$ with $\{S_{\mathrm{hol}}, S_{\mathcal{T}}\} = 0$ and acyclic action $S_{\mathcal{T}} = \int a_{uv}\,v\,u^\ddagger_{\mathrm{new}}$.

<table><tr><th>$u$</th><th>partner $v$</th><th>$a_{uv}$</th><th>$u$</th><th>partner $v$</th><th>$a_{uv}$</th></tr><tr><td>$V_{+\dot{a}}{}^A$</td><td>$\bar{\lambda}'_{\dot{a}}{}^A := \bar{\lambda}_{\dot{a}}{}^A + \tfrac{1}{2}(\nabla_{+\dot{a}}\mathfrak{c})^A$</td><td>$-2$</td><td>$\phi^I$</td><td>$\psi'_-{}^I := \psi_-{}^I + \tfrac{g}{\sqrt{2}}\mathfrak{c}^A(t_A)^I{}_J\phi^J$</td><td>$-\mathrm{i}\sqrt{2}$</td></tr><tr><td>$\lambda_+{}^A$</td><td>$D'^A := D^A - g C^A{}_{BC}\mathfrak{c}^B\lambda_+{}^C - \mathrm{i} f_{+-}{}^A$</td><td>$-1$</td><td>$\psi_+{}^I$</td><td>$F'^I := F^I - \tfrac{g}{\sqrt{2}}\mathfrak{c}^A(t_A)^I{}_J\psi_+{}^J$</td><td>$+\mathrm{i}\sqrt{2}$</td></tr></table>

**Table 3.1.**

Contractible pairs $(u, v) \in \mathcal{T}$, $\{S_{\mathrm{new}}, u\} = a_{uv}v$ [29, Table 1], and $(\mathfrak{c}'_A, B'_A)$ with $a_{uv} = +1$.

The retained $\mathcal{S} = \{\mathfrak{c}^A, V_-{}^{A\dot{a}}, \lambda_-{}^A; \bar{\phi}_I, \bar{\psi}^{\dot{a}}{}_I, \bar{F}_I\}$ and shifted antifields give Dolbeault superfields with $\mathrm{d}^2x^- := \mathrm{d} x^{-\dot{+}}\wedge\mathrm{d} x^{-\dot{-}}$,

$$
\begin{aligned}
  \mathfrak{c}^A &= \mathfrak{c}^{(0)A} + \tfrac{1}{2}\mathrm{d} x^-_{\dot{a}}V_-{}^{A\dot{a}} - \tfrac{\mathrm{i}}{4}\mathrm{d}^2x^-\,\lambda_-{}^A,&
  \mathfrak{b}_A &= \mathfrak{b}^{(0)}_A + \tfrac{1}{4}\mathrm{d} x^-_{\dot{a}}V^{\ddagger -\dot{a}}_{A,\mathrm{new}} - \tfrac{1}{8}\mathrm{d}^2x^-\,\mathfrak{c}^\ddagger_{A,\mathrm{new}},\\
  \gamma_I &= \bar{\phi}_I - \tfrac{1}{2\sqrt{2}}\mathrm{d} x^-_{\dot{a}}\bar{\psi}^{\dot{a}}{}_I + \tfrac{1}{8}\mathrm{d}^2x^-\,\bar{F}_I,&
  \beta^I &= \beta^{(0)I} - \tfrac{1}{2\sqrt{2}}\mathrm{d} x^-_{\dot{a}}\bar{\psi}^{\ddagger\dot{a}I}_{\mathrm{new}} - \tfrac{1}{8}\mathrm{d}^2x^-\,\bar{\phi}^{\ddagger I}_{\mathrm{new}},
  \end{aligned} \tag{3.5}
$$

with $\mathfrak{c}^{(0)A} = \mathfrak{c}^A$, $\mathfrak{b}^{(0)}_A = -\frac{1}{4}\kappa_{AB}f_{++}{}^B - \frac{\mathrm{i}}{2}\lambda^{\ddagger -}{}_A$ and $\beta^{(0)I} = -\bar{F}^{\ddagger I} - \frac{\mathrm{i}}{\sqrt{2}}\psi_+{}^I$, on the Dolbeault BV space $\mathscr{E}_{\mathrm{hol}} := \Omega^{0,\bullet}(\mathbb{C}^2, \mathfrak{g})[1] \oplus \Omega^{2,\bullet}(\mathbb{C}^2, \mathfrak{g}^*) \oplus \Omega^{0,\bullet}(\mathbb{C}^2, \mathcal{R}^*) \oplus \Omega^{2,\bullet}(\mathbb{C}^2, \mathcal{R})[1]$.

With the holomorphic interaction

$$
S_{\mathrm{hol,int}} := \int_{\mathbb{C}^2}\Omega\wedge\Bigl[+\tfrac{g}{2}C^A{}_{BC}\mathfrak{b}_A\mathfrak{c}^B\mathfrak{c}^C + \mathrm{i} g\mathfrak{c}^A(t_A)^J{}_I\gamma_J\beta^I - \overline{W}(\gamma)\Bigr]_{(0,2)}, \tag{3.6}
$$

the reduced action $S_{\mathrm{hol}} = \int_{\mathbb{C}^2}\Omega\wedge[\mathfrak{b}_A\bar{\partial}\mathfrak{c}^A + (\bar{\partial}\gamma_I)\beta^I]_{(0,2)} + S_{\mathrm{hol,int}}$ gives differential $s_{\mathrm{hol}}$ by antibracket with $S_{\mathrm{hol}}$.

> *Proof sketch.*

See [29, §§3.1–3.2] and §S.2.1.

The $(0,0)$ components give normalized BV letters [50, eq. 4.12]. For self-dual $f_{++}{}^A$,

$$
\hat{\psi}_+{}^I := \psi_+{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I} = \mathrm{i}\sqrt{2}\,\beta^{(0)I},\qquad
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B = -4\kappa^{AB}\mathfrak{b}^{(0)}_B, \tag{3.7}
$$

and $\gamma^{(0)}_I = \bar{\phi}_I$. Antifields cancel the equation-of-motion terms in $Q_-$ [S.2.4].

*The holomorphic theory and the standard gauge.*

For $\partial_\mu \mapsto \mathrm{i} k_\mu$, $k_{a\dot{a}} := \mathrm{i}(\sigma^\mu)_{a\dot{a}}k_\mu$ the scalar line is $\mathcal{D}_{\varepsilon,L}(k) = \int_\varepsilon^L\mathrm{e}^{-\tau k^2}\mathrm{d}\tau$. The contact $\Delta_{\varepsilon,L} := k^2\mathcal{D}_{\varepsilon,L} = \mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-L k^2}$ has position kernel $K_\varepsilon - K_L$ with heat kernel $K_L$.

In gauge $\bar{\partial}^* := 2\,\partial_+{}^{\dot{a}}\big(\tfrac{\partial}{\partial x^{-\dot{a}}}\lrcorner\,\cdot\,\big)$, $[\bar{\partial}, \bar{\partial}^*] = -\nabla^2$ the $(0,2)$-form heat kernel $K^{\mathrm{hol}}_L$ and Bochner–Martinelli propagator $P^{\mathrm{hol}}$ are

$$
\begin{gathered}
[K^{\mathrm{hol}}_L(x,y)]_\Omega = -\tfrac{1}{8}K_L(x,y)\,\mathrm{d}(x-y)^{-\dot{+}}\wedge\mathrm{d}(x-y)^{-\dot{-}},\qquad
P^{\mathrm{hol}}(\varepsilon, L) := \int_\varepsilon^L(\bar{\partial}^*\otimes\operatorname{id})K^{\mathrm{hol}}_\tau\,\mathrm{d}\tau ,\\
\langle\mathfrak{c}^{(0)A}\,\mathfrak{b}^{(1)\dot{a}}_B\rangle_{\mathrm{hol}} = \tfrac{1}{4}\delta^A{}_B k_+{}^{\dot{a}}\mathcal{D}_{\varepsilon,L}(k) = -\langle\mathfrak{c}^{(1)A\dot{a}}\,\mathfrak{b}^{(0)}_B\rangle_{\mathrm{hol}},\qquad
\langle\gamma^{(0)}_I\,\beta^{(1)\dot{a}J}\rangle_{\mathrm{hol}} = -\tfrac{1}{4}\delta_I{}^J k_+{}^{\dot{a}}\mathcal{D}_{\varepsilon,L}(k),
\end{gathered} \tag{3.8}
$$

with BV Laplacian $\Delta^{\mathrm{hol}}_L$ smeared by $K^{\mathrm{hol}}_L$.

Derivative-free $S_{\mathrm{hol,int}}$ and holomorphic $\Omega$ make $\bar{\partial}S_{\mathrm{hol,int}} = 0$ a total derivative. The master equation of $S_{\mathrm{hol}}$ reduces to $\{S_{\mathrm{hol,int}}, S_{\mathrm{hol,int}}\} = 0$.

The Lorenz–Feynman gauge breaks $Q_-$ through the vertex $\int(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A})\mathfrak{c}'_A$.

Fermions $\Psi_\sigma = -\int\mathfrak{c}'_A(\partial^\mu V_\mu{}^A + \mathrm{i}\textcolor{#a3271f}{\sigma}D^A + \frac{1}{2}(1-\textcolor{#a3271f}{\sigma}^2)\kappa^{AB}B'_B)$ yield $(1-\sigma)\int(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A})\mathfrak{c}'_A$. The operators $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$ run from $Q^{\mathrm{GF}}_{\mathrm{LF}} = Q^{\mathrm{GF}}_{\mathrm{cov}}(0)$ to $Q^{\mathrm{GF}}_{\mathrm{std}} := Q^{\mathrm{GF}}_{\mathrm{cov}}(1)$ [51, Proposition 4.2],

$$
(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0,\qquad [Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}},\qquad [\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = 0,\qquad (\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0 , \tag{3.9}
$$

Thus $[Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = -\nabla^2$. For fixed $-S_{\mathrm{int}}(\xi_0)/\hbar$ vertices the lines are [51, Table 4.1].

Standard-gauge massless lines $\langle V_{+\dot{a}}{}^A(-k)\,V_-{}^{B\dot{b}}(k)\rangle_{\mathrm{std}} = -2\kappa^{AB}\delta_{\dot{a}}{}^{\dot{b}}\mathcal{D}_{\varepsilon,L}(k)$ mix BPS and non-BPS fields, producing nonlocal vertices upon elimination.

## 3.2 The constant contact contraction

By $Q^{\mathrm{GF}}$ and $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}] = -\nabla^2$ the propagator is $P(\varepsilon,L)(k) = Q^{\mathrm{GF}}\,\Delta_{\varepsilon,L}(k)/k^2$ [51, (3.7)]. With first-order numerator its pole survives as $Q^{\mathrm{GF}}_{\mathrm{std}}\phi^I = -\bar{\phi}^{\ddagger I}$. On $D^A$, $Q^{\mathrm{GF}}_{\mathrm{std}} D^A \ni (-\nabla^2)D^\ddagger_A$ cancels it.

Choose $\iota : \mathscr{E}_{\mathrm{hol}} \hookrightarrow \mathscr{E}$, $\pi : \mathscr{E} \twoheadrightarrow \mathscr{E}_{\mathrm{hol}}$ and acyclic complement $\mathscr{E}_{\mathrm{ac}} := \ker\pi$. The constant inverse $P_{\mathrm{ac},0} : \mathscr{E} \to \mathscr{E}$ of $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$ on $\mathscr{E}_{\mathrm{ac}}$ gives the homotopy. Gauge fixing $(-\nabla^2)P_{\mathrm{ac},0}$ yields contact $P_{\mathrm{ac}}(\varepsilon, L) := (K_\varepsilon - K_L)P_{\mathrm{ac},0}$.

$$
P_{\mathrm{ac}}(\varepsilon, L)(k) = \big(k^2P_{\mathrm{ac},0}\big)\,\frac{\mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-L k^2}}{k^2} = \Delta_{\varepsilon,L}(k)\,P_{\mathrm{ac},0} \;\xrightarrow{\varepsilon\to 0^+,\,L\to\infty}\; P_{\mathrm{ac},0} , \tag{3.10}
$$

Its position-space limit is $\delta^{(4)}(x-y)P_{\mathrm{ac},0}$.

On Table 3.1 pairs and antifields, $\delta_0u = a_{uv}v \Rightarrow P_{\mathrm{ac},0} v = a_{uv}^{-1}u$ gives inverse $P_{\mathrm{ac},0}$ to $\delta_0 := (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})|_{\partial=0}$. For common targets of $Q_{\mathrm{BV}}$, $\delta_{\mathrm{susy}}$ use the orthogonal complement [S.2.1]. This persists at $\delta_\partial$.

> **Background Card: Symplectic Strong Deformation Retractions and Homological Perturbation [ZK:21-bv-paqft]**

In a strong deformation retraction $(\iota_0, \pi_0, h_0)$ of $(\mathcal{E}, \delta_0)$ onto $(\mathcal{E}', d_0)$ the degree-$-1$ cochain maps $\iota_0, \pi_0$, $h_0$ and homotopy satisfy $\pi_0\iota_0 = \operatorname{id}$, $\delta_0 h_0 + h_0\delta_0 = \operatorname{id} - \iota_0\pi_0$, $h_0^2 = h_0\iota_0 = \pi_0 h_0 = 0$ [51, (3.4)].

The retraction is *symplectic* [32] when $\iota_0$ preserves the odd pairing, $\ker\pi_0 = (\operatorname{im}\iota_0)^{\perp}$ and $h_0$ is graded-symmetric. Then $\iota_0, \pi_0$ preserve antibrackets.

If $(\delta_0 + \delta')^2 = 0$ and $\delta'h_0$ is locally nilpotent, $(\operatorname{id} + \delta' h_0)^{-1} := \sum_{\substack{k\ge 0\\\mathrm{steps}}}(-1)^k(\delta' h_0)^k$ gives the perturbed retraction [17, §2, 32],

$$
\begin{gathered}
\iota' := (\operatorname{id} + h_0\delta')^{-1}\iota_0,\qquad
\pi' := \pi_0(\operatorname{id} + \delta' h_0)^{-1},\qquad
h' := h_0(\operatorname{id} + \delta' h_0)^{-1},\\
d' := d_0 + \pi_0\delta'(\operatorname{id} + h_0\delta')^{-1}\iota_0 = \pi'(\delta_0 + \delta')\iota',
\end{gathered} \tag{3.11}
$$

symplectic for pairing-preserving $\delta'$. Under $h_0\delta' h_0 = 0$ the series terminate at $k = 1$, $h' = h_0$.

For $\delta' = \delta_\partial$ only the first correction survives.

> **Theorem 3.3** (Symplectic strong deformation retraction with a constant contact propagator).

In unshifted coordinates, translation- and $\mathrm{SU}(2)_-$-equivariant $\iota : \mathscr{E}_{\mathrm{hol}} \hookrightarrow \mathscr{E}$, $\pi : \mathscr{E} \twoheadrightarrow \mathscr{E}_{\mathrm{hol}}$ and local $P_{\mathrm{ac},0}$ preserve brackets. On $\mathscr{E}_{\mathrm{ac}} = \ker\pi$ they invert $Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}$ for every $k_\mu \in \mathbb{R}^4$,

$$
\begin{gathered}
\pi\iota = \operatorname{id}_{\mathscr{E}_{\mathrm{hol}}},\qquad (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0} + P_{\mathrm{ac},0}(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}) = \operatorname{id}_{\mathscr{E}} - \iota\pi,\\
P_{\mathrm{ac},0}^2 = P_{\mathrm{ac},0}\iota = \pi P_{\mathrm{ac},0} = 0,\qquad \pi Q^{\mathrm{GF}}_{\mathrm{std}}\iota = \bar{\partial}^* .
\end{gathered} \tag{3.12}
$$

The nonzero components of $P_{\mathrm{ac},0}$ are in [S.2.5], including

$$
P_{\mathrm{ac},0}\psi_-{}^I = \tfrac{\mathrm{i}}{\sqrt{2}}\phi^I,\quad
P_{\mathrm{ac},0} F^I = \tfrac{1}{3}\bar{F}^{\ddagger I} - \tfrac{\mathrm{i}\sqrt{2}}{3}\psi_+{}^I,\quad
P_{\mathrm{ac},0}\bar{\lambda}_{\dot{a}}{}^A = -\tfrac{1}{2}V_{+\dot{a}}{}^A,\quad
P_{\mathrm{ac},0} D^A = -\lambda_+{}^A . \tag{3.13}
$$

The map $\pi$ kills contractible pairs and antifields. On the complement (S.2.6) gives $\pi(\psi_+{}^I) = \frac{\mathrm{i}\sqrt{2}}{3}\beta^{(0)I}$, $\pi(\bar{F}^{\ddagger I}) = -\frac{2}{3}\beta^{(0)I}$. The closed embedding $\iota$ is tabulated in S.2.2.

> *Proof sketch.*

The block inverse $P_{\mathrm{ac},0}$ contracts $\delta_0$ to $(\mathscr{E}_{\mathrm{hol}}, 0)$. By $P_{\mathrm{ac},0}\delta_\partial P_{\mathrm{ac},0} = 0$, (3.11) truncates, preserving $P_{\mathrm{ac},0}$ and giving $\iota = (\operatorname{id} - P_{\mathrm{ac},0}\delta_\partial)\iota_0$, $\pi = \pi_0(\operatorname{id} - \delta_\partial P_{\mathrm{ac},0})$, $\pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\iota = \bar{\partial}$.

$$
\begin{gathered}
\iota' := (\operatorname{id} + h_0\delta')^{-1}\iota_0,\qquad
\pi' := \pi_0(\operatorname{id} + \delta' h_0)^{-1},\qquad
h' := h_0(\operatorname{id} + \delta' h_0)^{-1},\\
d' := d_0 + \pi_0\delta'(\operatorname{id} + h_0\delta')^{-1}\iota_0 = \pi'(\delta_0 + \delta')\iota',
\end{gathered} \tag{3.11}
$$

Proof in §S.2.3.

*Interacting tree projection.*

For $s = Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} + s_{\mathrm{int}}$-closed $\operatorname{tr}(\bar{\phi}\,\nabla_{+\dot{a}}\hat{\psi}_+)$ with $s_{\mathrm{int}} := \{S_{\mathrm{int}}, -\}$, gluon terms of $\nabla_{+\dot{a}} = \partial_{+\dot{a}} - \mathrm{i} g[V_{+\dot{a}}, -]$ can violate $\pi(s\mathcal{O}) = s_{\mathrm{hol}}(\pi\mathcal{O})$.

> Extend $\pi, \iota$ by multiplication $\pi_{\mathrm{alg}}, \iota_{\mathrm{alg}}$ and $P_{\mathrm{ac},0}$ by homotopy $P_{\mathrm{ac},0}^{\mathrm{poly}}$ [40, (S.2.8)]. The derivation $s_{\mathrm{int}}$ raises arity on $\mathscr{O}(\mathscr{E})$. By (3.11),

$$
\begin{gathered}
\iota' := (\operatorname{id} + h_0\delta')^{-1}\iota_0,\qquad
\pi' := \pi_0(\operatorname{id} + \delta' h_0)^{-1},\qquad
h' := h_0(\operatorname{id} + \delta' h_0)^{-1},\\
d' := d_0 + \pi_0\delta'(\operatorname{id} + h_0\delta')^{-1}\iota_0 = \pi'(\delta_0 + \delta')\iota',
\end{gathered} \tag{3.11}
$$

$$
\begin{gathered}
\iota_\infty := \big(\operatorname{id} + P_{\mathrm{ac},0}^{\mathrm{poly}} s_{\mathrm{int}}\big)^{-1}\iota_{\mathrm{alg}},\qquad P_{\mathrm{ac},\infty} := P_{\mathrm{ac},0}^{\mathrm{poly}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1},\\
\pi_\infty := \pi_{\mathrm{alg}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1} : \mathscr{O}_{\mathrm{loc}}(\mathscr{E}) \to \mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}),\qquad
\pi_\infty\circ s = s_{\mathrm{hol}}\circ\pi_\infty .
\end{gathered} \tag{3.14}
$$

At $\hbar^0$ the rooted $S_{\mathrm{int}}$-trees of $\pi_\infty(\mathcal{O})$ attach to $\mathcal{O}$ by $P_{\mathrm{ac},0}$, with leaves projected by $\pi$. This integrates out $\mathscr{E}_{\mathrm{ac}}$ [Figure S.2.1].

Disjoint trees give multiplicativity $\pi_\infty(\mathcal{O}_1\mathcal{O}_2) = \pi_\infty(\mathcal{O}_1)\,\pi_\infty(\mathcal{O}_2)$. On single letters,

$$
\pi_\infty(\Phi) = \pi(\Phi) - \pi_\infty\!\Big(\big\{S_{\mathrm{int}},\, P_{\mathrm{ac},0}\Phi\big\}\Big). \tag{3.15}
$$

BPS-letter trees vanish. Loops enter in §3.5.

> **Proposition 3.4** (Off-shell BPS letter dictionary and exact collapse of nonlinear tails).

The free embedding sends $(0,0)$-forms to (3.7) by (S.2.9). On these letters,

$$
\hat{\psi}_+{}^I := \psi_+{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I} = \mathrm{i}\sqrt{2}\,\beta^{(0)I},\qquad
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B = -4\kappa^{AB}\mathfrak{b}^{(0)}_B, \tag{3.7}
$$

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

for every jet polynomial $X$.

> *Proof sketch.*

Since $P_{\mathrm{ac},0}$ kills $\bar{\phi}, \phi, V_+, \psi_+, \bar{F}^\ddagger, \lambda^{\ddagger -}$, (3.15) stops. Multiplicativity removes gluon tails.

Proof in §S.2.4.

## 3.3 The affine $(t, t')$-homotopy to the split gauge

At the split endpoint of $t$, $t'$ propagates $\iota(\mathscr{E}_{\mathrm{hol}})$ by $\bar{\partial}^*$ and $\mathscr{E}_{\mathrm{ac}}$ by contact $P_{\mathrm{ac},0}$,

$$
Q^{\mathrm{GF}}_{\mathrm{split}} := \iota\bar{\partial}^*\pi + (-\nabla^2)P_{\mathrm{ac},0} ,\qquad
[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{split}}] = \iota[\bar{\partial},\bar{\partial}^*]\pi + (-\nabla^2)(\operatorname{id}_{\mathscr{E}} - \iota\pi) = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}}. \tag{3.17}
$$

Square-zero $Q_0, Q_1$ of degree $-1$ satisfy $((1-u)Q_0 + uQ_1)^2 = u(1-u)[Q_0, Q_1]$. For vectors and ghosts $[Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{split}}] \neq 0$ requires the intermediate gauge

$$
Q^{\mathrm{GF}}_{\mathrm{mid}} := \iota\pi Q^{\mathrm{GF}}_{\mathrm{std}}\iota\pi + (\operatorname{id}_{\mathscr{E}}-\iota\pi)Q^{\mathrm{GF}}_{\mathrm{std}}(\operatorname{id}_{\mathscr{E}}-\iota\pi) \tag{3.18}
$$

Both commutators vanish, so both segments are admissible.

> **Lemma 3.5** (Block decomposition of $Q^{\mathrm{GF}}_{\mathrm{std}}$, intermediate gauge $Q^{\mathrm{GF}}_{\mathrm{mid}}$, and the affine $(t, t')$-homotopies).

Along $\mathscr{E} = \iota(\mathscr{E}_{\mathrm{hol}}) \oplus \mathscr{E}_{\mathrm{ac}}$ split $Q^{\mathrm{GF}}_{\mathrm{std}}$ into the holomorphic block $Q^{\mathrm{GF}}_{\mathrm{hol}}$, in- and out-mixing $Q^{\mathrm{GF}}_{\mathrm{in}}$, $Q^{\mathrm{GF}}_{\mathrm{out}}$ and covariant acyclic block $Q^{\mathrm{GF}}_{\mathrm{ac}}$,

$$
\begin{gathered}
Q^{\mathrm{GF}}_{\mathrm{std}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}} + Q^{\mathrm{GF}}_{\mathrm{ac}},\qquad
Q^{\mathrm{GF}}_{\mathrm{hol}} := \iota\pi Q^{\mathrm{GF}}_{\mathrm{std}}\iota\pi = \iota\bar{\partial}^*\pi,\qquad
Q^{\mathrm{GF}}_{\mathrm{ac}} := (\operatorname{id}_{\mathscr{E}}-\iota\pi)Q^{\mathrm{GF}}_{\mathrm{std}}(\operatorname{id}_{\mathscr{E}}-\iota\pi),\\
Q^{\mathrm{GF}}_{\mathrm{in}} := \iota\pi Q^{\mathrm{GF}}_{\mathrm{std}}(\operatorname{id}_{\mathscr{E}}-\iota\pi),\qquad
Q^{\mathrm{GF}}_{\mathrm{out}} := (\operatorname{id}_{\mathscr{E}}-\iota\pi)Q^{\mathrm{GF}}_{\mathrm{std}}\iota\pi,
\end{gathered} \tag{3.19}
$$

so that $Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + Q^{\mathrm{GF}}_{\mathrm{ac}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (-\nabla^2)P_{\mathrm{ac},0}$.

(1) On matter $Q^{\mathrm{GF}}_{\mathrm{ac}} = (-\nabla^2)P_{\mathrm{ac},0}$, hence $Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{split}}$ [blocks (S.2.10)–(S.2.14)].

(2) $(Q^{\mathrm{GF}}_{\mathrm{mid}})^2 = [Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{mid}}] = [Q^{\mathrm{GF}}_{\mathrm{mid}}, Q^{\mathrm{GF}}_{\mathrm{split}}] = 0$.

Consequently the two affine families of gauge-fixing operators

$$
\begin{align}
Q^{\mathrm{GF}}_{t,0} &:= (1 - \textcolor{#a3271f}{t})\,Q^{\mathrm{GF}}_{\mathrm{std}} + \textcolor{#a3271f}{t}\,Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (1 - \textcolor{#a3271f}{t})\big(Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}}\big) + Q^{\mathrm{GF}}_{\mathrm{ac}},\qquad t \in [0,1], \tag{3.20} \\
Q^{\mathrm{GF}}_{1,t'} &:= (1 - \textcolor{#a3271f}{t'})\,Q^{\mathrm{GF}}_{\mathrm{mid}} + \textcolor{#a3271f}{t'}\,Q^{\mathrm{GF}}_{\mathrm{split}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (1 - \textcolor{#a3271f}{t'})\,Q^{\mathrm{GF}}_{\mathrm{ac}} + \textcolor{#a3271f}{t'}\,(-\nabla^2)P_{\mathrm{ac},0},\qquad t' \in [0,1], \tag{3.21}
\end{align}
$$

satisfy $(Q^{\mathrm{GF}}_{t,0})^2 = [Q^{\mathrm{GF}}_{t,0}, \partial_tQ^{\mathrm{GF}}_{t,0}] = 0$, $(Q^{\mathrm{GF}}_{1,t'})^2 = [Q^{\mathrm{GF}}_{1,t'}, \partial_{t'}Q^{\mathrm{GF}}_{1,t'}] = 0$ and $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{t,0}] = [Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{1,t'}] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}}$ for all $(t, t') \in [0,1]^2$; on matter $Q^{\mathrm{GF}}_{1,t'} = Q^{\mathrm{GF}}_{\mathrm{split}}$.

At $(t, t') = (1, 1)$ the propagator is

$$
P^{\mathrm{split}}(\varepsilon, L) = (\iota\otimes\iota)\,P^{\mathrm{hol}}(\varepsilon, L) + P_{\mathrm{ac}}(\varepsilon, L). \tag{3.22}
$$

> *Proof sketch.*

By $Q^{\mathrm{GF}}_{\mathrm{out}}Q^{\mathrm{GF}}_{\mathrm{in}} = 0$ and the blocks of $(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0$, $(Q^{\mathrm{GF}}_{\mathrm{mid}})^2 = [Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{mid}}] = 0$. Then $[Q^{\mathrm{GF}}_{\mathrm{ac}}, P_{\mathrm{ac},0}] = 0$ gives $[Q^{\mathrm{GF}}_{\mathrm{mid}}, Q^{\mathrm{GF}}_{\mathrm{split}}] = 0$. The straight-segment identity proves (2).

Proof in §S.2.5.

On $t$, $t'$ use [51, Tables 4.2–4.4]. On $t$ the mixed gluon line is $\langle V_{+\dot{a}}{}^A(-k)\,V_-{}^{B\dot{b}}(k)\rangle_t =-2\textcolor{#a3271f}{(1 - t)}\kappa^{AB}\delta_{\dot{a}}{}^{\dot{b}}\mathcal{D}_{\varepsilon,L}(k)$.

At $(t, t') = (1, 1)$ lines meeting $V_{+\dot{a}}$ or $\phi$ vanish, $\textcolor{#a3271f}{P^{\mathrm{split}}_{V_+\bullet} = P^{\mathrm{split}}_{\phi\bullet} = 0}$.

## 3.4 Integrating out the contractible sector along $t''$

In split gauge every line in $\mathscr{E}_{\mathrm{ac}}$ is $\Delta_{\varepsilon,L}P_{\mathrm{ac},0}$.

Integrating $\mathscr{E}_{\mathrm{ac}}$ on $[L, \infty)$ with weight $t''$ multiplies each external $\mathscr{E}_{\mathrm{ac}}$ by $\textcolor{#a3271f}{(1 - t'')}$.

On internal contact lines it gives the kernel

$$
\mathrm{e}^{-\varepsilon k^2} - \textcolor{#a3271f}{(1 - t'')}\mathrm{e}^{-L k^2} \xrightarrow{\ t''\to 1,\ \varepsilon\to 0^+\ } \delta^{(4)}(x-y).
$$

A closed unimodular canonical map transfers the $\beta^{(0)}$ weight from $\psi_+$ to $\bar{F}^\ddagger$ affinely in $t''$ [S.2.1].

At $t'' = 1$ there remain $P^{\mathrm{hol}}$ and the cubic vertices of $-S_{\mathrm{hol,int}}/\hbar$.

The connected Wick sum $\mathcal{W}$ [§2.1] yields $S_{\mathrm{hol,int}}[L] = -\hbar\log(\lim_{\varepsilon\to 0^+}\mathrm{e}^{\hbar\partial_{P^{\mathrm{hol}}(\varepsilon,L)}}\mathrm{e}^{-S_{\mathrm{hol,int}}/\hbar})$.

> **Input 3.6** (Ultraviolet finiteness of holomorphic theories [42, Theorem 3.4, Proposition 4.4], [39, Theorem 5, Corollary 4]).

In gauge $\bar{\partial}^*$ on $\mathbb{C}^2$ the $\mathcal{W}(P^{\mathrm{hol}}(\varepsilon,L), S_{\mathrm{hol,int}})$ graphs converge at $\varepsilon \to 0^+$ to $S_{\mathrm{hol,int}}^{\mathrm{CT}}(\varepsilon) = 0$. Obstruction $\lim_{L\to 0^+}O_1[L]$ sums three-vertex wheels [2.3(3)]. Without self-loops, decorated graphs converge distributionally at $\varepsilon \to 0^+$.

By 4.5 the $n$-loop term of $S_{\mathrm{hol,int}}[L]$ vanishes for $n \ge 2$. Finite smeared sources in $(0,0)$-forms and $\partial_{+\dot{a}}$ require no counterterms [S.2.2].

## 3.5 The regularized quantum twist map

*Step 1: absorbing $S_{\mathrm{susy}}^{(2)}$ by an elementary field–antifield shift.*

Renormalize physical graphs with kinetic operator $Q_{\mathrm{BV}}$ and interaction $S_{\mathrm{susy}}^{(2)} + \mathcal{V}$.

With $\mathcal{K}_L := \int_0^L\mathrm{e}^{\tau\nabla^2}\mathrm{d}\tau$, so $\mathcal{K}_L(-\nabla^2) = \operatorname{id} - \mathrm{e}^{L\nabla^2}$, attaching $S_{\mathrm{susy}}^{(2)}$ to $P(0,L) = \mathcal{K}_LQ^{\mathrm{GF}}_{\mathrm{std}}$ defines the shift

$$
\Xi_L := \operatorname{id}_{\mathscr{E}} + \mathcal{K}_L\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}} ,\qquad \Xi_\infty\psi_+{}^I = \hat{\psi}_+{}^I,\quad \Xi_\infty f^{(1)}_{++}{}^A = \hat{f}_{++}^{(1)A}, \tag{3.23}
$$

acting multiplicatively on composite operators.

At $\mathcal{V}^B(\varepsilon) := \mathcal{V} - \mathcal{V}^{\mathrm{CT}}(\varepsilon)$ minimal subtraction [2.3(1)] gives $\mathcal{S}^{(Q)}_L(\mathcal{V}) := \lim_{\varepsilon\to 0^+}\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\mathrm{e}^{-\mathcal{V}^B(\varepsilon)/\hbar}$ with free differential $Q \in \{Q_{\mathrm{BV}}, Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}\}$. Both sides use $P(\varepsilon,L) = \int_\varepsilon^LQ^{\mathrm{GF}}_{\mathrm{std}} K_\tau\,\mathrm{d}\tau$ by $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = 0$.

> **Proposition 3.7** (Explicit action of $\Xi_L$ and exact $Z_{\mathrm{dress}}^{\mathrm{min}} = \operatorname{id}$ in the standard gauge).

In $Q^{\mathrm{GF}}_{\mathrm{std}}$ the map $\Xi_L$ fixes antifields and shifts fields by (S.2.17), with inverse $\operatorname{id}_{\mathscr{E}} - \mathcal{K}_L\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}}$.

It preserves $\{-,-\}$, $\Delta_L$ and obeys $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\Xi_L = \Xi_L(Q_{\mathrm{BV}}+\mathrm{e}^{L\nabla^2}\delta_{\mathrm{susy}})$, sending $S_{\mathrm{susy}}^{(2)} + \mathcal{V}^B(\varepsilon)$ graphs to $\Xi_\varepsilon(\mathcal{V}^B(\varepsilon))$ at each $0 S.2.18)].

In minimal subtraction at $Q^{\mathrm{GF}}_{\mathrm{std}}$, $(S_{\mathrm{susy}}^{(2)} + \mathcal{V})^{\mathrm{CT}}(\varepsilon) = \mathcal{V}^{\mathrm{CT}}(\varepsilon)$. Perturbative agreement is [24, 18]

$$
\Xi_L\Big(\mathrm{e}^{+S_{\mathrm{susy}}^{(2)}/\hbar}\mathcal{S}_L^{(Q_{\mathrm{BV}})}\big(S_{\mathrm{susy}}^{(2)} + \mathcal{V}\big)\Big) = \mathcal{S}_L^{(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})}\big(Z_{\mathrm{dress}}(\mathcal{V})\big),\qquad Z_{\mathrm{dress}}^{\mathrm{min}} = \operatorname{id} ; \tag{3.24}
$$

For prescription $\mathcal{S}_L^{(Q_{\mathrm{BV}})}\circ Z_{\mathrm{scheme}}$ apply $Z_{\mathrm{dress}} = Z_{\mathrm{scheme}}$ with finite local coupling change $Z_{\mathrm{scheme}}$ [38, §2].

> *Proof sketch.*

By (3.9), $\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}}$ sends fields to antifields and squares to zero. Each $S_{\mathrm{susy}}^{(2)}$ pairs one of each, so $-S_{\mathrm{susy}}^{(2)}$ shifts its field. The $\mathcal{K}_\varepsilon = O(\varepsilon)$ times $\varepsilon^{-1}$ pole cancels $-\mathcal{V}^{\mathrm{CT}}(\varepsilon)$.

$$
(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0,\qquad [Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}},\qquad [\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = 0,\qquad (\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0 , \tag{3.9}
$$

Proof in §S.2.7.

*Step 2: gauge-interval homotopy lifting.*

On either $Q^{\mathrm{GF}}_{\mathrm{std}} \xrightarrow{t} Q^{\mathrm{GF}}_{\mathrm{mid}} \xrightarrow{t'} Q^{\mathrm{GF}}_{\mathrm{split}}$ segment [3.5], the $t$ derivative marks $\partial_t P_t$.

> **Theorem 3.8** (Gauge-interval homotopy lifting along $Q^{\mathrm{GF}}_{\mathrm{std}} \to Q^{\mathrm{GF}}_{\mathrm{mid}} \to Q^{\mathrm{GF}}_{\mathrm{split}}$).

Take either commuting segment $(1-t)Q^{\mathrm{GF}}_0 + tQ^{\mathrm{GF}}_1$, $t \in [0,1]$, $[Q^{\mathrm{GF}}_0, Q^{\mathrm{GF}}_1] = 0$ of Lemma 3.5 with difference $\mathrm{d} G = Q^{\mathrm{GF}}_1 - Q^{\mathrm{GF}}_0$.

(1) *Family kernels.*

The marked-edge propagator $P'_t(\varepsilon,L)(x,y) := \big(\textcolor{#a3271f}{(1-t)}Q^{\mathrm{GF}}_0 + \textcolor{#a3271f}{t}Q^{\mathrm{GF}}_1\big)\,\mathrm{d} G\int_\varepsilon^L \ell\,K_\ell(x,y)\,\mathrm{d}\ell$ and the boundary kernel $R_t(\ell)(x,y) := \mathrm{d} G\,\ell\,K_\ell(x,y)$ satisfy

$$
\big[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}},\; P'_t(\varepsilon,L)\big] = \partial_t P_t(\varepsilon,L) + R_t(\varepsilon) - R_t(L) . \tag{3.25}
$$

On the interval take free differential $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} + \mathrm{d}_{\mathrm{dR}}$, $\mathrm{d}_{\mathrm{dR}} = \mathrm{d} t\,\partial_t$ with $\mathrm{d} t$ on the left,

$$
\widetilde{K}_\ell = K_\ell - \mathrm{d} t\,R_t(\ell),\qquad
  \widetilde{P}(\varepsilon,L) = P_t(\varepsilon,L) + \mathrm{d} t\,P'_t(\varepsilon,L),\qquad
  \big(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} + \mathrm{d}_{\mathrm{dR}}\big)\widetilde{P}(\varepsilon,L) = \widetilde{K}_\varepsilon - \widetilde{K}_L . \tag{3.26}
$$

On functionals $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, \partial_{P'_t}] = \sigma\big(\partial_t(\partial_{P_t}) + \partial_{R_t(\varepsilon)} - \partial_{R_t(L)}\big)$, with sign $\sigma = \pm1$ from Lemma 2.1.

(2) *Quantizations.*

Modulo $\hbar^{n+1}$, transport along $t \in [0,1]$ maps $\{S_{\mathrm{int},0}[L]\}$ in gauge $Q^{\mathrm{GF}}_0$ to $\{S_{\mathrm{int},1}[L]\}$ in gauge $Q^{\mathrm{GF}}_1$.

Up to BV homotopy, mark edge $P'_t$ or cut $R_t(\varepsilon)$ and act canonically by local $O'_t$, preserving QME obstructions and finite-jet locality.

(3) *Local operators.*

In $\hat{s}_{\mathrm{fam}} = \mathrm{d} t\,\partial_t + \hat{s}_t + \mathrm{d} t\,u_t$ use the local differential $\hat{s}_t = s_0 + \hbar s_{1,t} + \hbar^2s_{2,t} + \cdots$ [2.4] at $t$. Map $u_t = \hbar u_{1,t} + \hbar^2u_{2,t} + \cdots$ transports insertions.

It obeys $\partial_t\hat{s}_t = [\hat{s}_t, u_t]$, and the ordered exponential

$$
\begin{gathered}
  \mathcal{T}_{\mathrm{path}} = \mathrm{P}\exp\Big(-\int_0^1u_t\,\mathrm{d} t\Big) = 1 - \hbar U_1 + \hbar^2\Big(-U_2 + \int_0^1u_{1,t}\,U_1(t)\,\mathrm{d} t\Big) + \mathcal{O}(\hbar^3),\\
  U_n = \int_0^1u_{n,t}\,\mathrm{d} t,\qquad U_1(t) = \int_0^tu_{1,v}\,\mathrm{d} v,
  \end{gathered} \tag{3.27}
$$

gives $\hat{s}_{(1)}\mathcal{T}_{\mathrm{path}} = \mathcal{T}_{\mathrm{path}}\hat{s}_{(0)}$, with $\hat{s}_{(i)}$ the local differential in gauge $Q^{\mathrm{GF}}_i$.

At order $\hbar^2$,

$$
s_2^{(1)} - s_2^{(0)} = \int_0^1\big[s_{1,t}, u_{1,t}\big]\,\mathrm{d} t + \big[s_0, U_2\big]. \tag{3.28}
$$

Compose along $Q^{\mathrm{GF}}_{\mathrm{std}} \to Q^{\mathrm{GF}}_{\mathrm{mid}} \to Q^{\mathrm{GF}}_{\mathrm{split}}$ and apply (3.28) twice for $s_2^{\mathrm{split}} - s_2^{\mathrm{std}}$.

> *Proof.*

*Step 1 (kernel identity).*

Using $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_i] = -\nabla^2$, $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, \mathrm{d} G] = 0$, $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, P'_t] = \mathrm{d} G\int_\varepsilon^L\ell\,(-\nabla^2)K_\ell\,\mathrm{d}\ell$ and $(-\nabla^2)K_\ell = -\partial_\ell K_\ell$, integration by parts gives $\int_\varepsilon^L\ell\,(-\partial_\ell K_\ell)\,\mathrm{d}\ell = \varepsilon K_\varepsilon - L K_L + \int_\varepsilon^L K_\ell\,\mathrm{d}\ell$. This is (3.25) by $\partial_t P_t = \mathrm{d} G\int_\varepsilon^L K_\ell\,\mathrm{d}\ell$.

$$
\big[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}},\; P'_t(\varepsilon,L)\big] = \partial_t P_t(\varepsilon,L) + R_t(\varepsilon) - R_t(L) . \tag{3.25}
$$

*Step 2 (family kernels).*

$[\mathrm{d}_{\mathrm{dR}}, Q^{\mathrm{GF}}_t] = \mathrm{d} t\,\mathrm{d} G$ commutes with $-\nabla^2$, so $\mathrm{e}^{-\ell(-\nabla^2 + \mathrm{d} t\,\mathrm{d} G)} = \widetilde{K}_\ell$, $\int_\varepsilon^LQ^{\mathrm{GF}}_t\widetilde{K}_\ell\,\mathrm{d}\ell = \widetilde{P}$, and Step 1 gives (3.26).

$$
\widetilde{K}_\ell = K_\ell - \mathrm{d} t\,R_t(\ell),\qquad
  \widetilde{P}(\varepsilon,L) = P_t(\varepsilon,L) + \mathrm{d} t\,P'_t(\varepsilon,L),\qquad
  \big(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} + \mathrm{d}_{\mathrm{dR}}\big)\widetilde{P}(\varepsilon,L) = \widetilde{K}_\varepsilon - \widetilde{K}_L . \tag{3.26}
$$

*Step 3 (quantizations).*

By (3.25), $\partial_t\mathrm{e}^{\hbar\partial_{P_t(\varepsilon,L)}}\mathrm{e}^{-S_{\mathrm{int},t}^B(\varepsilon)/\hbar}$ is $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}-\hbar\Delta_L)$-exact with one marked $P'_t$, modulo endpoint terms at $\varepsilon$, $L$.

$$
\big[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}},\; P'_t(\varepsilon,L)\big] = \partial_t P_t(\varepsilon,L) + R_t(\varepsilon) - R_t(L) . \tag{3.25}
$$

Subtract poles [2.3(1)]. At order $\hbar$ the shift $S_{\mathrm{int},t} \mapsto S_{\mathrm{int},t} - \int_0^t O'_u\,\mathrm{d} u$ cancels the defect, giving $\widetilde{P}$, $S^B_{\mathrm{int},t} + \mathrm{d} t\,J^B_t$ up to homotopy. The $\ell$ in $P'_t$ preserves finite-jet locality.

*Step 4 (operators).*

The cut identity [51, eq. 3.19] over the interval defines $\hat{s}_{\mathrm{fam}}$ by Step 2 and Lemma 2.1.

Gauge independence of $s_0$ and $0 = \hat{s}_{\mathrm{fam}}^2 = \hat{s}_t^2 + \mathrm{d} t\,(\partial_t\hat{s}_t - [\hat{s}_t, u_t])$ give $u_t = O(\hbar)$. Maps $\mathcal{T}_t\hat{s}_{(0)}\mathcal{T}_t^{-1}$, $\hat{s}_t$ have the same flow and initial value, yielding (3.27) and its order-$\hbar^2$ integral (3.28).

Details in §S.2.8.

Transport $u_t$ marks $P'_t$ or cuts $-R_t(\varepsilon)$ and adds the $J^{\mathrm{loc}}_t$ bracket.

> **Remark 3.9** (The local part of the transport).

Along $Q^{\mathrm{GF}}_{t,0}$ the $J^{\mathrm{loc}}_{1,t}$ bracket finitely renormalizes $\hat{\psi}_+$, $\hat{f}_{++}$. It vanishes on letters along $Q^{\mathrm{GF}}_{1,t'}$.

Marked two- and three-point bulk graphs determine one-loop transport’s rational part [§S.2.9].

*Step 3: Gaussian pushforward.*

In split gauge $\mathscr{E}_{\mathrm{ac}}$ has tail $P_{\mathrm{ac}}(L,\infty) = K_LP_{\mathrm{ac},0}$ [Figure S.2.2]. Antibracket preservation [3.3] permits Gaussian integration.

> **Input 3.10** (Odd-symplectic Gaussian BV integration [32], [14, Ch. 2]).

For bracket-preserving $(\iota, \pi, P_{\mathrm{ac},0})$ from $(\mathscr{E}, Q)$ to $(\mathscr{E}_{\mathrm{red}}, Q_{\mathrm{red}})$, Gaussian integration over $\mathscr{E}_{\mathrm{ac}} = \ker\pi$ with line $P_{\mathrm{ac}}$ gives $\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}}}\big(Q - \hbar\Delta\big) = \big(Q_{\mathrm{red}} - \hbar\Delta_{\mathrm{red}}\big)\,\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}}}$.

Finite-$L$ pushforward is local in the parametrix and finite jets [S.2.3].

> **Proposition 3.11** (Gaussian BV pushforward over $\mathscr{E}_{\mathrm{ac}}$).

In the gauge $Q^{\mathrm{GF}}_{\mathrm{split}}$,

$$
P_{\mathrm{ac}}(L,\infty) + P^{\mathrm{split}}(\varepsilon, L) = (\iota\otimes\iota)P^{\mathrm{hol}}(\varepsilon, L) + P_{\mathrm{ac}}(\varepsilon, \infty),\qquad P_{\mathrm{ac}}(\varepsilon,\infty)(x,y) = K_\varepsilon(x,y)P_{\mathrm{ac},0}, \tag{3.29}
$$

and $\mathcal{T}_{\mathrm{push}}(S_{\mathrm{int}})[L] := -\hbar\log\big(\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}}\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar}\big)$ intertwines the flows across $0

$$
\begin{gathered}
\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}}\big(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} - \hbar\Delta_L\big) = \big(\bar{\partial}-\hbar\Delta^{\mathrm{hol}}_L\big)\,\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}},\\
\mathrm{e}^{-\mathcal{T}_{\mathrm{push}}(S_{\mathrm{int}})[L]/\hbar} = \lim_{\varepsilon\to 0^+}\mathrm{e}^{\hbar\partial_{P^{\mathrm{hol}}(\varepsilon,L)}}\pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(\varepsilon,\infty)}}\mathrm{e}^{-S_{\mathrm{int}}^B(\varepsilon)/\hbar}.
\end{gathered} \tag{3.30}
$$

> *Proof sketch.*

Add $K_LP_{\mathrm{ac},0}$ to (3.22). At $(L, L')$ pushforward commutes with flow. Use Input 3.10 of Theorem 3.3.

$$
P^{\mathrm{split}}(\varepsilon, L) = (\iota\otimes\iota)\,P^{\mathrm{hol}}(\varepsilon, L) + P_{\mathrm{ac}}(\varepsilon, L). \tag{3.22}
$$

Proof in §S.2.10.

Composition gives Definition 5.1 on actions and local operators.
