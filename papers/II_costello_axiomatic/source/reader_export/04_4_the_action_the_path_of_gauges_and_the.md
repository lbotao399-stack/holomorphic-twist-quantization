# 4 The action, the path of gauges and the complete Feynman rules

Fix $\mathcal{N}=1$ data $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$ with compact reductive algebra $\mathfrak{g}$, invariant form $\kappa_{AB}$, finite-dimensional unitary matter $\mathcal{R}$, generators $(t_A)^I{}_J$ and renormalizable superpotentials.

Use $\nabla_\mu = \partial_\mu - \mathrm{i} gV_\mu$, $\delta_{\mathrm{gauge}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A$, $\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J$ and bispinor coordinates $x^{a\dot{a}}$ with holomorphic derivatives $\partial_{+\dot{a}} = (\sigma^\mu)_{+\dot{a}}\partial_\mu$ (Appendix A).

The propagator is affine along each gauge parameter $\sigma, t, t' \in [0,1]$:

$$
Q^{\mathrm{GF}}_{\mathrm{LF}}\ \xrightarrow{\ \sigma\ }\ \text{standard gauge}\ \xrightarrow{\ t\ }\ \text{intermediate gauge}\ \xrightarrow{\ t'\ }\ \text{split gauge}.
$$

Vary $\sigma$ from $Q^{\mathrm{GF}}_{\mathrm{LF}}$ ($\sigma = 0$) to the $Q_-$-preserving endpoint ($\sigma = 1$). Then $t$ removes BPS–non-BPS mixing and $t'$ removes massless non-BPS propagation.

The final segment $t''$ integrates out the contractible sector on $\mathbb{C}^2$ (Paper III [27]).

![**Figure 4.1.** Gauge path on $\mathbb{C}^2$ (§§4.2, 4.3). Paper III [27] integrates out the contractible sector. Waves carry $V_\mu$, dots ghosts, arrows matter. Blue marks contacts $\mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-Lk^2}$, green Dolbeault lines. Mixed $\langle V_\mu(-k)D(k)\rangle_\sigma = -\sigma\kappa^{AB}k_\mu\mathcal{D}_{\varepsilon,L}(k)$ vanishes at $\sigma = 0$ and from $t' = 1$ onward.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-sec3-gauge-path.png)

## 4.1 Off-shell BV action and the BPS letters

The BV space $\mathscr{E}$ contains $V_\mu{}^A, \lambda_a{}^A, \bar{\lambda}_{\dot{a}}{}^A, D^A, \mathfrak{c}^A, \mathfrak{c}'_A, B'_A$, $\phi^I, \psi_a{}^I, F^I, \bar{\phi}_I, \bar{\psi}_{\dot{a}I}, \bar{F}_I$ and antifields $\varphi^\ddagger_\Lambda$. Local functionals $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})$ integrate polynomials in their finite jets.

> **Definition 4.1** (Off-shell $4\mathrm{D}$ $\mathcal{N}=1$ BV master action [18, Chs.⁠ 26–27], [13, §3.1]).

On $\mathscr{E}$ use Appendix A, $C_{ABC} := \kappa_{AE}C^E{}_{BC}$ and rigid $\xi^a \in \mathbb{S}_+$. With $\mathrm{e}^{-S(\xi)/\hbar}$ and $s_\xi\mathcal{O} := \{S(\xi), \mathcal{O}\}$, the action $S(\xi) = \int_{\mathbb{R}^4}\mathrm{d}^4x\,(\mathcal{L}_{\mathrm{vec}} + \mathcal{L}_{\mathrm{mat}} + \mathcal{L}_{\mathrm{pot}} + \mathcal{L}_{\mathrm{BV}}(\xi))$ satisfies $\{S(\xi), S(\xi)\} = 0$ with densities

$$
\begin{align}
\mathcal{L}_{\mathrm{vec}} &= \tfrac{1}{4}\kappa_{AB}f_{\mu\nu}{}^A f^{\mu\nu B} - \mathrm{i}\kappa_{AB}\bar{\lambda}_{\dot{a}}{}^A(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\lambda_b)^B - \tfrac{1}{2}\kappa_{AB}D^A D^B, \tag{4.1} \\
\mathcal{L}_{\mathrm{mat}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I \\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I, \tag{4.2} \\
\mathcal{L}_{\mathrm{pot}} &= -F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J, \tag{4.3} \\
\mathcal{L}_{\mathrm{BV}}(\xi) &= \big(\!-(\nabla_\mu\mathfrak{c})^A - \xi^a(\sigma_\mu)_{a\dot{c}}\bar{\lambda}^{\dot{c}A}\big)V^{\mu\ddagger}{}_A + \big(\!-(S_L^{\mu\nu})_a{}^c\xi_c\,f_{\mu\nu}{}^A + \xi_a D^A + g C^A{}_{BC}\mathfrak{c}^B\lambda_a{}^C\big)\lambda^{\ddagger a}{}_A \\
&\quad + g C^A{}_{BC}\mathfrak{c}^B\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\ddagger\dot{a}}{}_A + \big(-\mathrm{i}\xi^a(\sigma^\mu)_{a\dot{c}}(\nabla_\mu\bar{\lambda}^{\dot{c}})^A + g C^A{}_{BC}\mathfrak{c}^B D^C\big)D^\ddagger_A + \tfrac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C\mathfrak{c}^\ddagger_A + B'_A\mathfrak{c}'^{\ddagger A} \\
&\quad + \big(-\mathrm{i}\sqrt{2}\,\xi^a\psi_a{}^I - \mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J\big)\phi^\ddagger_I + \big(-\mathrm{i}\sqrt{2}\,\xi_a F^I - \mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\psi_a{}^J\big)\psi^{\ddagger a}{}_I \\
&\quad - \mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J F^J F^\ddagger_I + \mathrm{i} g\mathfrak{c}^A\bar{\phi}_J(t_A)^J{}_I\bar{\phi}^{\ddagger I} + \big(\sqrt{2}\,\xi^b(\sigma^\mu)_{b\dot{a}}(\nabla_\mu\bar{\phi})_I + \mathrm{i} g\mathfrak{c}^A\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\big)\bar{\psi}^{\ddagger\dot{a}I} \\
&\quad + \big(-\sqrt{2}\,\xi^b(\sigma^\mu)_{b\dot{a}}(\nabla_\mu\bar{\psi}^{\dot{a}})_I + 2g\,\xi^a\lambda_a{}^A\bar{\phi}_J(t_A)^J{}_I + \mathrm{i} g\mathfrak{c}^A\bar{F}_J(t_A)^J{}_I\big)\bar{F}^{\ddagger I}, \tag{4.4}
\end{align}
$$

For $W(\phi) \in (\operatorname{Sym}^{\le 3}\mathcal{R}^*)^\mathfrak{g}$ and $\overline{W}(\bar{\phi}) \in (\operatorname{Sym}^{\le 3}\mathcal{R})^\mathfrak{g}$ write $\mathcal{L}_{\mathrm{pot}} = \mathcal{L}_W + \mathcal{L}_{\overline{W}}$ for the $W$- and $\overline{W}$-dependent terms.

At $\xi_0{}^a = \delta^a{}_-$ keep $\mathcal{L}_{\mathrm{pot}}$ in the interaction and split $S(\varphi,\varphi^\ddagger; \xi_0)$ as

$$
S(\varphi,\varphi^\ddagger; \xi_0) = S_{\mathrm{free}}(\varphi,\varphi^\ddagger) + S_{\mathrm{susy}}^{(2)}(\varphi,\varphi^\ddagger) + S_{\mathrm{int}}(\varphi,\varphi^\ddagger),\qquad
Q_{\mathrm{BV}} := \{S_{\mathrm{free}}, -\},\qquad
\delta_{\mathrm{susy}} := \{S_{\mathrm{susy}}^{(2)}, -\}, \tag{4.5}
$$

where $S_{\mathrm{free}} = S(0)|_{g=W=\overline{W}=0}$ and $S_{\mathrm{susy}}^{(2)} = S(\xi_0)|_{g=W=\overline{W}=0} - S_{\mathrm{free}}$ obey $Q_{\mathrm{BV}}^2 = Q_{\mathrm{BV}}\delta_{\mathrm{susy}} + \delta_{\mathrm{susy}}Q_{\mathrm{BV}} = \delta_{\mathrm{susy}}^2 = 0$.

For cubic $W, \overline{W}$ of $R$-charges $\pm 2$, $S(\xi_0)$ has twisted degree $\mathrm{tdeg} := \mathrm{gh} - R = 0$ and weight $\mathrm{wt} := \Delta_{\mathrm{can}} + \frac{1}{2}R + \mathrm{tdeg} = 4$.

On fields $s_{\xi_0}$ acts as $s_{\mathrm{BRST}} + Q_-$. The free parts of BRST ($s_{\mathrm{BRST}} := s_\xi|_{\xi=0}$) and supersymmetry ($Q_-$) are $Q_{\mathrm{BV}}$ and $\delta_{\mathrm{susy}}$.

At $g = W = \overline{W} = 0$ the quadratic field–antifield terms $S_{\mathrm{susy}}^{(2)}$ generate $\delta_{\mathrm{susy}}$.

### 4.1.1 Review of the classical twist

The BPS letters are the antifield-completed fields

$$
\hat{\psi}_+{}^I := \psi_+{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\qquad
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
f_{++}{}^A := \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^BV_+{}^{\dot{a}C}, \tag{4.6}
$$

together with $\mathfrak{c}^A$, $\bar{\phi}_I$, the antichiral gaugino $\bar{\lambda}_{\dot{a}}{}^A$ and their holomorphic covariant derivatives; we write $\hat{f}_{++}{}_A := \kappa_{AB}\hat{f}_{++}{}^B$.

The bare variations $Q_-\psi_+{}^I = \mathrm{i}\sqrt{2}F^I$ and $Q_-f_{++}{}^A = -2(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^A$ cancel against the antifield variations off shell, giving

$$
\begin{aligned}
(s_{\mathrm{BRST}} + Q_-)\hat{\psi}_+{}^I &= -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\hat{\psi}_+{}^J - \mathrm{i}\sqrt{2}\,\partial^I\overline{W}(\bar{\phi}),\\
(s_{\mathrm{BRST}} + Q_-)\hat{f}_{++}{}^A &= +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C - 2\sqrt{2}\,g\,\kappa^{AB}\bar{\phi}_J(t_B)^J{}_I\hat{\psi}_+{}^I,
\end{aligned} \tag{4.7}
$$

with $s_0\bar{\phi}_I = \mathrm{i} g\mathfrak{c}^A\bar{\phi}_K(t_A)^K{}_I$ and $s_0\mathfrak{c}^A = \frac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C$.

The holomorphic gauge field is soldered to the antichiral gaugino:

$$
(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\,\bar{\lambda}_{\dot{a}}{}^A,\qquad
Q_- V_{-\dot{a}}{}^A = 0, \tag{4.8}
$$

so $\bar{\lambda}_{\dot{a}}{}^A$ is cohomologous to $-\frac{1}{2}(\nabla_{+\dot{a}}\mathfrak{c})^A$.

The contractible pairs are $(V_{+\dot{a}}, \bar{\lambda}_{\dot{a}} + \frac{1}{2}\nabla_{+\dot{a}}\mathfrak{c})$, $(\lambda_+, D - \mathrm{i} f_{+-} + \cdots)$, $(\phi, \psi_- + \cdots)$, $(\psi_+, F + \cdots)$ and $(\mathfrak{c}', B')$ [13, Table 1].

Antiholomorphic jets are on-shell $Q_-$-exact. Holomorphic jets of $\mathfrak{c}^A, \bar{\phi}_I, \hat{\psi}_+{}^I, \hat{f}_{++}{}_A$ generate BPS words, with $\bar{\lambda}$ fixed by soldering.

## 4.2 From the Feynman gauge to the $Q_-$-preserving standard gauge

Deform the gauge fermion until $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}] = 0$.

For $\sigma \in [0,1]$ use[4]

$$
\Psi_\sigma(\varphi) := -\int_{\mathbb{R}^4}\mathrm{d}^4x\,\mathfrak{c}'_A\Big(\partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B\Big), \tag{4.9}
$$

The endpoints are $\Psi_{\mathrm{LF}} = \Psi_0$ at $\sigma = 0$ and the $Q_-$-preserving $\Psi_1 = -\int\mathrm{d}^4x\,\mathfrak{c}'_A(\partial^\mu V_\mu{}^A + \mathrm{i} D^A)$ at $\sigma = 1$.

On the slice $\mathcal{L}_{\Psi_\sigma} := \{\varphi^\ddagger_\Lambda = \delta_l\Psi_\sigma/\delta\varphi^\Lambda\} \subset \mathscr{E}$ selected by $\Psi_\sigma$, four vector-sector antifields survive:

$$
\mathfrak{c}'^{\ddagger A} = -\big(\partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B\big),\quad
V^{\mu\ddagger}{}_A = \partial^\mu\mathfrak{c}'_A,\quad
D^\ddagger_A = -\mathrm{i}\sigma\,\mathfrak{c}'_A,\quad
B'^{\ddagger A} = -\tfrac{1}{2}(1-\sigma^2)\kappa^{AB}\mathfrak{c}'_B . \tag{4.10}
$$

Restrict $S(\varphi,\varphi^\ddagger; \xi_0)$ in (4.1)–(4.4) to $\mathcal{L}_{\Psi_\sigma}$. At coupling $g$ the gauge-fixed action $S\big|_{\mathcal{L}_{\Psi_\sigma}} = S_{\mathrm{phys}} + S_{\mathrm{gf},\sigma}$ contains

$$
S_{\mathrm{gf},\sigma}(\varphi) := \int_{\mathbb{R}^4}\mathrm{d}^4x\,\Big[
\begin{aligned}[t]
  &-B'_A\big(\partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B\big)
  + (\partial^\mu\mathfrak{c}'_A)(\nabla_\mu\mathfrak{c})^A\\
  &+ (1 - \sigma)\big(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A}\big)\mathfrak{c}'_A
  - \sigma g\,C^A{}_{BC}\big(V_{-\dot{c}}{}^B\bar{\lambda}^{\dot{c}C} + \mathrm{i}\,\mathfrak{c}^B D^C\big)\mathfrak{c}'_A\Big].
\end{aligned} \tag{4.11}
$$

> [4] The vector auxiliary $D^A$ in $Q_-\lambda_+{}^A = -D^A + \cdots$ replaces $B'_A$ in the gauge condition.

At $\sigma = 1$ the propagator commutes with $Q_-$ and the two-point insertions $(1-\sigma)\int\mathrm{d}^4x\,(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A})\mathfrak{c}'_A$ drop out.

The free mixed correlator $\langle V_\mu{}^A(p)\,\lambda_\sigma{}^B(-p)\rangle_0$ violates the Lorenz–Feynman supersymmetry Ward identity.

> In (4.11), $V^{\mu\ddagger}{}_A = \partial^\mu\mathfrak{c}'_A$ gives $(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A})\mathfrak{c}'_A$, and $D^\ddagger_A = -\mathrm{i}\sigma\mathfrak{c}'_A$ adds the connection $-\mathrm{i}\sigma g C^A{}_{BC}\mathfrak{c}^BD^C\mathfrak{c}'_A$.

$$
S_{\mathrm{gf},\sigma}(\varphi) := \int_{\mathbb{R}^4}\mathrm{d}^4x\,\Big[
\begin{aligned}[t]
  &-B'_A\big(\partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B\big)
  + (\partial^\mu\mathfrak{c}'_A)(\nabla_\mu\mathfrak{c})^A\\
  &+ (1 - \sigma)\big(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A}\big)\mathfrak{c}'_A
  - \sigma g\,C^A{}_{BC}\big(V_{-\dot{c}}{}^B\bar{\lambda}^{\dot{c}C} + \mathrm{i}\,\mathfrak{c}^B D^C\big)\mathfrak{c}'_A\Big].
\end{aligned} \tag{4.11}
$$

Restrict $S_{\mathrm{susy}}^{(2)}$ to $\mathcal{L}_{\Psi_\sigma}$ to obtain the bilinear mixing term

$$
S_{\mathrm{susy}}^{(2)}\big|_{\mathcal{L}_{\Psi_\sigma}} = \int_{\mathbb{R}^4}\mathrm{d}^4x\,\Big[+\big(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A}\big)\mathfrak{c}'_A - \mathrm{i}\big(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A}\big)(-\mathrm{i}\sigma\,\mathfrak{c}'_A)\Big] = (1 - \sigma)\int_{\mathbb{R}^4}\mathrm{d}^4x\,\big(\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A}\big)\mathfrak{c}'_A . \tag{4.12}
$$

At $\sigma = 0$ the mixing breaks $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{LF}}] = 0$. At $\sigma = 1$ it vanishes since $\partial^\mu V_\mu{}^A + \mathrm{i} D^A$ is $Q_-$-closed.

At $g \neq 0$ the remaining term $-\sigma g\,C^A{}_{BC}(V_{-\dot{c}}{}^B\bar{\lambda}^{\dot{c}C} + \mathrm{i}\mathfrak{c}^B D^C)\mathfrak{c}'_A$ comes from the $D^\ddagger_A$ vertices in (4.4).

In the unshifted coordinates of Definition 4.1, $Q_{\mathrm{BV}}$, $\delta_{\mathrm{susy}}$ and $S_{\mathrm{int}}(\xi_0)$ are independent of $\sigma$.

$Q_{\mathrm{BV}}$ generates free gauge variations and field equations ($Q_{\mathrm{BV}} V_\mu{}^A = -\partial_\mu\mathfrak{c}^A,\ Q_{\mathrm{BV}}\mathfrak{c}'_A = B'_A,\ Q_{\mathrm{BV}} D^\ddagger_A = \kappa_{AB}D^B$). The free $Q_-$ is $\delta_{\mathrm{susy}}$ ($\delta_{\mathrm{susy}} V_{+\dot{a}}{}^A = -2\bar{\lambda}_{\dot{a}}{}^A,\ \delta_{\mathrm{susy}}\lambda_+{}^A = -D^A + \mathrm{i} f^{(1)}_{+-}{}^A,\ \delta_{\mathrm{susy}}\phi^I = -\mathrm{i}\sqrt{2}\psi_-{}^I,\ \delta_{\mathrm{susy}}\psi_+{}^I = \mathrm{i}\sqrt{2}F^I$). See on the gauge path.

Equation (3.3) takes $\Psi_\sigma$ to $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$, with nonzero-mode image $\operatorname{im}Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma) = \mathcal{L}_{\Psi_\sigma}$.

Its endpoints are $Q^{\mathrm{GF}}_{\mathrm{LF}} = Q^{\mathrm{GF}}_{\mathrm{cov}}(0)$ and the $Q_-$-invariant $Q^{\mathrm{GF}}_{\mathrm{std}} := Q^{\mathrm{GF}}_{\mathrm{cov}}(1)$.

The heat-kernel construction requires $[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}] = -\nabla^2$ throughout and commutation with $\delta_{\mathrm{susy}}$ at $\sigma = 1$.

> **Proposition 4.2** (The gauge-fixing operator $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$ and $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]$).

For each $\sigma \in [0,1]$, $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$ vanishes on $(\lambda^{\ddagger a}{}_A, \bar{\lambda}^{\ddagger\dot{a}}{}_A, \mathfrak{c}^\ddagger_A)$ and all matter antifields. On the vector multiplet,

$$
\begin{gathered}
Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)\,V_\mu{}^A = \kappa^{AB}\big(-\delta_{\mu\nu}V^{\nu\ddagger}{}_B + \mathrm{i}\sigma\,\partial_\mu D^\ddagger_B + \tfrac{1}{2}(1-\sigma^2)\partial_\mu\mathfrak{c}'_B\big) - \partial_\mu B'^{\ddagger A},\\
Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)\,\mathfrak{c}^A = \partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B + \mathfrak{c}'^{\ddagger A},
\end{gathered} \tag{4.13}
$$

On matter use $Q^{\mathrm{GF}}\phi^I = -\bar{\phi}^{\ddagger I}$, $Q^{\mathrm{GF}} F^I = (-\nabla^2)\bar{F}^{\ddagger I}$, $Q^{\mathrm{GF}}\psi_a{}^I = \mathrm{i}(\sigma^\mu)_{a\dot{b}}\partial_\mu\bar{\psi}^{\ddagger\dot{b}I}$ and conjugates. At $\sigma = 0$ this is $Q^{\mathrm{GF}}_{\mathrm{LF}}$. For $\sigma \in [0,1]$, $(Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma))^2 = 0$ and $[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}}$.

The commutator $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]$ is nonzero exclusively on four species,

$$
\begin{aligned}
[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]V_\mu{}^A &= \mathrm{i}(\sigma - 1)\kappa^{AB}\partial_\mu\lambda^{\ddagger +}{}_B,&\;
[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]\lambda_+{}^A &= \mathrm{i}(\sigma - 1)\kappa^{AB}\partial_\mu V^{\mu\ddagger}{}_B,\\
[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]\mathfrak{c}^A &= (\sigma - 1)\partial_{-\dot{c}}\bar{\lambda}^{\dot{c}A},&\;
[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]\bar{\lambda}^{\ddagger\dot{a}}{}_A &= (\sigma - 1)\partial_-{}^{\dot{a}}\mathfrak{c}^\ddagger_A,
\end{aligned} \tag{4.14}
$$

so the standard gauge $Q^{\mathrm{GF}}_{\mathrm{std}} = Q^{\mathrm{GF}}_{\mathrm{cov}}(1)$ obeys

$$
(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0,\qquad [Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}},\qquad [\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{std}}] = 0,\qquad (\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0 . \tag{4.15}
$$

> *Proof.*

Because $\Psi_\sigma$ is quadratic, (3.3) conjugates the kinetic cofactor by $E_\sigma = \operatorname{id} + G_\sigma$, with $G_\sigma^2 = 0$. This gives (4.13) and preserves $(Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma))^2 = 0$ and $[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)] = (-\nabla^2)\mathbf{1}_{\mathscr{E}}$.

$$
Q^{\mathrm{GF}} = E_\Psi^{-1}Q^{\mathrm{GF}}_{\mathrm{sh}}E_\Psi,\qquad
Q^{\mathrm{GF}}_{\mathrm{sh}}\varphi^\Lambda = -(-\nabla^2)\big(H_\Psi^{-1}\big)^{\Lambda\Sigma}\varphi^\ddagger_\Sigma,\qquad
Q^{\mathrm{GF}}_{\mathrm{sh}}\varphi^\ddagger_\Lambda = 0 . \tag{3.3}
$$

$$
\begin{gathered}
Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)\,V_\mu{}^A = \kappa^{AB}\big(-\delta_{\mu\nu}V^{\nu\ddagger}{}_B + \mathrm{i}\sigma\,\partial_\mu D^\ddagger_B + \tfrac{1}{2}(1-\sigma^2)\partial_\mu\mathfrak{c}'_B\big) - \partial_\mu B'^{\ddagger A},\\
Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)\,\mathfrak{c}^A = \partial^\mu V_\mu{}^A + \mathrm{i}\sigma\,D^A + \tfrac{1}{2}(1-\sigma^2)\kappa^{AB}B'_B + \mathfrak{c}'^{\ddagger A},
\end{gathered} \tag{4.13}
$$

On $V_\mu{}^A$ the longitudinal, $D$, $B'$ and $\mathfrak{c}'^\ddagger$ terms cancel in $Q_{\mathrm{BV}}Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)V_\mu{}^A + Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)Q_{\mathrm{BV}} V_\mu{}^A = (-\nabla^2)V_\mu{}^A$.

Each entry of $\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma) + Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)\delta_{\mathrm{susy}}$ in (4.14) contains the mixing factor $\sigma - 1$ of (4.12).

Finally $(\delta_{\mathrm{susy}}Q^{\mathrm{GF}}_{\mathrm{std}})^2 = -\delta_{\mathrm{susy}}^2(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0$.

> Use propagator $P_\sigma(\varepsilon, L)(x,y) = \int_\varepsilon^LQ^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)_x K_\tau(x,y)\,\mathrm{d}\tau$ from (3.7) and expand $-\frac{1}{\hbar}S_{\mathrm{int}}(\xi_0)$ for the vertices.

$$
P(\varepsilon, L)(x, y) := \int_\varepsilon^L \mathrm{d}\tau\,\big(Q^{\mathrm{GF}}_x \mathrm{e}^{-\tau H_x}\Omega_{\mathrm{BV}}\big)(x, y),\qquad
Q_{\mathrm{BV}} P(\varepsilon,L) + P(\varepsilon,L)Q_{\mathrm{BV}} = \mathrm{e}^{-\varepsilon H} - \mathrm{e}^{-L H}. \tag{3.7}
$$

On (4.10), $V^{\mu\ddagger}{}_B - \partial^\mu\mathfrak{c}'_B$ and $D^\ddagger_B + \mathrm{i}\sigma\,\mathfrak{c}'_B$ replace $V^{\mu\ddagger}{}_B$ and $D^\ddagger_B$. Setting shifted antifields to zero gives $\sigma$-dependent antighost vertices.

In unshifted coordinates the vertices are fixed. The $\partial^\mu\mathfrak{c}'_B$ in $V^{\mu\ddagger}{}_B|_{\mathcal{L}_{\Psi_\sigma}}$ gives the propagators

$$
\big\langle\mathfrak{c}^A(-k)\,V^{\mu\ddagger}{}_B(k)\big\rangle_\sigma = \big\langle\mathfrak{c}^A(-k)\,\mathrm{i} k^\mu\mathfrak{c}'_B(k)\big\rangle_\sigma = +\mathrm{i}\,\delta^A{}_B k^\mu\,\mathcal{D}_{\varepsilon,L}(k),\qquad
\big\langle\mathfrak{c}^A(-k)\,D^\ddagger_B(k)\big\rangle_\sigma = \textcolor{#a3271f}{-\mathrm{i}\sigma}\,\delta^A{}_B\,\mathcal{D}_{\varepsilon,L}(k).
$$

Contract the first line with $+g\,C^B{}_{EC}V_\nu{}^E\mathfrak{c}^C V^{\nu\ddagger}{}_B$ to recover the Faddeev–Popov loop.

Table 4.1 marks every $\sigma$-dependent factor in red.

The vertex tensors are normalized by

$$
-\tfrac{1}{\hbar}S_{\mathrm{int}}(\xi_0) = \sum_{\substack{n=3,4\\\mathrm{valences}}}\frac{1}{\hbar\,n!}\int V_{\Lambda_1\cdots\Lambda_n}\Phi^{\Lambda_1}\cdots\Phi^{\Lambda_n}, \tag{4.16}
$$

All momenta are incoming, $\sum_{\substack{r\\\mathrm{legs}}} p_r = 0$ and $\partial_\mu \mapsto \mathrm{i} p_\mu$. Vertices include $n!$ for identical species.

In (4.1)–(4.4) the gaugino, scalar, Yukawa and BRST vertices are $+\mathrm{i} g\,C_{ABC}(\bar{\sigma}^\mu)^{\dot{a}b}$, $+g(t_A)^J{}_I(p_\phi - p_{\bar{\phi}})_\mu$, ($+\mathrm{i}\sqrt{2}\,g(t_A)^J{}_I\varepsilon^{ab}$, $+\mathrm{i}\sqrt{2}\,g(t_A)^J{}_I\varepsilon^{\dot{a}\dot{b}}$) and $V(V_\nu{}^B, \mathfrak{c}^C, V^{\mu\ddagger}{}_A) = +g\,C^A{}_{BC}\delta_\nu{}^\mu$. See on the gauge path.

> In graphs of $S_{\mathrm{int},\varepsilon}[L]$ replace the marked line by the subtracted cut (3.20).

$$
\{A, B\}_\varepsilon = \{A, B\}_0 + \{A, B\}_{\check{K}_\varepsilon},\qquad
\check{K}_\varepsilon(k)\,\delta^\Lambda{}_\Sigma = \big(K_\varepsilon(k) - K_0(k)\big)\delta^\Lambda{}_\Sigma = \big(\mathrm{e}^{-\varepsilon k^2} - 1\big)\delta^\Lambda{}_\Sigma . \tag{3.20}
$$

The quadratic functional $S_{\mathrm{susy}}^{(2)}$ stays in the interaction.

In the standard gauge the quadratic vertices $-\frac{1}{\hbar}(\delta_{\mathrm{susy}}\varphi^\Lambda)\varphi^\ddagger_\Lambda$ shift the external fields [27].

**Table 4.1.**

> Nonzero $\sigma$-gauge propagators $P_\sigma(\varepsilon,L)(k) = \langle\Phi_1(-k)\,\Phi_2(k)\rangle_\sigma$. Use $k_{a\dot{b}} = \mathrm{i}(\sigma^\mu)_{a\dot{b}}k_\mu$, $\mathcal{D}_{\varepsilon,L}$ from (3.1), and $\Delta_{\varepsilon,L}(k) := k^2\mathcal{D}_{\varepsilon,L}(k) = \mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-Lk^2}$.

$$
\mathcal{D}_{\varepsilon,L}(p) := \int_\varepsilon^L \mathrm{e}^{-\tau p^2}\,\mathrm{d}\tau = \frac{\mathrm{e}^{-\varepsilon p^2} - \mathrm{e}^{-L p^2}}{p^2} \;\xrightarrow[\varepsilon\to 0^+,\;L\to\infty]{}\; \frac{1}{p^2}. \tag{3.1}
$$

The reversed order obeys $\langle\Phi_2(-k)\,\Phi_1(k)\rangle_\sigma = (-1)^{|\Phi_1||\Phi_2|}\langle\Phi_1(k)\,\Phi_2(-k)\rangle_\sigma$; $\sigma = 0$ is $Q^{\mathrm{GF}}_{\mathrm{LF}}$ and $\sigma = 1$ is $Q^{\mathrm{GF}}_{\mathrm{std}}$.

<table><tr><th style="text-align:center">**Line**</th><th>**Pair $(-k, k)$**</th><th>**Stripped propagator, $\sigma \in [0,1]$**</th></tr><tr><td style="text-align:center"></td><td>$\big\langle V_\mu{}^A(-k)\,V_\nu{}^B(k)\big\rangle_\sigma$</td><td>$= \kappa^{AB}\delta_{\mu\nu}\,\mathcal{D}_{\varepsilon,L}(k)\;\;\Big(\big\langle V_{+\dot{a}}{}^A(-k)\,V_-{}^{B\dot{b}}(k)\big\rangle_\sigma = -2\kappa^{AB}\delta_{\dot{a}}{}^{\dot{b}}\mathcal{D}_{\varepsilon,L}(k)\Big)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle V_\mu{}^A(-k)\,D^B(k)\big\rangle_\sigma$</td><td>$= \textcolor{#a3271f}{-\sigma}\,\kappa^{AB}k_\mu\,\mathcal{D}_{\varepsilon,L}(k)\;\;\Big(\big\langle V_{a\dot{a}}{}^A(-k)\,D^B(k)\big\rangle_\sigma = \textcolor{#a3271f}{+\mathrm{i}\sigma}\,\kappa^{AB}k_{a\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)\Big)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle V_\mu{}^A(-k)\,B'_B(k)\big\rangle_\sigma$</td><td>$= -\mathrm{i}\,\delta^A{}_B k_\mu\,\mathcal{D}_{\varepsilon,L}(k)\;\;\Big(\big\langle V_{a\dot{a}}{}^A(-k)\,B'_B(k)\big\rangle_\sigma = -\delta^A{}_B k_{a\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)\Big)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle D^A(-k)\,D^B(k)\big\rangle_\sigma$</td><td>$= -\kappa^{AB}\,\Delta_{\varepsilon,L}(k)\quad\text{(pole-free Gaussian contact)}$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\mathfrak{c}^A(-k)\,\mathfrak{c}'_B(k)\big\rangle_\sigma$</td><td>$= +\delta^A{}_B\,\mathcal{D}_{\varepsilon,L}(k) = -\big\langle\mathfrak{c}'_B(-k)\,\mathfrak{c}^A(k)\big\rangle_\sigma$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\mathfrak{c}^A(-k)\,V^{\mu\ddagger}{}_B(k)\big\rangle_\sigma$</td><td>$= +\mathrm{i}\,\delta^A{}_B k^\mu\,\mathcal{D}_{\varepsilon,L}(k)\quad\big(\text{from }V^{\mu\ddagger}{}_B = \partial^\mu\mathfrak{c}'_B\text{ on }\mathcal{L}_{\Psi_\sigma}\text{; Faddeev--Popov loops}\big)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\mathfrak{c}^A(-k)\,D^\ddagger_B(k)\big\rangle_\sigma$</td><td>$= \textcolor{#a3271f}{-\mathrm{i}\sigma}\,\delta^A{}_B\,\mathcal{D}_{\varepsilon,L}(k)\quad\big(\text{from }D^\ddagger_B = -\mathrm{i}\sigma\,\mathfrak{c}'_B\text{ on }\mathcal{L}_{\Psi_\sigma}\big)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\mathfrak{c}^A(-k)\,B'^{\ddagger B}(k)\big\rangle_\sigma$</td><td>$= \textcolor{#a3271f}{-\tfrac{1}{2}(1-\sigma^2)}\,\kappa^{AB}\,\mathcal{D}_{\varepsilon,L}(k)\quad(\to 0\text{ at }\sigma = 1)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle V_\mu{}^A(-k)\,\mathfrak{c}'^{\ddagger B}(k)\big\rangle_\sigma$</td><td>$= \textcolor{#a3271f}{-\tfrac{\mathrm{i}}{2}(1-\sigma^2)}\,\kappa^{AB}k_\mu\,\mathcal{D}_{\varepsilon,L}(k)\quad(\to 0\text{ at }\sigma = 1)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle B'_A(-k)\,\mathfrak{c}'^{\ddagger B}(k)\big\rangle_\sigma$</td><td>$= +\delta_A{}^B\,\Delta_{\varepsilon,L}(k)\quad\text{(pole-free Gaussian contact)}$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\lambda_a{}^A(-k)\,\bar{\lambda}_{\dot{b}}{}^B(k)\big\rangle_\sigma$</td><td>$= \kappa^{AB}(\sigma^\mu)_{a\dot{b}}k_\mu\,\mathcal{D}_{\varepsilon,L}(k) = -\mathrm{i}\kappa^{AB}k_{a\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\phi^I(-k)\,\bar{\phi}_J(k)\big\rangle_\sigma$</td><td>$= +\delta^I{}_J\,\mathcal{D}_{\varepsilon,L}(k)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle\psi_a{}^I(-k)\,\bar{\psi}_{\dot{b}J}(k)\big\rangle_\sigma$</td><td>$= \delta^I{}_J(\sigma^\mu)_{a\dot{b}}k_\mu\,\mathcal{D}_{\varepsilon,L}(k) = -\mathrm{i}\delta^I{}_J k_{a\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td></tr><tr><td style="text-align:center"></td><td>$\big\langle F^I(-k)\,\bar{F}_J(k)\big\rangle_\sigma$</td><td>$= -\delta^I{}_J\,\Delta_{\varepsilon,L}(k)\quad\text{(pole-free Gaussian contact)}$</td></tr></table>

The standard gauge commutes with $\delta_{\mathrm{susy}}$ but mixes $V_{+\dot{a}}{}^A$, $\phi^I$, $\psi_-{}^I$ with $V_{-\dot{a}}{}^A$, $\bar{\phi}_I$, $\bar{\psi}_{\dot{a}I}$ at $x \neq y$.

$$
\big\langle V_{+\dot{a}}{}^A(-k)\,V_-{}^{B\dot{b}}(k)\big\rangle_{\mathrm{std}} = -2\kappa^{AB}\delta_{\dot{a}}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k),\qquad
\big\langle\phi^I(-k)\,\bar{\phi}_J(k)\big\rangle_{\mathrm{std}} = \delta^I{}_J\,\mathcal{D}_{\varepsilon,L}(k),\qquad
\mathcal{D}_{\varepsilon,L}(k) \to \frac{1}{k^2} .
$$

Integrating the mixed sector would introduce $(-\nabla^2)^{-1}$ at a vertex.

Split gauge removes this massless propagation.

## 4.3 The homotopy to the split gauge

On $D^A$ the numerator $k^2$ cancels the pole of $Q^{\mathrm{GF}}_{\mathrm{std}} D^A \ni (-\nabla^2)D^\ddagger_A$, leaving the contact $\Delta_{\varepsilon,L}(k) = \mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-Lk^2} \to \delta^{(4)}(x-y)$.

The constant matrix $P_{\mathrm{ac},0}$ inverts the derivative-free part of $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$ on contractible pairs. Gauge fixing $(-\nabla^2)P_{\mathrm{ac},0}$ gives contact $\Delta_{\varepsilon,L}(k)P_{\mathrm{ac},0}$.

At every momentum, $\iota : \mathscr{E}_{\mathrm{hol}} \hookrightarrow \mathscr{E}$ and $\pi$ obey $\pi\iota = \operatorname{id}$, $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0} + P_{\mathrm{ac},0}(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}) = \operatorname{id}_{\mathscr{E}} - \iota\pi$ and $P_{\mathrm{ac},0}^2 = P_{\mathrm{ac},0}\iota = \pi P_{\mathrm{ac},0} = 0$ (Paper III [27], Theorem 3.3).

The contact matrix is nonzero exclusively on

$$
\begin{align}
P_{\mathrm{ac},0}\psi_-{}^I &= \tfrac{\mathrm{i}}{\sqrt{2}}\phi^I,\quad
P_{\mathrm{ac},0}\phi^\ddagger_I = \tfrac{\mathrm{i}}{\sqrt{2}}\psi^{\ddagger -}{}_I,\quad
P_{\mathrm{ac},0} F^I = \tfrac{1}{3}\bar{F}^{\ddagger I} - \tfrac{\mathrm{i}\sqrt{2}}{3}\psi_+{}^I, \\
P_{\mathrm{ac},0}\bar{F}_I &= \tfrac{1}{3}F^\ddagger_I,\quad
P_{\mathrm{ac},0}\psi^{\ddagger +}{}_I = \tfrac{\mathrm{i}\sqrt{2}}{3}F^\ddagger_I, \tag{4.17} \\
P_{\mathrm{ac},0}\bar{\lambda}_{\dot{a}}{}^A &= -\tfrac{1}{2}V_{+\dot{a}}{}^A,\quad
P_{\mathrm{ac},0} V^{\ddagger +\dot{a}}{}_A = -\tfrac{1}{2}\bar{\lambda}^{\ddagger\dot{a}}{}_A,\quad
P_{\mathrm{ac},0} D^A = -\lambda_+{}^A,\quad
P_{\mathrm{ac},0} B'_A = \mathfrak{c}'_A, \\
P_{\mathrm{ac},0}\lambda^{\ddagger +}{}_A &= \kappa_{AB}\lambda_+{}^B + D^\ddagger_A,\quad
P_{\mathrm{ac},0}\mathfrak{c}'^{\ddagger A} = -\kappa^{AB}B'^\ddagger_B, \tag{4.18}
\end{align}
$$

On letters $\pi(\mathfrak{c}^A) = \mathfrak{c}^{(0)A}$, $\pi(\bar{\phi}_I) = \gamma^{(0)}_I$, $\pi(\bar{\lambda}_{\dot{a}}{}^A) = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^{(0)A}$ and $\pi(F^I) = \pi(V_{+\dot{a}}{}^A) = \pi(\phi^I) = 0$, with the gaugino represented by $-\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$.

The split gauge and the block-diagonal intermediate gauge are

$$
Q^{\mathrm{GF}}_{\mathrm{split}} := \iota\bar{\partial}^*\pi + (-\nabla^2)P_{\mathrm{ac},0},\qquad
Q^{\mathrm{GF}}_{\mathrm{mid}} := \iota\pi Q^{\mathrm{GF}}_{\mathrm{std}}\iota\pi + (\operatorname{id}_{\mathscr{E}}-\iota\pi)Q^{\mathrm{GF}}_{\mathrm{std}}(\operatorname{id}_{\mathscr{E}}-\iota\pi), \tag{4.19}
$$

with $\bar{\partial}^*$ the Dolbeault gauge-fixing operator, $[\bar{\partial},\bar{\partial}^*] = -\nabla^2$.

Straight interpolation squares to $u(1-u)$ times the endpoint anticommutator. For vectors $[Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{split}}] \neq 0$, necessitating the commuting intermediate $Q^{\mathrm{GF}}_{\mathrm{mid}}$.

> **Lemma 4.3** (Block decomposition and the affine homotopies).

Relative to $\mathscr{E} = \iota(\mathscr{E}_{\mathrm{hol}}) \oplus \ker\pi$, split $Q^{\mathrm{GF}}_{\mathrm{std}}$ into its holomorphic $Q^{\mathrm{GF}}_{\mathrm{hol}} = \iota\bar{\partial}^*\pi$, mixed $Q^{\mathrm{GF}}_{\mathrm{in}}$, $Q^{\mathrm{GF}}_{\mathrm{out}}$ and acyclic $Q^{\mathrm{GF}}_{\mathrm{ac}}$ blocks:

$$
Q^{\mathrm{GF}}_{\mathrm{std}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}} + Q^{\mathrm{GF}}_{\mathrm{ac}},\qquad Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + Q^{\mathrm{GF}}_{\mathrm{ac}},\qquad Q^{\mathrm{GF}}_{\mathrm{split}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (-\nabla^2)P_{\mathrm{ac},0} . \tag{4.20}
$$

On matter, $Q^{\mathrm{GF}}_{\mathrm{ac}} = (-\nabla^2)P_{\mathrm{ac},0}$, so $Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{split}}$ there.

One has $(Q^{\mathrm{GF}}_{\mathrm{mid}})^2 = [Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{mid}}] = [Q^{\mathrm{GF}}_{\mathrm{mid}}, Q^{\mathrm{GF}}_{\mathrm{split}}] = 0$, so the two affine families

$$
\begin{align}
Q^{\mathrm{GF}}_{t,0} &:= (1 - t)\,Q^{\mathrm{GF}}_{\mathrm{std}} + t\,Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (1 - t)\big(Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}}\big) + Q^{\mathrm{GF}}_{\mathrm{ac}},\qquad t \in [0,1], \tag{4.21} \\
Q^{\mathrm{GF}}_{1,t'} &:= (1 - t')\,Q^{\mathrm{GF}}_{\mathrm{mid}} + t'\,Q^{\mathrm{GF}}_{\mathrm{split}} = Q^{\mathrm{GF}}_{\mathrm{hol}} + (1 - t')\,Q^{\mathrm{GF}}_{\mathrm{ac}} + t'\,(-\nabla^2)P_{\mathrm{ac},0},\qquad t' \in [0,1], \tag{4.22}
\end{align}
$$

square to zero, commute with their derivatives, and obey $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{t,0}] = [Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{1,t'}] = (-\nabla^2)\mathbf{1}_{\mathscr{E}}$.

At $(t, t') = (1,1)$ the Dolbeault lines $P^{\mathrm{hol}}(\varepsilon,L) = \int_\varepsilon^L(\bar{\partial}^*\otimes\operatorname{id})K^{\mathrm{hol}}_\tau\mathrm{d}\tau$ coexist with pole-free contacts,

$$
P^{\mathrm{split}}(\varepsilon, L) = (\iota\otimes\iota)\,P^{\mathrm{hol}}(\varepsilon, L) + \Delta_{\varepsilon,L}\,P_{\mathrm{ac},0}. \tag{4.23}
$$

> *Proof.*

$Q^{\mathrm{GF}}_{\mathrm{std}}$ preserves the antiholomorphic images of $\iota$, giving $Q^{\mathrm{GF}}_{\mathrm{out}}Q^{\mathrm{GF}}_{\mathrm{in}} = 0$. The blocks of $(Q^{\mathrm{GF}}_{\mathrm{std}})^2 = 0$ yield $(Q^{\mathrm{GF}}_{\mathrm{ac}})^2 = 0$, $(Q^{\mathrm{GF}}_{\mathrm{hol}})^2 = \iota(\bar{\partial}^*)^2\pi = 0$ and $[Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}}, Q^{\mathrm{GF}}_{\mathrm{mid}}] = 0$, hence $(Q^{\mathrm{GF}}_{\mathrm{mid}})^2 = [Q^{\mathrm{GF}}_{\mathrm{std}}, Q^{\mathrm{GF}}_{\mathrm{mid}}] = 0$.

The inclusion $Q^{\mathrm{GF}}_{\mathrm{std}}(\operatorname{im}P_{\mathrm{ac},0}) \subset \ker P_{\mathrm{ac},0}$ gives $[Q^{\mathrm{GF}}_{\mathrm{ac}}, P_{\mathrm{ac},0}] = 0$ and $[Q^{\mathrm{GF}}_{\mathrm{mid}}, Q^{\mathrm{GF}}_{\mathrm{split}}] = 0$.

Each segment joins commuting square-zero ends.

Commutation of $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$ with $\iota\pi$, $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{hol}}] = (-\nabla^2)\iota\pi$, $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{ac}}] = [Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, (-\nabla^2)P_{\mathrm{ac},0}] = (-\nabla^2)(\operatorname{id} - \iota\pi)$ and $[Q_{\mathrm{BV}}+\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{in}} + Q^{\mathrm{GF}}_{\mathrm{out}}] = 0$ gives the last identity.

For the coordinate blocks see on the gauge path.

The vertices of §4.2 persist throughout. The lines are $P_t(\varepsilon,L) = \int_\varepsilon^LQ^{\mathrm{GF}}_{t,0}K_\tau\,\mathrm{d}\tau$ along $t$ and $P_{1,t'}(\varepsilon,L) = \int_\varepsilon^LQ^{\mathrm{GF}}_{1,t'}K_\tau\,\mathrm{d}\tau$ along $t'$.

Tables 4.2 and 4.3 interpolate from $Q^{\mathrm{GF}}_{\mathrm{std}}$ at $t = 0$ to $Q^{\mathrm{GF}}_{\mathrm{mid}}$ at $t = 1$. Red factors vary along the path.

**Table 4.2.**

Chiral matter propagators $P_t(\varepsilon,L)(k) = \langle\varphi_1(-k),\,\varphi_2(k)\rangle_t$ along $t \in [0,1]$, from $Q^{\mathrm{GF}}_{\mathrm{std}}$ ($t = 0$) to $Q^{\mathrm{GF}}_{\mathrm{mid}}$ ($t = 1$).

On matter $Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{split}}$. Reverse a line using $(-1)^{|\varphi_1||\varphi_2|}$ and $k \mapsto -k$.

<table><tr><th style="text-align:center">**Line**</th><th>**Pair $(-k, k)$**</th><th>**Propagator $P_t(\varepsilon,L)(k)$**</th><th>**Behaviour, $t : 0 \to 1$**</th></tr><tr><td style="text-align:center"></td><td>$\langle\phi^I,\,\bar{\phi}_J\rangle_t$</td><td>$\textcolor{#a3271f}{(1 - t)}\,\delta^I{}_J\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>massless $1/k^2$ scalar mixing $\to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\psi_-{}^I,\,\bar{\psi}_{\dot{a}J}\rangle_t$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(1 - t)}\,\delta^I{}_J\,k_{-\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>massless $1/k^2$ mixing of $\psi_-$ $\to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\psi_+{}^I,\,\bar{\psi}_{\dot{a}J}\rangle_t$</td><td>$-\mathrm{i}\textcolor{#a3271f}{\big(1 - \tfrac{2}{3}t\big)}\,\delta^I{}_J\,k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$1 \to \tfrac{1}{3}$ (the $\hat{\psi}_+$ sum stays $1$)</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{F}^{\ddagger I},\,\bar{\psi}_{\dot{a}J}\rangle_t$</td><td>$\textcolor{#a3271f}{+\tfrac{\sqrt{2}}{3}t}\,\delta^I{}_J\,k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>turns on, $0 \to +\tfrac{\sqrt{2}}{3}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\phi}_I,\,\bar{\psi}^{\ddagger\dot{a}J}\rangle_t$</td><td>$\textcolor{#a3271f}{+\tfrac{t}{\sqrt{2}}}\,\delta_I{}^J\,k_+{}^{\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>Dolbeault $\gamma^{(0)}\text{--}\beta^{(1)}$ line, $0 \to +\tfrac{1}{\sqrt{2}}$</td></tr><tr><td style="text-align:center"></td><td>$\langle F^I,\,\bar{F}_J\rangle_t$</td><td>$-\textcolor{#a3271f}{\big(1 - \tfrac{2}{3}t\big)}\,\delta^I{}_J\,\Delta_{\varepsilon,L}(k)$</td><td>auxiliary contact, $-1 \to -\tfrac{1}{3}$</td></tr><tr><td style="text-align:center"></td><td>$\langle F^I,\,\psi^{\ddagger +}{}_J\rangle_t$</td><td>$\textcolor{#a3271f}{-\tfrac{\mathrm{i}\sqrt{2}}{3}t}\,\delta^I{}_J\,\Delta_{\varepsilon,L}(k)$</td><td>contact turns on, $0 \to -\tfrac{\mathrm{i}\sqrt{2}}{3}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\psi_-{}^I,\,\phi^\ddagger_J\rangle_t$</td><td>$\textcolor{#a3271f}{-\tfrac{\mathrm{i}}{\sqrt{2}}t}\,\delta^I{}_J\,\Delta_{\varepsilon,L}(k)$</td><td>$P_{\mathrm{ac},0}$ contact turns on, $0 \to -\tfrac{\mathrm{i}}{\sqrt{2}}$</td></tr></table>

**Table 4.3.**

Vector-sector lines $P_t(\varepsilon,L)(k)$ from $Q^{\mathrm{GF}}_{\mathrm{std}}$ ($t = 0$) to $Q^{\mathrm{GF}}_{\mathrm{mid}}$ ($t = 1$).

All omitted pairs vanish, including $\langle V_+, V_+\rangle_t = \langle V_-, V_-\rangle_t = 0$.

<table><tr><th style="text-align:center">**Line**</th><th>**Pair $(-k, k)$**</th><th>**Propagator $P_t(\varepsilon,L)(k)$**</th><th>**Behaviour, $t : 0 \to 1$**</th></tr><tr><td style="text-align:center"></td><td>$\langle V_\mu{}^A,\,V_\nu{}^B\rangle_t$</td><td>$\textcolor{#a3271f}{(1 - t)}\,\kappa^{AB}\delta_{\mu\nu}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>gluon line in $Q^{\mathrm{GF}}_{\mathrm{in}}\!+\!Q^{\mathrm{GF}}_{\mathrm{out}}$: $1 \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\;\Leftrightarrow\langle V_{+\dot{a}}{}^A,\,V_-{}^{B\dot{b}}\rangle_t$</td><td>$-2\textcolor{#a3271f}{(1 - t)}\,\kappa^{AB}\delta_{\dot{a}}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$V_+$–$V_-$ mixing $\to \mathbf{0}$ at $t = 1$</td></tr><tr><td style="text-align:center"></td><td>$\langle\lambda_-{}^A,\,\bar{\lambda}_{\dot{b}}{}^B\rangle_t$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(1 - t)}\,\kappa^{AB}k_{-\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>Dirac line in $Q^{\mathrm{GF}}_{\mathrm{in}}\!+\!Q^{\mathrm{GF}}_{\mathrm{out}}$: $1 \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\lambda_+{}^A,\,\bar{\lambda}_{\dot{b}}{}^B\rangle_t$</td><td>$-\mathrm{i}\kappa^{AB}k_{+\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>unchanged in $Q^{\mathrm{GF}}_{\mathrm{ac}}$: $1 \to 1$</td></tr><tr><td style="text-align:center"></td><td>$\langle\mathfrak{c}^A,\,\mathfrak{c}'_B\rangle_t;\; \langle\mathfrak{c}^A,\,D^\ddagger_B\rangle_t$</td><td>$\textcolor{#a3271f}{(1 - t)}\,\delta^A{}_B\big[1;\; -\mathrm{i}\big]\mathcal{D}_{\varepsilon,L}(k)$</td><td>covariant ghost: $1 \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,\mathfrak{c}'_B\rangle_t;\; \langle\bar{\lambda}_{\dot{a}}{}^A,\,D^\ddagger_B\rangle_t$</td><td>$\textcolor{#a3271f}{\tfrac{t}{2}}\,\delta^A{}_B\big[-1;\; +\mathrm{i}\big]k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>turns on in $Q^{\mathrm{GF}}_{\mathrm{mid}}$: $0 \to \mp\tfrac{1}{2}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\mathfrak{c}^A,\,V^{\ddagger -\dot{a}}{}_B\rangle_t;\; \langle\mathfrak{c}^A,\,V^{\ddagger +\dot{a}}{}_B\rangle_t$</td><td>$+\tfrac{1}{2}\delta^A{}_B\big[\textcolor{#a3271f}{(1\!+\!t)}k_+{}^{\dot{a}};\,\textcolor{#a3271f}{(1\!-\!t)}k_-{}^{\dot{a}}\big]\mathcal{D}_{\varepsilon,L}$</td><td>$\mathfrak{c}^{(0)}\text{--}\mathfrak{b}^{(1)}$ line: $+\tfrac{1}{2} \to +1$; $V^{\ddagger +}$ line $\to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_-{}^{A\dot{a}},\,\lambda^{\ddagger -}{}_B\rangle_t$</td><td>$\textcolor{#a3271f}{-\mathrm{i} t}\,\delta^A{}_B\,k_+{}^{\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$\mathfrak{c}^{(1)}\text{--}\mathfrak{b}^{(0)}$ $BF$ line: $0 \to -\mathrm{i}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,V^{\ddagger -\dot{b}}{}_B\rangle_t$</td><td>$\textcolor{#a3271f}{+\tfrac{t}{4}}\,\delta^A{}_B\,k_{+\dot{a}}k_+{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>turns on, $0 \to +\tfrac{1}{4}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_{+\dot{a}}{}^A, D^B\rangle_t$; $\langle V_-{}^{A\dot{a}}, D^B\rangle_t$</td><td>$+\mathrm{i}\kappa^{AB}\big[\textcolor{#a3271f}{(1\!+\!t)}k_{+\dot{a}};\,\textcolor{#a3271f}{(1\!-\!t)}k_-{}^{\dot{a}}\big]\mathcal{D}_{\varepsilon,L}$</td><td>$V_+D$: $+\mathrm{i} \to +2\mathrm{i}$; $V_-D \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_{+\dot{a}}{}^A, B'_B\rangle_t$; $\langle V_-{}^{A\dot{a}}, B'_B\rangle_t$</td><td>$-\delta^A{}_B\big[k_{+\dot{a}};\,\textcolor{#a3271f}{(1\!-\!t)}k_-{}^{\dot{a}}\big]\mathcal{D}_{\varepsilon,L}(k)$</td><td>$V_+B'$ stays $-1$; $V_-B' \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_{+\dot{a}}{}^A,\,\lambda^{\ddagger +}{}_B\rangle_t$</td><td>$\textcolor{#a3271f}{-\mathrm{i} t}\,\delta^A{}_B\,k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>turns on in $Q^{\mathrm{GF}}_{\mathrm{mid}}$: $0 \to -\mathrm{i}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,V^{\ddagger +\dot{b}}{}_B\rangle_t$</td><td>$\delta^A{}_B\big[\textcolor{#a3271f}{\tfrac{t}{2}}\delta_{\dot{a}}{}^{\dot{b}}\Delta_{\varepsilon,L}\!-\!\textcolor{#a3271f}{\tfrac{t}{4}}k_{+\dot{a}}k_-{}^{\dot{b}}\mathcal{D}_{\varepsilon,L}\big]$</td><td>soldering contact turns on</td></tr><tr><td style="text-align:center"></td><td>$\langle D^A, D^B\rangle_t$; $\langle D^A, \lambda^{\ddagger +}{}_B\rangle_t$</td><td>$\big[-\textcolor{#a3271f}{(1\!+\!t)}\kappa^{AB};\;\textcolor{#a3271f}{+\tfrac{t}{2}}\delta^A{}_B\big]\Delta_{\varepsilon,L}(k)$</td><td>$-1 \to -2$; $0 \to +\tfrac{1}{2}$</td></tr><tr><td style="text-align:center"></td><td>$\langle B'_A,\,\mathfrak{c}'^{\ddagger B}\rangle_t$</td><td>$+\delta_A{}^B\,\Delta_{\varepsilon,L}(k)$</td><td>unchanged contact $+1$</td></tr><tr><td style="text-align:center"></td><td>$\langle D^A, B'_B\rangle_t = -\langle B'_B, \lambda^{\ddagger +}{}_A\rangle_t$</td><td>$\textcolor{#a3271f}{-\tfrac{\mathrm{i} t}{2}}\,\delta^A{}_B\,\Delta_{\varepsilon,L}(k)$</td><td>turns on in $Q^{\mathrm{GF}}_{\mathrm{mid}}$: $0 \to -\tfrac{\mathrm{i}}{2}$</td></tr></table>

In the intermediate gauge the internal lines

$$
\langle\phi\bar{\phi}\rangle_1 = \langle\psi_-\bar{\psi}\rangle_1 = \langle V_\mu V_\nu\rangle_1 = \langle\mathfrak{c}\mathfrak{c}'\rangle_1 = 0
$$

Every line ending on $\phi^I$ vanishes, removing the $\phi$ loops at $t = 1$.

Along $t'$ the matter lines retain their $t = 1$ values (Table 4.2). Table 4.4 gives the vector lines.

**Table 4.4.**

Vector-sector propagators $P_{1,t'}(\varepsilon,L)(k)$ from $Q^{\mathrm{GF}}_{\mathrm{mid}}$ ($t' = 0$) to $Q^{\mathrm{GF}}_{\mathrm{split}}$ ($t' = 1$).

Omitted pairs vanish throughout $t'$.

<table><tr><th style="text-align:center">**Line**</th><th>**Pair $(-k, k)$**</th><th>**Propagator $P_{1,t'}(\varepsilon,L)(k)$**</th><th>**Behaviour, $t' : 0 \to 1$**</th></tr><tr><td style="text-align:center"></td><td>$\langle\lambda_+{}^A,\,\bar{\lambda}_{\dot{b}}{}^B\rangle_{1,t'}$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(1 - t')}\,\kappa^{AB}k_{+\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>acyclic $1/k^2$ Dirac line: $1 \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,\mathfrak{c}'_B\rangle_{1,t'};\; \langle\bar{\lambda}_{\dot{a}}{}^A,\,D^\ddagger_B\rangle_{1,t'}$</td><td>$\tfrac{\textcolor{#a3271f}{1 - t'}}{2}\,\delta^A{}_B\big[-1;\; +\mathrm{i}\big]k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$Q^{\mathrm{GF}}_{\mathrm{mid}}$ transient: $\mp\tfrac{1}{2} \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\mathfrak{c}^A,\,V^{\ddagger -\dot{a}}{}_B\rangle_{1,t'}$</td><td>$+\delta^A{}_B\,k_+{}^{\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$\mathfrak{c}^{(0)}\text{--}\mathfrak{b}^{(1)}$ $BF$ line: $+1$, fixed</td></tr><tr><td style="text-align:center"></td><td>$\langle V_-{}^{A\dot{a}},\,\lambda^{\ddagger -}{}_B\rangle_{1,t'}$</td><td>$-\mathrm{i}\,\delta^A{}_B\,k_+{}^{\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$\mathfrak{c}^{(1)}\text{--}\mathfrak{b}^{(0)}$ $BF$ line: $-\mathrm{i}$, fixed</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,V^{\ddagger -\dot{b}}{}_B\rangle_{1,t'}$</td><td>$\textcolor{#a3271f}{+\tfrac{1 + t'}{4}}\,\delta^A{}_B\,k_{+\dot{a}}k_+{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$+\tfrac{1}{4} \to +\tfrac{1}{2}$, as $\pi(\bar{\lambda}) = -\tfrac{1}{2}\partial_+\mathfrak{c}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_{+\dot{a}}{}^A,\,D^B\rangle_{1,t'};\; \langle V_{+\dot{a}}{}^A,\,B'_B\rangle_{1,t'}$</td><td>$\textcolor{#a3271f}{(1 - t')}\big[+2\mathrm{i}\kappa^{AB};\;-\delta^A{}_B\big]k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$1/k^2$ lines of $V_+$ $\to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle V_{+\dot{a}}{}^A,\,\lambda^{\ddagger +}{}_B\rangle_{1,t'}$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(1 - t')}\,\delta^A{}_B\,k_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k)$</td><td>$Q^{\mathrm{GF}}_{\mathrm{mid}}$ transient: $-\mathrm{i} \to \mathbf{0}$</td></tr><tr><td style="text-align:center"></td><td>$\langle\bar{\lambda}_{\dot{a}}{}^A,\,V^{\ddagger +\dot{b}}{}_B\rangle_{1,t'}$</td><td>$\delta^A{}_B\big[+\tfrac{1}{2}\delta_{\dot{a}}{}^{\dot{b}}\Delta_{\varepsilon,L}\!-\!\tfrac{\textcolor{#a3271f}{1-t'}}{4}k_{+\dot{a}}k_-{}^{\dot{b}}\mathcal{D}_{\varepsilon,L}\big]$</td><td>pure contact $+\tfrac{1}{2}\Delta_{\varepsilon,L}$ at $t' = 1$</td></tr><tr><td style="text-align:center"></td><td>$\langle D^A, D^B\rangle_{1,t'}$; $\langle D^A, \lambda^{\ddagger +}{}_B\rangle_{1,t'}$</td><td>$\big[-2\textcolor{#a3271f}{(1\!-\!t')}\kappa^{AB};\;\textcolor{#a3271f}{+\tfrac{1-3t'}{2}}\delta^A{}_B\big]\Delta_{\varepsilon,L}(k)$</td><td>$\langle DD\rangle \to \mathbf{0}$; $+\tfrac{1}{2} \to -1$, the contact $P_{\mathrm{ac},0} D$</td></tr><tr><td style="text-align:center"></td><td>$\langle B'_A, \mathfrak{c}'^{\ddagger B}\rangle_{1,t'}$; $\langle\lambda^{\ddagger +}{}_A, \lambda^{\ddagger +}{}_B\rangle_{1,t'}$</td><td>$\big[+\delta_A{}^B;\; \textcolor{#a3271f}{+t'}\,\kappa_{AB}\big]\Delta_{\varepsilon,L}(k)$</td><td>$P_{\mathrm{ac},0}$ contacts of $B'$, $\lambda^{\ddagger +}$ at $t' = 1$</td></tr><tr><td style="text-align:center"></td><td>$\langle D^A, B'_B\rangle_{1,t'} = -\langle B'_B, \lambda^{\ddagger +}{}_A\rangle_{1,t'}$</td><td>$-\tfrac{\mathrm{i}\textcolor{#a3271f}{(1 - t')}}{2}\,\delta^A{}_B\,\Delta_{\varepsilon,L}(k)$</td><td>$Q^{\mathrm{GF}}_{\mathrm{mid}}$ contact transient $\to \mathbf{0}$</td></tr></table>

At $(t, t') = (1, 1)$, lines ending on $V_{+\dot{a}}{}^A$ or $\phi^I$ vanish. A split $P^{\mathrm{split}}_{X\bullet}$ line with external $X$ yields $\textcolor{#a3271f}{P^{\mathrm{split}}_{V_+\bullet} = P^{\mathrm{split}}_{\phi\bullet} = 0}$.

The surviving terms are Dolbeault propagation $(\iota\otimes\iota)P^{\mathrm{hol}}(\varepsilon,L)$ and contacts $P_{\mathrm{ac}}(\varepsilon,L)$, as in (4.23).
