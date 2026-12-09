# 6 General $\mathcal{N}=1$ gauge theories in single-Majorana BMHV

Let \(\mathcal R\) be a finite-dimensional unitary representation of the compact gauge algebra \(\mathfrak g\), with \([t_A,t_B]=\mathrm i C^C{}_{AB}t_C\) and invariant metric \(\kappa_{AB}\). The chiral multiplet \((\phi^I,\psi_a{}^I,F^I)\) has \(\nabla_\mu\phi^I=\partial_\mu\phi^I-\mathrm igV_\mu{}^A(t_A)^I{}_J\phi^J\). Write the cubic couplings as \(y_{IJK}=\partial_I\partial_J\partial_K W\) and \(\bar y^{IJK}=\partial^I\partial^J\partial^K\overline W\). Linear and mass terms are allowed.



The four-dimensional matter and Yukawa densities are

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

At $\xi=\xi_0$ and zero translation ghost, $Q_-\psi_+{}^I=\mathrm i\sqrt2F^I$,$Q_-\bar\phi_I=0$. Varying $\bar F_I$ gives

$$
s_0\bar F^{\ddagger I}=F^I+\partial^I\overline W(\bar\phi)-\mathrm ig\,\mathfrak c^A(t_A)^I{}_J\bar F^{\ddagger J}.
$$

The off-shell $s_0$-covariant BPS letters beyond $(\mathfrak{c}^A, \hat{f}_{++}{}^B)$ are antichiral scalar $\bar{\phi}_I$ and BV-completed chiral fermion

$$
\hat{\psi}_+{}^I := \psi_+{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\qquad
s_0\hat{\psi}_+{}^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\hat{\psi}_+{}^J - \mathrm{i}\sqrt{2}\,\partial^I\overline{W}(\bar{\phi}). \tag{6.2}
$$

The auxiliary variations cancel in $\hat\psi_+{}^I$. The gaugino antifield supplies the matter current in the curvature variation:

$$
s_0\hat f_{++}{}_{A}=g C^C{}_{AB}\mathfrak c^B\hat f_{++}{}_{C}-2\sqrt2\,g\,\bar\phi_J(t_A)^J{}_I\hat\psi_+{}^I.
$$

## 6.1 Single-Majorana BMHV continuation with chiral $\gamma_5$ gauge coupling

In this unitary basis $\delta^{IJ}$ identifies the Weyl component arrays. Their chiral blocks transform in $\mathcal R$ and $\mathcal R^*$.

$$
\Psi_{\mathcal{A}}{}^I := \big(\mathrm i\psi_a{}^I,\; \mathrm i\delta^{IJ}\bar{\psi}^{\dot{a}}{}_J\big)_{\mathcal{A}},\qquad
\bar{\Psi}^{\mathcal{A}I} := \Psi_{\mathcal{B}}{}^I C_d^{\mathcal{B}\mathcal{A}},\qquad
P_L := \tfrac{1}{2}(\mathbf{1} + \gamma_5),\qquad
P_R := \tfrac{1}{2}(\mathbf{1} - \gamma_5). \tag{6.3}
$$

Thus $\psi_a{}^I=-\mathrm i(P_L\Psi)_a{}^I$,$\bar\psi^{\dot a}{}_I=-\mathrm i\delta_{IJ}(P_R\Psi)^{\dot a J}$. The signed chiral generators are

Resolve vector and axial parts using $P_L+P_R=1$,$P_L-P_R=\gamma_5$.

$$
\delta_{IL}(t_A)^L{}_J\,(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I\,(P_R)_{\mathcal{B}}{}^{\mathcal{C}}
= \tfrac{1}{2}\big(\delta_{IL}(t_A)^L{}_J - \delta_{JL}(t_A)^L{}_I\big)\,\delta_{\mathcal{B}}{}^{\mathcal{C}}
+ \tfrac{1}{2}\big(\delta_{IL}(t_A)^L{}_J + \delta_{JL}(t_A)^L{}_I\big)\,(\gamma_5)_{\mathcal{B}}{}^{\mathcal{C}}. \tag{6.4}
$$

In four dimensions, integrating $-\tfrac12\delta_{IJ}\bar\Psi^I\bar\gamma^\mu(\nabla_\mu\Psi)^J$ by parts gives the (6.1) Weyl kinetic term. Majorana expansion gives

$$
\begin{aligned}
\mathcal L_{\mathrm{mat+pot}}={}&(\nabla_\mu\bar\phi)_I(\nabla^\mu\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\bar\gamma^\mu(\nabla_\mu\Psi)^J-\bar F_IF^I+gD^A\bar\phi_J(t_A)^J{}_I\phi^I\\
&-\sqrt2g\,\bar\phi_J(t_A)^J{}_I\,\bar\lambda^A P_L\Psi^I+\sqrt2g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar\lambda^A P_R\Psi^K\\
&-F^I\partial_I W-\bar F_I\partial^I\overline W-\tfrac12\partial_I\partial_J W\,(P_L\Psi)^{aI}(P_L\Psi)_a{}^J\\
&-\tfrac12\partial^I\partial^J\overline W\,\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot a L}.
\end{aligned}
$$

In four dimensions \((C_d\bar{\gamma}^\mu)_{\mathcal{A}\mathcal{B}}\) is symmetric and \((C_d\bar{\gamma}^\mu\gamma_5)_{\mathcal{A}\mathcal{B}}\) antisymmetric (\(\{\bar{\gamma}^\mu, \gamma_5\} = 0\)). Grassmann antisymmetry of \(\Psi^I\Psi^J\) retains both parts of (6.4), giving \(-\mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I\) modulo divergences.

In $(d-4)$ hat dimensions, $[\hat{\gamma}^m, \gamma_5] = 0$ makes $(C_d\hat{\gamma}^m)_{\mathcal{A}\mathcal{B}}$ and $(C_d\hat{\gamma}^m\gamma_5)_{\mathcal{A}\mathcal{B}}$ symmetric. Odd exchange of $\Psi^I\Psi^J$ kills each $(I \leftrightarrow J)$-symmetric coupling to $\hat{V}_m{}^A$.

For complex $\mathcal{R}$, BMHV breaks $d$-dimensional gauge symmetry [4,6] regardless of added fields.

Continue $\Psi_{\mathcal{A}}{}^I$ by (6.4). A real Majorana basis kills the symmetric generator, giving a vectorlike continuation.

> **Definition 6.1 (Single-Majorana chiral-$\gamma_5$ BMHV regularization of the general $\mathcal{N}=1$ theory).**

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

The supersymmetry-ghost coefficient $Q_\xi$ and gauge BRST variation of the Majorana field are

$$
\begin{gathered}
s_{\mathrm{BRST}}\Psi_{\mathcal{A}}{}^I = -\mathrm{i} g\mathfrak{c}^C\Big[(P_L)_{\mathcal{A}}{}^{\mathcal{B}}(t_C)^I{}_J - (P_R)_{\mathcal{A}}{}^{\mathcal{B}}\delta^{IK}(t_C)^L{}_K\delta_{LJ}\Big]\Psi_{\mathcal{B}}{}^J,\\
Q_\xi \phi^I = -\sqrt{2}\,\bar{\xi}^{\mathcal{A}}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I,\qquad
Q_\xi \bar{\phi}_I = Q_\xi F^I = 0,\\
Q_\xi \Psi_{\mathcal{A}}{}^I = \sqrt{2}\,(P_L\xi)_{\mathcal{A}}F^I + \sqrt{2}\,\delta^{IJ}(\gamma^M P_L\xi)_{\mathcal{A}}(\nabla_M\bar{\phi})_J,\\
Q_\xi \bar{F}_I = -\sqrt{2}\,\delta_{IJ}\bar{\xi}^{\mathcal{A}}P_L(\gamma^M)_{\mathcal{A}}{}^{\mathcal{B}}(\nabla_M\Psi)_{\mathcal{B}}{}^J + 2\mathrm{i} g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\xi}^{\mathcal{A}}P_L\lambda_{\mathcal{A}}{}^A,
\end{gathered} \tag{6.6}
$$

where \((\nabla_\mu\Psi)_{\mathcal{B}}{}^J\) carries the chiral connection (6.4) and \((\hat{\nabla}_m\Psi)_{\mathcal{B}}{}^J = \hat{\partial}_m\Psi_{\mathcal{B}}{}^J\).

> **Matter action and BV bracket. Combine $S_{0,\mathrm{vec}}$ from (3.2) with both fermion densities from (6.5). Place antifields right of their variations.**

$$
\begin{aligned}
S_0={}&\int\mathrm d^dx\,\Big[
 \tfrac14 F^A_{MN}F_A^{MN}
 +\tfrac12\bar\lambda_A\gamma^M(\nabla_M\lambda)^A
 -\tfrac12 D^AD_A\\
&\hspace{20mm}+\tfrac12(\partial^MV_M{}^A-\mathfrak c'^{\ddagger A})
                    (\partial^NV_{NA}-\mathfrak c'^\ddagger_A)\Big]\\[2pt]
&+\int\mathrm d^dx\,\Big[-(\nabla_M\mathfrak c)^A\widehat V^{M\ddagger}{}_A
 +\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C\mathfrak c^\ddagger_A\\[-1pt]
&\hspace{19mm}+gC^A{}_{BC}\mathfrak c^B\lambda_{\mathcal A}{}^C
                    \lambda^{\ddagger\mathcal A}{}_A
 +g C^A{}_{BC}\mathfrak c^BD^C D^\ddagger_A\Big]\\[2pt]
&+\int\mathrm d^dx\,\Big[-\mathrm i(\bar\xi\gamma_M\lambda^A)\widehat V^{M\ddagger}{}_A
 +(-S^{MN}\xi F^A_{MN}+\gamma_5\xi D^A)_{\mathcal A}\lambda^{\ddagger\mathcal A}{}_A\\
&\hspace{19mm}+(\bar\xi\gamma_5\gamma^M(\nabla_M\lambda)^A)D^\ddagger_A
 +(\bar\xi\gamma^N\xi)V_N{}^A\mathfrak c^\ddagger_A\Big]\\[2pt]
&+\int\mathrm d^dx\,a^N\Big[(\partial_N V_M{}^A)V^{M\ddagger}{}_A
 +(\partial_N\mathfrak c'_A)\mathfrak c'^{\ddagger A}
 +(\partial_N\mathfrak c^A)\mathfrak c^\ddagger_A\\
&\hspace{19mm}+(\partial_N\lambda_{\mathcal A}{}^A)\lambda^{\ddagger\mathcal A}{}_A
 +(\partial_ND^A)D^\ddagger_A\Big]+(\bar\xi\gamma^M\xi)a^\ddagger_M .
\end{aligned}\tag{3.2}
$$

The Majorana kinetic term fixes the internal matter line.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

Couple the chiral multiplet and its antifields to the vector action.

$$
\begin{aligned}
S_0={}&S_{0,\mathrm{vec}}+\int\mathrm d^dx\,\Big[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\bar F_IF^I+gD^A\bar\phi_J(t_A)^J{}_I\phi^I+\mathcal L_{\mathrm{ferm},d}+\mathcal L_{\mathrm{yuk},d}\\
&-F^I\partial_IW-\bar F_I\partial^I\overline W-\tfrac12(\partial_I\partial_J W)(P_L\Psi)^{aI}(P_L\Psi)_a{}^J\\
&-\tfrac12(\partial^I\partial^J\overline W)\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot a L}\\
&+[-\mathrm i g\mathfrak c^A(t_A)^I{}_J\phi^J-\sqrt2\,\bar\xi P_L\Psi^I+a^M\partial_M\phi^I]\phi^\ddagger_I\\
&+[\mathrm i g\mathfrak c^A\bar\phi_J(t_A)^J{}_I+a^M\partial_M\bar\phi_I]\bar\phi^{\ddagger I}\\
&+\Big[-\mathrm i g\mathfrak c^A\big((t_A)^I{}_JP_L-\delta^{IK}(t_A)^L{}_K\delta_{LJ}P_R\big)\Psi^J\\
&\hspace{10mm}+\sqrt2 P_L\xi F^I+\sqrt2\delta^{IJ}\gamma^MP_L\xi(\nabla_M\bar\phi)_J+a^M\partial_M\Psi^I\Big]_{\mathcal A}\Psi^{\ddagger\mathcal A}{}_I\\
&+[-\mathrm i g\mathfrak c^A(t_A)^I{}_JF^J+a^M\partial_M F^I]F^\ddagger_I\\
&+\Big[\mathrm i g\mathfrak c^A\bar F_J(t_A)^J{}_I-\sqrt2\,\delta_{IJ}\bar\xi P_L\gamma^M(\nabla_M\Psi)^J\\
&\hspace{10mm}+2\mathrm i g\bar\phi_J(t_A)^J{}_I\bar\xi P_L\lambda^A+a^M\partial_M\bar F_I\Big]\bar F^{\ddagger I}\Big].
\end{aligned}
$$

Right antifield derivatives give the field brackets. Use massless free propagators and two-leg superpotential mass insertions.

$$
\begin{aligned}
\{S_0,X\}_d&=\frac{\delta_r S_0}{\delta X^\ddagger},\qquad \{S_0,X^\ddagger\}_d=-\frac{\delta_r S_0}{\delta X},\qquad X\in\{\phi,\bar\phi,\Psi,F,\bar F\},\\
\{S_0,\bar F^{\ddagger I}\}_d&=F^I+\partial^I\overline W-\mathrm i g\mathfrak c^A(t_A)^I{}_J\bar F^{\ddagger J}+a^M\partial_M\bar F^{\ddagger I},\\
\langle\phi^I(p)\bar\phi_J(-p)\rangle_{0,d}&=\frac{\hbar\delta^I{}_J}{p^2},\qquad \langle F^I(p)\bar F_J(-p)\rangle_{0,d}=-\hbar\delta^I{}_J.
\end{aligned}
$$

$$
\begin{aligned}
\tfrac12\{S_0,S_0\}_d=\int\mathrm d^dx\,\Big\{
&-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)
                                    (\bar\xi\gamma_M\lambda^B)\\
&+\Big[(\gamma^M\gamma^N\xi)(\bar\xi\gamma_N(\nabla_M\lambda)^A)
          -\xi(\bar\xi\gamma^M(\nabla_M\lambda)^A)\\
&\qquad+(\gamma_5\xi)(\bar\xi\gamma_5\gamma^M(\nabla_M\lambda)^A)
          +(\bar\xi\gamma^M\xi)(\nabla_M\lambda)^A\Big]_{\mathcal A}
                      \lambda^{\ddagger\mathcal A}{}_A\\
&-\mathrm i g C^A{}_{BC}(\bar\xi\gamma_M\lambda^B)
                     (\bar\xi\gamma_5\gamma^M\lambda^C)D^\ddagger_A\Big\}.
\end{aligned}\tag{3.3}
$$

Vary the matter density. Translations integrate to zero. Varying each source coefficient again gives its antifield term.

$$
\begin{aligned}
\tfrac12\{S_0,S_0\}_d={}&\tfrac12\{S_{0,\mathrm{vec}},S_{0,\mathrm{vec}}\}_d+(s_{\mathrm{BRST}}+Q_\xi)\left.(S_0-S_{0,\mathrm{vec}})\right|_{\text{matter antifields}=0}\\
&+\sum_{\substack{X\in\{\phi,\bar\phi,\Psi,F,\bar F\}\\\rm matter\ fields}}\int\mathrm d^dx\,\{S_0,\{S_0,X\}_d\}_d\,X^\ddagger,\\
\left.\tfrac12\big(\{S_0,S_0\}_d-\{S_{0,\mathrm{vec}},S_{0,\mathrm{vec}}\}_d\big)\right|_{\xi=a=X^\ddagger=0}&=\Delta_{\mathrm{BRST}}^{\mathrm{sym}}+\Delta_{\mathrm{BRST}}^{\mathrm{anti}}.
\end{aligned}
$$

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

> **Definition 6.1 (continued).**

$$
\begin{gathered}
  \big\langle\Psi_{\mathcal{A}}{}^I(p)\,\Psi_{\mathcal{B}}{}^J(-p)\big\rangle_{0,d}
  = +\frac{\mathrm{i}\hbar}{p^2}\,\delta^{IJ}\big(\bar{\not{p}} + \hat{\not{p}}\big)_{\mathcal{A}}{}^{\mathcal{C}}C_{d,\mathcal{C}\mathcal{B}},\qquad
  \hat{\psi}_+{}^I = -\mathrm i\bar{\zeta}^{\mathcal{A}}\Psi_{\mathcal{A}}{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\\
  \big\{S_0,\, \bar{\phi}_I\big\}_d = s_0\bar{\phi}_I,\qquad
  \big\{S_0,\, \hat{\psi}_+{}^I\big\}_d = s_0\hat{\psi}_+{}^I.
  \end{gathered} \tag{6.7}
$$

> **Matter vertex rules**

![Matter vertices. Take incoming momenta and keep spinor slots ordered.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-chiral-matter-vertex-rules.png)

$$
\begin{aligned}
V_M{}^A\bar\phi_I(q)\phi^J(p):&\quad \frac g\hbar(p-q)_M(t_A)^I{}_J,\\
V_M{}^A V_N{}^B\bar\phi_I\phi^J:&\quad-\frac{g^2}{\hbar}g_{MN}(t_A t_B+t_B t_A)^I{}_J,\\
D^A\bar\phi_I\phi^J:&\quad -\frac{g}{\hbar}(t_A)^I{}_J,\\
V_\mu{}^A,\Psi_1,\Psi_2:&\quad-\frac{\mathrm i g}{\hbar}\bar\Psi_1^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi_2^J,\\
\bar\phi,\lambda,\Psi:&\quad \frac{\sqrt2g}{\hbar}\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I,\\
\phi,\lambda,\Psi:&\quad-\frac{\sqrt2g}{\hbar}\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K,\\
F^I\phi^J\phi^K:&\quad\frac{y_{IJK}}{\hbar},\qquad \bar F_I\bar\phi_J\bar\phi_K:\quad\frac{\bar y^{IJK}}{\hbar},\\
\phi,\Psi_1,\Psi_2:&\quad\frac{y_{IJK}}{\hbar}\phi^K(P_L\Psi_1)^{aI}(P_L\Psi_2)_a{}^J,\\
\bar\phi,\Psi_1,\Psi_2:&\quad\frac{\bar y^{IJK}}{\hbar}\bar\phi_K\delta_{IL}\delta_{JM}(P_R\Psi_1)_{\dot a}{}^L(P_R\Psi_2)^{\dot a M}.
\end{aligned}
$$

> **Definition 6.1 (continued).**

Change of continuation. Exchanging $\gamma^M$ for $\bar\gamma^M$ inserts a local evanescent operator. At matched couplings a finite local renormalization relates anomaly-free prescriptions obeying the restored Ward identities.

$$
\begin{aligned}
\gamma^M-\bar\gamma^M&=\hat\gamma^M,\qquad \left.\hat\gamma^M\right|_{d=4}=0,\\
\hat s^{\,\prime}&=T\hat sT^{-1},\qquad T=1+\hbar T_1+O(\hbar^2),\\
s_1^{\,\prime}-s_1&=T_1s_0-s_0T_1.
\end{aligned}
$$



> **Lemma 6.2 (Majorana propagator, output representatives, and the evanescent BRST and supersymmetry breakings).**

In Definition 6.1:

(a) Propagator chirality and exactness of matter letters.

With $p^2 = \bar{p}^2 + \hat{p}^2$ the barred part flips chirality ($P_L \leftrightarrow P_R$), pairing $\psi_a{}^I$,$\bar{\psi}^{\dot{b}}{}_J$ by $\delta^I{}_J$. The hat part preserves chirality by $\delta^{IJ}$.

The projected matter letters have zero hat remainder.**** crash! one hat means d-4 part p, another hat means the antifields redefinition****

$$
\begin{gathered}
  \big\langle\Psi_{\mathcal{A}}{}^I(p)\,\Psi_{\mathcal{B}}{}^J(-p)\big\rangle_{0,d}
  = +\frac{\mathrm{i}\hbar}{p^2}\,\delta^{IJ}\big(\bar{\not{p}} + \hat{\not{p}}\big)_{\mathcal{A}}{}^{\mathcal{C}}C_{d,\mathcal{C}\mathcal{B}},\qquad
  \hat{\psi}_+{}^I = -\mathrm i\bar{\zeta}^{\mathcal{A}}\Psi_{\mathcal{A}}{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\\
  \big\{S_0,\, \bar{\phi}_I\big\}_d = s_0\bar{\phi}_I,\qquad
  \big\{S_0,\, \hat{\psi}_+{}^I\big\}_d = s_0\hat{\psi}_+{}^I.
  \end{gathered} \tag{6.7}
$$

(b) Ghost–gaugino output representatives.

By Proposition 5.3(1), replacing $\bar{\lambda}_{\dot{a}}{}^A \mapsto -\frac{1}{2}(\nabla_{+\dot{a}}\mathfrak{c})^A$ shifts a bilinear by an $s_0$-exact $V_{+\dot{a}}$ coboundary.

At \(x_i\) the \(\mathfrak{c}^A\) coefficient sums \(\mathfrak{c}^A\) and \(\bar{\lambda}_{\dot{a}}{}^A\) probes via \(\bar{\lambda}_{\dot{a}}{}^A \mapsto -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^A\).**** so nabla and partial, which one is true?***

(c) Evanescent BRST and supersymmetry breakings.

The free matter action obeys $d$-dimensional $\mathcal{O}(\xi)$ invariance (6.6), excluding quadratic supersymmetry breaking.

At $\mathcal{O}(\xi^0)$ the hat kinetic term alone breaks BRST. Split cubic defect $\Delta_{\mathrm{BRST}} = \Delta_{\mathrm{BRST}}^{\mathrm{sym}} + \Delta_{\mathrm{BRST}}^{\mathrm{anti}}$ by matter-slot symmetry.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

The antisymmetric part is minus the inhomogeneous $-\hat{\partial}_m\mathfrak{c}^A$ variation of $s_{\mathrm{BRST}}\hat{V}_m{}^A$ acting on hat-gluon coupling $\mathcal{L}_{\hat{V}} := +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\delta_{IL}(t_A)^L{}_J - \delta_{JL}(t_A)^L{}_I\big)\bar{\Psi}^I\hat{\gamma}^m\hat{V}_m{}^A\Psi^J$.

In a real Majorana basis for \(\mathcal{R}\), \(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I = 0\) kills the symmetric part. The antisymmetric part survives for every \(\mathcal{R}\).*** but that s weird, since N=1 SYM don't have this part, I believe this is a part of definition problem: you should use the easist way to define: \bar\psi \gamma^\mu\nabla_\mu \Psi, not \bar\gamma^\mu and only \hat\gamma^\mu. you have two choices, one is this , the other is just only V_\bar\mu ,no V_\hat\mu field at all***

At $\mathcal{O}(\xi)$, $\Delta_{\mathrm{SUSY}} = \Delta_{\mathrm{SUSY}}^{(2)} + \Delta_{\mathrm{SUSY}}^{(3)} + \Delta_{\mathrm{SUSY}}^{(4)}$ contains $\Delta_{\mathrm{SUSY}}^{(2)}$ from $\hat{\partial}_m\bar{\phi}$ and $\hat{\partial}_m\Psi$ in (6.6) against $\overline{W}(\bar{\phi})$, plus cubic and quartic hat gauge and Yukawa variations.

> **Proof.**

Lemma 4.3 gives $P_L\bar{\not{p}} = \bar{\not{p}}P_R$,$P_L\hat{\not{p}} = \hat{\not{p}}P_L$,$\bar{\zeta}^{\mathcal{A}}(\hat{\gamma}^mP_L\xi)_{\mathcal{A}} = 0$. The last removes the hat derivative in $\bar{\zeta}^{\mathcal{A}}\{S_0, \Psi_{\mathcal{A}}{}^I\}_d$. Term $\{S_0, \bar{F}^{\ddagger I}\}_d$ cancels auxiliary $F^I$.

Item (b) follows from (5.13)–(5.14).

At $g = 0$ the $d$-dimensional identity $\gamma^N\gamma^M\partial_N\partial_M = \partial^2$ cancels the scalar–fermion variation. Equal transpose parities of $C_d\bar{\gamma}^\mu P_L$,$C_d\hat{\gamma}^mP_L$ cancel the auxiliary variation.

Lower both BRST generator slots with $\delta_{IJ}$ and split under matter-index exchange.

The barred terms are gauge invariant.

The $\hat{\partial}_m\mathfrak{c}$ term retains the antisymmetric generator. Integrating $\mathfrak{c}$ by parts again cancels half. (6.8) and (6.9) are the symmetric and remaining antisymmetric terms.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

See Section 3.5.1 for the derivation and the repository for the component vertex.

Both parts of $\Delta_{\mathrm{BRST}}$ contribute.

The symmetric piece cancels noncovariant Konishi and $\hat{\psi}_+{}^I\hat{\psi}_+{}^J$ terms. On $\hat{\psi}_+{}^I\hat{f}_{++}{}_B$ each piece gives half the ghost-triangle and mixing-box densities.

The colour rules are the representation bracket $[t_A, t_B] = \mathrm{i} C^C{}_{AB}t_C$, Jacobi for $C^A{}_{BC}$, and $\mathfrak{g}$-invariance $(t_A)^{(M}{}_I\bar y^{JK)I} = 0 = y_{I(JK}(t_A)^I{}_{M)}$ of the superpotentials.

Reflect $R_1$ to $\bar{R}_1$ by exchanging $x'$,$x''$ in $R_1$. Push each graph onto both cells.

At simplex corner $x = e_i$ line $i$ has zero momentum, fixing $(k', k'')$ to $(p_1, p_2)$,$(p_2, p_1)$,$(0, p_1 + p_2)$ or $(p_1 + p_2, 0)$. Triangles span $R_1$ or $\bar{R}_1$. Boxes repeat a corner and bubbles occupy one.

Group lines at corner $k$ into fibres $I_k$ with sums $y_k$. Euler–Dirichlet integration over each fibre gives a polynomial density on $R_1$ or $\bar{R}_1$, or a point mass.

$$
\int_{\Delta_{n-1}}\prod_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i^{a_i}\,\mathrm{e}^{\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i N_{k(i)}}\,\mathrm{d} x
= \int_{\Delta_{K-1}}\prod_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}}\frac{y_k^{|a_k|+|I_k|-1}\prod_{i\in I_k}a_i!}{(|a_k|+|I_k|-1)!}\,\mathrm{e}^{\sum_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}} y_k N_k}\,\mathrm{d} y, \tag{6.10}
$$

the Dirichlet pushforward, where $N_k$ is the exponent at $k$, line $i$ has corner $k(i)$, and $|a_k| := \sum_{\substack{i\in I_k\\\mathrm{corner\ fiber}}}a_i$.

## 6.2 Worked example 3: the Konishi pair

Open Konishi pair $\mathcal{O}_{\mathrm{Kon},I}{}^J := \bar{\phi}_I\hat{\psi}_+{}^J$ tests the one-loop lift.

> **Example 6.3 (The Konishi pair $\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')$ and the pair $\hat{\psi}_+{}^I(x')\,\hat{\psi}_+{}^J(x'')$).**

Both hat remainders vanish, $\{S_0, \mathcal{O}\}_d - s_0\mathcal{O} = 0$ by (6.7), leaving bulk cut $-\frac{1}{\hbar}(\Delta_{\mathrm{SUSY}} + \Delta_{\mathrm{BRST}})\,\mathcal{O}$ (Figure 6.1).

$$
\begin{gathered}
  \big\langle\Psi_{\mathcal{A}}{}^I(p)\,\Psi_{\mathcal{B}}{}^J(-p)\big\rangle_{0,d}
  = +\frac{\mathrm{i}\hbar}{p^2}\,\delta^{IJ}\big(\bar{\not{p}} + \hat{\not{p}}\big)_{\mathcal{A}}{}^{\mathcal{C}}C_{d,\mathcal{C}\mathcal{B}},\qquad
  \hat{\psi}_+{}^I = -\mathrm i\bar{\zeta}^{\mathcal{A}}\Psi_{\mathcal{A}}{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\\
  \big\{S_0,\, \bar{\phi}_I\big\}_d = s_0\bar{\phi}_I,\qquad
  \big\{S_0,\, \hat{\psi}_+{}^I\big\}_d = s_0\hat{\psi}_+{}^I.
  \end{gathered} \tag{6.7}
$$

The Konishi pair has one supersymmetry cut and two BRST cuts. Each contains a matter line, gaugino line and chirality-preserving Majorana hat propagator.

Labels $(0),(1),\ldots$ mark independent vertex fields, starting at the source. Each derivative pair contracts one Fourier line. Retain the ordered external monomial and the bilocal phases at $x',x''$.

> **Figure 6.1(a1)**

![Figure 6.1(a1). Returning scalar from $Y_2$. Both fermion lines meet at the bulk supersymmetry defect.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-matter-konishi-triangle-routed.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac g2(\bar\xi\bar\gamma_\mu\lambda^A)\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-2g\delta_{JK}(t_A)^J{}_I(\bar\xi P_L\Psi^I)(\bar\lambda^A P_R\Psi^K)\big)_{(1)}\big]\,\big(\bar\phi_I(x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

Vary $V_\mu$ in the kinetic term and $\phi^I$ in $Y_2$ at the upper vertex. The lower vertex supplies $Y_2=\sqrt2g\,\phi^I\delta_{JK}(t_E)^J{}_I\bar\lambda^E P_R\Psi^K$. The returning hat numerator commutes with $P_R$.

$$
\begin{aligned}
\left.\Delta_{\mathrm{SUSY}}^{(3)}\right|_{\lambda\Psi\Psi}={}&\int\mathrm d^dx\,\Big\{\tfrac g2(\bar\xi\bar\gamma_\mu\lambda^A)\bar\Psi^I\bar\gamma^\mu\big[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R\big]\Psi^J\\
&\hspace{7mm}-2g\,\delta_{JK}(t_A)^J{}_I(\bar\xi P_L\Psi^I)(\bar\lambda^A P_R\Psi^K)\Big\}.
\end{aligned}
$$

$$
\begin{gathered}
s_{\mathrm{BRST}}\Psi_{\mathcal{A}}{}^I = -\mathrm{i} g\mathfrak{c}^C\Big[(P_L)_{\mathcal{A}}{}^{\mathcal{B}}(t_C)^I{}_J - (P_R)_{\mathcal{A}}{}^{\mathcal{B}}\delta^{IK}(t_C)^L{}_K\delta_{LJ}\Big]\Psi_{\mathcal{B}}{}^J,\\
Q_\xi \phi^I = -\sqrt{2}\,\bar{\xi}^{\mathcal{A}}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I,\qquad
Q_\xi \bar{\phi}_I = Q_\xi F^I = 0,\\
Q_\xi \Psi_{\mathcal{A}}{}^I = \sqrt{2}\,(P_L\xi)_{\mathcal{A}}F^I + \sqrt{2}\,\delta^{IJ}(\gamma^M P_L\xi)_{\mathcal{A}}(\nabla_M\bar{\phi})_J,\\
Q_\xi \bar{F}_I = -\sqrt{2}\,\delta_{IJ}\bar{\xi}^{\mathcal{A}}P_L(\gamma^M)_{\mathcal{A}}{}^{\mathcal{B}}(\nabla_M\Psi)_{\mathcal{B}}{}^J + 2\mathrm{i} g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\xi}^{\mathcal{A}}P_L\lambda_{\mathcal{A}}{}^A,
\end{gathered} \tag{6.6}
$$

The continued kinetic term fixes internal fermion chirality.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

$$
\begin{gathered}
  \big\langle\Psi_{\mathcal{A}}{}^I(p)\,\Psi_{\mathcal{B}}{}^J(-p)\big\rangle_{0,d}
  = +\frac{\mathrm{i}\hbar}{p^2}\,\delta^{IJ}\big(\bar{\not{p}} + \hat{\not{p}}\big)_{\mathcal{A}}{}^{\mathcal{C}}C_{d,\mathcal{C}\mathcal{B}},\qquad
  \hat{\psi}_+{}^I = -\mathrm i\bar{\zeta}^{\mathcal{A}}\Psi_{\mathcal{A}}{}^I - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger I},\\
  \big\{S_0,\, \bar{\phi}_I\big\}_d = s_0\bar{\phi}_I,\qquad
  \big\{S_0,\, \hat{\psi}_+{}^I\big\}_d = s_0\hat{\psi}_+{}^I.
  \end{gathered} \tag{6.7}
$$

With $e^{\mathrm ip\cdot x}$ each derivative gives $\mathrm i p$ and the transposed generator contributes $-1$. In the first external order,

$$
\begin{aligned}
\left.s_1(\bar\phi_I\hat\psi_+{}^J)\right|_{\mathrm{(a1)},\,C,p_1;\,E,p_2}&=+\frac{\mathrm i\sqrt2g^2}{32\pi^2}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\,\\
&\quad\times \delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M\,\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2e^{\mathrm i(p_1\cdot x_1+p_2\cdot x_2)}.
\end{aligned}
$$

Exchange $(C,p_1)$,$(E,p_2)$ with their generators and both arguments $x_1,x_2$ of (5.16) for the other Wick assignment.

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

> **Figure 6.1(a2)**

![Figure 6.1(a2). First ghost momentum at the Yukawa vertex of the symmetric BRST graph.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-61a2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\delta^{J_{0}}{}_{I_{0}}}{\ell^2}\frac{\delta_l}{\delta \phi^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \bar\phi_{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(2)}\big]\,\big(\bar\phi_I(x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\mathfrak c^E(p_2)_{(2)}}.
\end{aligned}
$$

In (6.8)–(6.9) transpose by $\delta^{JM}\delta_{KL}$. Orders $\Delta_{\rm BRST}^{\rm sym}Y_2$,$Y_2\Delta_{\rm BRST}^{\rm sym}$ each yield $1/2$ on this cell.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
\left.s_1(\bar\phi_I\hat\psi_+{}^J)\right|_{\mathrm{(a2)},\,C,p_1;\,E,p_2}&=-\frac{\mathrm i\sqrt2g^2}{32\pi^2}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\,\\
&\quad\times \big[\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M+(t_C)^K{}_I(t_E)^J{}_K\big]\,\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2e^{\mathrm i(p_1\cdot x_1+p_2\cdot x_2)}.
\end{aligned}
$$

> **Figure 6.1(a3)**

![Figure 6.1(a3). Second ghost momentum at the Yukawa vertex of the symmetric BRST graph.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-61a3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(1)}\big]\,\big(\bar\phi_I(x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\mathfrak c^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

In (6.8)–(6.9) transpose by $\delta^{JM}\delta_{KL}$. Orders $\Delta_{\rm BRST}^{\rm sym}Y_2$,$Y_2\Delta_{\rm BRST}^{\rm sym}$ each yield $1/2$ on this cell.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
\left.s_1(\bar\phi_I\hat\psi_+{}^J)\right|_{\mathrm{(a3)},\,C,p_1;\,E,p_2}&=-\frac{\mathrm i\sqrt2g^2}{32\pi^2}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\,\\
&\quad\times \big[\delta^{JM}\delta_{KL}(t_E)^K{}_I(t_C)^L{}_M+(t_E)^K{}_I(t_C)^J{}_K\big]\,\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2e^{\mathrm i(p_2\cdot x_1+p_1\cdot x_2)}.
\end{aligned}
$$

$$
\begin{aligned}
(-1)_{\text{ghost exchange}}\,p_{2,+\dot a}p_{1,+}{}^{\dot a}&=p_{1,+\dot a}p_{2,+}{}^{\dot a},\\
-\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M+\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M&=0.
\end{aligned}
$$

> **Figure 6.1(b1)**

![Figure 6.1(b1). Antiholomorphic superpotential defect and gauge Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-61b1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{J_{1}}{}_{I_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \phi^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \bar\phi_{I_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_2-p_1)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[-\tfrac12\bar y^{IJK}\bar F_I\bar\phi_J\bar\phi_K-\tfrac12\bar y^{IJK}\bar\phi_K\delta_{IL}\delta_{JH}(P_R\Psi)_{\dot a}{}^L(P_R\Psi)^{\dot a H}\right]\right|_{\bar\phi\bar\phi\Psi}\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(2)}\,\bar\phi_K(p_2)_{(1)}}.
\end{aligned}
$$

Insert antichiral Yukawa term $\tfrac12\bar y^{IJK}\bar\phi_K\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J$ from (6.1). In $\Delta_{\rm SUSY}^{(2)}$ the superpotential variation is local, leaving three propagators.

$$
\begin{aligned}
\left.Q_\xi\bar F_I\right|_{\Psi}&=-\sqrt2\,\delta_{IJ}\bar\xi P_L\gamma^M\partial_M\Psi^J,\qquad Q_\xi\bar\phi_I=0,\\
\left.Q_\xi\Psi^I\right|_{\bar\phi}&=\sqrt2\,\delta^{IJ}\gamma^M P_L\xi\,\partial_M\bar\phi_J,\\
Q_\xi[(P_R\Psi)_{\dot a}{}^L(P_R\Psi)^{\dot aH}]&=(P_R Q_\xi\Psi)_{\dot a}{}^L(P_R\Psi)^{\dot a H}-(P_R\Psi)_{\dot a}{}^L(P_R Q_\xi\Psi)^{\dot a H}.
\end{aligned}
$$

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat\psi_+{}^J)\big|_{\rm(b1)}&=-\frac{2\mathrm i g}{32\pi^2}\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\Big[\\
&\quad (1-r_1-r_2)(t_E)^I{}_M\bar y^{MJK}\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\bar\phi_K)(x_2)\\
&\quad {}+r_1\bar y^{IKM}(t_E)^J{}_M\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2)\Big].
\end{aligned}
$$

> **Figure 6.1(b2)**

![Figure 6.1(b2). Gauge supersymmetry defect and antiholomorphic Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-61b2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac g2(\bar\xi\bar\gamma_\mu\lambda^A)\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-2g\delta_{JK}(t_A)^J{}_I(\bar\xi P_L\Psi^I)(\bar\lambda^A P_R\Psi^K)\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\tfrac12\partial^I\partial^J\overline W\,\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot aL}\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(1)}\,\bar\phi_K(p_2)_{(2)}}.
\end{aligned}
$$

The antichiral vertex $\tfrac12\bar y^{IJK}\bar\phi_K\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J$ in (6.1) has two fermion assignments, cancelling $1/2$.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat\psi_+{}^J)\big|_{\rm(b2)}&=-\frac{2\mathrm i g}{32\pi^2}\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\Big[\\
&\quad -(r_1+r_2)\delta^{IL}\delta_{MN}(t_E)^N{}_L\bar y^{MJK}\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\bar\phi_K)(x_2)\\
&\quad {}-(1-r_1)\bar y^{IKM}\delta^{JL}\delta_{MN}(t_E)^N{}_L\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2)\Big].
\end{aligned}
$$

> **Figure 6.1(b3)**

![Figure 6.1(b3). Symmetric BRST defect and antiholomorphic Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-61b3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-\mathrm i\bar\zeta\Psi^J\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\tfrac12\partial^I\partial^J\overline W\,\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot aL}\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\mathfrak c^E(p_1)_{(1)}\,\bar\phi_K(p_2)_{(2)}}.
\end{aligned}
$$

The antichiral vertex $\tfrac12\bar y^{IJK}\bar\phi_K\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J$ in (6.1) has two fermion assignments, cancelling $1/2$.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat\psi_+{}^J)\big|_{\rm(b3)}&=-\frac{2\mathrm i g}{32\pi^2}\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\Big[\\
&\quad (r_1+r_2)\big[\delta^{IL}\delta_{MN}(t_E)^N{}_L+(t_E)^I{}_M\big]\bar y^{MJK}\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\bar\phi_K)(x_2)\\
&\quad {}+(1-r_1)\bar y^{IKM}\big[\delta^{JL}\delta_{MN}(t_E)^N{}_L+(t_E)^J{}_M\big]\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
(1-r_1-r_2)+(r_1+r_2)&=1,\qquad r_1+(1-r_1)=1,\\
-(r_1+r_2)+(r_1+r_2)&=0,\qquad -(1-r_1)+(1-r_1)=0.
\end{aligned}
$$

> **Keep $-\sqrt2g\,\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I$,$+\sqrt2g\,\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K$ in Yukawa order (6.5) and outgoing fields in attachment order. Insert defect hat momenta before integrating (5.7).**

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

$$
\begin{aligned}
\mathrm{(a1)}={}&-\frac{\mathrm i\sqrt2g^2}{32\pi^2}\int_{R_1}\mathrm dr_1\mathrm dr_2\,\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M(\partial_{+\dot a}\mathfrak c^C|_{x_1})(\partial_+{}^{\dot a}\mathfrak c^E|_{x_2}),\\\mathrm{(a2)+(a3)}={}&+\frac{\mathrm i\sqrt2g^2}{32\pi^2}\int_{R_1}\mathrm dr_1\mathrm dr_2\,\big[\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M+(t_C)^K{}_I(t_E)^J{}_K\big]\\&\hspace{22mm}\times(\partial_{+\dot a}\mathfrak c^C|_{x_1})(\partial_+{}^{\dot a}\mathfrak c^E|_{x_2}).
\end{aligned}
$$

Extract ordered ghost modes $\mathfrak c^C(p_1)\mathfrak c^E(p_2)$ with phases $e^{\mathrm i p\cdot x}$. Bilinear (6.11) gives $\bar\lambda^C(p_1),\mathfrak c^E(p_2)$ in (a2), $\mathfrak c^C(p_1),\bar\lambda^E(p_2)$ in (a3).

$$
\begin{aligned}
\left.\mathrm{(a2)}\right|_{C,p_1;\,E,p_2}={}&-\frac{\mathrm i\sqrt2g^2}{32\pi^2}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\\&\times\big[\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M+(t_C)^K{}_I(t_E)^J{}_K\big]\\&\times\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,e^{\mathrm i(p_1\cdot x_1+p_2\cdot x_2)},\\\left.\mathrm{(a3)}\right|_{C,p_1;\,E,p_2}={}&-\frac{\mathrm i\sqrt2g^2}{32\pi^2}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\\&\times\big[\delta^{JM}\delta_{KL}(t_E)^K{}_I(t_C)^L{}_M+(t_E)^K{}_I(t_C)^J{}_K\big]\\&\times\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,e^{\mathrm i(p_2\cdot x_1+p_1\cdot x_2)}.
\end{aligned}
$$

Place $p_1$ at $x_2$ for $\bar R_1$. Ghost exchange gives $-1$. $p_{2,+\dot a}p_{1,+}{}^{\dot a}=-p_{1,+\dot a}p_{2,+}{}^{\dot a}$ gives $-1$. BRST orders $\Delta_{\mathrm{BRST}}^{\mathrm{sym}}Y_2$,$Y_2\Delta_{\mathrm{BRST}}^{\mathrm{sym}}$ each carry $1/2$. Panel (a1) cancels the first tensor on both cells.

Integrate (6.11) times $-2\mathrm i g\,\mathrm dr_1\mathrm dr_2/(32\pi^2)$ over $R_1$ in orders $(\partial_{+\dot a}\mathfrak c^E)_{x_1}(\partial_+{}^{\dot a}\bar\phi_K)_{x_2}$,$(\partial_{+\dot a}\bar\phi_K)_{x_1}(\partial_+{}^{\dot a}\mathfrak c^E)_{x_2}$. Covariant (b1,b3) give $(1/6,1/6)$,$(1/3,1/3)$. Noncovariant (b2,b3) cancel pointwise.

> **Use masters (5.7), pushforward (6.10) and $\bar{\lambda}_{\dot{a}} \mapsto -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$ of Lemma 6.2(b). On $R_1$ use units $\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})$ for $\bar{\phi}_I\hat{\psi}_+{}^J$ and $-\frac{2\mathrm{i} g}{32\pi^2}$ for $\hat{\psi}_+{}^I\hat{\psi}_+{}^J$:**

$$
\int_{\Delta_{n-1}}\prod_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i^{a_i}\,\mathrm{e}^{\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i N_{k(i)}}\,\mathrm{d} x
= \int_{\Delta_{K-1}}\prod_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}}\frac{y_k^{|a_k|+|I_k|-1}\prod_{i\in I_k}a_i!}{(|a_k|+|I_k|-1)!}\,\mathrm{e}^{\sum_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}} y_k N_k}\,\mathrm{d} y, \tag{6.10}
$$

$$
\begin{aligned}
\Gamma^{\mathrm{Kon}}_{\Delta_{\mathrm{SUSY}},Y_2}\text{ (a1)} &= (-1)\,\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M,\\
\Gamma^{\mathrm{Kon},(1),(2)}_{\Delta_{\mathrm{BRST}},Y_2}\text{ (a2)+(a3)} &= (+1)\,\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M + (+1)\,(t_C)^K{}_I(t_E)^J{}_K,\\[3pt]
\Gamma^{\psi\psi}_{\Delta_{\mathrm{SUSY},2},\overline{W},Y_2}\text{ (b1)} &= (1 - r_1 - r_2)\,(t_E)^I{}_M\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2} + r_1\,\bar y^{IKM}(t_E)^J{}_M\,\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2},\\
\Gamma^{\psi\psi}_{\Delta_{\mathrm{SUSY},3},\overline{W}}\text{ (b2)} &= -(r_1 + r_2)\,\delta^{IL}\delta_{MN}(t_E)^N{}_L\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}\\
&\quad - (1 - r_1)\,\bar y^{IKM}\delta^{JL}\delta_{MN}(t_E)^N{}_L\,\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2},\\
\Gamma^{\psi\psi}_{\Delta_{\mathrm{BRST}},\overline{W}}\text{ (b3)} &= \Big[(r_1 + r_2)\,\delta^{IL}\delta_{MN}(t_E)^N{}_L + (r_1 + r_2)\,(t_E)^I{}_M\Big]\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}\\
&\quad + \bar y^{IKM}\Big[(1 - r_1)\,\delta^{JL}\delta_{MN}(t_E)^N{}_L + (1 - r_1)\,(t_E)^J{}_M\Big]\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}.
\end{aligned} \tag{6.11}
$$

Panels (a1–a3) cancel on $\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M$,$(-1) + (+1) = 0$, leaving $+1$ on $(t_C)^K{}_I(t_E)^J{}_K$.

For real $\mathcal{R}$ in a Majorana basis $\delta^{JM}\delta_{KL}(t_E)^L{}_M = -(t_E)^J{}_K$. On $(t_C)^K{}_I(t_E)^J{}_K$, (a1) gives $+1$ and (a2,a3) give $= 0$ ($\Delta_{\mathrm{BRST}}^{\mathrm{sym}} = 0$). Neither uses $\Delta_{\mathrm{BRST}}^{\mathrm{anti}}$.

Panels (b1–b3) cancel noncovariant terms pointwise and merge $(1 - r_1 - r_2) + (r_1 + r_2) = 1$,$r_1 + (1 - r_1) = 1$ across $R_1$. For real $\mathcal{R}$ only (b1,b2) survive.

> **The Konishi densities are constant. Differentiating $\bar{\phi}_I$ inserts $\mathrm{i} k'_{+\dot{b}} \mapsto \mathrm{i}((1 - r_1)p_1 + (1 - r_1 - r_2)p_2)_{+\dot{b}}$ on the scalar (Figure 6.1(a1)–(a3), §5A.2), multiplying (6.11) by $\int_{R_1}(1 - r_1) = \frac{1}{3}$ or $\int_{R_1}(1 - r_1 - r_2) = \frac{1}{6}$.**

$$
\begin{aligned}
\Gamma^{\mathrm{Kon}}_{\Delta_{\mathrm{SUSY}},Y_2}\text{ (a1)} &= (-1)\,\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M,\\
\Gamma^{\mathrm{Kon},(1),(2)}_{\Delta_{\mathrm{BRST}},Y_2}\text{ (a2)+(a3)} &= (+1)\,\delta^{JM}\delta_{KL}(t_C)^K{}_I(t_E)^L{}_M + (+1)\,(t_C)^K{}_I(t_E)^J{}_K,\\[3pt]
\Gamma^{\psi\psi}_{\Delta_{\mathrm{SUSY},2},\overline{W},Y_2}\text{ (b1)} &= (1 - r_1 - r_2)\,(t_E)^I{}_M\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2} + r_1\,\bar y^{IKM}(t_E)^J{}_M\,\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2},\\
\Gamma^{\psi\psi}_{\Delta_{\mathrm{SUSY},3},\overline{W}}\text{ (b2)} &= -(r_1 + r_2)\,\delta^{IL}\delta_{MN}(t_E)^N{}_L\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}\\
&\quad - (1 - r_1)\,\bar y^{IKM}\delta^{JL}\delta_{MN}(t_E)^N{}_L\,\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2},\\
\Gamma^{\psi\psi}_{\Delta_{\mathrm{BRST}},\overline{W}}\text{ (b3)} &= \Big[(r_1 + r_2)\,\delta^{IL}\delta_{MN}(t_E)^N{}_L + (r_1 + r_2)\,(t_E)^I{}_M\Big]\bar y^{MJK}\,\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1}\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}\\
&\quad + \bar y^{IKM}\Big[(1 - r_1)\,\delta^{JL}\delta_{MN}(t_E)^N{}_L + (1 - r_1)\,(t_E)^J{}_M\Big]\partial_{+\dot{a}}\bar{\phi}_K|_{x_1}\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}.
\end{aligned} \tag{6.11}
$$

In these weights (a1) contributes $-1$ on the noncovariant tensor. Panels (a2,a3) give $+1$ there and $+1$ on the covariant tensor, giving

$$
s_1\big(\partial_{+\dot{b}}\bar{\phi}_I\,\hat{\psi}_+{}^J\big) = \frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\,(t_C)^K{}_I(t_E)^J{}_K\Big[\tfrac{1}{3}\big(\partial_{+\dot{b}}\partial_{+\dot{a}}\mathfrak{c}^C\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big) + \tfrac{1}{6}\big(\partial_{+\dot{a}}\mathfrak{c}^C\big)\big(\partial_{+\dot{b}}\partial_+{}^{\dot{a}}\mathfrak{c}^E\big)\Big]. \tag{6.12}
$$

At coincidence $\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{2}$ and $\partial_{+\dot{a}}\mathfrak{c}^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$ give class $s_1(\bar{\phi}_I\hat{\psi}_+{}^J) \equiv \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}$ (§6.5). Its trace $\mathcal{O}_{\mathrm{Kon},I}{}^I$ lifts to $\operatorname{tr}_\mathcal{R}(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$ with Konishi coefficient [18,13], normalized in Paper III (Proposition 2.12).

The Konishi pair at this order is superpotential-independent. For other pairs use $\bar y^{IJK}$(b1–b3).

## 6.3 The remaining pairs, diagram by diagram

For $\bar{\phi}_I\hat{f}_{++}{}_B$,$\hat{\psi}_+{}^I\hat{f}_{++}{}_B$ and the matter loop in $\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ include operator cut $\{S_0, \hat{f}_{++}{}_B\}_d - s_0\hat{f}_{++}{}_B$ (4.13) and bulk cut (Figure 6.2).

> **Figure 6.2(a1)**

![Figure 6.2(a1). Scalar–gluon and gaugino–gluon triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62a1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\delta^{J_{0}}{}_{I_{0}}}{\ell^2}\frac{\delta_l}{\delta \phi^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \bar\phi_{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(\bar\phi_I(x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi_K(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

Cut $-2\mathrm i\Gamma^m\hat\partial_m\lambda_{+,B}$ in (4.13). The linear-$V$ term of $(\nabla_M\bar\phi)_I(\nabla^M\phi)^I$ differentiates opposite scalar legs. Multiply their momentum difference by $g C_{ABC}\gamma^M$.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

$$
\begin{aligned}
s_1(\bar\phi_I\hat f_{++}{}_{B})\big|_{\mathrm{(a1)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^K{}_I C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1\big)\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(a2)**

![Figure 6.2(a2). Two gauge Yukawa vertices on the scalar–curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62a2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\delta^{J_{0}}{}_{I_{0}}}{\ell^2}\frac{\delta_l}{\delta \phi^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \bar\phi_{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(\bar\phi_I(x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(1)}\,\bar\phi_K(p_2)_{(2)}}.
\end{aligned}
$$

For $Y_1$ use $-\sqrt2g\,\bar\phi_J(t_B)^J{}_I\bar\lambda^B P_L\Psi^I$. Vertex $Y_2$ is the second term of (6.5). The shifted numerator leaves $1-r_1-r_2$.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

$$
\begin{aligned}
s_1(\bar\phi_I\hat f_{++}{}_{B})\big|_{\mathrm{(a2)},\,\rm ordered}&=\frac{-4g^2}{32\pi^2}(t_E)^L{}_I(t_B)^K{}_L\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1-r_1-r_2\big)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\bar\phi_K)(x_2).
\end{aligned}
$$

> **Figure 6.2(a3)**

![Figure 6.2(a3). Bulk gauge supersymmetry defect and conjugate Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62a3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\delta^{J_{0}}{}_{I_{0}}}{\ell^2}\frac{\delta_l}{\delta \phi^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \bar\phi_{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(2)}\big]\,\big(\bar\phi_I(x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(1)}\,\bar\phi_K(p_2)_{(2)}}.
\end{aligned}
$$

Hat integral (5.7) leaves shifted numerator terms $r_1$,$r_2$, completing the scalar derivative in (a2).

$$
\begin{aligned}
Q_\xi V_M{}^A&=-\mathrm i\bar\xi\gamma_M\lambda^A,\qquad Q_\xi\phi^I=-\sqrt2\,\bar\xi P_L\Psi^I,\\
\left.Q_\xi\Psi^I\right|_{V\bar\phi}&=\sqrt2\mathrm i g\,\delta^{IJ}\gamma^MP_L\xi\,V_M{}^A\bar\phi_K(t_A)^K{}_J,\\
\left.Q_\xi\bar\lambda^A\right|_V&=[-S^{MN}\xi(\partial_M V_N{}^A-\partial_N V_M{}^A)]^{\mathsf T}C_d,\qquad Q_\xi\bar\Psi^I=(Q_\xi\Psi^I)^{\mathsf T}C_d.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\bar\phi_I\hat f_{++}{}_{B})\big|_{\mathrm{(a3)},\,\rm ordered}&=\frac{-4g^2}{32\pi^2}(t_E)^L{}_I(t_B)^K{}_L\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_1+r_2\big)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\bar\phi_K)(x_2).
\end{aligned}
$$

> **Figure 6.2(a4)**

![Figure 6.2(a4). Matter-fermion gauge vertex on the curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62a4-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_2) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_2-p_1)_{(2)}}\\
&\quad\times\Big\{\big(\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,A}+g C^H{}_{AJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')+\big[\kappa_{AH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{AHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(2)}\,\bar\phi_L(p_2)_{(1)}}.
\end{aligned}
$$

Use $V_\mu$ in (6.5) and $V_\mu$ in (6.1). Matter-tensor reversal exchanges outputs and selects $+8\sqrt2\,\mathrm i g^2(t_A)^K{}_M(t_B)^M{}_L$ of (6.14).

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

The scalar–fermion pair emits two differentiated ghosts.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{\psi}_+{}^I(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}\tag{6.14}
$$

Exchange ghost and curvature, preserving both colour orders.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^A{}_{FC}C^F{}_{BE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^F{}_{AC}C^B{}_{FE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

On the scalar–curvature pair contract the scalar generator first.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^L{}_I(t_B)^K{}_L\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4g^2(t_A)^K{}_L(t_E)^L{}_J\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big),  
\end{aligned}
$$

The fermion–curvature pair receives a conjugate Yukawa contribution.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^I{}_L(t_B)^L{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad + 4\sqrt{2}\,g\,\bar y^{IKM}(t_B)^L{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad - 4g^2(t_A)^L{}_K(t_E)^J{}_L\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad - 4\sqrt{2}\,g\,(t_A)^K{}_M\bar y^{MJL}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), 
\end{aligned}
$$

The conjugate Yukawa vertex gives both two-fermion orders.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-2\mathrm{i} g\,(t_E)^I{}_M\bar y^{MJK}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad - 2\mathrm{i} g\,\bar y^{IKM}(t_E)^J{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

Gauge and matter loops share colour slots on two curvatures.

$$
\begin{aligned}
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4g^2 C^E{}_{AF}C^F{}_{BG}\,(\partial_{+\dot{a}}\hat{f}_{++}{}_E|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^G|_{x_2}) \\
&\quad - 4g^2 C^F{}_{AE}C^G{}_{BF}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G|_{x_2}) \\
&\quad - 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2}) \\
&\quad + 8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L|_{x_2})\Big).
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat f_{++}{}_{A}\hat f_{++}{}_{B})\big|_{\mathrm{(a4)},\,\rm ordered}&=\frac{-8\sqrt2\,\mathrm i g^2}{32\pi^2}(t_A)^M{}_K(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1-r_1-r_2\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

> **Figure 6.2(b1-i)**

![Figure 6.2(b1-i). Scalar gauge vertex on the curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b1s-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{J_{1}}{}_{I_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \phi^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \bar\phi_{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,A}+g C^H{}_{AJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')+\big[\kappa_{AH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{AHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\bar\phi_L(p_2)_{(2)}}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat f_{++}{}_{A}\hat f_{++}{}_{B})\big|_{\mathrm{(b1-i)},\,\rm ordered}&=\frac{-8\sqrt2\,\mathrm i g^2}{32\pi^2}(t_A)^M{}_K(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

> **Figure 6.2(b1-ii)**

![Figure 6.2(b1-ii). Bulk supersymmetry defect and matter-fermion gauge vertex on the curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b1d-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(2)}\big]\,\big(\big[\kappa_{AH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{AHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\bar\phi_L(p_2)_{(2)}}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat f_{++}{}_{A}\hat f_{++}{}_{B})\big|_{\mathrm{(b1-ii)},\,\rm ordered}&=\frac{-8\sqrt2\,\mathrm i g^2}{32\pi^2}(t_A)^M{}_K(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_2\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

$$
\begin{aligned}
(1-r_1-r_2)+r_1+r_2&=1.
\end{aligned}
$$

> **Figure 6.2(b2-i)**

![Figure 6.2(b2-i). Two Yukawa vertices on the fermion–curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b2y-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{J_{1}}{}_{I_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \phi^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \bar\phi_{I_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_2-p_1)_{(2)}}\\
&\quad\times\Big\{\big(-\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(2)}\,[-\mathrm i\bar\zeta\Psi^K](p_2)_{(1)}}.
\end{aligned}
$$

Project the gaugino to $-\tfrac12\partial_{+\dot a}\mathfrak c^E$ at $P_L$,$P_R$ in (6.5). Preserve external fermion–ghost order.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{ferm},d} &= -\tfrac{1}{2}\bar{\Psi}^{\mathcal{A}I}(\bar{\gamma}^\mu)_{\mathcal{A}}{}^{\mathcal{B}}\Big(\delta_{IJ}\partial_\mu\Psi_{\mathcal{B}}{}^J - \mathrm{i} g V_\mu{}^A\big[\delta_{IL}(t_A)^L{}_J(P_L)_{\mathcal{B}}{}^{\mathcal{C}} - \delta_{JL}(t_A)^L{}_I(P_R)_{\mathcal{B}}{}^{\mathcal{C}}\big]\Psi_{\mathcal{C}}{}^J\Big)\\
&\quad - \tfrac{1}{2}\delta_{IJ}\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J,\\
\mathcal{L}_{\mathrm{yuk},d} &= -\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_L)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^I + \sqrt{2}\,g\,\phi^I\delta_{JK}(t_A)^J{}_I\,\bar{\lambda}^{\mathcal{A}A}(P_R)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^K,
\end{aligned} \tag{6.5}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b2-i)},\,\rm ordered}&=\frac{-4g^2}{32\pi^2}(t_E)^I{}_L(t_B)^L{}_K\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1-r_1-r_2\big)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\hat\psi_+{}^K)(x_2).
\end{aligned}
$$

> **Figure 6.2(b2-ii)**

![Figure 6.2(b2-ii). BRST and matter–gluon triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b2b-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\mathfrak c^E(p_1)_{(1)}\,[-\mathrm i\bar\zeta\Psi^K](p_2)_{(2)}}.
\end{aligned}
$$

Both BRST orders give $(r_1+r_2)/2$. The transposed generator in (6.8)–(6.9) cancels (b3-ii).

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b2-ii)},\,\rm ordered}&=\frac{-4g^2}{32\pi^2}(t_E)^I{}_L(t_B)^L{}_K\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_1+r_2\big)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\hat\psi_+{}^K)(x_2).
\end{aligned}
$$

> **Figure 6.2(b3-i)**

![Figure 6.2(b3-i). Matter–gluon and gaugino–gluon triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3p-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}\bar g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(-\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b3-i)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1-r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b3-ii)**

![Figure 6.2(b3-ii). Bulk supersymmetry defect on the transposed matter contraction.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3d-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac g2(\bar\xi\bar\gamma_\mu\lambda^A)\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-2g\delta_{JK}(t_A)^J{}_I(\bar\xi P_L\Psi^I)(\bar\lambda^A P_R\Psi^K)\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^E(p_1)_{(1)}\,[-\mathrm i\bar\zeta\Psi^K](p_2)_{(2)}}.
\end{aligned}
$$

On the transposed (6.13) contraction the gauge supersymmetry cut and symmetric BRST cut (b2-ii) give opposite ordered densities.

$$
\begin{align}
\bar{\phi}_I\hat{f}_{++}{}_B,\; (t_E)^L{}_I(t_B)^K{}_L &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},Y_1 Y_2}\text{ (a2)}} + \underbrace{(r_1 + r_2)}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\Delta_{\mathrm{SUSY}},Y_2}\text{ (a3)}} = 1, \\
\bar{\phi}_I\hat{f}_{++}{}_B,\; \mathrm{i}(t_F)^K{}_I C^F{}_{BE} &: \quad \underbrace{1}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},gg\text{-}\phi g}\text{ (a1)}} = 1, \\
\hat{f}_{++}{}_A\hat{f}_{++}{}_B \to \hat{\psi}_+{}^K\bar{\phi}_L,\; (t_A)^M{}_K(t_B)^L{}_M &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\psi g Y_1}\text{ (a4)}} + \underbrace{r_1}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\phi g Y_1}\text{ (b1)}} + \underbrace{r_2}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\Delta_{\mathrm{SUSY}},\psi g}\text{ (b1)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\; (t_E)^I{}_L(t_B)^L{}_K &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},Y_1 Y_2}\text{ (b2)}} + \underbrace{(r_1 + r_2)}_{\Delta_{\mathrm{BRST}},\text{ cov.\ (b2)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\;\text{non-covariant} &: \quad
\underbrace{-(r_1 + r_2)}_{\Delta_{\mathrm{SUSY}}\text{ (b3)}} + \underbrace{(r_1 + r_2)}_{\Delta_{\mathrm{BRST}},\text{ non-cov.}} = 0, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\; \mathrm{i}(t_F)^I{}_K C^F{}_{BE} &: \quad
\underbrace{(1 - r_1)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\psi g\text{-}gg}\text{ (b3)}} + \underbrace{\tfrac{1}{2}r_1}_{\Delta_{\mathrm{BRST}},\,\mathrm{gh}\text{ (b3)}} + \underbrace{\tfrac{1}{2}r_1}_{\Delta_{\mathrm{BRST}},\,S_{\lambda\mathfrak{c}'}\text{ (b4)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g\overline{W}),\; \bar y^{IKM}(t_B)^L{}_M &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\overline{W} Y_1}\text{ (c1)}} + \underbrace{r_2}_{\Gamma^{\psi\hat{f}_{++}}_{\Delta_{\mathrm{SUSY},3},\overline{W}}\text{ (c2)}} + \underbrace{r_1}_{\Gamma^{\psi\hat{f}_{++}}_{\Delta_{\mathrm{SUSY},2},\overline{W}\text{-}\phi g}\text{ (c3)}} = 1. \tag{6.13}
\end{align}
$$

The supersymmetry and BRST insertions cancel at each point of the simplex.

$$
\begin{aligned}
\Delta_{\rm SUSY}^{(3)}:\quad &-\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2(r_1+r_2)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\hat\psi_+{}^K)(x_2),\\
\Delta_{\rm BRST}^{\rm sym}:\quad &+\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2(r_1+r_2)\,(\partial_{+\dot a}\mathfrak c^E)(x_1)(\partial_+{}^{\dot a}\hat\psi_+{}^K)(x_2),\\
&-(r_1+r_2)+(r_1+r_2)=0.
\end{aligned}
$$

> **Figure 6.2(b3-iii)**

![Figure 6.2(b3-iii). Symmetric BRST ghost triangle, direct vertex order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3s0-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{H_{1}}{}_{J_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \mathfrak c\prime_{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \mathfrak c^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\mathfrak c^E(p_2)_{(2)}}.
\end{aligned}
$$

In (6.8)–(6.9) the symmetric hat derivative acts on the matter fermion. Differentiate the antighost at the ghost vertex. This orientation gives one quarter of the covariant ghost-triangle density.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b3-iii)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(\tfrac18 r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b3-iv)**

![Figure 6.2(b3-iv). Symmetric BRST ghost triangle, reversed vertex order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3s1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\hbar\delta^{J_{1}}{}_{H_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_2-p_1)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(2)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(2)}\,\mathfrak c^E(p_2)_{(1)}}.
\end{aligned}
$$

In (6.8)–(6.9) the symmetric hat derivative acts on the matter fermion. Differentiate the antighost at the ghost vertex. This orientation gives one quarter of the covariant ghost-triangle density.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b3-iv)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(\tfrac18 r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b3-v)**

![Figure 6.2(b3-v). Antisymmetric BRST ghost triangle, direct vertex order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3a0-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{H_{1}}{}_{J_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \mathfrak c\prime_{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \mathfrak c^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{4}(\hat\partial_m\mathfrak c^A)[\delta_{IK}(t_A)^K{}_J-\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\mathfrak c^E(p_2)_{(2)}}.
\end{aligned}
$$

In (6.8)–(6.9) the antisymmetric hat derivative acts on the ghost. Differentiate the antighost at the ghost vertex. This orientation gives one quarter of the covariant ghost-triangle density.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b3-v)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(\tfrac18 r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b3-vi)**

![Figure 6.2(b3-vi). Antisymmetric BRST ghost triangle, reversed vertex order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b3a1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\hbar\delta^{J_{1}}{}_{H_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_2-p_1)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{4}(\hat\partial_m\mathfrak c^A)[\delta_{IK}(t_A)^K{}_J-\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\Psi^J\big)_{(2)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(2)}\,\mathfrak c^E(p_2)_{(1)}}.
\end{aligned}
$$

In (6.8)–(6.9) the antisymmetric hat derivative acts on the ghost. Differentiate the antighost at the ghost vertex. This orientation gives one quarter of the covariant ghost-triangle density.

$$
\begin{align}
\Delta_{\mathrm{BRST}}^{\mathrm{sym}} &= +\frac{\mathrm{i} g}{2}\int\mathrm{d}^dx\,\mathfrak{c}^C\big(\delta_{IL}(t_C)^L{}_J + \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}\big(\hat{\gamma}^m\gamma_5\big)_{\mathcal{A}}{}^{\mathcal{B}}\hat{\partial}_m\Psi_{\mathcal{B}}{}^J, \tag{6.8} \\
\Delta_{\mathrm{BRST}}^{\mathrm{anti}} &= +\frac{\mathrm{i} g}{4}\int\mathrm{d}^dx\,\big(\hat{\partial}_m\mathfrak{c}^C\big)\big(\delta_{IL}(t_C)^L{}_J - \delta_{JL}(t_C)^L{}_I\big)\,\bar{\Psi}^{\mathcal{A}I}(\hat{\gamma}^m)_{\mathcal{A}}{}^{\mathcal{B}}\Psi_{\mathcal{B}}{}^J. \tag{6.9}
\end{align}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(b3-vi)},\,\rm ordered}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(\tfrac18 r_1\big)\,(\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b4-i)**

![Figure 6.2(b4-i). Symmetric BRST ghost-mixing box, direct order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b4s0-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{H_{1}}{}_{J_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \mathfrak c\prime_{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \mathfrak c^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1)_{(2)}}\\
&\quad\times \frac{\hbar\kappa^{H_{3}J_{3}}\bar g_{M_{3}N_{3}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{3}}{}^{J_{3}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{3}}{}^{H_{3}}(-\ell-p_1-p_2)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\mathrm i (\bar\xi\gamma_M\lambda^A)\partial^M\mathfrak c'_A\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\bar\lambda^E(p_2)_{(3)}}.
\end{aligned}
$$

With matter momenta $p_K,p_E$ and displacements $\theta_1,\theta_2$, the symmetric direct order gives one quarter.

$$
\begin{aligned}
\left.W_{\rm box}\right|_{\mathrm{(b4-i)}}&=\tfrac14\left[2r_1r_2-\tfrac{\mathrm i}{2}r_1r_2(\theta_1-\theta_2)\!\cdot\!\big[r_1p_K-(1-r_1-r_2)p_E\big]\right],\\
\left.s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\right|_{\mathrm{(b4-i)},\,\mathrm{ordered}}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\, \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\left.W_{\rm box}\right|_{\mathrm{(b4-i)}}\\
&\quad\times (\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b4-ii)**

![Figure 6.2(b4-ii). Symmetric BRST ghost-mixing box, reversed order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b4s1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_2) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\hbar\delta^{J_{2}}{}_{H_{2}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{2}}(\ell+p_2)_{(3)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{2}}(-\ell-p_2)_{(2)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{3}J_{3}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{3}}{}^{I_{3}}(-\ell-p_2-p_1)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}\mathfrak c^A[\delta_{IK}(t_A)^K{}_J+\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\gamma_5\hat\partial_m\Psi^J\big)_{(3)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(-\mathrm i (\bar\xi\gamma_M\lambda^A)\partial^M\mathfrak c'_A\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(3)}\,\bar\lambda^E(p_2)_{(1)}}.
\end{aligned}
$$

The symmetric reversed order contributes one quarter.

$$
\begin{aligned}
\left.W_{\rm box}\right|_{\mathrm{(b4-ii)}}&=\tfrac14\left[2r_1r_2-\tfrac{\mathrm i}{2}r_1r_2(\theta_1-\theta_2)\!\cdot\!\big[r_1p_K-(1-r_1-r_2)p_E\big]\right],\\
\left.s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\right|_{\mathrm{(b4-ii)},\,\mathrm{ordered}}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\, \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\left.W_{\rm box}\right|_{\mathrm{(b4-ii)}}\\
&\quad\times (\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b4-iii)**

![Figure 6.2(b4-iii). Antisymmetric BRST ghost-mixing box, direct order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b4a0-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{H_{1}}{}_{J_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \mathfrak c\prime_{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \mathfrak c^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1)_{(2)}}\\
&\quad\times \frac{\hbar\kappa^{H_{3}J_{3}}\bar g_{M_{3}N_{3}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{3}}{}^{J_{3}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{3}}{}^{H_{3}}(-\ell-p_1-p_2)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{4}(\hat\partial_m\mathfrak c^A)[\delta_{IK}(t_A)^K{}_J-\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\Psi^J\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\mathrm i (\bar\xi\gamma_M\lambda^A)\partial^M\mathfrak c'_A\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(1)}\,\bar\lambda^E(p_2)_{(3)}}.
\end{aligned}
$$

The antisymmetric direct order contributes one quarter.

$$
\begin{aligned}
\left.W_{\rm box}\right|_{\mathrm{(b4-iii)}}&=\tfrac14\left[2r_1r_2-\tfrac{\mathrm i}{2}r_1r_2(\theta_1-\theta_2)\!\cdot\!\big[r_1p_K-(1-r_1-r_2)p_E\big]\right],\\
\left.s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\right|_{\mathrm{(b4-iii)},\,\mathrm{ordered}}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\, \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\left.W_{\rm box}\right|_{\mathrm{(b4-iii)}}\\
&\quad\times (\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

> **Figure 6.2(b4-iv)**

![Figure 6.2(b4-iv). Antisymmetric BRST ghost-mixing box, reversed order.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62b4a1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_2) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{-\hbar\delta^{J_{2}}{}_{H_{2}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{2}}(\ell+p_2)_{(3)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{2}}(-\ell-p_2)_{(2)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{3}J_{3}}\big[(\not\ell+\not p_2+\not p_1) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{3}}{}^{I_{3}}(-\ell-p_2-p_1)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{4}(\hat\partial_m\mathfrak c^A)[\delta_{IK}(t_A)^K{}_J-\delta_{JK}(t_A)^K{}_I]\bar\Psi^I\hat\gamma^m\Psi^J\big)_{(3)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(-\mathrm i (\bar\xi\gamma_M\lambda^A)\partial^M\mathfrak c'_A\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{[-\mathrm i\bar\zeta\Psi^K](p_1)_{(3)}\,\bar\lambda^E(p_2)_{(1)}}.
\end{aligned}
$$

The antisymmetric reversed order contributes one quarter.

$$
\begin{aligned}
\left.W_{\rm box}\right|_{\mathrm{(b4-iv)}}&=\tfrac14\left[2r_1r_2-\tfrac{\mathrm i}{2}r_1r_2(\theta_1-\theta_2)\!\cdot\!\big[r_1p_K-(1-r_1-r_2)p_E\big]\right],\\
\left.s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\right|_{\mathrm{(b4-iv)},\,\mathrm{ordered}}&=\frac{4\mathrm i g^2}{32\pi^2}(t_F)^I{}_K C^F{}_{BE}\, \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\left.W_{\rm box}\right|_{\mathrm{(b4-iv)}}\\
&\quad\times (\partial_{+\dot a}\hat\psi_+{}^K)(x_1)(\partial_+{}^{\dot a}\mathfrak c^E)(x_2).
\end{aligned}
$$

Integrating $x_1,x_2$ of (5.16) by parts against the Fourier exponential gives zero normal flux.

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

$$
\begin{aligned}
\left(W_{\rm box}-\tfrac12r_1\right)e^{\mathrm i(p_K\cdot x_1+p_E\cdot x_2)}&=\partial_{r_1}\!\left[\tfrac12r_1^2r_2\,e^{\mathrm i(p_K\cdot x_1+p_E\cdot x_2)}\right]\\
&\quad-\partial_{r_2}\!\left[\tfrac12r_1r_2(1-r_2)\,e^{\mathrm i(p_K\cdot x_1+p_E\cdot x_2)}\right],\\
\tfrac12r_1^2r_2-\tfrac12r_1r_2(1-r_2)&=-\tfrac12r_1r_2(1-r_1-r_2).
\end{aligned}
$$

> **Figure 6.2(c1)**

![Figure 6.2(c1). Operator cut and antiholomorphic Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62c1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(-\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\tfrac12\partial^I\partial^J\overline W\,\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot aL}\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi_K(p_1)_{(1)}\,\bar\phi_L(p_2)_{(2)}}.
\end{aligned}
$$

Both matter-fermion contractions of $\tfrac12\partial^I\partial^J\overline W\,\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J$ give tensor $\bar y^{IKM}$ in (6.1).

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(c1)},\,\rm ordered}&=\frac{4\sqrt2g}{32\pi^2}\bar y^{IKM}(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(1-r_1-r_2\big)\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

> **Figure 6.2(c2)**

![Figure 6.2(c2). Gauge supersymmetry defect and antiholomorphic Yukawa vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62c2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(2)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\tfrac12\partial^I\partial^J\overline W\,\delta_{IK}\delta_{JL}(P_R\Psi)_{\dot a}{}^K(P_R\Psi)^{\dot aL}\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\phi_K(p_1)_{(1)}\,\bar\phi_L(p_2)_{(2)}}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(c2)},\,\rm ordered}&=\frac{4\sqrt2g}{32\pi^2}\bar y^{IKM}(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_2\big)\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

> **Figure 6.2(c3)**

![Figure 6.2(c3). Antiholomorphic superpotential defect and scalar–gluon vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62c3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{0}}{}^{I_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\delta^{J_{1}}{}_{I_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \phi^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \bar\phi_{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\bar g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[-\tfrac12\bar y^{IJK}\bar F_I\bar\phi_J\bar\phi_K-\tfrac12\bar y^{IJK}\bar\phi_K\delta_{IL}\delta_{JH}(P_R\Psi)_{\dot a}{}^L(P_R\Psi)^{\dot a H}\right]\right|_{\bar\phi\bar\phi\Psi}\big)_{(1)}\big]\,\big(\big[-\mathrm i\bar\zeta\Psi^I\big](x')\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x'')\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi_K(p_1)_{(1)}\,\bar\phi_L(p_2)_{(2)}}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{\mathrm{(c3)},\,\rm ordered}&=\frac{4\sqrt2g}{32\pi^2}\bar y^{IKM}(t_B)^L{}_M\,\\
&\quad\times \int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\big(r_1\big)\,(\partial_{+\dot a}\bar\phi_K)(x_1)(\partial_+{}^{\dot a}\bar\phi_L)(x_2).
\end{aligned}
$$

$$
\begin{aligned}
(1-r_1-r_2)+r_2+r_1&=1.
\end{aligned}
$$

> **Figure 6.2(c4)**

![Figure 6.2(c4). Chiral superpotential vertex and its vanishing projection.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-62c4-edges.png)

$$
\begin{aligned}
&\frac{y_{IJK}}{\hbar}\phi^I(-p_1-p_2)\,(P_L\Psi_1)^{aJ}(p_1)(P_L\Psi_2)_a{}^K(p_2),\\
&P_L\frac{\mathrm i\hbar\delta^{IJ}\bar{\not p}\,C_d}{p^2}P_L^{\mathsf T}=\frac{\mathrm i\hbar\delta^{IJ}}{p^2}\bar{\not p}P_R P_L C_d=0.
\end{aligned}
$$

The chiral terms $-F^I\partial_IW+\tfrac12\partial_I\partial_JW\,\psi^{aI}\psi_a{}^J$ in (6.1) project by $P_L\bar{\not\ell}P_L=0$,$P_L\hat{\not\ell}P_L=\hat{\not\ell}P_L$. Neither gives the quadratic hat numerator.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
P_L\bar{\not\ell}P_L&=\bar{\not\ell}P_RP_L=0,\qquad\big.s_1(\hat\psi_+{}^I\hat f_{++}{}_{B})\big|_{y_{IJK}}=0.
\end{aligned}
$$

After $\bar\lambda_{\dot a}\mapsto-\tfrac12\nabla_{+\dot a}\mathfrak c$ use $\partial_{+\dot a}$ at $x_1$ and $\partial_+{}^{\dot a}$ at $x_2$. For ordered $X,Y$ multiply $\int_{R_1}\mathrm dr_1\mathrm dr_2\,(\partial_{+\dot a}X|_{x_1})(\partial_+{}^{\dot a}Y|_{x_2})$ by the tabulated colour and density.

$$
\begin{array}{c|c|l}
\text{panel}&(X,Y)& 32\pi^2\times\text{density}\\\hline
\mathrm{a1}&(\bar\phi_K,\mathfrak c^E)&4\mathrm i g^2(t_F)^K{}_I C^F{}_{BE}\\
\mathrm{a2}&(\mathfrak c^E,\bar\phi_K)&-4g^2(t_E)^L{}_I(t_B)^K{}_L(1-r_1-r_2)\\
\mathrm{a3}&(\mathfrak c^E,\bar\phi_K)&-4g^2(t_E)^L{}_I(t_B)^K{}_L(r_1+r_2)\\
\mathrm{a4}&(\hat\psi_+{}^K,\bar\phi_L)&-8\sqrt2\,\mathrm i g^2(t_A)^M{}_K(t_B)^L{}_M(1-r_1-r_2)\\
\mathrm{b1}&(\hat\psi_+{}^K,\bar\phi_L)&-8\sqrt2\,\mathrm i g^2(t_A)^M{}_K(t_B)^L{}_M(r_1+r_2)
\end{array}
$$

Reflect the attachments for $(X,Y)=(\bar\phi_K,\hat\psi_+{}^L)$ and use coefficient $+8\sqrt2\,\mathrm i g^2(t_A)^K{}_M(t_B)^M{}_L$ of (6.14). Both constant densities integrate to $\operatorname{vol}(R_1)=1/2$.

$$
\begin{array}{c|c|l}
\text{panel}&(X,Y)&32\pi^2\times\text{covariant density}\\\hline
\mathrm{b2}&(\mathfrak c^E,\hat\psi_+{}^K)&-4g^2(t_E)^I{}_L(t_B)^L{}_K[(1-r_1-r_2)+(r_1+r_2)]\\
\mathrm{b3}&(\hat\psi_+{}^K,\mathfrak c^E)&4\mathrm i g^2(t_F)^I{}_K C^F{}_{BE}[(1-r_1)+r_1/2]\\
\mathrm{b4}&(\hat\psi_+{}^K,\mathfrak c^E)&4\mathrm i g^2(t_F)^I{}_K C^F{}_{BE}\,r_1/2\\
\mathrm{c1,c2,c3}&(\bar\phi_K,\bar\phi_L)&4\sqrt2g\,\bar y^{IKM}(t_B)^L{}_M(1-r_1-r_2,\ r_2,\ r_1)\\
\mathrm{c4}&W(\phi)&0
\end{array}
$$

Sum both (b4) BRST symmetries and orientations. Momenta $p_K,p_E$ on $\hat\psi_+{}^K,\mathfrak c^E$ and displacements $\theta_1,\theta_2$ give

$$
\begin{aligned}
W_{\rm box}&=2r_1r_2-\tfrac{\mathrm i}{2}r_1r_2(\theta_1-\theta_2)\cdot\big[r_1 p_K-(1-r_1-r_2)p_E\big],\\\int_{R_1}\!\mathrm dr_1\mathrm dr_2\,2r_1r_2&=\tfrac1{12}=\int_{R_1}\!\mathrm dr_1\mathrm dr_2\,\tfrac12r_1.
\end{aligned}
$$

Pushing each panel onto $R_1$ gives its density on each surviving colour tensor.

> ****

$$
\begin{align}
\bar{\phi}_I\hat{f}_{++}{}_B,\; (t_E)^L{}_I(t_B)^K{}_L &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},Y_1 Y_2}\text{ (a2)}} + \underbrace{(r_1 + r_2)}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\Delta_{\mathrm{SUSY}},Y_2}\text{ (a3)}} = 1, \\
\bar{\phi}_I\hat{f}_{++}{}_B,\; \mathrm{i}(t_F)^K{}_I C^F{}_{BE} &: \quad \underbrace{1}_{\Gamma^{\bar{\phi}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},gg\text{-}\phi g}\text{ (a1)}} = 1, \\
\hat{f}_{++}{}_A\hat{f}_{++}{}_B \to \hat{\psi}_+{}^K\bar{\phi}_L,\; (t_A)^M{}_K(t_B)^L{}_M &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\psi g Y_1}\text{ (a4)}} + \underbrace{r_1}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\phi g Y_1}\text{ (b1)}} + \underbrace{r_2}_{\Gamma^{\hat{f}_{++}\hat{f}_{++}}_{\Delta_{\mathrm{SUSY}},\psi g}\text{ (b1)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\; (t_E)^I{}_L(t_B)^L{}_K &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},Y_1 Y_2}\text{ (b2)}} + \underbrace{(r_1 + r_2)}_{\Delta_{\mathrm{BRST}},\text{ cov.\ (b2)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\;\text{non-covariant} &: \quad
\underbrace{-(r_1 + r_2)}_{\Delta_{\mathrm{SUSY}}\text{ (b3)}} + \underbrace{(r_1 + r_2)}_{\Delta_{\mathrm{BRST}},\text{ non-cov.}} = 0, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g^2),\; \mathrm{i}(t_F)^I{}_K C^F{}_{BE} &: \quad
\underbrace{(1 - r_1)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\psi g\text{-}gg}\text{ (b3)}} + \underbrace{\tfrac{1}{2}r_1}_{\Delta_{\mathrm{BRST}},\,\mathrm{gh}\text{ (b3)}} + \underbrace{\tfrac{1}{2}r_1}_{\Delta_{\mathrm{BRST}},\,S_{\lambda\mathfrak{c}'}\text{ (b4)}} = 1, \\
\hat{\psi}_+{}^I\hat{f}_{++}{}_B\;(g\overline{W}),\; \bar y^{IKM}(t_B)^L{}_M &: \quad
\underbrace{(1 - r_1 - r_2)}_{\Gamma^{\psi\hat{f}_{++}}_{\{S_0,\mathcal{O}\},\overline{W} Y_1}\text{ (c1)}} + \underbrace{r_2}_{\Gamma^{\psi\hat{f}_{++}}_{\Delta_{\mathrm{SUSY},3},\overline{W}}\text{ (c2)}} + \underbrace{r_1}_{\Gamma^{\psi\hat{f}_{++}}_{\Delta_{\mathrm{SUSY},2},\overline{W}\text{-}\phi g}\text{ (c3)}} = 1. \tag{6.13}
\end{align}
$$

All densities refer to the coordinates (5.16).

In both (b4) orientations insert $\Delta_{\mathrm{BRST}}^{\mathrm{sym}}$ or $\Delta_{\mathrm{BRST}}^{\mathrm{anti}}$ at $\mathcal{O}(\xi^2)$. Contract $\Delta_{\mathrm{BRST}}$ with barred momentum using the second master in (5.7).

On $\mathrm{i}(t_F)^I{}_KC^F{}_{BE}$, $W_{\mathrm{box}} = 2r_1r_2 + (\text{terms linear in the external momenta})$ minus $\frac{1}{2}r_1$ is a divergence on $R_1$ with zero normal flux on $\partial R_1$. All derivative moments equal those of $\frac{1}{2}r_1$ (equation (3.93),the box integration by parts).

The antisymmetric hat-gluon coupling of Lemma 6.2(c) removes $\Delta_{\mathrm{BRST}}^{\mathrm{anti}}$. A finite redistribution without additional poles preserves the $s_1$ class on every pair and derivative order.

The census of every graph across all BPS pairs is in the repository (single-Majorana evaluation of every pair).

> **Theorem 6.4 (Complete one-loop supercharge $s_1$ of the general $\mathcal{N}=1$ gauge theory in BMHV).**

Let $\mathfrak{g}$ be any compact Lie algebra, $\mathcal{R}$ any finite-dimensional unitary representation, and $W, \overline{W}$ any renormalizable superpotentials.

In Definition 6.1 through $g^2$,$g\overline{W}$,$gy$ evaluate $s_1$ on separated pairs from $\{\mathfrak{c}^A, \bar{\phi}_I, \hat{\psi}_+{}^I, \hat{f}_{++}{}_A\}$ at $(x', x'')$. Taylor expansion in $(x'-x, x''-x)$ gives every derivative pattern. Proposition 5.3 supplies gauginos.

It vanishes on the pairs $(\mathfrak{c},\mathfrak{c})$, $(\mathfrak{c},\bar{\phi})$, $(\bar{\phi},\mathfrak{c})$, $(\mathfrak{c},\hat{\psi}_+)$, $(\hat{\psi}_+,\mathfrak{c})$, $(\bar{\phi},\bar{\phi})$.

On the other BPS pairs reduce colour by §6.1. Integrate over $R_1$ of (5.16), contracting the two holomorphic derivatives at $x_1$, $x_2$ over $\dot{a}$:

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

The scalar–fermion pair emits two differentiated ghosts.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{\psi}_+{}^I(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}\tag{6.14}
$$

Exchange ghost and curvature, preserving both colour orders.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^A{}_{FC}C^F{}_{BE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^F{}_{AC}C^B{}_{FE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

On the scalar–curvature pair contract the scalar generator first.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^L{}_I(t_B)^K{}_L\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4g^2(t_A)^K{}_L(t_E)^L{}_J\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big),  
\end{aligned}
$$

The fermion–curvature pair receives a conjugate Yukawa contribution.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^I{}_L(t_B)^L{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad + 4\sqrt{2}\,g\,\bar y^{IKM}(t_B)^L{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad - 4g^2(t_A)^L{}_K(t_E)^J{}_L\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad - 4\sqrt{2}\,g\,(t_A)^K{}_M\bar y^{MJL}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), 
\end{aligned}
$$

The conjugate Yukawa vertex gives both two-fermion orders.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-2\mathrm{i} g\,(t_E)^I{}_M\bar y^{MJK}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad - 2\mathrm{i} g\,\bar y^{IKM}(t_E)^J{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

Gauge and matter loops share colour slots on two curvatures.

$$
\begin{aligned}
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4g^2 C^E{}_{AF}C^F{}_{BG}\,(\partial_{+\dot{a}}\hat{f}_{++}{}_E|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^G|_{x_2}) \\
&\quad - 4g^2 C^F{}_{AE}C^G{}_{BF}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G|_{x_2}) \\
&\quad - 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2}) \\
&\quad + 8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L|_{x_2})\Big).
\end{aligned}
$$

Chiral $W(\phi)$, mass and linear terms vanish.

Replace symmetrized $\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)}$ by $\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}$ and $\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E$ by $-2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E$ in (5.25) and Proposition 6.5. This gives $Q_1$ on gauge invariants modulo field equations. Paper II §6.4 computes the dressing for every representation.

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

Let $C_2(\mathcal{R}) := \kappa^{AB}t_At_B$ be the quadratic Casimir on $\mathcal{R}$, scalar on each irreducible summand. Coincident bilinear $\kappa_{AB}f_{++}{}^A f_{++}{}^B$ obeys

$$
Q_1\big(\kappa_{AB}f_{++}{}^A f_{++}{}^B\big) = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}f_{++}{}^A\big)\bar{\lambda}^{\dot{a}B} - \frac{\mathrm{i}\sqrt{2}\,g^2 C_2(\mathcal{R})}{4\pi^2}\,\big(\nabla_{+\dot{a}}\psi_+{}^I\big)\big(\nabla_+{}^{\dot{a}}\bar{\phi}_I\big). \tag{6.15}
$$

> **Proof.**

In (4.17) replace $\tfrac12\{S_0,S_0\}_d$ with $\Delta_{\mathrm{SUSY}} + \Delta_{\mathrm{BRST}}$. Sum bridgeless graphs with zero or one $\mathcal{O}(\xi^2)$ insertion of $S_{\lambda\mathfrak{c}'}$ and both Lemma 6.2(b) representatives. Counterterm $\{\delta S_1, \mathcal{O}\}$ acts on one letter, preserving the two-letter class.

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

Equations (6.11)–(6.13) cancel noncovariant contractions between $\Delta_{\mathrm{SUSY}}$ and $\Delta_{\mathrm{BRST}}$. Apply the colour rules and Dirichlet pushforward (6.10). On $R_1$,$\bar{R}_1$ the densities equal $1$ pointwise in channels without $S_{\lambda\mathfrak{c}'}$.

$$
\int_{\Delta_{n-1}}\prod_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i^{a_i}\,\mathrm{e}^{\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i N_{k(i)}}\,\mathrm{d} x
= \int_{\Delta_{K-1}}\prod_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}}\frac{y_k^{|a_k|+|I_k|-1}\prod_{i\in I_k}a_i!}{(|a_k|+|I_k|-1)!}\,\mathrm{e}^{\sum_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}} y_k N_k}\,\mathrm{d} y, \tag{6.10}
$$

For $S_{\lambda\mathfrak{c}'}$ in $\hat{f}_{++}\hat{\psi}_+$,$\hat{\psi}_+\hat{f}_{++}$,$\mathfrak{c}\hat{f}_{++}$,$\hat{f}_{++}\mathfrak{c}$ integrate by parts as in (5.19), §6.3. Opposite diagonal fluxes cancel, leaving $1$.

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

The chirality-preserving $W(\phi)$ vertex lacks pole numerator $\hat{\ell}^2$ (Figure 6.2(c4)). Mass and linear insertions lower the divergence degree, so $y_{IJK}$, mass and linear terms vanish.

Symbolic colour and two independent derivative generators give (6.14) for every pair, output and ghost representative in Definition 6.1, in both schemes (pair-by-pair comparison,Taylor patterns).

Paper II, eq. 6.3 gives the same heat-kernel result.

## 6.4 The matter sector to all orders in $g$ and the ultraviolet truncation

Order-$g^3$ graphs complete $\partial_{+\dot{a}}$ in (6.14) to $\nabla_{+\dot{a}}$ at all $g$ powers. Power counting excludes poles at $g^{\ge 4}$ (Figure 6.3).

> **Figure 6.3(a1-i)*** and here your phi is weird: it should be just a rbitrary representation, not adjoint, so no \bar\phi_A******

![Figure 6.3(a1-i). External gluon on the matter fermion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a1p-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_3) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_3)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_3)_{(3)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_1-p_3)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_1+p_3+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_1+p_3+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_1-p_3-p_2)_{(3)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(3)}\,V_+{}^E(p_3)_{(2)}}.
\end{aligned}
$$

For external order $\bar\phi^C(p_1),\bar\lambda_{\dot a}{}^D(p_2),V_+{}^{\dot a E}(p_3)$ extract the logarithmic Taylor term at zero momentum with denominator mass $m>0$. Contract hats before $d\to4$. For tensor (6.17),

$$
\begin{aligned}
  \{S_0, \mathcal{O}\}_d\text{ (a1)--(b1)} &: \quad
  \underbrace{\big(\tfrac{1}{6} + \tfrac{1}{12}\big)}_{\text{boxes (a1)}} + \underbrace{\tfrac{1}{12}}_{\text{box (a2)}}
  + \underbrace{\tfrac{3}{8}}_{\text{seagull (a3)}}
  + \underbrace{\big(\!-\tfrac{1}{8} - \tfrac{1}{8}\big)}_{\text{boxes (a4)}}
  + \underbrace{\tfrac{1}{4}}_{\hat{V}\text{-}gg\text{ (b1)}}
  + \underbrace{\tfrac{3}{8}}_{\hat{V}\text{-}3g\text{ (b1)}} = +\frac{13}{12},\\
  -\frac{1}{\hbar}\Delta_{\mathrm{SUSY}}\,\mathcal{O}\text{ (b2)--(b3)} &: \quad
  \underbrace{\big(\tfrac{1}{12} - \tfrac{1}{12} - \tfrac{1}{12}\big)}_{\Delta_{\mathrm{SUSY},3}\text{ boxes (b2)}}
  + \underbrace{\tfrac{1}{4}}_{\Delta_{\mathrm{SUSY},3}\text{ triangle (b3)}} = +\frac{1}{6},\qquad
  \frac{13}{12} + \frac{1}{6} = \frac{5}{4} = 1 + \frac{1}{4}.
  \end{aligned} \tag{6.17}
$$

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac{1}{4}\hat\ell^2\bar\ell^2-\tfrac{1}{2}(\hat\ell^2)^2.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a1-i)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{6}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(a1-ii)**

![Figure 6.3(a1-ii). External gluon on the scalar.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a1s-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(2)}\,V_+{}^E(p_3)_{(3)}}.
\end{aligned}
$$

Attaching the gluon to the scalar gives the numerator $-\tfrac{1}{4}\hat\ell^2\bar\ell^2$.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a1-ii)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{12}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(a2)**

![Figure 6.3(a2). External gluon on the gaugino between two Yukawa vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_3) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_3)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_3)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_3+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_3+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_3+p_1)_{(3)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_3-p_1)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_3+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_3+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_3-p_1-p_2)_{(3)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(2)}\,\bar\lambda^D(p_2)_{(3)}\,V_+{}^E(p_3)_{(1)}}.
\end{aligned}
$$

The gaugino contraction leaves one barred and one evanescent momentum square.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac{1}{4}\hat\ell^2\bar\ell^2.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a2)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{12}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(a3)**

![Figure 6.3(a3). Scalar seagull with one internal and one external gauge field.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}\bar g_{M_{1}N_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_2+p_1+p_3)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_2+p_1+p_3)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_2-p_1-p_3)_{(2)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g^2\bar\phi_I(t_A)^I{}_J(t_B)^J{}_K\phi^K V_M{}^A V^{MB}\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(2)}\,\bar\lambda^D(p_2)_{(1)}\,V_+{}^E(p_3)_{(2)}}.
\end{aligned}
$$

Two gluon derivatives on $g^2\bar\phi\,t_At_B\phi\,V_M{}^AV^{MB}$ in the (6.1) scalar kinetic term give $g^2(t_At_B+t_Bt_A)\delta^{MN}$ at quadratic order in $V$.

$$
\begin{aligned}
\mathcal{L}_{\mathrm{mat}+\mathrm{pot}} &= \delta^{\mu\nu}(\nabla_\mu\bar{\phi})_I(\nabla_\nu\phi)^I - \mathrm{i}\bar{\psi}_{\dot{a}I}(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\psi_b)^I - \bar{F}_I F^I + g\,D^A\bar{\phi}_J(t_A)^J{}_I\phi^I\\
&\quad + \mathrm{i}\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\lambda^{aA}\psi_a{}^I - \mathrm{i}\sqrt{2}\,g\,\bar{\psi}_{\dot{a}J}(t_A)^J{}_I\bar{\lambda}^{\dot{a}A}\phi^I\\
&\quad - F^I\partial_I W(\phi) + \tfrac{1}{2}\partial_I\partial_J W(\phi)\,\psi^{aI}\psi_a{}^J - \bar{F}_I\partial^I\overline{W}(\bar{\phi}) + \tfrac{1}{2}\partial^I\partial^J\overline{W}(\bar{\phi})\,\bar{\psi}_{\dot{a}I}\bar{\psi}^{\dot{a}}{}_J.
\end{aligned} \tag{6.1}
$$

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac{3}{4}\hat\ell^2.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a3)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{3}{8}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(a4-i)**

![Figure 6.3(a4-i). External gluon on the exchanged gauge field.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a4g-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_2)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_2)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_2+p_3)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_2+p_3)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_2-p_3)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_2+p_3+p_1)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_2+p_3+p_1)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_2-p_3-p_1)_{(3)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(3)}\,\bar\lambda^D(p_2)_{(1)}\,V_+{}^E(p_3)_{(2)}}.
\end{aligned}
$$

The gauge-line attachment retains both evanescent terms $\tfrac{1}{4}\hat\ell^2\bar\ell^2+\tfrac{1}{4}(\hat\ell^2)^2$.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a4-i)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(-\tfrac{1}{8}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(a4-ii)**

![Figure 6.3(a4-ii). External gluon on the exchanged gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63a4l-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_3) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_3)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_3)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_3+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_3+p_2)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_3-p_2)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_3+p_2+p_1)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_3+p_2+p_1)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_3-p_2-p_1)_{(3)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(3)}\,\bar\lambda^D(p_2)_{(2)}\,V_+{}^E(p_3)_{(1)}}.
\end{aligned}
$$

The gaugino attachment produces the same numerator $\tfrac{1}{4}\hat\ell^2\bar\ell^2+\tfrac{1}{4}(\hat\ell^2)^2$.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(a4-ii)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(-\tfrac{1}{8}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b1-i)**

![Figure 6.3(b1-i). Nonlinear curvature cut and two gaugino–gluon vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b1l-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_3) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_3)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_3)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\hat g_{M_{2}N_{2}}}{(\ell+p_3+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_3+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_3-p_2)_{(2)}}\\
&\quad\times\Big\{\big(\kappa^{AB}\bar\phi_A(x)\big[-2\mathrm i\,\Gamma^m\big(\hat\partial_m\lambda_{+,B}+g C^H{}_{BJ}\hat V_m{}^J\lambda_{+,H}\big)\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(0)}\,\bar\lambda^D(p_2)_{(2)}\,V_+{}^E(p_3)_{(1)}}.
\end{aligned}
$$

Insert $-2\mathrm i g\,\Gamma^m[\hat V_m,\lambda_+]_B$ from (4.13) with the source scalar a spectator. The identical ordinary vertices carry $1/2!$.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac{1}{8}(d-4)\bar\ell^2.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b1-i)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{4}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b1-ii)**

![Figure 6.3(b1-ii). Both components of $V_N$ connect the three-gluon and gaugino vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-matter-curvature-triangle-routed.png)

The scalar is a spectator. Clockwise from the cut, the middle gluon has the full $d$-dimensional metric. External momenta are physical.

$$
\begin{aligned}
&[\hbar^1]\,\kappa^{AB}\bar\phi_A(p_1)(-2\mathrm i g)C^H{}_{BF}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\;\Gamma^m\frac{\hbar\kappa^{FJ}\hat g_m{}^{P}}{\ell^2}\frac{\mathrm i g}{\hbar}C_{JEK}V^{\mu E}(p_3)\\
&\quad\times\big[g_{P\mu}(\ell-p_3)_Q+g_{\mu Q}(\ell+2p_3)_P-g_{QP}(2\ell+p_3)_\mu\big]\frac{\hbar\kappa^{KL}g^{QR}}{(\ell+p_3)^2}\\
&\quad\times\frac{-\mathrm i\hbar\big[(\not\ell+\not p_3+\not p_2)\gamma_R\lambda^D(p_2)\big]_+}{(\ell+p_3+p_2)^2}\,\frac{-g}{\hbar}C_{HLD}.
\end{aligned}
$$

$$
\begin{aligned}
\hat g_m{}^P\!\left[g_{P\mu}(\ell-p_3)_Q+g_{\mu Q}(\ell+2p_3)_P-g_{QP}(2\ell+p_3)_\mu\right]&=g_{\mu Q}\hat\ell_m-\hat g_{mQ}(2\ell+p_3)_\mu.
\end{aligned}
$$

Barred and hat middle gluons contribute $1/8$ and $1/4$, respectively.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b1-ii)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{3}{8}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b2-i)**

![Figure 6.3(b2-i). Bulk supersymmetry defect, gluon on the matter fermion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b2p-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_3) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_3)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_3)_{(3)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_1-p_3)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_1+p_3+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_1+p_3+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_1-p_3-p_2)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(1)}\big]\,\big(\kappa^{AB}\bar\phi_A(x)\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(3)}\,V_+{}^E(p_3)_{(2)}}.
\end{aligned}
$$

Attaching the gluon to the matter fermion gives $-\tfrac{1}{4}\hat\ell^2\bar\ell^2$.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b2-i)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{12}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b2-ii) *** I want open color for all ,but now you are closed color*****

![Figure 6.3(b2-ii). Bulk supersymmetry defect, gluon on the scalar.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b2s-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(1)}\big]\,\big(\kappa^{AB}\bar\phi_A(x)\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\mathrm i g V_M{}^A[\bar\phi_I(t_A)^I{}_J\partial^M\phi^J-(\partial^M\bar\phi_I)(t_A)^I{}_J\phi^J]\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(2)}\,V_+{}^E(p_3)_{(3)}}.
\end{aligned}
$$

The scalar attachment reverses the preceding numerator to \(\tfrac{1}{4}\hat\ell^2\bar\ell^2\).

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b2-ii)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(-\tfrac{1}{12}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b2-iii)**

![Figure 6.3(b2-iii). Bulk supersymmetry defect, gluon on the internal gauge line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b2g-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_3)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_3)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_3)_{(1)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{2}J_{2}}\big[(\not\ell+\not p_3+\not p_1) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_3+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_3+p_1)_{(3)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{2}}{}^{I_{2}}(-\ell-p_3-p_1)_{(2)}}\\
&\quad\times \frac{\hbar\delta^{I_{3}}{}_{J_{3}}}{(\ell+p_3+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{3}}(\ell+p_3+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{3}}(-\ell-p_3-p_1-p_2)_{(3)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(2)}\big]\,\big(\kappa^{AB}\bar\phi_A(x)\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(2)}\,\bar\lambda^D(p_2)_{(3)}\,V_+{}^E(p_3)_{(1)}}.
\end{aligned}
$$

The gauge-line attachment gives the same barred–evanescent product $\tfrac{1}{4}\hat\ell^2\bar\ell^2$.

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b2-iii)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(-\tfrac{1}{12}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

> **Figure 6.3(b3)**

![Figure 6.3(b3). Bulk supersymmetry defect, gluon on the nonlinear source curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b3-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}\bar g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{-\mathrm i\hbar \delta^{I_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \Psi_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \Psi_{\mathcal A_{1}}{}^{I_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\delta^{I_{2}}{}_{J_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \bar\phi_{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \phi^{I_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big[-\hbar^{-1}\big(\left.Q_\xi\!\left[(\nabla_M\bar\phi)_I(\nabla^M\phi)^I-\tfrac12\delta_{IJ}\bar\Psi^I\gamma^M\partial_M\Psi^J+\tfrac{\mathrm i g}{2}V_\mu{}^A\bar\Psi^I\bar\gamma^\mu[\delta_{IK}(t_A)^K{}_J P_L-\delta_{JK}(t_A)^K{}_I P_R]\Psi^J-\sqrt2g\bar\phi_J(t_A)^J{}_I\bar\lambda^A P_L\Psi^I\right]\right|_{V\bar\phi\Psi}\big)_{(1)}\big]\,\big(\kappa^{AB}\bar\phi_A(x)\big[\kappa_{BH}\partial_{+\dot a}V_+{}^{\dot a H}+\tfrac g2 C_{BHJ}V_{+\dot a}{}^H V_+{}^{\dot a J}\big](x)\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\sqrt2g\phi^I\delta_{JK}(t_A)^J{}_I\bar\lambda^A P_R\Psi^K\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\phi^C(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(2)}\,V_+{}^E(p_3)_{(0)}}.
\end{aligned}
$$

The two gauge fields in $f_{++}^{(2)}=\tfrac g2[V_{+\dot a},V_+{}^{\dot a}]$ supply the source's external and internal lines.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac{1}{2}\hat\ell^2.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\kappa^{AB}\bar\phi_A\hat f_{++}{}_{B})\right|_{\mathrm{(b3)}}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}\left(\tfrac{1}{4}\right)\,C_{CDE}\bar\phi^C(p_1)\bar\lambda_{\dot a}{}^D(p_2)V_+{}^{\dot a E}(p_3).
\end{aligned}
$$

$$
\begin{aligned}
\frac16+\frac1{12}+\frac1{12}+\frac38-\frac18-\frac18+\frac14+\frac38&=\frac{13}{12},\\
\frac1{12}-\frac1{12}-\frac1{12}+\frac14&=\frac16,\qquad \frac{13}{12}+\frac16=\frac54.
\end{aligned}
$$

**** I don't need this line, I only need this in a " sum (b_1)+(b_2)...=... a final result equation"

> **Figure 6.3(b4)**

![Figure 6.3(b4). Ordered gauge insertions on the straight transporter.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-63b4-edges.png)

The two-gluon transporter in Proposition 5.6 has $0\le t_1\le t_2\le1$. Negative degree removes the local residue beyond one gluon.

$$
\begin{aligned}
\mathcal U_{\rm pt}(x,x_i)^A{}_B\big|_{V^2}&=g^2(x_i-x)^\mu(x_i-x)^\nu\int_0^1\!\mathrm dt_2\int_0^{t_2}\!\mathrm dt_1\,\\
&\quad\times C^A{}_{EC}V_\mu{}^E\big(x+t_1(x_i-x)\big)C^C{}_{FB}V_\nu{}^F\big(x+t_2(x_i-x)\big).
\end{aligned}
$$

$$
\begin{aligned}
\omega&=1-N_{V,\mathrm{ext}}\le-1\quad (N_{V,\mathrm{ext}}\ge2),\qquad\lim_{d\to4}(d-4)\mathcal A_{\rm finite}=0.
\end{aligned}
$$

Trace adjoint legs in order $\bar\phi^C$,$\bar\lambda_{\dot a}{}^D$,$V_+{}^{\dot aE}$. Attach the gluon to the gaugino in (a2), to the seagull in (a3). The (b1) triangles contain nonlinear curvature or a hat gluon.

$$
\begin{aligned}
\begin{pmatrix}\mathrm{a1}\\\mathrm{a2}\\\mathrm{a3}\\\mathrm{a4}\\\mathrm{b1}\\\mathrm{b2}\\\mathrm{b3}\end{pmatrix}&=-\frac{g^3 C_2(\mathfrak g)}{4\pi^2}C_{CDE}\bar\phi^C\bar\lambda_{\dot a}{}^D V_+{}^{\dot aE}\begin{pmatrix}1/6+1/12\\1/12\\3/8\\-1/8-1/8\\1/4+3/8\\1/12-1/12-1/12\\1/4\end{pmatrix},\\\tfrac14+\tfrac1{12}+\tfrac38-\tfrac14+\tfrac58-\tfrac1{12}+\tfrac14&=\tfrac54.
\end{aligned}
$$

In (b4) the transporter acts on separated outputs. For $N_{V,\mathrm{ext}}\ge2$, $\omega=1-N_{V,\mathrm{ext}}\le-1$ kills the local residue. For one gluon (6.18) gives $1+1/4$.

The order-$g^3$ weights covariantize both output derivatives.

> **Proposition 6.5 (Matter covariantization to all orders in $g$ and ultraviolet dropout at $g^{\ge 4}$).**

In Definition 6.1 at each coupling order in $g$,

(1) Order-$g^3$ assembly and truncation.

Take invariant scalar–curvature contraction $\mathcal{O} = \eta^{IB}\bar{\phi}_I\hat{f}_{++}{}_B$, $\eta^{IB}(t_A)^J{}_I\bar{\phi}_J\hat{f}_{++}{}_B - \mathrm{i}\eta^{IB}C^D{}_{BA}\bar{\phi}_I\hat{f}_{++}{}_D = 0$. For an adjoint chiral multiplet use trace $\kappa^{AB}\bar{\phi}_A\hat{f}_{++}{}_B$.

At $g^2$ the kernel (6.14) fixes the two-letter class. The off-shell representative is

$$
\begin{aligned}
  s_1\big(\kappa^{AB}\bar{\phi}_A\hat{f}_{++}{}_B\big)\big|_{g^2} &= -\frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\Big[\big(\partial_+{}^{\dot{a}}\bar{\phi}\big)^C\bar{\lambda}_{\dot{a}}{}^D - \tfrac{1}{4}\,\bar{\phi}^C\big(\partial_+{}^{\dot{a}}\bar{\lambda}_{\dot{a}}\big)^D\Big]\\
  &= \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\Big[\big(\partial_{+\dot{a}}\bar{\phi}\big)^C\bar{\lambda}^{\dot{a}D} - \tfrac{1}{4}\,\bar{\phi}^C\big(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\Big],
  \end{aligned} \tag{6.16}
$$

at $\mathfrak{c} = \Phi^\ddagger = 0$ with index placement $X^{\dot{a}}Y_{\dot{a}} = -X_{\dot{a}}Y^{\dot{a}}$. The second term is a $\lambda_-$ equation of motion, leaving $-\frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\kappa_{CD}(\partial_+{}^{\dot{a}}\bar{\phi})^C\bar{\lambda}_{\dot{a}}{}^D$ modulo $\operatorname{im} s_0$.

At $g^3$ the external $\bar{\phi}^C\bar{\lambda}_{\dot{a}}{}^D V_+{}^{\dot{a}E}$ diagrams (Figure 6.3(a1)–(b3)) give, in units of order-$g^3$ term $-\frac{g^3 C_2(\mathfrak{g})}{4\pi^2}C_{CDE}\,\bar{\phi}^C\bar{\lambda}_{\dot{a}}{}^D V_+{}^{\dot{a}E}$ of $\frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\kappa_{CD}(\nabla_{+\dot{a}}\bar{\phi})^C\bar{\lambda}^{\dot{a}D}$,

$$
\begin{aligned}
  \{S_0, \mathcal{O}\}_d\text{ (a1)--(b1)} &: \quad
  \underbrace{\big(\tfrac{1}{6} + \tfrac{1}{12}\big)}_{\text{boxes (a1)}} + \underbrace{\tfrac{1}{12}}_{\text{box (a2)}}
  + \underbrace{\tfrac{3}{8}}_{\text{seagull (a3)}}
  + \underbrace{\big(\!-\tfrac{1}{8} - \tfrac{1}{8}\big)}_{\text{boxes (a4)}}
  + \underbrace{\tfrac{1}{4}}_{\hat{V}\text{-}gg\text{ (b1)}}
  + \underbrace{\tfrac{3}{8}}_{\hat{V}\text{-}3g\text{ (b1)}} = +\frac{13}{12},\\
  -\frac{1}{\hbar}\Delta_{\mathrm{SUSY}}\,\mathcal{O}\text{ (b2)--(b3)} &: \quad
  \underbrace{\big(\tfrac{1}{12} - \tfrac{1}{12} - \tfrac{1}{12}\big)}_{\Delta_{\mathrm{SUSY},3}\text{ boxes (b2)}}
  + \underbrace{\tfrac{1}{4}}_{\Delta_{\mathrm{SUSY},3}\text{ triangle (b3)}} = +\frac{1}{6},\qquad
  \frac{13}{12} + \frac{1}{6} = \frac{5}{4} = 1 + \frac{1}{4}.
  \end{aligned} \tag{6.17}
$$

Weight $1$ completes $\partial_{+\dot{a}}\bar{\phi} \mapsto \nabla_{+\dot{a}}\bar{\phi}$ and $\frac{1}{4}$ completes (6.16). Equation $\kappa_{CD}C^C{}_{EF}V_{+\dot{a}}{}^E\bar{\phi}^F\bar{\lambda}^{\dot{a}D} = -\kappa_{CD}\bar{\phi}^C C^D{}_{EF}V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}F}$ fixes their common order-$g$ sign.

On this adjoint contraction $\kappa_{CD}\bar{\phi}^C(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D = s_0\big(\mathrm{i}\,\bar{\phi}^C\lambda^{\ddagger -}{}_C\big)$ is $s_0$-exact.

With $(\mathcal{O})_1 = 0$, at $\mathfrak{c} = \Phi^\ddagger = 0$,

$$
\begin{aligned}
  s_1\big(\kappa^{AB}\bar{\phi}_A\hat{f}_{++}{}_B\big) &= \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\Big[\big(\nabla_{+\dot{a}}\bar{\phi}\big)^C\bar{\lambda}^{\dot{a}D} - \tfrac{1}{4}\,\bar{\phi}^C\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\Big]\\
  &\equiv \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\big(\nabla_{+\dot{a}}\bar{\phi}\big)^C\bar{\lambda}^{\dot{a}D}\qquad\big(\text{mod }\operatorname{im} s_0\big)
  \end{aligned} \tag{6.18}
$$

to all orders in $g$.

At $g^{\ge 4}$ the $N_{V,\mathrm{ext}} \ge 2$-gluon graphs on $\bar{\phi}_I\hat{f}_{++}{}_B$ have degree $\omega = 1 - N_{V,\mathrm{ext}} 6.3(b4)), excluding $1/\varepsilon$ poles at $\varepsilon \to 0^+$.

(2) Parallel-transport completion for every $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$.

For $\frac{1}{2}\operatorname{tr}_{\mathcal{R}}(t_A\{t_B, t_C\})$ zero the counterterm [4] restores $\lim_{\varepsilon\to 0}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d = 0$. Dress each $\mathcal{R}$, $\mathcal{R}^*$ or adjoint letter at $x_1, x_2 \in [x', x'']$ with $\mathcal{U}_{\mathrm{pt}}(x, x_i)$ (Proposition 5.6). This covariantizes $\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)} \mapsto \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}$, $\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \mapsto -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E$ in (6.14) at every $g$ power.

> **Proof.**

At $g^2$ contract both $(\bar{\phi}_I, \hat{f}_{++}{}_B)$ terms of (6.14) with $\kappa^{IB}$.

Generators $(t_A)^I{}_J = \mathrm{i} C^I{}_{AJ}$ and identity $\kappa^{AB}C^E{}_{AF}C^F{}_{BG} = -C_2(\mathfrak{g})\delta^E{}_G$ give $+4g^2C_2(\mathfrak{g})(\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_E)$ and $-4g^2C_2(\mathfrak{g})(\partial_{+\dot{a}}\bar{\phi}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^E)$. Exchanging dotted contractions makes them add. Applying $\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{2}$,$\partial_{+\dot{a}}\mathfrak{c} \mapsto -2\bar{\lambda}_{\dot{a}}$ gives the class.

The remainder (6.16) is $s_0$-exact. Antisymmetry of $C_{JCI}$ kills the $s_0(2\mathrm{i}\lambda^{\ddagger -}{}_C)$ Yukawa part on $\kappa^{CD}\bar{\phi}_D$.

$$
\begin{aligned}
  s_1\big(\kappa^{AB}\bar{\phi}_A\hat{f}_{++}{}_B\big)\big|_{g^2} &= -\frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\Big[\big(\partial_+{}^{\dot{a}}\bar{\phi}\big)^C\bar{\lambda}_{\dot{a}}{}^D - \tfrac{1}{4}\,\bar{\phi}^C\big(\partial_+{}^{\dot{a}}\bar{\lambda}_{\dot{a}}\big)^D\Big]\\
  &= \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{CD}\Big[\big(\partial_{+\dot{a}}\bar{\phi}\big)^C\bar{\lambda}^{\dot{a}D} - \tfrac{1}{4}\,\bar{\phi}^C\big(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\Big],
  \end{aligned} \tag{6.16}
$$

At $g^3$ Figure 6.3(a1)–(b3) gives (6.17). Sectors $\Delta_{\mathrm{BRST}}$, quartic $\Delta_{\mathrm{SUSY}}$ and $S_{\lambda\mathfrak{c}'}$ vanish.

$$
\begin{aligned}
  \{S_0, \mathcal{O}\}_d\text{ (a1)--(b1)} &: \quad
  \underbrace{\big(\tfrac{1}{6} + \tfrac{1}{12}\big)}_{\text{boxes (a1)}} + \underbrace{\tfrac{1}{12}}_{\text{box (a2)}}
  + \underbrace{\tfrac{3}{8}}_{\text{seagull (a3)}}
  + \underbrace{\big(\!-\tfrac{1}{8} - \tfrac{1}{8}\big)}_{\text{boxes (a4)}}
  + \underbrace{\tfrac{1}{4}}_{\hat{V}\text{-}gg\text{ (b1)}}
  + \underbrace{\tfrac{3}{8}}_{\hat{V}\text{-}3g\text{ (b1)}} = +\frac{13}{12},\\
  -\frac{1}{\hbar}\Delta_{\mathrm{SUSY}}\,\mathcal{O}\text{ (b2)--(b3)} &: \quad
  \underbrace{\big(\tfrac{1}{12} - \tfrac{1}{12} - \tfrac{1}{12}\big)}_{\Delta_{\mathrm{SUSY},3}\text{ boxes (b2)}}
  + \underbrace{\tfrac{1}{4}}_{\Delta_{\mathrm{SUSY},3}\text{ triangle (b3)}} = +\frac{1}{6},\qquad
  \frac{13}{12} + \frac{1}{6} = \frac{5}{4} = 1 + \frac{1}{4}.
  \end{aligned} \tag{6.17}
$$

Order-$g$ parts of $(\nabla_{+\dot{a}}\bar{\phi})^C$,$(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$ fix split $\frac{5}{4} = 1 + \frac{1}{4}$ (graph by graph).

At orders $g^{\ge 4}$, (5.26) gives $\omega = 1 - N_{V,\mathrm{ext}} \le -1$.

$$
\omega = \Delta_{\mathrm{can}}(\mathcal{O}) + \tfrac{k}{2} - \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{external\ fields}}}\Delta_{\mathrm{can}}(\Phi_i) \tag{5.26}
$$

By Proposition 5.6(2) the restored bulk identity makes $d_1 = [s_1]$ preserve invariants. The two-field truncation fixes the covariant two-letter word.

The adjoint trace uses a real basis and its invariant reference pairing.

A basis mixing adjoint and complex components can break pairing invariance. Four order-$g^3$ hat-propagator graphs give a finite gaugino BRST defect. Its counterterm completes $s_1$.

The matter ring carries zero momentum through $\Delta_{\mathrm{BRST}}$. At $g^3$ with external $(\mathfrak{c}, \lambda, \bar{\lambda})$, only $\lambda\bar{\lambda}\,\partial\mathfrak{c}$ survives.

A finite non-invariant counterterm $N_{ABE}\lambda_-{}^A\bar{\lambda}^BV_+{}^E$ in $\delta S_1$ restores the bulk master equation at this order if

$$
s_{\mathrm{BRST}}\big(N_{ABE}\,\lambda_-{}^A\bar{\lambda}^BV_+{}^E\big) = -\big\langle\Delta_{\mathrm{BRST}}\big\rangle_{\mathfrak{c}\lambda\bar{\lambda}}, \tag{6.19}
$$

which vanishes in a real basis for a real representation.

The antifield $\lambda^{\ddagger -}$ of $\hat{f}_{++}{}_B$ adds a multiple of $\eta^{CB}N_{BDE}\bar{\phi}_C\bar{\lambda}^DV_+{}^E$ to $s_1(\eta^{IB}\bar{\phi}_I\hat{f}_{++}{}_B)$. For the adjoint in a complex basis, adding this bracket gives covariant (6.16) with weights $\frac{5}{4} = 1 + \frac{1}{4}$ of (6.17) (order-$g^3$ counterterm,order-$g^3$ matter graphs).

Include the one-site antifield term for one multiplet or an adjoint with complex matter in a block basis. The gaugino field equation vanishes on BPS states.

A pairing mixing blocks leaves $0.49$ and $0.56$ residues on $\mathfrak{su}_3$ with $\mathbf{8}\oplus\mathbf{3}\oplus\bar{\mathbf{3}}$, $\mathbf{8}\oplus\mathbf{3}$. Proposition 6.5(2) still applies to classes.

## 6.5 Assembled covariant results for every pair class

At coincidence $\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{2}$, lift (5.18) or (6.14) by (5.25), with $\partial_{+\dot{a}}\mathfrak{c}^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$,$\partial_{+\dot{a}} \mapsto \nabla_{+\dot{a}}$ on the other letters, modulo $\operatorname{im} s_0$.

$$
\begin{align}
s_1\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) &\equiv -\frac{g^2}{4\pi^2}\,C^A{}_{FC}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}, \\
s_1\big(\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big) &\equiv -\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)_E\bar{\lambda}^{\dot{a}G} + C^F{}_{AE}C^G{}_{BF}\,\bar{\lambda}^{\dot{a}E}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)_G\Big] \\
&\quad - \frac{\mathrm{i}\sqrt{2}\,g^2}{8\pi^2}\Big[(t_A)^M{}_K(t_B)^L{}_M\big(\nabla_{+\dot{a}}\hat{\psi}_+\big)^K\big(\nabla_+{}^{\dot{a}}\bar{\phi}\big)_L - (t_A)^K{}_M(t_B)^M{}_L\big(\nabla_{+\dot{a}}\bar{\phi}\big)_K\big(\nabla_+{}^{\dot{a}}\hat{\psi}_+\big)^L\Big], \\
s_1\big(\bar{\phi}_I\hat{\psi}_+{}^J\big) &\equiv \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\,(t_C)^K{}_I(t_E)^J{}_K\,\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}, \\
s_1\big(\bar{\phi}_I\hat{f}_{++}{}_B\big) &\equiv \frac{g^2}{8\pi^2}\Big[(t_E)^L{}_I(t_B)^K{}_L\,\bar{\lambda}_{\dot{a}}{}^E\big(\nabla_+{}^{\dot{a}}\bar{\phi}\big)_K - \mathrm{i}\,(t_F)^K{}_I C^F{}_{BE}\big(\nabla_{+\dot{a}}\bar{\phi}\big)_K\bar{\lambda}^{\dot{a}E}\Big], \tag{6.20} \\
s_1\big(\hat{\psi}_+{}^I\hat{f}_{++}{}_B\big) &\equiv \frac{g^2}{8\pi^2}\Big[(t_E)^I{}_L(t_B)^L{}_K\,\bar{\lambda}_{\dot{a}}{}^E\big(\nabla_+{}^{\dot{a}}\hat{\psi}_+\big)^K - \mathrm{i}\,(t_F)^I{}_K C^F{}_{BE}\big(\nabla_{+\dot{a}}\hat{\psi}_+\big)^K\bar{\lambda}^{\dot{a}E}\Big] \\
&\quad + \frac{\sqrt{2}\,g}{16\pi^2}\,\bar y^{IKM}(t_B)^L{}_M\big(\nabla_{+\dot{a}}\bar{\phi}\big)_K\big(\nabla_+{}^{\dot{a}}\bar{\phi}\big)_L, \\
s_1\big(\hat{\psi}_+{}^I\hat{\psi}_+{}^J\big) &\equiv \frac{\mathrm{i} g}{16\pi^2}\Big[(t_E)^I{}_M\bar y^{MJK}\,\bar{\lambda}_{\dot{a}}{}^E\big(\nabla_+{}^{\dot{a}}\bar{\phi}\big)_K + \bar y^{IKM}(t_E)^J{}_M\big(\nabla_{+\dot{a}}\bar{\phi}\big)_K\bar{\lambda}^{\dot{a}E}\Big],
\end{align}
$$

The mirror pairs follow by $x' \leftrightarrow x''$. Pairs $(\mathfrak{c}, \mathfrak{c})$,$(\mathfrak{c}, \bar{\phi})$,$(\mathfrak{c}, \hat{\psi}_+)$,$(\bar{\phi}, \bar{\phi})$ and gaugino pairs $(\bar{\lambda}, \bar{\lambda})$,$(\bar{\lambda}, \partial\mathfrak{c})$ have zero class.

## 6.6 A non-BPS matter composite

By Theorem 5.7(2), nilpotence preserves $s_0$-exactness at one loop.

> **Example 6.6 (Explicit graphs on a non-BPS composite).**

Take $\mathcal{W}_{\dot{a}} = \kappa^{AB}\bar{\phi}_A(\nabla_{-\dot{a}}\phi)_B$ with $s_0\mathcal{W}_{\dot{a}} = -\mathrm{i}\sqrt{2}\,\kappa^{AB}\bar{\phi}_A(\nabla_{-\dot{a}}\psi_-)_B$ at $\mathfrak{c} = 0$ in one real-basis adjoint multiplet with $\Delta_{\mathrm{BRST}} = 0$,$W = \overline{W} = 0$.

By Lemma 4.3 both operator cuts vanish. Charge $J_L$ leaves bulk-cut channels $(\bar{\phi}, \psi_-)$,$(\bar{\lambda}, V_{-\dot{a}})$ on $\mathcal{W}_{\dot{a}}$.

In units $\alpha_{\mathfrak g}$, residues $\pm\frac{\sqrt{2}}{24}$,$\pm\frac{\sqrt{2}}{12}$,$\pm\frac{\mathrm{i}}{12}$ cancel within each channel. No graph reaches $s_1(s_0\mathcal{W}_{\dot{a}})$ (evaluation of the non-BPS graphs).

In convention (3.13) let $\delta Z_\phi^{\rm fin}$,$\delta Z_\psi^{\rm fin}$ be finite scalar and fermion squared-field-factor shifts.
Relative scalar rescaling contributes $\{S,\tfrac12(\delta Z_\psi^{\rm fin}-\delta Z_\phi^{\rm fin})\int{\rm d}^4x\,\phi^I\phi^\ddagger{}_I\}$ to $\hbar\delta S_1$ in (4.6).
At $\mathfrak c=\Phi^\ddagger=0$,

$$
\begin{aligned}
\hbar\delta S_1={}&\delta S_{\rm recover\ susy}^{\rm part}
+\delta Z_g^{\rm fin}\, g\,\partial_g S\\
&+\Big\{S,-\tfrac12\delta Z_3^{\rm fin}\widehat{\mathcal N}_V
-\tfrac12\delta Z_2^{\rm fin}\mathcal N_\lambda
-\tfrac12\delta Z_D^{\rm fin}\mathcal N_D
-\delta Z_{\mathfrak c}^{\rm fin}\mathcal N_{\mathfrak c}\\
&\hspace{17mm}-\delta Z_{D^\ddagger\lambda^\ddagger}^{\rm fin}\mathcal F_{D^\ddagger\lambda^\ddagger}
+\delta\xi_f\,\mathcal F_{\rm gf}\Big\},\qquad \delta\xi_f=0\ \text{at fixed gauge}.
\end{aligned}\tag{3.13}
$$

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0(\mathcal{O})_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{4.6}
$$

$$
\begin{aligned}
\hbar s_1\mathcal W_{\dot a}
 &=\{\hbar\delta S_1,\mathcal W_{\dot a}\}
 =\tfrac12(\delta Z_\psi^{\rm fin}-\delta Z_\phi^{\rm fin})\,s_0\mathcal W_{\dot a}\\
 &=s_0\!\left(\tfrac12(\delta Z_\psi^{\rm fin}-\delta Z_\phi^{\rm fin})\mathcal W_{\dot a}\right),\\
\hbar s_1(s_0\mathcal W_{\dot a})&=\{\hbar\delta S_1,s_0\mathcal W_{\dot a}\}=0 .
\end{aligned}\tag{6.21}
$$

proving $s_1(s_0\mathcal{W}) = -s_0(s_1\mathcal{W})$ in (5.31), with $s_0$-primitive $\tfrac12(\delta Z_\psi^{\rm fin}-\delta Z_\phi^{\rm fin})\mathcal W$ for $\hbar s_1\mathcal W$.

$$
s_1(\mathcal{O}) = s_1(s_0\mathcal{W}) = -s_0\big(s_1\mathcal{W}\big) \;\in\; \operatorname{im} s_0,\qquad
  \mathcal{O} + \hbar\,s_1\mathcal{W} + \cdots = \hat{s}\mathcal{W}, \tag{5.31}
$$

The two-site kernel (6.14) is independent of the cubic anomaly and restoring counterterms [4]. The order-$\hbar$ bracket with $\mathcal{O}$ acts on one letter (Paper III, Theorem 2.10).
