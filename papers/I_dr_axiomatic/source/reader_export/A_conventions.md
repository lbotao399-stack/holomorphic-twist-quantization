# A Conventions

For spinors and supersymmetry see [25, Ch. 26], for bispinor coordinates [21, §§2–3, App. A].

On flat Euclidean $\mathbb{R}^4$ take coordinates $x^\mu$ ($\mu \in \{0,1,2,3\}$), metric $g_{\mu\nu} = \delta_{\mu\nu}$ and $p^2 = \delta^{\mu\nu}p_\mu p_\nu \ge 0$. Move vector indices with $\delta$.

Extend to $d$ dimensions by (2.21),(3.1).

## A.1 Gauge Lie algebra, matter representations, and covariant derivatives

Let compact $G$ have complexified Lie algebra $\mathfrak{g}$ ($\dim_\mathbb{C}\mathfrak{g} = d_\mathfrak{g}$) and dual $\mathfrak{g}^*$.

Uppercase $A, B, C, E$ label abstract slots on $\mathfrak{g}$ ($x^A \in \mathfrak{g}$) and $\mathfrak{g}^*$ ($\omega_A \in \mathfrak{g}^*$). Basis $(e_m)^A$ and dual $(e^m)_A$ ($m \in \{1,\dots,d_\mathfrak{g}\}$) give components by $x^A = x^m(e_m)^A$,$\omega_A = \omega_m(e^m)_A$.

Contract dual slots implicitly with opposite variance. Sum loop orders, matter sectors, edges and permutations with an explicit labelled $\sum$.

On semisimple $\mathfrak{g}$ the nondegenerate invariant form $\kappa_{AB} \in \operatorname{Sym}^2(\mathfrak{g}^*)$ has inverse $\kappa^{AB}$.

Hermitian $t_A$ and anti-Hermitian $T_A$ generators obey

$$
[t_B, t_C] = \mathrm{i} C^A{}_{BC}t_A,\qquad
T_A = -\mathrm{i} t_A,\qquad
[T_B, T_C] = +C^A{}_{BC}T_A,\qquad
C_{ABC} = \kappa_{AE}C^E{}_{BC}, \tag{A.1}
$$

so that the adjoint action reads $[T_B, X^C T_C] = +C^A{}_{BC}X^C T_A$.

Chiral matter has finite-dimensional representation $\mathcal{R} = \bigoplus_{\substack{s \in \{1,\dots,M\}\\\mathrm{matter\ multiplets}}}\mathcal{R}_s$, indices $I, J, K \in \{1,\dots,\dim\mathcal{R}\}$, dual $\mathcal{R}^*$ and Hermitian and anti-Hermitian generators $(t_A)^I{}_J$,$(T_A)^I{}_J = -\mathrm{i}(t_A)^I{}_J$.

On each irreducible summand the lowest component $\phi^I$ has $\mathrm{U}(1)_R$ charge $r_I \in (0,2)$.

The gauge-covariant derivatives and the field strength are

$$
\begin{aligned}
(\nabla_\mu\phi)^I &:= \partial_\mu\phi^I - \mathrm{i} g V_\mu{}^A(t_A)^I{}_J\phi^J, &\qquad
(\nabla_\mu\bar{\phi})_I &:= \partial_\mu\bar{\phi}_I + \mathrm{i} g V_\mu{}^A\bar{\phi}_J(t_A)^J{}_I,\\
f_{\mu\nu}{}^A &:= \partial_\mu V_\nu{}^A - \partial_\nu V_\mu{}^A + g C^A{}_{BC}V_\mu{}^B V_\nu{}^C, &\qquad
(\nabla_\mu\mathfrak{c})^A &:= \partial_\mu\mathfrak{c}^A + g C^A{}_{BC}V_\mu{}^B\mathfrak{c}^C.
\end{aligned} \tag{A.2}
$$

For adjoint field $X = X^A T_A$ and $V_\mu = V_\mu{}^A T_A$ the matrix expressions are $\nabla_\mu X = \partial_\mu X + g[V_\mu, X]$ and $f_{\mu\nu} = \partial_\mu V_\nu - \partial_\nu V_\mu + g[V_\mu, V_\nu]$.

With covariant derivative $\nabla_\mu = \partial_\mu - \mathrm{i} g V_\mu$, the gauge-field BRST variation is minus the ghost's covariant derivative.

With the Faddeev–Popov ghost $\mathfrak{c}^A$ ($\mathrm{gh}(\mathfrak{c}^A) = +1$),

$$
\begin{gathered}
s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A = -\partial_\mu\mathfrak{c}^A - g C^A{}_{BC}V_\mu{}^B\mathfrak{c}^C,\qquad
s_{\mathrm{BRST}}\mathfrak{c}^A = +\tfrac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C,\\
\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J,\qquad
\delta_{\mathrm{gauge}}\bar{\phi}_I = +\mathrm{i} g\mathfrak{c}^A\bar{\phi}_J(t_A)^J{}_I,\qquad
\delta_{\mathrm{gauge}}\lambda_a{}^A = +g C^A{}_{BC}\mathfrak{c}^B\lambda_a{}^C.
\end{gathered} \tag{A.3}
$$

## A.2 Weyl spinors and Clifford algebra

Under $\mathrm{Spin}(4) \cong \mathrm{SU}(2)_+ \times \mathrm{SU}(2)_-$ chiral Weyl spinors $S_+ \cong \mathbb{C}^2$ carry $a, b \in \{+,-\}$, antichiral $S_- \cong \mathbb{C}^2$ carry $\dot{a}, \dot{b} \in \{\dot{+},\dot{-}\}$.

The skew forms are $\varepsilon^{+-} = -\varepsilon^{-+} = +1 = -\varepsilon_{+-} = \varepsilon_{-+}$ and $\varepsilon^{\dot{+}\dot{-}} = -\varepsilon^{\dot{-}\dot{+}} = +1 = -\varepsilon_{\dot{+}\dot{-}} = \varepsilon_{\dot{-}\dot{+}}$.

Indices move by $\psi^a = \varepsilon^{ab}\psi_b$, $\psi_b = \varepsilon_{bc}\psi^c$, $\bar{\psi}^{\dot{a}} = \varepsilon^{\dot{a}\dot{b}}\bar{\psi}_{\dot{b}}$ and $\bar{\psi}_{\dot{b}} = \varepsilon_{\dot{b}\dot{c}}\bar{\psi}^{\dot{c}}$.

Contract undotted upper with lower ($\xi^a\psi_a{}^I$,$\lambda^{aA}\psi_a{}^I$), dotted lower with upper ($\bar{\psi}_{\dot{a}J}\bar{\lambda}^{\dot{a}A}$).

With Pauli matrices $\sigma_1, \sigma_2, \sigma_3$ and Wick rotation $x^0_L = \mathrm{i} x^0$ the intertwiners

$$
(\sigma^\mu)_{a\dot{b}} := (-\mathrm{i}\mathbf{1}_2, \sigma_1, \sigma_2, \sigma_3)_{a\dot{b}},\qquad
(\bar{\sigma}^\mu)^{\dot{a}b} := \varepsilon^{\dot{a}\dot{c}}\varepsilon^{bd}(\sigma^\mu)_{d\dot{c}} = (-\mathrm{i}\mathbf{1}_2, -\sigma_1, -\sigma_2, -\sigma_3)^{\dot{a}b}
$$

satisfy Clifford and define chiral spin generators $(S_L^{\mu\nu})_a{}^b$,$(S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}}$.

$$
\begin{gathered}
(\sigma^\mu)_{a\dot{c}}(\bar{\sigma}^\nu)^{\dot{c}b} + (\sigma^\nu)_{a\dot{c}}(\bar{\sigma}^\mu)^{\dot{c}b} = -2\delta^{\mu\nu}\delta_a{}^b,\\
(S_L^{\mu\nu})_a{}^b := \tfrac{\mathrm{i}}{4}\big((\sigma^\mu)_{a\dot{c}}(\bar{\sigma}^\nu)^{\dot{c}b} - (\sigma^\nu)_{a\dot{c}}(\bar{\sigma}^\mu)^{\dot{c}b}\big),\\
(S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}} := \tfrac{\mathrm{i}}{4}\big((\bar{\sigma}^\mu)^{\dot{a}c}(\sigma^\nu)_{c\dot{b}} - (\bar{\sigma}^\nu)^{\dot{a}c}(\sigma^\mu)_{c\dot{b}}\big).
\end{gathered} \tag{A.4}
$$

Completeness and lowering indices give the Fierz relations

$$
(\sigma^\mu)_{a\dot{a}}(\bar{\sigma}_\mu)^{\dot{b}b} = -2\delta_a{}^b\delta_{\dot{a}}{}^{\dot{b}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}. \tag{A.5}
$$

At $a = b = +$ the second identity implies $(\sigma^\mu)_{+\dot{a}}(\sigma_\mu)_{+\dot{b}} = 0$ for gauge components $V_{+\dot{a}}$.

## A.3 Four-component Majorana spinors, the spin generator, and the super-Poincaré algebra

Sections 2–6 use four-component Majorana spinor indices $\alpha, \beta \in \{1,2,3,4\}$.

Column spinors carry a lower index, $\lambda_\alpha{}^A := (\lambda_a{}^A, \bar{\lambda}^{\dot{a}A})_\alpha$ and $\xi_\alpha := (\xi_a, \bar{\xi}^{\dot{a}})_\alpha$.

The charge-conjugation tensors are $C^{\alpha\beta} = \operatorname{diag}(\varepsilon^{ab}, \varepsilon_{\dot{a}\dot{b}})^{\alpha\beta}$ and $C_{\alpha\beta} = -C^{\alpha\beta} = \operatorname{diag}(\varepsilon_{ab}, \varepsilon^{\dot{a}\dot{b}})_{\alpha\beta}$, with $C^{\alpha\rho}C_{\rho\beta} = \delta^\alpha{}_\beta$.

Majorana rows $\bar{\lambda}^{\alpha A} := \lambda_\beta{}^A C^{\beta\alpha}$,$\bar{\xi}^\alpha := \xi_\beta C^{\beta\alpha}$ carry upper indices. Explicit bilinear contractions require no transpose.

The gamma matrices and the chirality matrix are

$$
(\gamma^\mu)_\alpha{}^\beta := \begin{pmatrix}0 & \mathrm{i}(\sigma^\mu)_{a\dot{b}} \\ \mathrm{i}(\bar{\sigma}^\mu)^{\dot{a}b} & 0\end{pmatrix}_\alpha{}^\beta,\qquad
(\gamma_5)_\alpha{}^\beta := \operatorname{diag}(\mathbf{1}_2, -\mathbf{1}_2)_\alpha{}^\beta,
$$

with $(\gamma^\mu)_\alpha{}^\rho(\gamma^\nu)_\rho{}^\beta + (\gamma^\nu)_\alpha{}^\rho(\gamma^\mu)_\rho{}^\beta = 2g^{\mu\nu}\delta_\alpha{}^\beta$ and symmetric $C^{\alpha\rho}(\gamma^\mu)_\rho{}^\beta$.

The Lorentz spin generator is the Hermitian combination

$$
(S^{\mu\nu})_\alpha{}^\beta := -\tfrac{\mathrm{i}}{4}[\gamma^\mu, \gamma^\nu]_-{}_\alpha{}^\beta = -\tfrac{\mathrm{i}}{4}\big[(\gamma^\mu)_\alpha{}^\rho(\gamma^\nu)_\rho{}^\beta - (\gamma^\nu)_\alpha{}^\rho(\gamma^\mu)_\rho{}^\beta\big] = \operatorname{diag}\big((S_L^{\mu\nu})_a{}^b, (S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}}\big)_\alpha{}^\beta, \tag{A.6}
$$

and in $d$ dimensions $S^{MN} = -\frac{\mathrm{i}}{4}[\gamma^M, \gamma^N]_-$ with generators $\gamma^M$ of (2.21). Off shell the gaugino variation is $Q_\xi\lambda_\sigma{}^B = -(S^{\rho\tau})_\sigma{}^\delta\xi_\delta\,f_{\rho\tau}{}^B + (\gamma_5)_\sigma{}^\delta\xi_\delta\,D^B$.

Modulo a total derivative the two gaugino kinetic terms obey $\frac{1}{2}\kappa_{AB}\bar{\lambda}^{\alpha A}(\gamma^\mu)_\alpha{}^\beta(\nabla_\mu\lambda_\beta)^B = -\mathrm{i}\kappa_{AB}\bar{\lambda}_{\dot{a}}{}^A(\bar{\sigma}^\mu)^{\dot{a}b}(\nabla_\mu\lambda_b)^B$.

The $\mathcal{N}=1$ super-Poincaré algebra has $\{Q_a, Q_b\} = \{\bar{Q}_{\dot{a}}, \bar{Q}_{\dot{b}}\} = 0$ and $\{Q_a, \bar{Q}_{\dot{b}}\} = 2(\sigma^\mu)_{a\dot{b}}P_\mu$.

Under $\mathrm{SU}(2)_+ \times \mathbb{C}^\times_R$ every nonzero chiral spinor is equivalent to $\xi_0{}^a := \delta^a{}_- = (0,1)$, with lowered components $\xi_{0,+} = -1$,$\xi_{0,-} = 0$.

It selects the twisting supercharge $Q_- := \xi_0{}^a Q_a$ with $Q_-^2 = 0$, $J_L = -\frac{1}{2}$ and $R = -1$, whose stabilizer is $\mathrm{U}(2)_{\mathrm{tw}} = \mathrm{SU}(2)_- \times \mathrm{U}(1)_{\mathrm{tw}}$.

## A.4 Bispinor coordinates on $\mathbb{R}^4 \cong \mathbb{C}^2$ and self-dual curvature

Contracting $x^\mu$,$\partial_\mu$ with the intertwiners gives bispinor coordinates $x^{a\dot{a}} := x^\mu(\bar{\sigma}_\mu)^{\dot{a}a}$, holomorphic $z^{\dot{a}} := x^{+\dot{a}}$, antiholomorphic $\bar{z}^{\dot{a}} := x^{-\dot{a}}$, and derivatives $\partial_{a\dot{a}} := (\sigma^\mu)_{a\dot{a}}\partial_\mu = -2\frac{\partial}{\partial x^{a\dot{a}}}$.

$$
\begin{aligned}
x^{+\dot{+}} &= -(x^3 + \mathrm{i} x^0), & x^{+\dot{-}} &= -(x^1 + \mathrm{i} x^2), &
x^{-\dot{+}} &= -(x^1 - \mathrm{i} x^2), & x^{-\dot{-}} &= x^3 - \mathrm{i} x^0,\\
\partial_{+\dot{+}} &= \partial_3 - \mathrm{i}\partial_0, & \partial_{+\dot{-}} &= \partial_1 - \mathrm{i}\partial_2, &
\partial_{-\dot{+}} &= \partial_1 + \mathrm{i}\partial_2, & \partial_{-\dot{-}} &= -\partial_3 - \mathrm{i}\partial_0.
\end{aligned} \tag{A.7}
$$

These coordinates give $|x|^2 = x^-{}_{\dot{a}}x^{+\dot{a}}$.

On a plane wave $\mathrm{e}^{\mathrm{i} q_\mu x^\mu}$ the derivative $\partial_{a\dot{a}}$ acts by $k_{a\dot{a}} = \mathrm{i}(\sigma^\mu)_{a\dot{a}}q_\mu$.

> **Bispinor gauge fields $V_{a\dot{a}}{}^A := (\sigma^\mu)_{a\dot{a}}V_\mu{}^A$ and their canonically dual antifields $V^{\ddagger a\dot{a}}{}_A := -\frac{1}{2}(\bar{\sigma}_\mu)^{\dot{a}a}V^{\mu\ddagger}{}_A$ obey $\{V^{\ddagger a\dot{a}}{}_A(x), V_{b\dot{b}}{}^B(y)\} = \delta_A{}^B\delta^a{}_b\delta^{\dot{a}}{}_{\dot{b}}\delta^{(4)}(x-y)$ and, by (A.5), $V_{a\dot{a}}{}^A V^{\ddagger a\dot{a}}{}_B = V_\mu{}^A V^{\mu\ddagger}{}_B$.**

$$
(\sigma^\mu)_{a\dot{a}}(\bar{\sigma}_\mu)^{\dot{b}b} = -2\delta_a{}^b\delta_{\dot{a}}{}^{\dot{b}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}. \tag{A.5}
$$

The bispinor covariant derivative is $\nabla_{a\dot{a}} := \partial_{a\dot{a}} - \mathrm{i} g[V_{a\dot{a}}, -]$ for Hermitian $t_A$, equivalently $\partial_{a\dot{a}} + g[V_{a\dot{a}}, -]$ for anti-Hermitian $T_A = -\mathrm{i} t_A$.

The self-dual, anti-self-dual and mixed curvature components are

$$
\begin{aligned}
f_{++}{}^A &:= +\mathrm{i}(S_L^{\mu\nu})_+{}^- f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C},\\
f_{--}{}^A &:= -\mathrm{i}(S_L^{\mu\nu})_-{}^+ f_{\mu\nu}{}^A = \partial_{-\dot{a}}V_-{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{-\dot{a}}{}^B V_-{}^{\dot{a}C},\\
f_{+-}{}^A &:= -\mathrm{i}(S_L^{\mu\nu})_+{}^+ f_{\mu\nu}{}^A = \tfrac{1}{2}\big(\partial_{+\dot{a}}V_-{}^{\dot{a}A} + \partial_{-\dot{a}}V_+{}^{\dot{a}A} + g C^A{}_{BC}V_{+\dot{a}}{}^B V_-{}^{\dot{a}C}\big),
\end{aligned} \tag{A.8}
$$

and they assemble the Yang–Mills density as $\frac{1}{4}\kappa_{AB}f_{\mu\nu}{}^A f^{\mu\nu B} = \kappa_{AB}(\frac{1}{2}f_{++}{}^A f_{--}{}^B - \frac{1}{2}f_{+-}{}^A f_{+-}{}^B) + \frac{1}{8}\kappa_{AB}\varepsilon^{\mu\nu\rho\sigma}f_{\mu\nu}{}^A f_{\rho\sigma}{}^B$.

Only components $V_{+\dot{a}}$ enter matrix expression $\frac{g}{2}[V_{+\dot{a}}, V_+{}^{\dot{a}}]$ for the quadratic self-dual curvature.
