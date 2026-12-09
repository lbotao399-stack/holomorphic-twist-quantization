# A Conventions

Euclidean $\mathbb{R}^4$ has metric $\delta_{\mu\nu}$ and weight $\mathrm{e}^{-S/\hbar}$. See [18, Ch. 26] and [13, App. A] for spinors and bispinors.

## A.1 Gauge algebra, covariant derivatives and the BRST sign

For compact reductive $\mathfrak{g}$ use invariant $\kappa_{AB}$ and Hermitian $t_A$ satisfying $[t_B, t_C] = \mathrm{i} C^A{}_{BC}t_A$, $C_{ABC} = \kappa_{AE}C^E{}_{BC}$, $C_2(\mathfrak{g})\kappa_{AB} = C_{ACE}\kappa^{CF}\kappa^{EG}C_{BFG}$. Unitary $\mathcal{R}$ has indices $I, J, K$, generators $(t_A)^I{}_J$, and $C_2(\mathcal{R}) = \kappa^{AB}t_At_B$ on each irreducible summand.

The covariant derivatives, the field strength and the gauge and BRST variations are

$$
\begin{gathered}
(\nabla_\mu\phi)^I = \partial_\mu\phi^I - \mathrm{i} g V_\mu{}^A(t_A)^I{}_J\phi^J,\qquad
(\nabla_\mu\mathfrak{c})^A = \partial_\mu\mathfrak{c}^A + g C^A{}_{BC}V_\mu{}^B\mathfrak{c}^C,\\
f_{\mu\nu}{}^A = \partial_\mu V_\nu{}^A - \partial_\nu V_\mu{}^A + g C^A{}_{BC}V_\mu{}^B V_\nu{}^C,\\
s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A,\qquad
s_{\mathrm{BRST}}\mathfrak{c}^A = +\tfrac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C,\qquad
\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J,
\end{gathered} \tag{A.1}
$$

and $-\nabla^2 = -\delta^{\mu\nu}\partial_\mu\partial_\nu$ is the flat Laplacian.

Equivalently use $\nabla_\mu = \partial_\mu + \mathrm{i} gV_\mu$ under $g \mapsto -g$. Even powers of $g$ agree.

## A.2 Weyl spinors, Clifford algebra and bispinor coordinates

Chiral spinors carry $a \in \{+,-\}$ and antichiral spinors $\dot{a} \in \{\dot{+},\dot{-}\}$, with $\varepsilon^{+-} = \varepsilon^{\dot{+}\dot{-}} = +1 = -\varepsilon_{+-}$, $\psi^a = \varepsilon^{ab}\psi_b$.

The intertwiners $(\sigma^\mu)_{a\dot{b}} = (-\mathrm{i}\mathbf{1}_2, \sigma_1, \sigma_2, \sigma_3)_{a\dot{b}}$ and $(\bar{\sigma}^\mu)^{\dot{a}b} = \varepsilon^{\dot{a}\dot{c}}\varepsilon^{bd}(\sigma^\mu)_{d\dot{c}}$ obey

$$
(\sigma^\mu)_{a\dot{c}}(\bar{\sigma}^\nu)^{\dot{c}b} + (\sigma^\nu)_{a\dot{c}}(\bar{\sigma}^\mu)^{\dot{c}b} = -2\delta^{\mu\nu}\delta_a{}^b,\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}, \tag{A.2}
$$

so $(\sigma^\mu)_{+\dot{a}}(\sigma_\mu)_{+\dot{b}} = 0$.

The twisting supercharge is $Q_- = \xi_0{}^aQ_a$ with $\xi_0{}^a = \delta^a{}_-$.

The bispinor coordinates and derivatives are $x^{a\dot{a}} = x^\mu(\bar{\sigma}_\mu)^{\dot{a}a}$ and $\partial_{a\dot{a}} = (\sigma^\mu)_{a\dot{a}}\partial_\mu$,

$$
\partial_{+\dot{+}} = \partial_3 - \mathrm{i}\partial_0,\quad \partial_{+\dot{-}} = \partial_1 - \mathrm{i}\partial_2,\quad
\partial_{-\dot{+}} = \partial_1 + \mathrm{i}\partial_2,\quad \partial_{-\dot{-}} = -\partial_3 - \mathrm{i}\partial_0,\qquad
-\nabla^2 = \partial_{+\dot{a}}\partial_-{}^{\dot{a}}, \tag{A.3}
$$

with holomorphic coordinates $z^{\dot{a}} = x^{+\dot{a}}$; on a plane wave $\partial_{a\dot{a}}$ acts as $k_{a\dot{a}} = \mathrm{i}(\sigma^\mu)_{a\dot{a}}k_\mu$.

The self-dual curvature is $f_{++}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \frac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}$.

> Under $s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A$ and $Q_\xi V_\mu{}^A = -\xi^b(\sigma_\mu)_{b\dot{c}}\bar{\lambda}^{\dot{c}A}$, the specialization $\xi_0$ gives the soldering relation (4.8) by (A.2) [13, Table 8].

$$
(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\,\bar{\lambda}_{\dot{a}}{}^A,\qquad
Q_- V_{-\dot{a}}{}^A = 0, \tag{4.8}
$$

$$
(\sigma^\mu)_{a\dot{c}}(\bar{\sigma}^\nu)^{\dot{c}b} + (\sigma^\nu)_{a\dot{c}}(\bar{\sigma}^\mu)^{\dot{c}b} = -2\delta^{\mu\nu}\delta_a{}^b,\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}, \tag{A.2}
$$
