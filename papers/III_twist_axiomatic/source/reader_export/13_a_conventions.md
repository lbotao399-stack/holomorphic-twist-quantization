# A Conventions

On flat Euclidean $\mathbb{R}^4$ use metric $\delta_{\mu\nu}$, hence $p^2 \ge 0$. Spinors follow [41, Ch. 26], twist and bispinor coordinates [29, §§2–3, App. A].

These agree with [50, Appendix A] and [51, Appendix A].

## A.1 Gauge and BRST signs

The gauge algebra $\mathfrak{g}$ has invariant form $\kappa_{AB}$ and Hermitian generators satisfying $[t_B, t_C] = \mathrm{i} C^A{}_{BC}t_A$. Chiral matter transforms in finite-dimensional $\mathcal{R}$ with generators $(t_A)^I{}_J$.

The covariant derivative $\nabla_\mu = \partial_\mu - \mathrm{i} gV_\mu$ gives $(\nabla_\mu\phi)^I = \partial_\mu\phi^I - \mathrm{i} gV_\mu{}^A(t_A)^I{}_J\phi^J$, $(\nabla_\mu\mathfrak{c})^A = \partial_\mu\mathfrak{c}^A + gC^A{}_{BC}V_\mu{}^B\mathfrak{c}^C$, $f_{\mu\nu}{}^A = \partial_\mu V_\nu{}^A - \partial_\nu V_\mu{}^A + gC^A{}_{BC}V_\mu{}^BV_\nu{}^C$.

For ghost-number-one $\mathfrak{c}^A$ the BRST and gauge transformations are

$$
s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A,\qquad
s_{\mathrm{BRST}}\mathfrak{c}^A = +\tfrac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C,\qquad
\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J . \tag{A.1}
$$

The replacement $g \mapsto -g$ gives convention $\nabla_\mu = \partial_\mu + \mathrm{i} gV_\mu$. Terms even in $g$, including orders $g^2$ and $g^2\overline{W}$, agree.

## A.2 Spinors, bispinor coordinates and the twisting supercharge

Chiral and antichiral indices are $a, b \in \{+,-\}$ and $\dot{a}, \dot{b} \in \{\dot{+},\dot{-}\}$, with $\varepsilon^{+-} = \varepsilon^{\dot{+}\dot{-}} = +1 = -\varepsilon_{+-}$.

Intertwiners $(\sigma^\mu)_{a\dot{b}} = (-\mathrm{i}\mathbf{1}_2, \sigma_1, \sigma_2, \sigma_3)_{a\dot{b}}$ and the blocks $(S_L^{\mu\nu})_a{}^b$, $(S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}}$ of $S^{\mu\nu} = -\frac{\mathrm{i}}{4}[\gamma^\mu, \gamma^\nu]_-$ satisfy $(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}$.

From $\{Q_a, \bar{Q}_{\dot{b}}\} = 2(\sigma^\mu)_{a\dot{b}}P_\mu$ and $\{Q_a, Q_b\} = 0$ the spinor $\xi_0{}^a := \delta^a{}_-$ selects $Q_- := \xi_0{}^aQ_a$ satisfying $Q_-^2 = 0$.

From bispinor coordinates $x^{a\dot{a}} := x^\mu(\bar{\sigma}_\mu)^{\dot{a}a}$ obtain holomorphic coordinates $z^{\dot{a}} := x^{+\dot{a}}$ and derivatives $\partial_{a\dot{a}} := (\sigma^\mu)_{a\dot{a}}\partial_\mu$,

$$
\begin{aligned}
x^{+\dot{+}} &= -(x^3 + \mathrm{i} x^0), & x^{+\dot{-}} &= -(x^1 + \mathrm{i} x^2), &
x^{-\dot{+}} &= -(x^1 - \mathrm{i} x^2), & x^{-\dot{-}} &= x^3 - \mathrm{i} x^0,\\
\partial_{+\dot{+}} &= \partial_3 - \mathrm{i}\partial_0, & \partial_{+\dot{-}} &= \partial_1 - \mathrm{i}\partial_2, &
\partial_{-\dot{+}} &= \partial_1 + \mathrm{i}\partial_2, & \partial_{-\dot{-}} &= -\partial_3 - \mathrm{i}\partial_0 .
\end{aligned} \tag{A.2}
$$

The volume form is $\Omega := 2\,\mathrm{d} x^{+\dot{+}}\wedge\mathrm{d} x^{+\dot{-}}$, the Dolbeault operator $\bar{\partial} = \mathrm{d} x^{-\dot{a}}\frac{\partial}{\partial x^{-\dot{a}}}$.

The twist uses both identities.

> **Proposition A.1** (Bispinor Laplacian, volume form, and gaugino–ghost soldering [29, Table 8, Eq. (3.15)]).

(1) The flat Laplacian is $-\nabla^2 := -\delta^{\mu\nu}\partial_\mu\partial_\nu = \partial_{+\dot{a}}\partial_-{}^{\dot{a}}$, and $\Omega\wedge\mathrm{d} x^{-\dot{+}}\wedge\mathrm{d} x^{-\dot{-}} = -8\,\mathrm{d}^4x$.

(2) Under $s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A$ and $Q_\xi V_\mu{}^A = -\xi^b(\sigma_\mu)_{b\dot{c}}\bar{\lambda}^{\dot{c}A}$, the specialization $\xi_0{}^b = \delta^b{}_-$ gives $(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A$ and $Q_-V_{-\dot{a}}{}^A = 0$.

> *Proof sketch.*

Apply (A.2) and, for (2), the Fierz relation at $\xi_{0,+} = -1$, $\xi_{0,-} = 0$.

Calculation in §S.2.2.

## A.3 Superspace and gradings

Flat superspace coordinates $(x^\mu, \theta^a, \bar{\theta}^{\dot{a}})$ have Berezin integrals normalized by $\int\mathrm{d}^2\theta\,(\theta^a\theta_a) = 1$, $\int\mathrm{d}^2\bar{\theta}\,(\bar{\theta}_{\dot{a}}\bar{\theta}^{\dot{a}}) = 1$, $\int\mathrm{d}^4\theta := -\int\mathrm{d}^2\theta\,\mathrm{d}^2\bar{\theta}$, and half-chiral integral $\int\mathrm{d}\theta^+\,F := \frac{1}{2}\partial F/\partial\theta^+|_{\theta = 0}$.

The supercovariant derivatives and supercharges are

$$
D_a = \frac{\partial}{\partial\theta^a} + \mathrm{i}(\sigma^\mu)_{a\dot{b}}\bar{\theta}^{\dot{b}}\partial_\mu,\qquad
Q_a := \frac{\partial}{\partial\theta^a} - \mathrm{i}(\sigma^\mu)_{a\dot{b}}\bar{\theta}^{\dot{b}}\partial_\mu,\qquad
\{Q_a, \bar{Q}_{\dot{b}}\} = +2\mathrm{i}\partial_{a\dot{b}}, \tag{A.3}
$$

and $\bar{D}_{\dot{a}}$, $\bar{Q}_{\dot{a}}$ are their conjugates.

Since $Q_- = \partial/\partial\theta^- - \mathrm{i}\bar{\theta}^{\dot{b}}\partial_{-\dot{b}}$ anticommutes with $\partial/\partial\theta^+$, a chiral or full superspace integral is a $Q_-$-variation of a half-superspace integral.

$$
Q_-\!\int_{\mathbb{R}^4}\!\mathrm{d}^4x\int\mathrm{d}\theta^+\,M = -\int_{\mathbb{R}^4}\!\mathrm{d}^4x\int\mathrm{d}^2\theta\,M,\qquad
Q_-\!\int_{\mathbb{R}^4}\!\mathrm{d}^4x\int\mathrm{d}\theta^+\mathrm{d}^2\bar{\theta}\,M = -\int_{\mathbb{R}^4}\!\mathrm{d}^4x\int\mathrm{d}^4\theta\,M . \tag{A.4}
$$

The antichiral $\int\mathrm{d}^2\bar{\theta}\,\overline{W}(\bar{\Phi})$ survives since it has no $\theta$ integral.

Antifields have $\mathrm{gh}(\varphi^\ddagger) = -1 - \mathrm{gh}(\varphi)$, $R(\varphi^\ddagger) = -R(\varphi)$, $\Delta_{\mathrm{can}}(\varphi^\ddagger) = 4 - \Delta_{\mathrm{can}}(\varphi)$. Table A.1 gives twisted degree $\mathrm{tdeg} := \mathrm{gh} - R$ and weight $\mathrm{wt} := \Delta_{\mathrm{can}} + \frac{1}{2}R + \mathrm{tdeg}$.

<table><tr><th></th><th style="text-align:center">$V_\mu$</th><th style="text-align:center">$\lambda_a$</th><th style="text-align:center">$\bar{\lambda}_{\dot{a}}$</th><th style="text-align:center">$D$</th><th style="text-align:center">$\mathfrak{c}$</th><th style="text-align:center">$\mathfrak{c}'$</th><th style="text-align:center">$B'$</th><th style="text-align:center">$\phi$</th><th style="text-align:center">$\psi_a$</th><th style="text-align:center">$F$</th><th style="text-align:center">$\bar{\phi}$</th><th style="text-align:center">$\bar{\psi}_{\dot{a}}$</th><th style="text-align:center">$\bar{F}$</th></tr><tr><td>$\Delta_{\mathrm{can}}$</td><td style="text-align:center">$1$</td><td style="text-align:center">$\frac{3}{2}$</td><td style="text-align:center">$\frac{3}{2}$</td><td style="text-align:center">$2$</td><td style="text-align:center">$0$</td><td style="text-align:center">$2$</td><td style="text-align:center">$2$</td><td style="text-align:center">$1$</td><td style="text-align:center">$\frac{3}{2}$</td><td style="text-align:center">$2$</td><td style="text-align:center">$1$</td><td style="text-align:center">$\frac{3}{2}$</td><td style="text-align:center">$2$</td></tr><tr><td>$\mathrm{gh}$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$1$</td><td style="text-align:center">$-1$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td></tr><tr><td>$R$</td><td style="text-align:center">$0$</td><td style="text-align:center">$1$</td><td style="text-align:center">$-1$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td><td style="text-align:center">$r$</td><td style="text-align:center">$r-1$</td><td style="text-align:center">$r-2$</td><td style="text-align:center">$-r$</td><td style="text-align:center">$1-r$</td><td style="text-align:center">$2-r$</td></tr><tr><td>$\mathrm{tdeg}$</td><td style="text-align:center">$0$</td><td style="text-align:center">$-1$</td><td style="text-align:center">$1$</td><td style="text-align:center">$0$</td><td style="text-align:center">$1$</td><td style="text-align:center">$-1$</td><td style="text-align:center">$0$</td><td style="text-align:center">$-r$</td><td style="text-align:center">$1-r$</td><td style="text-align:center">$2-r$</td><td style="text-align:center">$r$</td><td style="text-align:center">$r-1$</td><td style="text-align:center">$r-2$</td></tr><tr><td>$\mathrm{wt}$</td><td style="text-align:center">$1$</td><td style="text-align:center">$1$</td><td style="text-align:center">$2$</td><td style="text-align:center">$2$</td><td style="text-align:center">$1$</td><td style="text-align:center">$1$</td><td style="text-align:center">$2$</td><td style="text-align:center">$1-\frac{r}{2}$</td><td style="text-align:center">$2-\frac{r}{2}$</td><td style="text-align:center">$3-\frac{r}{2}$</td><td style="text-align:center">$1+\frac{r}{2}$</td><td style="text-align:center">$1+\frac{r}{2}$</td><td style="text-align:center">$1+\frac{r}{2}$</td></tr></table>

**Table A.1.**

Field gradings with chiral $R$-charge $r = r_I$.

The $(\bar{\phi}, \bar{\psi}_{\dot{a}}, \bar{F})$ components of $\gamma$ have weight $1 + \frac{r}{2}$, and $(\mathfrak{c}, V_{-\dot{a}}, \lambda_-)$ have weight $1$.
