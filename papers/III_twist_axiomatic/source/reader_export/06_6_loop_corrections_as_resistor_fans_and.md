# 6 Loop corrections as resistor fans, and the one- and two-loop values

Each $s_n\mathcal{O}$ graph has one cut [§2]. Normalized Schwinger times select its shortest-edge chamber.

One-loop chambers give $\frac{1}{6}$, $\frac{1}{24}$, contact subtraction $\log\frac{m+1}{m}$ [§S.5.1]. At $n$ loops use the fan.

## 6.1 All-loop resistor fans

On zero-form $X \in \{\mathfrak{c}^A, \mathfrak{b}_A, \gamma_I, \beta^I\}$ [§3], $s_n^{\mathrm{hol}}$ uses brackets $\{\mathfrak{b}_A, \mathfrak{c}^B\} = \delta_A{}^B$, $\{\beta^I, \gamma_J\} = \delta^I{}_J$ and tree differential $s_{\mathrm{hol}} X = \{S_{\mathrm{hol}}, X\}$.

At $n$ loops form degree gives $n + 1$ vertices, $2n + 1$ edges. With Laman bound $|\Gamma_1[S]| \le 2|S| - 3$ the graphs are chains $v_0 - \cdots - v_n$ with $n + 1$ spokes [31–29]. Their resistances are $t_r$, $u_r$. Currents parametrize

$$
R_n := \Big\{(\alpha, \beta) \in \Delta^n \times \Delta^n : \frac{\alpha_0}{\beta_0} \ge \cdots \ge \frac{\alpha_n}{\beta_n}\Big\},\qquad
\operatorname{vol}(R_n) = \frac{1}{(n!)^2(n+1)!}. \tag{6.1}
$$

> **Proposition 6.1** (Inverse Kirchhoff map onto $R_n$ and fan formula [29, Theorem 5.1]).

For end momenta $k, k'$ at $v_0, v_n$ the spoke and chain currents are $q_r = \alpha_rk + \beta_rk'$, $-a_rk + b_rk'$ with $\alpha, \beta \in \Delta^n$. Set $a_r := \sum_{\substack{j\in\{r,\dots,n\}\\\mathrm{spokes}}}\alpha_j$, $b_r := \sum_{\substack{j\in\{0,\dots,r-1\}\\\mathrm{spokes}}}\beta_j$, $\mu_r := \alpha_{r-1}\beta_r - \alpha_r\beta_{r-1}$ for $1 \le r \le n$ and $\nu_r := a_rb_{r+1} - b_ra_{r+1}$ for $0 \le r \le n$.

For $(t_r, u_r) \in \mathbb{R}_{>0}^{2n+1}$, positivity $\mu_r > 0$ at all $r$ gives the interior of $R_n$. Including radial scale, inversion gives

$$
t_r = \frac{\tau}{\nu_r},\qquad
u_r = \frac{\tau\,\mu_r}{\nu_{r-1}\,\nu_r},\qquad \tau > 0, \tag{6.2}
$$

The tree polynomial $U(t,u) = \tau^n/\prod_{r}\nu_r$ cancels Jacobian $|\det\partial(t,u)/\partial(\tau,\alpha,\beta)| = \tau^{2n}/\prod_{r}\nu_r^3$, leaving $\mathrm{d}^n\alpha\,\mathrm{d}^n\beta$ on $R_n$ after radial integration.

> *Proof.*

Kirchhoff’s loop law $t_{r-1}q_{r-1} + u_r(-a_rk + b_rk') - t_rq_r = 0$ reads $(t_{r-1} + t_r + u_r)(a_r, b_r) = t_{r-1}(a_{r-1}, b_{r-1}) + t_r(a_{r+1}, b_{r+1})$.

The determinant with $(a_r, b_r)$ fixes $t_r\nu_r$ at the same positive $\tau$ for each $r$. With $(a_{r-1}, b_{r-1})$ it gives $u_r = \tau\mu_r/(\nu_{r-1}\nu_r)$, hence $\mu_r > 0$ inside $R_n$.

Diagonal permutations tile $\Delta^n\times\Delta^n$ of volume $(n!)^{-2}$ by $(n+1)!$ equal-measure chambers.

Spoke $r$ carries fractions $\alpha_r$, $\beta_r$ of $k$, $k'$. Contraction $\gamma$ leaves $E_\gamma, E'_\gamma$ at $v_0, v_n$ (Figure 6.1),

$$
x(\alpha) = \sum_{\substack{r\in\{0,\dots,n\}\\\mathrm{spokes}}}\alpha_rx_r,\qquad x(\beta) = \sum_{\substack{r\in\{0,\dots,n\}\\\mathrm{spokes}}}\beta_rx_r . \tag{6.3}
$$

![**Figure 6.1.** (a) Spoke and chain resistances obey (6.2). The end vertices emit the letters at (6.3) (Proposition 6.1, Theorem 6.3). (b) The one-loop chamber of (6.1) satisfies $0\le\beta_0\le\alpha_0\le1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-fan-circuit.png)

> **Figure 6.1(a). One ordered fan contraction at loop order $n$.**

The $n+1$ cubic vertices, $n$ chain edges and $n+1$ spokes give $b_1=(2n+1)-(n+2)+1=n$.

$$
\frac{\left|\det\partial(t,u)/\partial(\tau,\alpha,\beta)\right|}{U(t,u)^3}=\frac{\tau^{2n}}{\prod_{r=0}^n\nu_r^3}\frac{\prod_{r=0}^n\nu_r^3}{\tau^{3n}}=\tau^{-n}.
$$

End momenta $k,k'$ give currents $\alpha_j k+\beta_j k'$, $-a_j k+b_j k'$. Chain reversal gives $1/2$.

> Figure 6.1(b). Ordered fan. Fix distinct input sites and both end letters under Corollary 6.2, with sign and spectators from (6.4).

$$
\begin{aligned}
&\left.Q_n\mathcal O\right|_{(r_0,\ldots,r_n);\,E,E'}\\
&=\frac{\epsilon_{\rm K}(r)}{2(32\pi^2)^n}\big(S_{X_{r_0}}M\cdots MS_{X_{r_n}}\big)_{EE'}\\
&\quad\times\int_{R_n}\!\mathrm d^n\alpha\,\mathrm d^n\beta\,\big(\nabla_{+\dot a}\otimes\nabla_+{}^{\dot a}\big)^n E\big(x(\alpha)\big)E'\big(x(\beta)\big)\,\mathcal O_{\widehat r}.
\end{aligned}
$$

On spoke $j$ use vertex $S_{X_{r_j}}$ and between vertices pairing $M$. Extracting the selected letters yields sign $\epsilon_{\rm K}(r)$ and spectator $\mathcal O_{\widehat r}$.

At $n = 1$ the fan is the two-site triangle. Sum the contractions and reconstruct physical jets,

> **Corollary 6.2** (All-loop fan formula and physical jet reconstruction [29, Theorem 5.1]).

For gauge algebra $\mathfrak{g}$ and matter $\mathcal{R}$ assume $(\mkern1.5mu\mathcal{W}_R/\mathfrak{f}\cdot\overline{W})^F = 0$ for marginal cubics $\mkern1.5mu\mathcal{W}_R$ and flavour algebra $\mathfrak{f}$, or use the twist-adapted scheme. On $\mathcal{O} = X_1(x_1)\cdots X_m(x_m)$ in $\mathfrak{c}^A, \hat{f}_{++}{}_A, \bar{\phi}_I, \hat{\psi}_+{}^I$ at $n \ge 1$ pair $S_X$ by $M$ [6.3],

$$
\begin{aligned}
Q_n\,\mathcal{O} = \frac{1}{2(32\pi^2)^n}\sum_{\substack{(r_0,\dots,r_n)\\\mathrm{distinct\ positions}}}\epsilon_{\mathrm{K}}(r)\sum_{\substack{E,E'\\\mathrm{outputs}}}&\big(S_{X_{r_0}}M\cdots MS_{X_{r_n}}\big)_{EE'}\\
&\times\int_{R_n}\mathrm{d}^n\alpha\,\mathrm{d}^n\beta\,\big(\nabla_{+\dot{a}}\otimes\nabla_+{}^{\dot{a}}\big)^nE\big(x(\alpha)\big)\,E'\big(x(\beta)\big)\;\mathcal{O}_{\widehat{r}},
\end{aligned} \tag{6.4}
$$

Here $x(\alpha) = \sum_{\substack{k\in\{0,\dots,n\}\\\mathrm{spokes}}}\alpha_kx_{r_k}$ and likewise $x(\beta)$. Moving $r$ forward gives sign $\epsilon_{\mathrm{K}}(r)$ and spectator $\mathcal{O}_{\widehat{r}}$. Reconstruct $\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^A$ as $-2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^A$.

The cases $n = 1$ and $n = 2$ give §6.3 and Theorem 6.3. In arbitrary schemes the separated component of $Q_n$ changing length by $1 - n$ requires the grading below.

> *Proof sketch.*

Each fan of $s_n^{\mathrm{hol}}$ integrates over $R_n$ [6.1]. Reconstruct by $\partial_{+\dot{a}} \to \nabla_{+\dot{a}}$ [S.5.5].

Proof in §S.5.2.

For $\tau_{\mathrm{BPS}} := \Delta_{\mathrm{can}} - J_L - J_{\dot{a}}$ with $J_L(Q_-) = -\frac{1}{2}$ and dotted spin $J_{\dot{a}}$, if non-exact letters have $\tau_{\mathrm{BPS}} = 1$ and $m$-letter composites obey $\tau_{\mathrm{BPS}} \ge m$, the grading excludes local mixing and fixes the separated-point kernels [S.5.6].

The trial $\Delta_{\mathrm{can}} + J_L = 1$ fails on $\bar{\lambda}_{\dot{a}}$, $\partial_{+\dot{a}}\mathfrak{c}$. The grading bounds and minimal-letter scheme independence remain open.

## 6.2 The two-loop supercharge

Prescriptions 4.8(2), 4.14 set $\overline{W}(\hbar) = \overline{W}$. Then physical $s_2$ equals the $n = 2$-loop fan (Figure 6.1, [29]).

> **Theorem 6.3** (Two-loop supercharge of a general $\mathcal{N}=1$ theory).

Take compact $\mathfrak{g}$ with structure constants $C^A{}_{BC}$, anomaly-free unitary $\mathcal{R}$ with generators $t_A$, and $\overline{W} = \frac{1}{6}\overline{W}^{IJK}\bar{\phi}_I\bar{\phi}_J\bar{\phi}_K + (\text{mass and linear terms})$.

For twist-adapted $\mathcal{O}$ in $\mathfrak{c}^A, \hat{f}_{++}{}_A, \bar{\phi}_I, \hat{\psi}_+{}^I$ with symmetrized $\nabla_{+\dot{a}}$-jets, read $\bar{\lambda}_{\dot{a}}{}^A$ as $-\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^A$. Then (6.4) and $\operatorname{vol} R_2 = \frac{1}{24}$ give

$$
\begin{aligned}
Q_n\,\mathcal{O} = \frac{1}{2(32\pi^2)^n}\sum_{\substack{(r_0,\dots,r_n)\\\mathrm{distinct\ positions}}}\epsilon_{\mathrm{K}}(r)\sum_{\substack{E,E'\\\mathrm{outputs}}}&\big(S_{X_{r_0}}M\cdots MS_{X_{r_n}}\big)_{EE'}\\
&\times\int_{R_n}\mathrm{d}^n\alpha\,\mathrm{d}^n\beta\,\big(\nabla_{+\dot{a}}\otimes\nabla_+{}^{\dot{a}}\big)^nE\big(x(\alpha)\big)\,E'\big(x(\beta)\big)\;\mathcal{O}_{\widehat{r}},
\end{aligned} \tag{6.4}
$$

$$
\begin{aligned}
Q_2\,\mathcal{O} = \frac{1}{2(32\pi^2)^2}\sum_{\substack{(r_0,r_1,r_2)\\\mathrm{distinct\ positions}}}\epsilon_{\mathrm{K}}(r)\sum_{\substack{E,E'\\\mathrm{outputs}}}&B_2(X_{r_0},X_{r_1},X_{r_2})_{EE'}\\
&\times\int_{R_2}\mathrm{d}^2\alpha\,\mathrm{d}^2\beta\,\big(\nabla_{+\dot{a}}\nabla_{+\dot{b}}E\big)\big(x(\alpha)\big)\big(\nabla_+{}^{\dot{a}}\nabla_+{}^{\dot{b}}E'\big)\big(x(\beta)\big)\,\mathcal{O}_{\widehat{r}},
\end{aligned} \tag{6.5}
$$

Contract three vertices through both propagators.

$$
B_2(X,Y,Z) = S_XMS_YMS_Z,\qquad
M_{\mathfrak{c}^A\hat{f}_{++}{}_B} = -M_{\hat{f}_{++}{}_B\mathfrak{c}^A} = 4\,\delta^A{}_B,\qquad M_{\bar{\phi}_I\hat{\psi}_+^J} = -M_{\hat{\psi}_+^J\bar{\phi}_I} = -\mathrm{i}\sqrt{2}\,\delta_I{}^J, \tag{6.6}
$$

Here $(S_X)_{EU} = \partial_E\partial_U(s_0X)$. One-loop matching fixes $M$.

On input $k$ the derivative gives $\alpha_k\nabla_{+\dot{a}}$ on $E$ and $\beta_k\nabla_{+\dot{a}}$ on $E'$. Reconstruct $\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)}\mathfrak{c}$ as $-2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}$ [Table S.5.2].

The orders are $g^3$ and $g^2\overline{W}$ with one $\overline{W}$ insertion. $W$ and linear or mass terms in $\overline{W}$ drop out.

> *Proof sketch.*

By 4.8(2), $\pi_\infty\widetilde{s}_2 = s_2^{\mathrm{hol}}\pi_\infty$. The two-loop fan [29, Corollary 4.8] has chain $S_XMS_YMS_Z$ and 6.1 kernel at $n = 2$. One-loop matching fixes $M$. Charge permits one $\overline{W}$.

Proof in §S.5.4.

In gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$ cut placements tile $R_2$ [51, 8.5]. Dimensional regularization agrees on $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++}\hat{f}_{++})$ [50, B.1]. Other schemes add one- and two-letter terms [51, eq. 8.11].

## 6.3 One- and two-loop values imported from the companion papers

At $n = 1$ the two-site kernel handles arbitrary jets. For example [50, eq. 6.14],

$$
s_1\big[\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')\big] = \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}), \tag{6.7}
$$

with $\partial_{+\dot{a}} \to \nabla_{+\dot{a}}$ and $\partial_{+\dot{a}}\mathfrak{c} \to -2\bar{\lambda}_{\dot{a}}$ for $Q_1$.

BMHV and heat kernels agree entrywise [51, Proposition 6.2] by Theorem 2.10.

In gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$ the open-colour $\mathcal{O}_{\mathrm{Kon},I}{}^J := \bar{\phi}_I(\psi_+{}^J - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger J})$ receives the four Yukawa–BRST graphs of Figure 6.2 and scalar graph $\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}$. For $\mathcal{C}_{I,CE}{}^J := +J\frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}(t_C)^K{}_I(t_E)^J{}_K$ [51, eqs. 5.10, 5.11],

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}) &= -\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \tfrac{1}{6}\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big],\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}) &= -J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,F^L\bar{\phi}_N .
\end{aligned} \tag{6.8}
$$

![**Figure 6.2.** The four standard-gauge Konishi graphs cut $\psi_+$, $\bar\phi$, $\bar\psi$ and $\phi$, respectively. The crimson edge pairs a field with its antifield. See (6.8) and [51, Proposition 5.2].](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-fans-konishi.png)

> **Konishi triangles. Vertices and routing.**

![BRST, Yukawa and superpotential vertices of $-S_{\rm int}$ with incoming momenta.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-vertices.png)

The Yukawa rule is $+\mathrm i\sqrt2g\bar\psi_{\dot a J}(t_E)^J{}_K\bar\lambda^{\dot a E}\phi^K$. The two scalar pairings cancel $1/2$.

$$
\begin{aligned}
+\tfrac12 W_{ILM}F^L\phi^I\phi^M&\longmapsto W_{ILM},\\
+\tfrac12\overline W^{JMN}\bar F_J\bar\phi_M\bar\phi_N&\longmapsto\overline W^{JMN}.
\end{aligned}
$$

The insertion supplies $p_1+p_2$, $p_1,p_2$ leave $I_1,I_2$, and loop routing is $\mathcal O\to I_1\to I_2\to\mathcal O$.

$$
k_1=q,\qquad k_2=q-p_1,\qquad k_3=q-p_1-p_2,\qquad \mathcal D_{\varepsilon,L}(k)=\int_\varepsilon^L\mathrm e^{-\tau k^2}\,\mathrm d\tau.
$$

The two vertex orderings cancel $1/2!$.

> **Konishi triangles. Reduction of the loop integral.**

For cut $m$ subtract $\tau_m=0$ from $\tau_m=\varepsilon$. Uncut times range from $\varepsilon$ to $L$.

$$
\begin{aligned}
\tau_{\mathrm{tot}}&=\tau_1+\tau_2+\tau_3,\qquad q=q'+\frac{(\tau_2+\tau_3)p_1+\tau_3p_2}{\tau_{\mathrm{tot}}},\\
\int\!\frac{\mathrm d^4q'}{(2\pi)^4}\,\mathrm e^{-\tau_{\rm tot}(q')^2}&=\frac{1}{16\pi^2\tau_{\rm tot}^2},\qquad\int\!\mathrm d^4q'\,q'_{+\dot a}\mathrm e^{-\tau_{\rm tot}(q')^2}=0.
\end{aligned}
$$

Use shifted numerators $k_2^*=(-\tau_1p_1+\tau_3p_2)/\tau_{\rm tot}$ and $k_3^*=(-\tau_1p_1-(\tau_1+\tau_2)p_2)/\tau_{\rm tot}$.

Scale uncut times by $\varepsilon$ to $u,v\in[1,L/\varepsilon]$. Take the cut–contact difference at fixed $L$.

> **Standard gauge. $\bar\phi$ cut at the insertion.**

![$\bar\phi_I\leftrightarrow\bar\phi^{\ddagger I}$ on $q$. The uncut fermion carries $q-p_1-p_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-barphi.png)

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}; L) &= -\,J\mathrm i\sqrt2\,g^2(t_C)^K{}_I(t_E)^J{}_K\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\\&\quad\times\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\big(\mathrm e^{-\varepsilon k_1^2}-1\big)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3).
\end{aligned}
$$

$$
\begin{aligned}
&16\pi^2\lim_{\varepsilon\to0^+}\big[\text{loop integral}\big]_{\mathrm{linear\ in}\ p_1,p_2}\\
&\quad=\int_1^\infty\!\mathrm du\int_1^\infty\!\mathrm dv\left[-\frac{p_1+(1+u)p_2}{(1+u+v)^3}+\frac{u\,p_2}{(u+v)^3}\right]_{+\dot a}\\
&\quad=\big(p_{1,+\dot a},p_{2,+\dot a}\big)\,\left(-\tfrac16,\;\tfrac12\log\tfrac32-\tfrac1{12}\right)^{\mathsf T}.
\end{aligned}
$$

Evaluate the scalar cut in external order.

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}) &= +\mathcal{C}_{I,CE}{}^J\\&\quad\times\Big[\tfrac{1}{6}(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\tfrac{1}{12} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big].
\end{aligned}
$$

> **Standard gauge. $\phi$ cut between the vertices.**

![$\phi^K\leftrightarrow\phi^\ddagger_K$ on $q-p_1$. The uncut fermion carries $q-p_1-p_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-phi.png)

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}; L) &= +\,J\mathrm i\sqrt2\,g^2(t_C)^K{}_I(t_E)^J{}_K\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\\&\quad\times\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\big(\mathrm e^{-\varepsilon k_2^2}-1\big)\mathcal{D}_{\varepsilon,L}(k_3).
\end{aligned}
$$

$$
\begin{aligned}
&16\pi^2\lim_{\varepsilon\to0^+}\big[\text{loop integral}\big]_{\mathrm{linear\ in}\ p_1,p_2}\\
&\quad=\int_1^\infty\!\mathrm du\int_1^\infty\!\mathrm dv\left[-\frac{u\,p_1+(1+u)p_2}{(1+u+v)^3}+\frac{u(p_1+p_2)}{(u+v)^3}\right]_{+\dot a}\\
&\quad=\big(p_{1,+\dot a},p_{2,+\dot a}\big)\,\left(\tfrac1{12}+\tfrac12\log\tfrac32,\;-\tfrac1{12}+\tfrac12\log\tfrac32\right)^{\mathsf T}.
\end{aligned}
$$

Keep that order for the scalar bulk cut.

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}) &= +\mathcal{C}_{I,CE}{}^J\\&\quad\times\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big].
\end{aligned}
$$

> **Standard gauge. $\bar\psi$ cut between the vertices.**

![$\bar\psi\leftrightarrow\bar\psi^\ddagger$ on $q-p_1$, gaugino at $I_1$, ghost at $I_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-barpsi.png)

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}; L) &= +\,J\mathrm i\sqrt2\,g^2(t_C)^K{}_I(t_E)^J{}_K\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\\&\quad\times\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\big(\mathrm e^{-\varepsilon k_2^2}-1\big)\mathcal{D}_{\varepsilon,L}(k_3).
\end{aligned}
$$

$$
\begin{aligned}
&16\pi^2\lim_{\varepsilon\to0^+}\big[\text{loop integral}\big]_{\mathrm{linear\ in}\ p_1,p_2}\\
&\quad=\int_1^\infty\!\mathrm du\int_1^\infty\!\mathrm dv\left[-\frac{u\,p_1+(1+u)p_2}{(1+u+v)^3}+\frac{u(p_1+p_2)}{(u+v)^3}\right]_{+\dot a}\\
&\quad=\big(p_{1,+\dot a},p_{2,+\dot a}\big)\,\left(\tfrac1{12}+\tfrac12\log\tfrac32,\;-\tfrac1{12}+\tfrac12\log\tfrac32\right)^{\mathsf T}.
\end{aligned}
$$

Project the bulk fermion cut before the colour trace.

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}) &= +\mathcal{C}_{I,CE}{}^J\\&\quad\times\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big].
\end{aligned}
$$

> **Standard gauge. $\psi_+$ cut at the insertion.**

![$\psi_+{}^J\leftrightarrow\psi^{\ddagger+}{}_J$ on $q-p_1-p_2$. The uncut fermion carries $q-p_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-psi.png)

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}; L) &= -\,J\mathrm i\sqrt2\,g^2(t_C)^K{}_I(t_E)^J{}_K\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\\&\quad\times\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_2)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\big(\mathrm e^{-\varepsilon k_3^2}-1\big).
\end{aligned}
$$

$$
\begin{aligned}
&16\pi^2\lim_{\varepsilon\to0^+}\big[\text{loop integral}\big]_{\mathrm{linear\ in}\ p_1,p_2}\\
&\quad=\int_1^\infty\!\mathrm du\int_1^\infty\!\mathrm dv\left[\frac{-u\,p_1+p_2}{(1+u+v)^3}+\frac{u\,p_1}{(u+v)^3}\right]_{+\dot a}\\
&\quad=\big(p_{1,+\dot a},p_{2,+\dot a}\big)\,\left(\tfrac1{12}+\tfrac12\log\tfrac32,\;\tfrac16\right)^{\mathsf T}.
\end{aligned}
$$

Project the fermion cut in the displayed ghost order.

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}) &= -\mathcal{C}_{I,CE}{}^J\\&\quad\times\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \tfrac{1}{6}\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big].
\end{aligned}
$$

> **Standard gauge. $W\overline W$ scalar triangle.**

![$\bar F_J\leftrightarrow\bar F^{\ddagger J}$ on $q-p_1-p_2$. Scalars at $q,q-p_1$ give $(1-t)^2$, with $t=0$ in standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-wbarw.png)

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}; L) &= +\textcolor{#a3271f}{(1-t)^2}J\,\mathrm{i}\sqrt{2}\,W_{ILM}\overline{W}^{JMN}F^L(p_1)\bar{\phi}_N(p_2)\\&\quad\times\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\big(\mathrm e^{-\varepsilon k_3^2}-1\big).
\end{aligned}
$$

$$
16\pi^2\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(q)^2\check K_\varepsilon(q)\xrightarrow{\varepsilon\to0^+}-\log\tfrac32\qquad(p_1=p_2=0).
$$

Keep the superpotential tensor order.

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}) &= -J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,F^L\bar{\phi}_N.
\end{aligned}
$$

> **Sum of the five standard-gauge graphs.**

At ordering $\mathfrak c^C\bar\lambda^{\dot a E}$ the $\mathfrak c^C\partial_{+\dot a}\bar\lambda^{\dot a E}$ coefficients cancel, and at reversed order the $(\partial_{+\dot a}\bar\lambda^{\dot a C})\mathfrak c^E$ coefficients cancel.

$$
\begin{aligned}
\Theta_{\mathrm{std},I}{}^J &= \mathcal{C}_{I,CE}{}^J\\&\quad\times\Big[\big(\tfrac{1}{4} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} - \big(\tfrac{1}{4} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big]\\&\quad - J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)W_{ILM}\overline{W}^{JMN}F^L\bar{\phi}_N .
\end{aligned}
$$

At $W=\overline W=0$ the gauge trace gives $\operatorname{tr}(t_Ct_E)=\operatorname{tr}(t_Et_C)$. Commuting the odd gaugino past the ghost cancels the logarithms.

$$
\Theta_{\mathrm{std},I}{}^I=+J\frac{\mathrm i\sqrt2\,g^2}{32\pi^2}\operatorname{tr}_{\mathcal R}\!\big((\partial_{+\dot a}\mathfrak c)\bar\lambda^{\dot a}\big).
$$

The traced Yukawa–BRST logarithms cancel. The unprojected scalar $W\overline W$ logarithm survives.

In standard gauge the discrepancy from [51, (5.6)] is $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})$-exact [51, (5.12)] by the $s$-commutator [2.10].

> **Holomorphic triangle. Cut on line 1.**

![Mark $K^{\rm hol}_\varepsilon(k_1)$ at the two $\mathfrak c\gamma\beta$ vertices. Dolbeault lines occupy $2,3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-hol-one.png)

For insertion $J\mathrm i\sqrt2\,\gamma_I^{(0)}\beta^{(0)J}$ the two Dolbeault numerators are

$$
k_{2,+\dot b}^*k_{3,+}^{*\,\dot b}=+\frac{\tau_1}{\tau_{\rm tot}}p_{1,+\dot b}p_{2,+}{}^{\dot b}.
$$

$$
\begin{aligned}
&-\frac{J\mathrm i g^2}{\sqrt2}(t_C)^K{}_I(t_E)^J{}_K\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\
&\quad\times\int\frac{\mathrm d^4q}{(2\pi)^4}\,k_{2,+\dot b} k_{3,+}{}^{\dot b}\mathcal D_{\varepsilon,L}(k_2)\mathcal D_{\varepsilon,L}(k_3)\,\mathrm e^{-\varepsilon k_1^2}\\
&\xrightarrow{\varepsilon\to0^+}-\frac{J\mathrm i g^2}{96\sqrt2\,\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot b}\mathfrak c^C)(\partial_+{}^{\dot b}\mathfrak c^E).
\end{aligned}
$$

> **Holomorphic triangle. Cut on line 2.**

![Mark $K^{\rm hol}_\varepsilon(k_2)$ at the two $\mathfrak c\gamma\beta$ vertices. Dolbeault lines occupy $1,3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-hol-two.png)

The middle cut reverses determinant orientation.

$$
k_{1,+\dot b}^*k_{3,+}^{*\,\dot b}=-\frac{\tau_2}{\tau_{\rm tot}}p_{1,+\dot b}p_{2,+}{}^{\dot b}.
$$

$$
\begin{aligned}
&+\frac{J\mathrm i g^2}{\sqrt2}(t_C)^K{}_I(t_E)^J{}_K\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\
&\quad\times\int\frac{\mathrm d^4q}{(2\pi)^4}\,k_{1,+\dot b} k_{3,+}{}^{\dot b}\mathcal D_{\varepsilon,L}(k_1)\mathcal D_{\varepsilon,L}(k_3)\,\mathrm e^{-\varepsilon k_2^2}\\
&\xrightarrow{\varepsilon\to0^+}-\frac{J\mathrm i g^2}{96\sqrt2\,\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot b}\mathfrak c^C)(\partial_+{}^{\dot b}\mathfrak c^E).
\end{aligned}
$$

> **Holomorphic triangle. Cut on line 3.**

![Mark $K^{\rm hol}_\varepsilon(k_3)$ at the two $\mathfrak c\gamma\beta$ vertices. Dolbeault lines occupy $1,2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-hol-three.png)

The last cut leaves numerators 1 and 2 in order.

$$
k_{1,+\dot b}^*k_{2,+}^{*\,\dot b}=+\frac{\tau_3}{\tau_{\rm tot}}p_{1,+\dot b}p_{2,+}{}^{\dot b}.
$$

$$
\begin{aligned}
&-\frac{J\mathrm i g^2}{\sqrt2}(t_C)^K{}_I(t_E)^J{}_K\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\
&\quad\times\int\frac{\mathrm d^4q}{(2\pi)^4}\,k_{1,+\dot b} k_{2,+}{}^{\dot b}\mathcal D_{\varepsilon,L}(k_1)\mathcal D_{\varepsilon,L}(k_2)\,\mathrm e^{-\varepsilon k_3^2}\\
&\xrightarrow{\varepsilon\to0^+}-\frac{J\mathrm i g^2}{96\sqrt2\,\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot b}\mathfrak c^C)(\partial_+{}^{\dot b}\mathfrak c^E).
\end{aligned}
$$

> **Three cuts and reconstruction of the physical letter.**

$$
\begin{aligned}
\Theta_{\mathrm{split},I}{}^J&=-3\frac{J\mathrm i g^2}{96\sqrt2\,\pi^2}(t_C)^K{}_I(t_E)^J{}_K(\partial_{+\dot b}\mathfrak c^C)(\partial_+{}^{\dot b}\mathfrak c^E)\\
&=-J\frac{\mathrm i\sqrt2\,g^2}{64\pi^2}(t_C)^K{}_I(t_E)^J{}_K(\partial_{+\dot b}\mathfrak c^C)(\partial_+{}^{\dot b}\mathfrak c^E).
\end{aligned}
$$

The odd source gives $\Theta=-J\,s_1\mathcal O$. On the trace, $\partial_{+\dot b}\mathfrak c$ gives $-2\bar\lambda_{\dot b}$ in class of Proposition 2.12.

Operator, action and $(s_0\mathcal{O})_1^{\mathrm{CT}}$ poles for $s_0\mathcal{O}$ cancel the cut divergence [51, Lemma 3.7, Figure 3.3]. Their finite parts give (2.5).

At two loops subtract one-loop graphs on $s_1\mathcal{O}$ and $(s_1\mathcal{O})_1^{\mathrm{CT}}$ in the $s_n\mathcal{O}$ recursion [51, eq. 3.27].
