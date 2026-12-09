# 6 One loop on every pair of letters, second core example, and covariant completion

In split gauge the triangle determinant (5.21) leaves a simplex integral in $x_i = \tau_i/\tau_{\mathrm{tot}}$.

Compute $s_1$ on separated $\mathfrak{c}^A, \bar{\phi}_I, \hat{\psi}_+{}^I, \hat{f}_{++}{}_A$, including $(\mathfrak{c}, \hat{f}_{++})$ and the external gluons completing $\partial_{+\dot{a}}$ to $\nabla_{+\dot{a}}$.

## 6.1 The simplex and arbitrary holomorphic derivatives

Taylor expansion of $\mathcal{X}(x')\,\mathcal{Y}(x'')$ in $(x' - x, x'' - x)$ gives the derivative words $(\partial_{+\dot{c}_1}\cdots\mathcal{X})(\partial_{+\dot{d}_1}\cdots\mathcal{Y})$.

The cut line has the shortest proper time in its sector.

> **Lemma 6.1** (Simplex tiling and arbitrary holomorphic derivatives).

Let $\Delta_2 = \{x \in \mathbb{R}_{\ge 0}^3 : x_1 + x_2 + x_3 = 1\}$, parametrized by $R_1 := \{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\}$ through $(x_1, x_2, x_3) = (r_1, r_2, 1 - r_1 - r_2)$.

(1) Cutting $m$ leaves lines $a

$$
\sum_{\substack{m\in\{1,2,3\}\\\mathrm{cut\ lines}}}\int_{[1,\infty)^2}f\big(x(u,v)\big)\frac{\mathrm{d} u\,\mathrm{d} v}{(1+u+v)^3} = \int_{\Delta_2}f(x)\,\mathrm{d}^2x . \tag{6.1}
$$

(2) Every contact-free split triangle has holomorphic numerators $k_{+\dot{b}}$. Since $\delta^{\mu\nu}(\sigma_\mu)_{+\dot{f}_1}(\sigma_\nu)_{+\dot{f}_2} = -2\varepsilon_{++}\varepsilon_{\dot{f}_1\dot{f}_2} = 0$, Gaussian integration sets $q'_{+\dot{f}} \mapsto 0$. Every derivative order is finite, and the letters lie at

$$
\begin{gathered}x_1 = x' + r_1(x'' - x'),\qquad x_2 = x' + (r_1 + r_2)(x'' - x'),\\
  \int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\; r_1^a\, r_2^b\, (1 - r_1 - r_2)^c = \frac{a!\,b!\,c!}{(a + b + c + 2)!}.\end{gathered} \tag{6.2}
$$

> *Proof.*

From $x_m = \frac{1}{1+u+v}$, $x_a = \frac{u}{1+u+v}$, $x_b = \frac{v}{1+u+v}$, condition $u, v \ge 1$ means $x_m$ is minimal. The Jacobian $\frac{(1+u)(1+v) - uv}{(1+u+v)^4} = \frac{1}{(1+u+v)^3}$ gives sector area $\frac{1}{6}$, as in (5.19).

After (5.16), $\delta^{\mu\nu}$ contracts each holomorphic $q'$ pair to zero. Momenta $k_1^* = (1 - r_1)p_1 + (1 - r_1 - r_2)p_2$ and $-k_3^* = r_1p_1 + (r_1 + r_2)p_2$ yield the translations (6.2) and their Euler beta moments.

$$
k_1^* = \frac{(\tau_2+\tau_3)p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_2^* = \frac{-\tau_1p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_3^* = \frac{-\tau_1p_1 - (\tau_1+\tau_2)p_2}{\tau_{\mathrm{tot}}}. \tag{5.16}
$$

Antiholomorphic components of $\langle V_+V_-\rangle$, $\langle\lambda_-\bar{\lambda}\rangle$ and $\langle\psi_-\bar{\psi}\rangle$ in standard gauge allow $q'_{-\dot{b}}q'_+{}^{\dot{b}}$ on differentiated letters.

Component power poles in Lemma 3.8 cancel within each Lorentz sum. Three counterterms carry the derivative logs and satisfy (3.24) in Example 6.3.

## 6.2 The one-loop supercharge on all pairs

Project each gaugino by $\bar{\lambda}_{\dot{a}} \mapsto -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$ to read off the colour weight $w_\Gamma$.

The vertices and internal representations fix the tensor in each colour channel. Graph weights are independent of $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$.

> **Proposition 6.2** (The one-loop supercharge on all pairs of letters).

Let $\mathfrak{g}$ be compact, $\mathcal{R}$ finite-dimensional unitary and $(W, \overline{W})$ renormalizable.

In $Q^{\mathrm{GF}}_{\mathrm{std}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}}$ at fixed $L$ as $\varepsilon \to 0^+$, the separated-pair class of $s_1$ vanishes on $(\mathfrak{c},\mathfrak{c})$, $(\mathfrak{c},\bar{\phi})$, $(\bar{\phi},\mathfrak{c})$, $(\mathfrak{c},\hat{\psi}_+)$, $(\hat{\psi}_+,\mathfrak{c})$, $(\bar{\phi},\bar{\phi})$. The remaining pairs give

The scalar–fermion pair emits a differentiated ghost at each output.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{\psi}_+{}^I(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}\tag{6.3}
$$

Exchange the ghost and curvature inputs, keeping the order of both colour tensors.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^A{}_{FC}C^F{}_{BE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2\,C^F{}_{AC}C^B{}_{FE}\,(\partial_{+\dot{a}}\mathfrak{c}^C|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

For a scalar and a curvature, contract the generator on the scalar leg first.

$$
\begin{aligned}
s_1\big[\bar{\phi}_I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^L{}_I(t_B)^K{}_L\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\bar{\phi}_J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad + 4g^2(t_A)^K{}_L(t_E)^L{}_J\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big),  
\end{aligned}
$$

For the matter fermion and curvature, the conjugate Yukawa vertex also contributes.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-4g^2(t_E)^I{}_L(t_B)^L{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad + 4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad + 4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), \\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K|_{x_2}) \\
&\quad - 4g^2(t_A)^L{}_K(t_E)^J{}_L\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2}) \\
&\quad - 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2})\Big), 
\end{aligned}
$$

With two matter fermions the conjugate Yukawa vertex supplies both orderings.

$$
\begin{aligned}
s_1\big[\hat{\psi}_+{}^I(x')\,\hat{\psi}_+{}^J(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_K|_{x_2}) \\
&\quad - 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^E|_{x_2})\Big), 
\end{aligned}
$$

Two curvature inputs give the gauge and matter contributions on the same colour slots.

$$
\begin{aligned}
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{1}{32\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\,\Big(4g^2 C^E{}_{AF}C^F{}_{BG}\,(\partial_{+\dot{a}}\hat{f}_{++}{}_E|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^G|_{x_2}) \\
&\quad - 4g^2 C^F{}_{AE}C^G{}_{BF}\,(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G|_{x_2}) \\
&\quad - 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\,(\partial_{+\dot{a}}\hat{\psi}_+{}^K|_{x_1})(\partial_+{}^{\dot{a}}\bar{\phi}_L|_{x_2}) \\
&\quad + 8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\,(\partial_{+\dot{a}}\bar{\phi}_K|_{x_1})(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L|_{x_2})\Big).
\end{aligned}
$$

the same in both gauges and at every point of the families (4.21)–(4.22).

Each graph lacks $1/\varepsilon$ and $\log(L/\varepsilon)$. In each gauge and colour channel $\sum_{\substack{\Gamma\\\mathrm{graphs}}} w_\Gamma = 1$ (Table 6.1). Split weights are rational. Standard-gauge $\log\frac{3}{2}$ terms cancel. All $\log\frac{3}{2}$ in the raw difference $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})U_{\mathcal{X}\mathcal{Y}}$ lie in the local $U_{\mathcal{X}\mathcal{Y}}$. Contributions from $W$, mass and linear vertices vanish. Quadratic $f_{++}$ bubbles vanish before integration.

Every gaugino pair follows through $\bar{\lambda}_{\dot{a}}{}^A = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^A - \frac{1}{2}(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})V_{+\dot{a}}{}^A$.

> *Proof.*

In $Q^{\mathrm{GF}}_{\mathrm{split}}$ multiply (5.21) by $1, \frac{1}{3}, \frac{2}{3}$ (Tables 4.2, 4.4). Each cut has area $\frac{1}{6}$ (Lemma 6.1). Together they tile $R_1$.

In the variations (4.7), contract $\mathfrak{c}$ with $\hat{f}_{++}$ or $\bar{\phi}$ with $\hat{\psi}_+$ at the cut. The component-action signs give the tensors of (6.3). Variations without conjugate letters give zero.

$$
\begin{aligned}
(s_{\mathrm{BRST}} + Q_-)\hat{\psi}_+{}^I &= -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\hat{\psi}_+{}^J - \mathrm{i}\sqrt{2}\,\partial^I\overline{W}(\bar{\phi}),\\
(s_{\mathrm{BRST}} + Q_-)\hat{f}_{++}{}^A &= +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C - 2\sqrt{2}\,g\,\kappa^{AB}\bar{\phi}_J(t_B)^J{}_I\hat{\psi}_+{}^I,
\end{aligned} \tag{4.7}
$$

In $Q^{\mathrm{GF}}_{\mathrm{std}}$, (5.19) weights the two output momenta by $\frac{1}{6}$ and $\frac{1}{12} \mp \frac{1}{2}\log\frac{3}{2}$ (Proposition 5.2, Step 4). Projection $\pi$ gives the same class.

The table of every pair and standard-gauge record tabulate open colour, gaugino outputs and differentiated inputs, derived in the one-loop chapter.

Each ordered tensor in (6.3) matches Paper I’s dimensional-regularization kernel [26], Theorem 6.4.

Its coincident glueball contraction, after the covariant completion of Subsection 6.4, is

$$
Q_1\big(\kappa_{AB}f_{++}{}^A f_{++}{}^B\big) = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}f_{++}{}^A\big)\bar{\lambda}^{\dot{a}B} - \frac{\mathrm{i}\sqrt{2}\,g^2 C_2(\mathcal{R})}{4\pi^2}\,\big(\nabla_{+\dot{a}}\psi_+{}^I\big)\big(\nabla_+{}^{\dot{a}}\bar{\phi}_I\big), \tag{6.4}
$$

with $C_2(\mathcal{R}) = \kappa^{AB}t_At_B$ on each irreducible summand.

Table 6.1 gives the projected weight of each graph in each gauge.

<table><tr><th>pair</th><th>outputs $I_1\,|\,I_2$</th><th>class weights $w_\Gamma$ of the graphs of $Q^{\mathrm{GF}}_{\mathrm{std}}$</th><th>class weights of the graphs of $Q^{\mathrm{GF}}_{\mathrm{split}}$</th></tr><tr><td>$(\bar{\phi},\hat{\psi}_+)$</td><td>$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>zero class ($W\overline{W}$)</td><td>$0$</td><td>–</td></tr><tr><td>$(\hat{\psi}_+,\bar{\phi})$</td><td>zero class ($W\overline{W}$)</td><td>$0$</td><td>–</td></tr><tr><td></td><td>$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\mathfrak{c},\hat{f}_{++})$</td><td>$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}+\tfrac{3}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}-\tfrac{3}{2}\log\tfrac{3}{2}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\hat{f}_{++},\mathfrak{c})$</td><td>$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}+\tfrac{3}{2}\log\tfrac{3}{2}$, $-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}-\tfrac{3}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\bar{\phi},\hat{f}_{++})$</td><td>$\partial\mathfrak{c}\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\bar{\phi}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}+\tfrac{3}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}-\tfrac{3}{2}\log\tfrac{3}{2}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td></td><td>zero class ($gW$)</td><td>$0$</td><td>–</td></tr><tr><td>$(\hat{f}_{++},\bar{\phi})$</td><td>$\partial\mathfrak{c}\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}+\tfrac{3}{2}\log\tfrac{3}{2}$, $-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}-\tfrac{3}{2}\log\tfrac{3}{2}$, $\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{4}-\tfrac{1}{2}\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td></td><td>zero class ($gW$)</td><td>$0$</td><td>–</td></tr><tr><td></td><td>$\partial\bar{\phi}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\hat{\psi}_+,\hat{f}_{++})$</td><td>$\partial\bar{\phi}\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\hat{\psi}_+\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td></td><td>$\partial\mathfrak{c}\,|\,\partial\hat{\psi}_+$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\hat{f}_{++},\hat{\psi}_+)$</td><td>$\partial\mathfrak{c}\,|\,\partial\hat{\psi}_+$</td><td>$\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\hat{\psi}_+\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\bar{\phi}\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\hat{\psi}_+,\hat{\psi}_+)$</td><td>$\partial\bar{\phi}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\mathfrak{c}\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td>$(\bar{\phi},\bar{\phi})$</td><td>zero class ($gW$)</td><td>$0$, $0$, $0$, $0$</td><td>–</td></tr><tr><td>$(\hat{f}_{++},\hat{f}_{++})$</td><td>$\partial\mathfrak{c}\,|\,\partial\hat{f}_{++}$</td><td>$\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td></td><td>zero class ($g^2$)</td><td>$0$, $0$, $0$, $0$, $0$, $0$</td><td>$0$, $0$, $0$, $0$, $0$, $0$</td></tr><tr><td></td><td>$\partial\hat{\psi}_+\,|\,\partial\bar{\phi}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{2}{9}$, $\tfrac{1}{9}$</td></tr><tr><td></td><td>$\partial\hat{f}_{++}\,|\,\partial\mathfrak{c}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{6}+\log\tfrac{3}{2}$, $\tfrac{1}{6}-\log\tfrac{3}{2}$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr><tr><td></td><td>$\partial\bar{\phi}\,|\,\partial\hat{\psi}_+$</td><td>$\tfrac{1}{3}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td><td>$\tfrac{2}{9}$, $\tfrac{1}{9}$, $\tfrac{1}{3}$, $\tfrac{1}{3}$</td></tr></table>

**Table 6.1.**

After output projection $\bar{\lambda}_{\dot{a}} \mapsto -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$, $w_\Gamma$ multiplies its ordered tensor in (6.3). Each gauge and colour channel sums to $1$.

Order-$W\overline{W}$ or order-$gW$ graphs emitting $F$ are $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})$-exact. The indicated $(\hat{f}_{++},\hat{f}_{++})$ graphs also have zero class.

The table of every pair also gives the local transport primitives.

The triangle has ordered corners $\mathcal O(k_1,-k_3)$, $I_1(-k_1,k_2,p_1)$ and $I_2(-k_2,k_3,p_2)$, with $k_1=q$, $k_2=q-p_1$, $k_3=q-p_1-p_2$.

In $\langle\ ,\ \rangle$ the fields label the oriented endpoints. Crimson double lines mark cuts. Commas list alternative external components.

Contract both cubic vertices of $-S_{\rm int}$ with the cut $\check K_\varepsilon(k_m)=\exp(-\varepsilon k_m^2)-1$ and two propagators $\mathcal D_{\varepsilon,L}(k_j)$. Gaussian contraction gives numerator $N_\Gamma|_{\tau_m}$.

$$
\begin{aligned}\mathcal A(\Gamma)&=\frac1{16\pi^2}\int_1^\infty\!\mathrm du\int_1^\infty\!\mathrm dv\left[\frac{N_\Gamma|_{\tau_m=\varepsilon}}{(1+u+v)^2}-\frac{N_\Gamma|_{\tau_m=0}}{(u+v)^2}\right],\\
\int_1^\infty\!\mathrm du\int_1^\infty\!\frac{\mathrm dv}{(1+u+v)^3}&=\frac16,\qquad \int_{R_1}\mathrm dr_1\,\mathrm dr_2=\frac12.\end{aligned}
$$

Project at $x^{\prime}=x^{\prime\prime}$ with undifferentiated inputs. The matrix units fix the component numerator. Contract the general vertex tensors for the open-colour output in (6.3).

Project both outputs by $\pi$ using $\pi\bar\lambda_{\dot a}=-\partial_{+\dot a}\mathfrak c/2$ and $\pi F=0$. Weight $w_\Gamma$ multiplies its ordered tensor in (6.3), including $1/(64\pi^2)$.

> In adjoint $\mathfrak{gl}(2)$ with basis $E_{ij}$, insert $E_{11},E_{22}$ and emit $E_{12},E_{21}$ in vertex order. Use $W=y\,\mathrm{tr}(\phi^3)/3$, $\overline W=\bar y\,\mathrm{tr}(\bar\phi^3)/3$. The shift $\Phi^\ddagger\mapsto\Phi^\ddagger+\delta_l\Psi/\delta\Phi$ gives the antighost vertices (§4.2). The component table inserts $\psi_++\mathrm i\sqrt2\,\bar F^\ddagger$ where the manuscript uses $\psi_+-\mathrm i\sqrt2\,\bar F^\ddagger$. Relative to the ghost, component $\bar\lambda$ reverses the manuscript sign and projects to $+(k_j)_{+\dot a}\mathfrak c/2$.

$$
-\tfrac{1}{\hbar}S_{\mathrm{int}}(\xi_0) = \sum_{\substack{n=3,4\\\mathrm{valences}}}\frac{1}{\hbar\,n!}\int V_{\Lambda_1\cdots\Lambda_n}\Phi^{\Lambda_1}\cdots\Phi^{\Lambda_n}, \tag{4.16}
$$

With $(k_j)_{a\dot b}=\mathrm i(\sigma^\mu)_{a\dot b}(k_j)_\mu$ (Table 4.1), component $(\sigma^\mu)_{a\dot b}(k_j)_\mu$ gives $-\mathrm i(k_j)_{a\dot b}$. Couplings follow $\nabla_\mu=\partial_\mu-\mathrm i g V_\mu$ (Appendix A).

Match internal components of the insertion, two vertices and three oriented lines. Multiply their entries and Wick sign, then sum the matches. The integral supplies the scalar heat factors. For odd $J\mathcal O$, keep $J$ on the left, giving $s_1\mathcal O=-\mathrm{coeff}_{J}(s_1(J\mathcal O))$.

For $w_\Gamma$ divide the projected standard-gauge component by its full split-channel coefficient. At $(\sigma^\mu)_{+\dot a}p_{1\mu}=(1,0)_{\dot a}$, $(\sigma^\mu)_{+\dot a}p_{2\mu}=(0,1)_{\dot a}$, $(\sigma^\mu)_{-\dot a}p_{j\mu}=0$ the common coupling cancels.

For separated or differentiated inputs, apply the cut-sector moments of §6.1 to the open-component polynomials.

For $(\mathfrak c,\mathfrak c),(\mathfrak c,\bar\phi),(\bar\phi,\mathfrak c),(\mathfrak c,\hat\psi_+),(\hat\psi_+,\mathfrak c)$ no allowed cubic field–antifield pairing closes a two-output triangle. All five amplitudes vanish in both gauges.

Ordered inputs $(\bar{\phi},\,\hat{\psi}_+)$, $(\hat{\psi}_+,\,\bar{\phi})$, $(\mathfrak{c},\,\hat{f}_{++})$, $(\hat{f}_{++},\,\mathfrak{c})$, $(\bar{\phi},\,\hat{f}_{++})$, $(\hat{f}_{++},\,\bar{\phi})$, $(\hat{\psi}_+,\,\hat{f}_{++})$, $(\hat{f}_{++},\,\hat{\psi}_+)$, $(\hat{\psi}_+,\,\hat{\psi}_+)$, $(\bar{\phi},\,\bar{\phi})$, $(\hat{f}_{++},\,\hat{f}_{++})$.

### $(\bar{\phi},\,\hat{\psi}_+)$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}$ ($g^2$), cut $k_1$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{12}}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi}$ ($g^2$), cut $k_2$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi^\ddagger,\,\phi)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{24} -  \frac{\sqrt{2} \mathrm{i}}{4}\log\!\frac32}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{3})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{24} + \frac{\sqrt{2} \mathrm{i}}{4}\log\!\frac32}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F}}$ ($W\overline{W}$), cut $k_3$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar F,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i y \bar y\,F(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}$ ($g^2$), cut $k_3$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{12}}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}$ ($g^2$), cut $k_1$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\bar\phi,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\bar\phi,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}}$ ($g^2$), cut $k_3$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\bar F,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}$ ($g^2$), cut $k_3$. Open-colour integral.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{6}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

### $(\hat{\psi}_+,\,\bar{\phi})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F}}$ ($W\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar\phi,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i y \bar y\,\bar\phi(p_1)\,F(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{2})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} (k_{2})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{12}}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi^\ddagger,\,\phi,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi,\,\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{24} -  \frac{\sqrt{2} \mathrm{i}}{4}\log\!\frac32}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{24} + \frac{\sqrt{2} \mathrm{i}}{4}\log\!\frac32}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} (k_{1})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{12}}{- \frac{\sqrt{2} \mathrm{i}}{4}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar F^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{6}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-g-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar\phi)$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[\mathrm{i}\sqrt{2}\,g^2(t_C)^I{}_K(t_E)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\mathfrak{c},\,\hat{f}_{++})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c^\ddagger,\,\mathfrak c,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c^\ddagger)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,D,\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D^\ddagger,\,V_0,\,\bar\lambda_{\dot +})$, $(D^\ddagger,\,V_2,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(D^\ddagger,\,V_1,\,\bar\lambda_{\dot -})$, $(D^\ddagger,\,V_3,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(D,\,D^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} (k_{3})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +\mathrm i g^{2} (k_{3})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,D,\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(D,\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(D,\,V_1)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(D,\,V_2)$</td><td>$- \frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(D,\,V_3)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,D,\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(D,\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(D,\,V_1)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(D,\,V_2)$</td><td>$- \frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(D,\,V_3)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} (k_{2})_{+\dot -}\,\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - \mathrm i g^{2} (k_{2})_{+\dot +}\,\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\mathfrak c,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} + \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}+\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}+\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$2 \mathrm i g^{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- 2 \mathrm i g^{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} -  \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}-\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}-\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{12}-\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{12}\right)\\&\qquad{}+\left(\tfrac{1}{2}-\tfrac{1}{2}+\tfrac{1}{2}-\tfrac{1}{2}+\tfrac{3}{2}-\tfrac{3}{2}\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\mathfrak{c}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\mathfrak c^\ddagger,\,\mathfrak c,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\mathfrak c,\,\mathfrak c^\ddagger)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{1})_{+\dot +}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-c-b-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{1})_{+\dot +}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^A{}_{FC}C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\hat{f}_{++},\,\mathfrak{c})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,D}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\mathfrak c)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,D)$</td><td>$\frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,D)$</td><td>$\frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\mathfrak c)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} + \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}+\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}+\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,D}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,D)$</td><td>$\frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,D)$</td><td>$\frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad - \mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$2 \mathrm i g^{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- 2 \mathrm i g^{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} -  \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}-\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}-\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},D^\ddagger\,D}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\mathfrak c)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,D^\ddagger,\,\bar\lambda_{\dot +})$, $(V_2,\,D^\ddagger,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,D^\ddagger,\,\bar\lambda_{\dot -})$, $(V_3,\,D^\ddagger,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(D^\ddagger,\,D)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},D^\ddagger\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} (k_{1})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)\\
&\quad +\mathrm i g^{2} (k_{1})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\mathfrak c)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\mathfrak c)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\mathfrak c^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\mathfrak c^\ddagger,\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{12}+\tfrac{1}{4}-\tfrac{1}{12}+\tfrac{1}{12}+\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{3}\right)\\&\qquad{}+\left(\tfrac{1}{2}+\tfrac{3}{2}-\tfrac{1}{2}-\tfrac{3}{2}+\tfrac{1}{2}-\tfrac{1}{2}\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{3})_{+\dot +}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{3})_{+\dot +}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-c-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\mathfrak c^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\mathfrak c^\ddagger,\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2\,C^F{}_{AC}C^B{}_{FE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\bar{\phi},\,\hat{f}_{++})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\bar{\phi}\,\phi}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\bar{\phi}\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{6}}{- \frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\mathfrak{c}\,\mathfrak{c}'}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\mathfrak c,\,\bar\phi)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\mathfrak{c}\,\mathfrak{c}'};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\bar\phi(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,D,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D^\ddagger,\,V_0,\,\bar\lambda_{\dot +})$, $(D^\ddagger,\,V_2,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(D^\ddagger,\,V_1,\,\bar\lambda_{\dot -})$, $(D^\ddagger,\,V_3,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(D,\,D^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} (k_{3})_{+\dot -}\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - \mathrm i g^{2} (k_{3})_{+\dot +}\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\phi(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi^\ddagger,\,\phi)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{12} -  \frac{\mathrm{i}}{2}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$, $(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 \mathrm i g^{2} (k_{3})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad +2 \mathrm i g^{2} (k_{3})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{12} + \frac{\mathrm{i}}{2}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,D,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(D,\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(D,\,V_1)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(D,\,V_2)$</td><td>$- \frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(D,\,V_3)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,D,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(D,\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(D,\,V_1)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(D,\,V_2)$</td><td>$- \frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(D,\,V_3)$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +\mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} -  \frac{\mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\phi(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{8} + \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{4}+\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}+\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(2 (k_{1})_{+\dot -} - (k_{2})_{+\dot -}\big)\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - \mathrm i g^{2} \big(2 (k_{1})_{+\dot +} - (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} -  \frac{3 \mathrm{i}}{4}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{12}-\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}-\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\phi\,\bar{\phi}}$ ($gW$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\lambda_{-},\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\phi,\,\lambda_{-},\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\phi\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad 2 \mathrm i g y\,F(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\sqrt{2} g y\,F(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-g0-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad 2 \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad - 2 \mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{6}}{- \frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{12}-\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{12}\right)\\&\qquad{}+\left(\tfrac{1}{2}-\tfrac{1}{2}+\tfrac{1}{2}-\tfrac{1}{2}+\tfrac{3}{2}-\tfrac{3}{2}\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\bar{\phi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\bar{\phi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\mathfrak{c}\,V^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\mathfrak c,\,\bar\phi)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\mathfrak{c}\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;V\,\lambda_-^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;V\,\lambda_-^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^K{}_I C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\bar{F}^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\lambda_{-},\,\bar\phi)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\bar{F}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{2 \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-b-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[-4g^2(t_E)^L{}_I(t_B)^K{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\hat{f}_{++},\,\bar{\phi})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,D}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\phi,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,D)$</td><td>$\frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,D)$</td><td>$\frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} -  \frac{\mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,\bar\phi(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} + (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{8} -  \frac{3 \mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{4}+\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}+\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,D}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\phi,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,D)$</td><td>$\frac{(k_{2})_{+\dot +} + (k_{2})_{-\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,D)$</td><td>$\frac{(k_{2})_{+\dot -} - (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,D)$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad - \mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{24} + \frac{\mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(-\frac{1}{12}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- 2 (k_{3})_{+\dot -} + (k_{2})_{+\dot -}\big)\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad - \mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} + (k_{2})_{+\dot +}\big)\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} + \frac{3 \mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{12}-\frac{3}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}-\frac{3}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\phi}$ ($gW$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\phi,\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\phi,\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 \mathrm i g y\,\bar F^\ddagger(p_1)\,F(p_2)\\
&\quad +\sqrt{2} g y\,\psi_{+}(p_1)\,F(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 \mathrm i g^{2} (k_{2})_{+\dot -}\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +2 \mathrm i g^{2} (k_{2})_{+\dot +}\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},D^\ddagger\,D}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,D^\ddagger,\,\bar\lambda_{\dot +})$, $(V_2,\,D^\ddagger,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,D^\ddagger,\,\bar\lambda_{\dot -})$, $(V_3,\,D^\ddagger,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(D,\,\phi,\,\bar\phi)$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(D^\ddagger,\,D)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},D^\ddagger\,D};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} (k_{1})_{+\dot -}\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad +\mathrm i g^{2} (k_{1})_{+\dot +}\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{24} -  \frac{\mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{12}+\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{12}+\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,\bar\phi(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} + (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{8} + \frac{\mathrm{i}}{4}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{4}-\frac{1}{2}\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{4}-\frac{1}{2}\log\frac{3}{2}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi^\ddagger,\,\phi,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi,\,\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{12} + \frac{\mathrm{i}}{2}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 \mathrm i g^{2} (k_{1})_{+\dot -}\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad - 2 \mathrm i g^{2} (k_{1})_{+\dot +}\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{12} -  \frac{\mathrm{i}}{2}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\mathfrak{c}'\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\bar\phi^\ddagger,\,\bar\phi)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\mathfrak{c}'\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar\phi(p_2)$</td><td>$\frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{6}}{- \frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\phi\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-g0-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar\phi)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar\phi)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar\phi)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar\phi)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi};\phi\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{12}+\tfrac{1}{4}-\tfrac{1}{12}+\tfrac{1}{12}+\tfrac{1}{12}+\tfrac{1}{4}+\tfrac{1}{3}\right)\\&\qquad{}+\left(\tfrac{1}{2}+\tfrac{3}{2}-\tfrac{1}{2}-\tfrac{3}{2}+\tfrac{1}{2}-\tfrac{1}{2}\right)\log\frac32=1.\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{F}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar F^\ddagger,\,\bar\phi)$</td><td>$2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{F}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{2 \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\lambda_-^\ddagger\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\lambda_-^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$, $(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};V^\ddagger\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\bar\phi^\ddagger,\,\bar\phi)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};V^\ddagger\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4\mathrm{i} g^2 C^F{}_{AE}(t_F)^K{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\bar{\psi}^\ddagger\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-g-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi};\bar{\psi}^\ddagger\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2(t_A)^K{}_L(t_E)^L{}_J\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\hat{\psi}_+,\,\hat{f}_{++})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\bar{\phi}\,\phi}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,V_0)$</td><td>$\frac{\sqrt{2} \mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_1)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_2)$</td><td>$- \frac{\sqrt{2} \mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_3)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar\phi,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\bar{\phi}\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2}}{6}}{- \frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\mathfrak{c}\,\mathfrak{c}'}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,V_0)$</td><td>$\frac{\sqrt{2} \mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_1)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_2)$</td><td>$- \frac{\sqrt{2} \mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,V_3)$</td><td>$- \frac{\sqrt{2} (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\mathfrak c,\,\bar F^\ddagger)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\mathfrak{c}\,\mathfrak{c}'};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \sqrt{2} g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\sqrt{2} g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\bar F^\ddagger(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{3}}{\frac{3 \mathrm{i}}{2}}=\frac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\mathfrak{c}\,\mathfrak{c}'}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\mathfrak c,\,\psi_{+})$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\mathfrak{c}\,\mathfrak{c}'};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\psi_{+}(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$, $(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2}}{6}}{- \frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\psi_{+},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{4} + \frac{3 \mathrm{i}}{2}\log\!\frac32}{\frac{3 \mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$2 \sqrt{2} g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- 2 \sqrt{2} g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{4} -  \frac{3 \mathrm{i}}{2}\log\!\frac32}{\frac{3 \mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\phi\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\lambda_{-},\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\phi,\,\lambda_{-},\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\phi\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$- 2 \sqrt{2} g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\psi_{+}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$2 \sqrt{2} g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\psi_{+}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-g0-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \sqrt{2} g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2}}{6}}{- \frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

Sum scalar–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum matter fermion–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\hat{\psi}_+\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

Sum ghost–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{F}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar F^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{F}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{2 \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\frac{2 \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\phi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar\phi,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\phi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\mathfrak{c}\,V^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\mathfrak c,\,\bar F^\ddagger)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\mathfrak{c}\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\mathfrak{c}\,V^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\mathfrak c,\,\psi_{+})$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\mathfrak{c}\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;V\,\lambda_-^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;V\,\lambda_-^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2(t_F)^I{}_K C^F{}_{BE}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\bar{F}^\ddagger}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\lambda_{-},\,\bar\phi)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\bar{F}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{2 \sqrt{2} g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{\sqrt{2} g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4\sqrt{2}\,g\,\overline{W}^{IKM}(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}^\ddagger\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-b-gs-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\lambda^{\ddagger -})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\lambda_{-},\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\phi,\,\lambda_{-},\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\psi}^\ddagger\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-4g^2(t_E)^I{}_L(t_B)^L{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

Sum ghost–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum scalar–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

Sum matter fermion–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\hat{\psi}_+\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

### $(\hat{f}_{++},\,\hat{\psi}_+)$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{4} + \frac{3 \mathrm{i}}{2}\log\!\frac32}{\frac{3 \mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$2 \sqrt{2} g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\psi_{+}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$- 2 \sqrt{2} g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\psi_{+}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{4} -  \frac{3 \mathrm{i}}{2}\log\!\frac32}{\frac{3 \mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\phi}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\phi,\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\phi,\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- 2 \sqrt{2} g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar F^\ddagger(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$2 \sqrt{2} g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\psi_{+}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2}}{6}}{\frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2}}{6}}{\frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\mathfrak{c}'\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar F^\ddagger)$</td><td>$- \frac{\sqrt{2} \mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar F^\ddagger)$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} \mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\bar F,\,\bar F^\ddagger)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\mathfrak{c}'\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$- \sqrt{2} g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\bar F^\ddagger(p_2)$</td><td>$\sqrt{2} g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\bar F^\ddagger(p_2)$</td><td>$- \frac{\sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{3}}{\frac{3 \mathrm{i}}{2}}=\frac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\mathfrak{c}'\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\psi^{\ddagger +},\,\psi_{+})$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\mathfrak{c}'\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\psi_{+}(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\psi_{+}(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\psi_{+}(p_2)$</td><td>$\frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\phi\,\bar{\phi}}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\bar F^\ddagger)$</td><td>$- \frac{\sqrt{2} \mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\bar F^\ddagger)$</td><td>$- \frac{\sqrt{2} (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} \mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar F,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{F};\phi\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2}}{6}}{\frac{\sqrt{2}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-g0-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\psi_{+})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\psi_{+})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\psi_{+})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{2}}{\frac{3 \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum ghost–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

Sum matter fermion–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\hat{\psi}_+\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum scalar–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{F}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar F^\ddagger,\,\bar\phi)$</td><td>$2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{F}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{2 \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\phi,\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\phi,\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\bar{\phi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\lambda_-^\ddagger\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\lambda_-^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad \sqrt{2} g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};V^\ddagger\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\bar F,\,\bar F^\ddagger)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};V^\ddagger\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar F^\ddagger(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;V^\ddagger\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\psi^{\ddagger +},\,\psi_{+})$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;V^\ddagger\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[4\mathrm{i} g^2 C^F{}_{AE}(t_F)^J{}_K\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\psi}\,\bar{F}^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\bar F,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\psi}\,\bar{F}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{2 \sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\frac{2 \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{\sqrt{2} g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar F^\ddagger(p_1)\,\mathfrak c(p_2)\\
&\quad +\frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\psi_{+}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[- 4g^2(t_A)^L{}_K(t_E)^J{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\psi}^\ddagger\,\bar{\phi}}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-be-gs-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar F,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F};\bar{\psi}^\ddagger\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \sqrt{2} g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4\sqrt{2}\,g\,(t_A)^K{}_M\overline{W}^{MJL}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

Sum scalar–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum matter fermion–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\hat{\psi}_+\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

Sum ghost–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

### $(\hat{\psi}_+,\,\hat{\psi}_+)$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\bar{F}}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar\phi,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\bar\psi_{\dot +},\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\phi,\,\bar\psi_{\dot -},\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 g (k_{3})_{+\dot -} \bar y\,\bar\phi(p_1)\,\bar\lambda_{\dot +}(p_2)\\
&\quad +2 g (k_{3})_{+\dot +} \bar y\,\bar\phi(p_1)\,\bar\lambda_{\dot -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\psi_+}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot -}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{3})_{+\dot +}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\bar{F}}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\phi,\,\bar\lambda_{\dot -})$</td><td>$\sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\phi,\,\bar\lambda_{\dot +})$</td><td>$- \sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar F,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\bar{F}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - 2 g (k_{1})_{+\dot -} \bar y\,\bar\lambda_{\dot +}(p_1)\,\bar\phi(p_2)\\
&\quad +2 g (k_{1})_{+\dot +} \bar y\,\bar\lambda_{\dot -}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\psi_+}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{1})_{+\dot -}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{1})_{+\dot +}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{1}{6}}{- \frac{1}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\bar{F};\bar{F}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar F^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\bar{F};\bar{F}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{2 g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\bar{F};\bar{\phi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar F,\,\bar\phi,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar F^\ddagger,\,\bar F)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\bar{F};\bar{\phi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\psi_+}$ ($g\overline{W}$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\psi_{+},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\psi^{\ddagger +},\,\psi_{+},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\psi_{+},\,\psi^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{g \bar y \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\psi_{+},\,\bar F^\ddagger)$, $(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +},\,\mathfrak c)$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g\overline{W}$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\psi_{+},\,\bar F^\ddagger)$, $(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$, $(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{3})_{+\dot +}}{3}</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g \bar y \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\bar{F};\bar{\psi}\,\bar{F}^\ddagger}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\bar F,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\bar{F};\bar{\psi}\,\bar{F}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{2 g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\psi_+}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\psi_{+})$</td><td>$1</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\psi_{+})$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi_{\dot +},\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,\bar\psi_{\dot -},\,\bar\phi)$</td><td>$- \bar y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\psi^{\ddagger +},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\psi^{\ddagger +},\,\psi_{+})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - \frac{g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[- 2\mathrm{i} g\,\overline{W}^{IKM}(t_E)^J{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\bar{F};\bar{\psi}^\ddagger\,\bar{\phi}}$ ($g\overline{W}$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-be-be-gs-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\psi_{+},\,\bar F^\ddagger)$</td><td>$\sqrt{2} \mathrm i</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar F^\ddagger)$</td><td>$-2</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +},\,\mathfrak c)$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar F,\,\bar\phi)$</td><td>$\bar y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot -}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{1})_{+\dot -}}{3}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar F,\,\bar F^\ddagger)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$+1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\bar{F};\bar{\psi}^\ddagger\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - g \bar y \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[-2\mathrm{i} g\,(t_E)^I{}_M\overline{W}^{MJK}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\bar{\phi}_K).
\end{aligned}
$$

Sum ghost–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum scalar–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

### $(\bar{\phi},\,\bar{\phi})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\bar{\phi}}$ ($gW$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-g-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - g y\,\mathfrak c(p_1)\,F(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger}$ ($gW$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-g-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi^\ddagger,\,\phi,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi,\,\phi^\ddagger)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi\,\phi^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g y\,F(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi}$ ($gW$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-g-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi^\ddagger,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\phi^\ddagger,\,\phi)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi^\ddagger\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad g y\,\mathfrak c(p_1)\,F(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\bar{\phi}}$ ($gW$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-g-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\bar\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\phi,\,\phi,\,F)$</td><td>$y</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\bar\phi^\ddagger,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\bar\phi^\ddagger,\,\bar\phi)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - g y\,F(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\pi F &= \pi(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})P_{\mathrm{ac},0}F=0,\\
\pi\mathcal A(\Gamma)&=0,\qquad w_\Gamma=0.
\end{aligned}
$$

$$
\sum_{\substack{\Gamma\\\mathrm{standard\ cuts}}}\pi\mathcal A(\Gamma)=0+0+0+0=0.
$$

In split gauge $P_{\phi\bar\phi}^{\mathrm{split}}=0$ removes the scalar line at $W$, giving zero.

### $(\hat{f}_{++},\,\hat{f}_{++})$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',V;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{12} -  \frac{\mathrm{i}}{2}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',V;\mathfrak{c}\,\mathfrak{c}'}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,\mathfrak c,\,V_0)$, $(V^{1\ddagger},\,\mathfrak c,\,V_1)$, $(V^{2\ddagger},\,\mathfrak c,\,V_2)$, $(V^{3\ddagger},\,\mathfrak c,\,V_3)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',V;\mathfrak{c}\,\mathfrak{c}'};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{1})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} (k_{1})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{1})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} (k_{1})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;V\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,V_0,\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_1,\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_2,\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,V_3,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} \big(- 2 (k_{3})_{+\dot -} + (k_{2})_{+\dot -}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} - (k_{3})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} - (k_{3})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} \big(- 2 (k_{3})_{+\dot -} + (k_{2})_{+\dot -}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} \big(- 2 (k_{3})_{+\dot +} + (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} \big(- 2 (k_{3})_{+\dot +} + (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{12} + \frac{\mathrm{i}}{2}\log\!\frac32}{- \frac{\mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\bar{\phi}\,\phi}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\phi,\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\phi,\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\phi,\,V_0,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_1,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_2,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\phi,\,V_3,\,\bar\phi)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\phi)$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\bar{\phi}\,\phi};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2} \mathrm{i}}{2}}{\frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\mathfrak{c}\,\mathfrak{c}'}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c',\,V_0,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_0,\,\bar\lambda_{\dot +})$, $(\mathfrak c',\,V_2,\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_1,\,\bar\lambda_{\dot -})$, $(\mathfrak c',\,V_3,\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(\mathfrak c',\,V_2,\,\mathfrak c)$</td><td>$\frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\mathfrak c',\,V_3,\,\mathfrak c)$</td><td>$\frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,\mathfrak c')$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\mathfrak{c}\,\mathfrak{c}'};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot -}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot +}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\bar{\lambda}\,\lambda_+}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\lambda_{\dot -},\,V_0)$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot -},\,V_3)$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot +},\,V_1)$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot +},\,V_2)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda_{+},\,V_0,\,\bar\lambda_{\dot +})$, $(\lambda_{+},\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{+},\,V_1,\,\bar\lambda_{\dot -})$, $(\lambda_{+},\,V_3,\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\lambda_{\dot -},\,\lambda_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,\lambda_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\bar{\lambda}\,\lambda_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot -} (k_{2})_{+\dot -}$</td></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot +} (k_{2})_{+\dot -}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- g^{2} (k_{3})_{+\dot -} (k_{2})_{+\dot +}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$g^{2} (k_{3})_{+\dot +} (k_{2})_{+\dot +}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\mathrm i g^{2} (k_{3})_{+\dot -} (k_{2})_{+\dot +}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \mathrm i g^{2} (k_{3})_{+\dot +} (k_{2})_{+\dot +}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$g^{2} (k_{3})_{+\dot -} (k_{2})_{+\dot -}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- g^{2} (k_{3})_{+\dot +} (k_{2})_{+\dot -}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}',\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{2}}{- \frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{6}}{\frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$- \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{6}}{- \frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\lambda_+\,\lambda_+^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\lambda_{+},\,\bar\lambda_{\dot +})$, $(V_2,\,\lambda_{+},\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{+},\,\bar\lambda_{\dot -})$, $(V_3,\,\lambda_{+},\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger +},\,V_0,\,V_3)$, $(\lambda^{\ddagger +},\,V_2,\,V_1)$</td><td>$g</td></tr><tr><td></td><td>$(\lambda^{\ddagger +},\,V_1,\,V_2)$, $(\lambda^{\ddagger +},\,V_3,\,V_0)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\lambda_{+},\,\lambda^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\lambda_+\,\lambda_+^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\lambda_+^\ddagger\,\lambda_+}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\lambda^{\ddagger +},\,V_3)$, $(V_2,\,\lambda^{\ddagger +},\,V_1)$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger +},\,V_2)$, $(V_3,\,\lambda^{\ddagger +},\,V_0)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda_{+},\,V_0,\,\bar\lambda_{\dot +})$, $(\lambda_{+},\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{+},\,V_1,\,\bar\lambda_{\dot -})$, $(\lambda_{+},\,V_3,\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\lambda^{\ddagger +},\,\lambda_{+})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\lambda_+^\ddagger\,\lambda_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$, $(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2} \mathrm{i}}{2}}{\frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-13.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{2}}{- \frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',V;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-14.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',V;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{12} + \frac{\mathrm{i}}{2}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{6}+\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}+\log\frac{3}{2}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;V\,V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-15.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_1,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_0,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\lambda_{-},\,\bar\lambda_{\dot +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_3,\,\lambda_{-},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_1,\,V_1)$, $(V_0,\,V_0)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;V\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{1})_{+\dot -} \big(2 (k_{1})_{+\dot -} - (k_{2})_{+\dot -}\big)}{2}$</td></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{1})_{+\dot +} (k_{1})_{+\dot -} + (k_{1})_{+\dot +} (k_{2})_{+\dot -} - 2 (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{g^{2} (k_{1})_{+\dot +} \big(2 (k_{1})_{+\dot +} - (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{1})_{+\dot +} (k_{1})_{+\dot -} + (k_{1})_{+\dot +} (k_{2})_{+\dot -} - 2 (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{1})_{+\dot +} \big(2 (k_{1})_{+\dot +} - (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{g^{2} (k_{1})_{+\dot -} \big(2 (k_{1})_{+\dot -} - (k_{2})_{+\dot -}\big)}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$2 \mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- 2 \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\mathrm{i}}{12} -  \frac{\mathrm{i}}{2}\log\!\frac32}{\frac{\mathrm{i}}{2}}=\frac{1}{6}-\log\frac{3}{2},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{6}-\log\frac{3}{2}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',V;\mathfrak{c}'\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-16.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,V_0)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_1)$, $(V_3,\,V_2)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_2)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_0,\,V_3)$, $(V_3,\,V_0)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_0)$, $(V_2,\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_1)$</td><td>$\frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_2)$, $(V_2,\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_1,\,V_3)$</td><td>$- \frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_2,\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot +}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_1)$</td><td>$- \frac{(k_{3})_{+\dot +} (k_{1})_{+\dot -}}{4}</td></tr><tr><td></td><td>$(V_3,\,V_3)$</td><td>$\frac{(k_{3})_{+\dot -} (k_{1})_{+\dot -}}{4}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger},\,V_0)$, $(\mathfrak c,\,V^{1\ddagger},\,V_1)$, $(\mathfrak c,\,V^{2\ddagger},\,V_2)$, $(\mathfrak c,\,V^{3\ddagger},\,V_3)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',V;\mathfrak{c}'\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\mathfrak{c}'\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-17.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,\mathfrak c',\,\bar\lambda_{\dot +})$, $(V_2,\,\mathfrak c',\,\bar\lambda_{\dot -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\mathfrak c',\,\bar\lambda_{\dot -})$, $(V_3,\,\mathfrak c',\,\bar\lambda_{\dot +})$</td><td>$g</td></tr><tr><td></td><td>$(V_2,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{\mathrm i g \big((k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\mathfrak c',\,\mathfrak c)$</td><td>$- \frac{g \big((k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c',\,\mathfrak c)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\mathfrak{c}'\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +}$</td></tr><tr><td>$\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$\frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\mathrm{i}}{6}}{- \frac{\mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\lambda_+\,\bar{\lambda}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-18.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\lambda_{+},\,\bar\lambda_{\dot +})$, $(V_2,\,\lambda_{+},\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{+},\,\bar\lambda_{\dot -})$, $(V_3,\,\lambda_{+},\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\lambda_{\dot -},\,\lambda_{-},\,V_0)$</td><td>$g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot -},\,\lambda_{-},\,V_3)$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,\lambda_{-},\,V_1)$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,\lambda_{-},\,V_2)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\lambda_{+},\,\bar\lambda_{\dot -})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\lambda_{+},\,\bar\lambda_{\dot +})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\lambda_+\,\bar{\lambda}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_0(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot -} (k_{2})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_1(p_2)$</td><td>$- g^{2} (k_{1})_{+\dot -} (k_{2})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_2(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot -} (k_{2})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_3(p_2)$</td><td>$g^{2} (k_{1})_{+\dot -} (k_{2})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_0(p_2)$</td><td>$\mathrm i g^{2} (k_{1})_{+\dot +} (k_{2})_{+\dot -}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_1(p_2)$</td><td>$g^{2} (k_{1})_{+\dot +} (k_{2})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_2(p_2)$</td><td>$- \mathrm i g^{2} (k_{1})_{+\dot +} (k_{2})_{+\dot +}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_3(p_2)$</td><td>$- g^{2} (k_{1})_{+\dot +} (k_{2})_{+\dot -}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\phi\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-19.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,\phi,\,\bar\phi)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_3,\,\phi,\,\bar\phi)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\lambda_{-},\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\phi,\,\lambda_{-},\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\phi,\,\bar\phi)$</td><td>$1</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\phi\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - 2 g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{- \frac{\sqrt{2} \mathrm{i}}{2}}{- \frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-g0-20.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(V_0,\,V_0)$, $(V_1,\,V_1)$, $(V_2,\,V_2)$, $(V_3,\,V_3)$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\mathrm i (k_{2})_{+\dot -}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{std}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad 2 g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\frac{\frac{\sqrt{2} \mathrm{i}}{2}}{\frac{3 \sqrt{2} \mathrm{i}}{2}}=\frac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

Sum ghost–curvature outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\mathfrak{c}\,\hat{f}_{++}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{6}+\tfrac{1}{6}+\tfrac{1}{3}+\tfrac{1}{3}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

Sum matter fermion–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\hat{\psi}_+\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum curvature–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\hat{f}_{++}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\left(\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{6}+\tfrac{1}{6}\right)\\&\qquad{}+\left(1-1\right)\log\frac32=1.\end{aligned}
$$

Sum scalar–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ standard\ gauge}\\\bar{\phi}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-01.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V^{0\ddagger},\,\mathfrak c,\,V_0)$, $(V^{1\ddagger},\,\mathfrak c,\,V_1)$, $(V^{2\ddagger},\,\mathfrak c,\,V_2)$, $(V^{3\ddagger},\,\mathfrak c,\,V_3)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(V_0,\,V^{0\ddagger})$, $(V_1,\,V^{1\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{1})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} (k_{1})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{1})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} (k_{1})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{F}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-02.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar F^\ddagger,\,\bar\phi)$</td><td>$2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar F^\ddagger,\,\bar\psi_{\dot -})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{F}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{4 g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\frac{2 \sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{\phi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-03.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\phi,\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\phi,\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot -})$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\phi,\,\bar\psi^{\ddagger \dot +})$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{\phi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\mathfrak{c}\,V^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-04.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\mathfrak c,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{1\ddagger})$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{2\ddagger})$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(\mathfrak c,\,V^{3\ddagger})$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\mathfrak{c}\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)\,\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\lambda_-^\ddagger\,V}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-05.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_2)$, $(V_0,\,V_0,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_3)$, $(V_0,\,V_0,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\lambda_-^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot -} + (k_{2})_{+\dot -}\big) \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} \big(- (k_{3})_{+\dot +} + (k_{2})_{+\dot +}\big) \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- (k_{3})_{+\dot +} + (k_{2})_{+\dot +}\big) \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} \big(- (k_{3})_{+\dot -} + (k_{2})_{+\dot -}\big) \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{\lambda}\,V^\ddagger}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-06.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\bar\lambda_{\dot -},\,V_0)$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot -},\,V_3)$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot +},\,V_1)$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\lambda_{-},\,\bar\lambda_{\dot +},\,V_2)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\lambda_{\dot -},\,V^{0\ddagger})$, $(\bar\lambda_{\dot +},\,V^{2\ddagger})$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot +} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot -},\,V^{1\ddagger})$</td><td>$- \frac{(k_{2})_{+\dot +} (k_{2})_{-\dot -} + (k_{2})_{+\dot -}^{2} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot -},\,V^{2\ddagger})$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +} (k_{2})_{-\dot -} - (k_{2})_{+\dot -}^{2} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot -},\,V^{3\ddagger})$, $(\bar\lambda_{\dot +},\,V^{1\ddagger})$</td><td>$- \frac{(k_{2})_{+\dot +} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,V^{0\ddagger})$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +}^{2} - (k_{2})_{+\dot +} (k_{2})_{-\dot -} + (k_{2})_{+\dot -} (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,V^{3\ddagger})$</td><td>$- \frac{(k_{2})_{+\dot +}^{2} + (k_{2})_{+\dot +} (k_{2})_{-\dot -} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}}{2}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\bar{\lambda}\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{2})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} (k_{2})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{2})_{+\dot +} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} (k_{2})_{+\dot -} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\psi_+\,\bar{\psi}}$ ($g^2$), cut $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-07.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(\lambda_{-},\,\psi_{+},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$, $(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$, $(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Cut 1
$\check K_\varepsilon(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-})$</td><td>$1</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\psi_{+},\,\bar\psi_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\psi_{+},\,\bar\psi_{\dot -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}',\lambda_-;\psi_+\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\check K_\varepsilon(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - \frac{2 g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\frac{\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-08.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_2)$, $(V_0,\,V_0,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_3)$, $(V_0,\,V_0,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V^{1\ddagger},\,V_1,\,\mathfrak c)$, $(V^{0\ddagger},\,V_0,\,\mathfrak c)$, $(V^{2\ddagger},\,V_2,\,\mathfrak c)$, $(V^{3\ddagger},\,V_3,\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V_1,\,V^{1\ddagger})$, $(V_0,\,V^{0\ddagger})$, $(V_2,\,V^{2\ddagger})$, $(V_3,\,V^{3\ddagger})$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +}^{2} - (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} \big(- 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -}^{2} + (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)$</td><td>$\mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-09.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot +} - 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot -} - (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$\frac{g \big((k_{3})_{+\dot -} + (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_2)$, $(V_1,\,V_1,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot -} - (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_3)$, $(V_1,\,V_1,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$\frac{g \big((k_{3})_{+\dot +} - (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot -} + (k_{3})_{-\dot +} + 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$- \frac{g \big(- (k_{3})_{+\dot +} + (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$- \frac{\mathrm i g \big(- (k_{3})_{+\dot +} - (k_{3})_{-\dot -} + 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot -} - 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$\frac{\mathrm i g \big((k_{3})_{+\dot +} + (k_{3})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$\frac{\mathrm i g \big(- 2 (k_{3})_{+\dot -} + 2 (k_{3})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$\frac{g \big(- 2 (k_{3})_{+\dot +} + 2 (k_{3})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},V^\ddagger\,V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big(2 (k_{3})_{+\dot +}^{2} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot +} - (k_{3})_{+\dot +} (k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot +} + 2 (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} \big(2 (k_{3})_{+\dot +} (k_{3})_{+\dot -} (k_{1})_{+\dot -} - 2 (k_{3})_{+\dot +} (k_{1})_{+\dot -} (k_{2})_{+\dot -} - 2 (k_{3})_{+\dot -}^{2} (k_{1})_{+\dot +} + (k_{3})_{+\dot -} (k_{1})_{+\dot +} (k_{2})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{4}$</td></tr><tr><td>$\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)$</td><td>$- \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\lambda_+\,\lambda_+^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-10.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\lambda_{+},\,\bar\lambda_{\dot +})$, $(V_2,\,\lambda_{+},\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_1,\,\lambda_{+},\,\bar\lambda_{\dot -})$, $(V_3,\,\lambda_{+},\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger +},\,V_0,\,V_3)$, $(\lambda^{\ddagger +},\,V_2,\,V_1)$</td><td>$g</td></tr><tr><td></td><td>$(\lambda^{\ddagger +},\,V_3,\,V_0)$, $(\lambda^{\ddagger +},\,V_1,\,V_2)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\lambda_{+},\,\lambda^{\ddagger +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\lambda_+\,\lambda_+^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot +}(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$\bar\lambda_{\dot -}(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\lambda_+^\ddagger\,\lambda_+}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-11.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\lambda^{\ddagger +},\,V_3)$, $(V_2,\,\lambda^{\ddagger +},\,V_1)$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger +},\,V_0)$, $(V_1,\,\lambda^{\ddagger +},\,V_2)$</td><td>$- g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda_{+},\,V_0,\,\bar\lambda_{\dot +})$, $(\lambda_{+},\,V_2,\,\bar\lambda_{\dot -})$</td><td>$- g</td></tr><tr><td></td><td>$(\lambda_{+},\,V_1,\,\bar\lambda_{\dot -})$, $(\lambda_{+},\,V_3,\,\bar\lambda_{\dot +})$</td><td>$\mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\lambda^{\ddagger +},\,\lambda_{+})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\lambda_+^\ddagger\,\lambda_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_0(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_1(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_2(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot +}}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot +}(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} (k_{1})_{+\dot -}}{2}$</td></tr><tr><td>$V_3(p_1)\,\bar\lambda_{\dot -}(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} (k_{1})_{+\dot -}}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-12.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi^{\ddagger \dot +},\,V_1,\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,V_2,\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_0,\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot -},\,V_3,\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar\psi^{\ddagger \dot +})$, $(\bar\psi_{\dot -},\,\bar\psi^{\ddagger \dot -})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}\,\bar{\psi}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad - 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}}$ ($g^2$), cut $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-13.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\psi_{\dot -},\,V_0,\,\psi_{-})$, $(\bar\psi_{\dot -},\,V_2,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_0,\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\psi_{+})$, $(\bar\psi_{\dot +},\,V_1,\,\psi_{-})$, $(\bar\psi_{\dot +},\,V_3,\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_1,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_3,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_2,\,\bar F^\ddagger)$, $(\bar\psi_{\dot +},\,V_0,\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,V_3,\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\psi_{\dot +},\,V_2,\,\psi_{-})$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Cut 2
$\check K_\varepsilon(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\psi_{\dot -})$, $(\bar\psi^{\ddagger \dot +},\,\bar\psi_{\dot +})$</td><td>$1</td></tr><tr><td>Propagator 3
$P_{\varepsilon,L}(k_3,-k_3)$</td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}^\ddagger\,\bar{\psi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\check K_\varepsilon(k_2)\,\mathcal D_{\varepsilon,L}(k_3)\,\Big[\\
&\quad 2 g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad - \sqrt{2} \mathrm i g^{2} \big(- (k_{3})_{+\dot +} (k_{1})_{+\dot -} + (k_{3})_{+\dot -} (k_{1})_{+\dot +}\big)\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V\,\lambda_-^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-14.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_1,\,V_1,\,V_0)$, $(V_2,\,V_2,\,V_0)$, $(V_3,\,V_3,\,V_0)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} + (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_2)$, $(V_0,\,V_0,\,V_2)$, $(V_3,\,V_3,\,V_2)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} + (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_1,\,V_3)$, $(V_0,\,V_0,\,V_3)$, $(V_2,\,V_2,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} + (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_1)$, $(V_2,\,V_0,\,V_2)$, $(V_3,\,V_0,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot +} + 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} - (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,V_0)$, $(V_1,\,V_2,\,V_2)$, $(V_1,\,V_3,\,V_3)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} - 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_1,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_0,\,\lambda^{\ddagger +})$, $(V_1,\,V_2,\,\lambda^{\ddagger +})$, $(V_2,\,V_3,\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_1)$, $(V_0,\,V_2,\,V_2)$, $(V_0,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot +} + (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} - 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,V_0)$, $(V_2,\,V_1,\,V_2)$, $(V_3,\,V_1,\,V_3)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot -} + 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} - (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_1,\,\lambda^{\ddagger -})$, $(V_0,\,V_3,\,\lambda^{\ddagger +})$, $(V_2,\,V_1,\,\lambda^{\ddagger +})$, $(V_3,\,V_2,\,\lambda^{\ddagger -})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,V_0,\,V_1)$, $(V_2,\,V_2,\,V_1)$, $(V_3,\,V_3,\,V_1)$</td><td>$- \frac{g \big((k_{1})_{+\dot -} + (k_{1})_{-\dot +} + (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,V_0)$, $(V_2,\,V_1,\,V_1)$, $(V_2,\,V_3,\,V_3)$</td><td>$- \frac{\mathrm i g \big((k_{1})_{+\dot -} - (k_{1})_{-\dot +} - 2 (k_{2})_{+\dot -} + 2 (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_2,\,V_0,\,\lambda^{\ddagger -})$, $(V_3,\,V_1,\,\lambda^{\ddagger -})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_0,\,V_2,\,V_0)$, $(V_1,\,V_2,\,V_1)$, $(V_3,\,V_2,\,V_3)$</td><td>$\frac{\mathrm i g \big(2 (k_{1})_{+\dot -} - 2 (k_{1})_{-\dot +} - (k_{2})_{+\dot -} + (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_2,\,\lambda^{\ddagger -})$, $(V_1,\,V_3,\,\lambda^{\ddagger -})$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,V_0,\,V_0)$, $(V_3,\,V_1,\,V_1)$, $(V_3,\,V_2,\,V_2)$</td><td>$- \frac{g \big((k_{1})_{+\dot +} - (k_{1})_{-\dot -} - 2 (k_{2})_{+\dot +} + 2 (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td></td><td>$(V_0,\,V_3,\,V_0)$, $(V_1,\,V_3,\,V_1)$, $(V_2,\,V_3,\,V_2)$</td><td>$\frac{g \big(2 (k_{1})_{+\dot +} - 2 (k_{1})_{-\dot -} - (k_{2})_{+\dot +} + (k_{2})_{-\dot -}\big)}{2}</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\lambda^{\ddagger -},\,\lambda_{-},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V_1,\,\lambda^{\ddagger -})$</td><td>$- \frac{\mathrm i (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_0,\,\lambda^{\ddagger -})$</td><td>$\frac{(k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V_2,\,\lambda^{\ddagger -})$</td><td>$- \frac{(k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(V_3,\,\lambda^{\ddagger -})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V\,\lambda_-^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$V_0(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{\mathrm i g^{2} \big((k_{1})_{+\dot -} - (k_{2})_{+\dot -}\big) \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_1(p_1)\,\mathfrak c(p_2)$</td><td>$\frac{g^{2} \big((k_{1})_{+\dot +} - (k_{2})_{+\dot +}\big) \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_2(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{\mathrm i g^{2} \big((k_{1})_{+\dot +} - (k_{2})_{+\dot +}\big) \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$V_3(p_1)\,\mathfrak c(p_2)$</td><td>$- \frac{g^{2} \big((k_{1})_{+\dot -} - (k_{2})_{+\dot -}\big) \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\lambda^{\ddagger -}(p_1)\,\mathfrak c(p_2)$</td><td>$- \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)$</td></tr></table>

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[4g^2 C^E{}_{AF}C^F{}_{BG}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{f}_{++}{}_E)(\partial_+{}^{\dot{a}}\mathfrak{c}^G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',V}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-15.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$\frac{(k_{3})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$- \frac{\mathrm i (k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$- \frac{(k_{3})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$\frac{\mathrm i (k_{3})_{+\dot -}}{2}</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,V^{0\ddagger},\,V_0)$, $(\mathfrak c,\,V^{1\ddagger},\,V_1)$, $(\mathfrak c,\,V^{2\ddagger},\,V_2)$, $(\mathfrak c,\,V^{3\ddagger},\,V_3)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(V^{0\ddagger},\,V_0)$, $(V^{1\ddagger},\,V_1)$, $(V^{2\ddagger},\,V_2)$, $(V^{3\ddagger},\,V_3)$</td><td>$-1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',V};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{3})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$\frac{g^{2} (k_{3})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{3})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$- \frac{g^{2} (k_{3})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V^\ddagger\,\mathfrak{c}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-16.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\mathfrak c,\,\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot +}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\mathfrak c)$</td><td>$- \mathrm i (k_{2})_{+\dot -}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\mathfrak c)$</td><td>$- (k_{2})_{+\dot +}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V^\ddagger\,\mathfrak{c}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\mathfrak c(p_1)\,\lambda^{\ddagger -}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[- 4g^2 C^F{}_{AE}C^G{}_{BF}\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V^\ddagger\,\bar{\lambda}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-17.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,V^{0\ddagger},\,\mathfrak c)$, $(V_1,\,V^{1\ddagger},\,\mathfrak c)$, $(V_2,\,V^{2\ddagger},\,\mathfrak c)$, $(V_3,\,V^{3\ddagger},\,\mathfrak c)$</td><td>$g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\lambda_{\dot -},\,\lambda_{-},\,V_0)$</td><td>$g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot -},\,\lambda_{-},\,V_3)$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,\lambda_{-},\,V_1)$</td><td>$- \mathrm i g</td></tr><tr><td></td><td>$(\bar\lambda_{\dot +},\,\lambda_{-},\,V_2)$</td><td>$- g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(V^{0\ddagger},\,\bar\lambda_{\dot -})$, $(V^{2\ddagger},\,\bar\lambda_{\dot +})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V^{0\ddagger},\,\bar\lambda_{\dot +})$</td><td>$\frac{\mathrm i \big((k_{2})_{+\dot +}^{2} - (k_{2})_{+\dot +} (k_{2})_{-\dot -} + (k_{2})_{+\dot -} (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\bar\lambda_{\dot -})$</td><td>$\frac{(k_{2})_{+\dot +} (k_{2})_{-\dot -} + (k_{2})_{+\dot -}^{2} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}}{2}</td></tr><tr><td></td><td>$(V^{1\ddagger},\,\bar\lambda_{\dot +})$, $(V^{3\ddagger},\,\bar\lambda_{\dot -})$</td><td>$\frac{(k_{2})_{+\dot +} (k_{2})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(V^{2\ddagger},\,\bar\lambda_{\dot -})$</td><td>$- \frac{\mathrm i \big((k_{2})_{+\dot +} (k_{2})_{-\dot -} - (k_{2})_{+\dot -}^{2} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}\big)}{2}</td></tr><tr><td></td><td>$(V^{3\ddagger},\,\bar\lambda_{\dot +})$</td><td>$\frac{(k_{2})_{+\dot +}^{2} + (k_{2})_{+\dot +} (k_{2})_{-\dot -} - (k_{2})_{+\dot -} (k_{2})_{-\dot +}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;V^\ddagger\,\bar{\lambda}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,N_\Gamma(q,p_1,p_2).
\end{aligned}
$$

<table><tr><th>Ordered external fields</th><th>Coefficient in the contracted numerator $N_\Gamma$</th></tr><tr><td>$\mathfrak c(p_1)\,V_0(p_2)$</td><td>$- \frac{\mathrm i g^{2} (k_{2})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_1(p_2)$</td><td>$- \frac{g^{2} (k_{2})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_2(p_2)$</td><td>$\frac{\mathrm i g^{2} (k_{2})_{+\dot +} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr><tr><td>$\mathfrak c(p_1)\,V_3(p_2)$</td><td>$\frac{g^{2} (k_{2})_{+\dot -} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{2}$</td></tr></table>

$$
\begin{aligned}
\operatorname{coeff}_{(\partial\hat f_{++})(\partial\mathfrak c),\,(\partial\mathfrak c)(\partial\hat f_{++})}\,\pi\mathcal A(\Gamma)&=(0,0),\\
\operatorname{coeff}_{(\partial\hat\psi_+)(\partial\bar\phi),\,(\partial\bar\phi)(\partial\hat\psi_+)}\,\pi\mathcal A(\Gamma)&=(0,0),\qquad w_\Gamma=0.
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\bar{F}^\ddagger}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-18.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar F^\ddagger,\,\lambda_{-},\,\bar\phi)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\bar{F}^\ddagger};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{4 g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad - \frac{2 \sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{2}{3}\,\frac{1/6}{1/2}=\tfrac{2}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{2}{9}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\psi_+}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-19.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi_{\dot +},\,\psi_{+})$, $(V_0,\,\bar\psi_{\dot -},\,\psi_{-})$, $(V_2,\,\bar\psi_{\dot -},\,\psi_{+})$</td><td>$- g</td></tr><tr><td></td><td>$(V_0,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$, $(V_2,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot +},\,\psi_{-})$, $(V_1,\,\bar\psi_{\dot -},\,\psi_{+})$, $(V_3,\,\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi_{\dot -},\,\bar F^\ddagger)$, $(V_3,\,\bar\psi_{\dot +},\,\bar F^\ddagger)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi_{\dot +},\,\psi_{-})$</td><td>$g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi_{\dot -},\,\psi_{-})$</td><td>$- \mathrm i g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\psi_{+},\,\lambda_{-},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi_{\dot +},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot +}}{3}</td></tr><tr><td></td><td>$(\bar\psi_{\dot -},\,\psi_{+})$</td><td>$\frac{\mathrm i (k_{2})_{+\dot -}}{3}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}\,\psi_+};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad \frac{2 g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\bar F^\ddagger(p_1)\,\bar\phi(p_2)\\
&\quad - \frac{\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)}{3}\,\psi_{+}(p_1)\,\bar\phi(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=\tfrac{1}{3}\,\frac{1/6}{1/2}=\tfrac{1}{9},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{9}\right)\,\bigl[- 8\sqrt{2}\,\mathrm{i} g^2(t_A)^M{}_K(t_B)^L{}_M\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\hat{\psi}_+{}^K)(\partial_+{}^{\dot{a}}\bar{\phi}_L).
\end{aligned}
$$

> 

![$\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}^\ddagger\,\bar{\phi}}$ ($g^2$), cut $k_3$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-b-b-gs-20.png)

<table><tr><th>Factor</th><th>Ordered components</th><th>Coefficient</th></tr><tr><td>Input
$\mathcal O(k_1,-k_3)$</td><td>$(\lambda^{\ddagger -},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>First vertex
$I_1(-k_1,k_2,p_1)$</td><td>$(V_0,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_1,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(V_2,\,\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \sqrt{2} \mathrm i g</td></tr><tr><td></td><td>$(V_3,\,\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\sqrt{2} g</td></tr><tr><td>Second vertex
$I_2(-k_2,k_3,p_2)$</td><td>$(\bar\phi,\,\lambda_{-},\,\psi_{+})$</td><td>$- \sqrt{2} g</td></tr><tr><td></td><td>$(\bar\phi,\,\lambda_{-},\,\bar F^\ddagger)$</td><td>$- 2 \mathrm i g</td></tr><tr><td>Propagator 1
$P_{\varepsilon,L}(k_1,-k_1)$</td><td>$(\lambda^{\ddagger -},\,V_0)$</td><td>$- \frac{(k_{1})_{+\dot -}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_1)$</td><td>$\frac{\mathrm i (k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_2)$</td><td>$\frac{(k_{1})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\lambda^{\ddagger -},\,V_3)$</td><td>$- \frac{\mathrm i (k_{1})_{+\dot -}}{2}</td></tr><tr><td>Propagator 2
$P_{\varepsilon,L}(k_2,-k_2)$</td><td>$(\bar\psi^{\ddagger \dot -},\,\bar\phi)$</td><td>$\frac{\sqrt{2} (k_{2})_{+\dot +}}{2}</td></tr><tr><td></td><td>$(\bar\psi^{\ddagger \dot +},\,\bar\phi)$</td><td>$- \frac{\sqrt{2} (k_{2})_{+\dot -}}{2}</td></tr><tr><td>Cut 3
$\check K_\varepsilon(k_3,-k_3)$</td><td>$(\lambda_{-},\,\lambda^{\ddagger -})$</td><td>$1</td></tr><tr><td>Wick sign</td><td></td><td>$-1$</td></tr></table>

$$
\begin{aligned}
\left.\mathcal I_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O}'',\lambda_-;\bar{\psi}^\ddagger\,\bar{\phi}};L)\right|_{\mathfrak{gl}(2)}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\check K_\varepsilon(k_3)\,\Big[\\
&\quad - 2 g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\bar F^\ddagger(p_2)\\
&\quad +\sqrt{2} \mathrm i g^{2} \big((k_{1})_{+\dot +} (k_{2})_{+\dot -} - (k_{1})_{+\dot -} (k_{2})_{+\dot +}\big)\,\bar\phi(p_1)\,\psi_{+}(p_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
w_\Gamma&=1\,\frac{1/6}{1/2}=\tfrac{1}{3},\\
\pi\mathcal A(\Gamma)&=\frac{1}{64\pi^2}\left(\frac{1}{3}\right)\,\bigl[8\sqrt{2}\,\mathrm{i} g^2(t_A)^K{}_M(t_B)^M{}_L\bigr]\\
&\qquad{}\times (\partial_{+\dot{a}}\bar{\phi}_K)(\partial_+{}^{\dot{a}}\hat{\psi}_+{}^L).
\end{aligned}
$$

Sum scalar–matter fermion outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\bar{\phi}\,\hat{\psi}_+\ \mathrm{outputs}}} w_\Gamma&=\tfrac{2}{9}+\tfrac{1}{9}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum matter fermion–scalar outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\hat{\psi}_+\,\bar{\phi}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{2}{9}+\tfrac{1}{9}=1.\end{aligned}
$$

Sum curvature–ghost outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\hat{f}_{++}\,\mathfrak{c}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

Sum ghost–curvature outputs.

$$
\begin{aligned}\sum_{\substack{\Gamma\,\mathrm{in\ split\ gauge}\\\mathfrak{c}\,\hat{f}_{++}\ \mathrm{outputs}}} w_\Gamma&=\tfrac{1}{3}+\tfrac{1}{3}+\tfrac{1}{3}=1.\end{aligned}
$$

## 6.3 Second core example: the gluon–ghost pair $(\mathfrak{c}, \hat{f}_{++})$

Figure 6.1 shows the two gauges for $(\mathfrak{c}^A, \hat{f}_{++}{}_B)$.

In $Q^{\mathrm{GF}}_{\mathrm{std}}$ ghost line $I_1I_2$ connects the vertices. Cut the ghost, $DD^\ddagger$, gluon or either component $V$, $\lambda^{\ddagger -}$ of $\hat{f}_{++}$. Gluon and mixed $\langle V_\mu D\rangle$ exchanges each occur twice.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$ the three graphs are the three Dolbeault cuts, of weight $\frac{1}{3}$ each.

![**Figure 6.1.** Pair $\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')$ in $Q^{\mathrm{GF}}_{\mathrm{std}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}}$. Double rails denote $\check{K}_\varepsilon$, waves $V_\mu$, dots ghosts, mixed lines $\langle V_\mu D\rangle$ (Table 4.1), blue contact lines, green Dolbeault lines and violet dashes $\xi$. Weights appear in Table 6.2.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-pairs-cf.png)

<table><tr><th>graph</th><th>lines $\mathcal{O}I_1\,|\,I_1I_2\,|\,I_2\mathcal{O}$</th><th style="text-align:center">order</th><th style="text-align:center">outputs $I_1\,|\,I_2$</th><th style="text-align:center">term</th><th style="text-align:center">weight</th></tr><tr><td colspan="6">$Q^{\mathrm{GF}}_{\mathrm{std}}$ ($t = t' = 0$)</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}}$</td><td>$\mathfrak{c}\,\mathfrak{c}^\ddagger\,|\,\mathfrak{c}\,\mathfrak{c}'\,|\,V\,\hat{f}_{++}$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\mathfrak{c},\bar{\lambda}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{3}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,D\,D^\ddagger\,|\,V\,\hat{f}_{++}$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\bar{\lambda}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,V\,V^\ddagger\,|\,V\,\hat{f}_{++}$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c},\bar{\lambda}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{4}-\tfrac{1}{2}\log\tfrac{3}{2}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,D\,V\,|\,V^\ddagger\,V$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,D\,V\,|\,\lambda_-\,\lambda_-^\ddagger$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\bar{\lambda}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,V\,V\,|\,V^\ddagger\,V$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c},\bar{\lambda}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{4}+\tfrac{3}{2}\log\tfrac{3}{2}$</td></tr><tr><td>$\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}$</td><td>$\mathfrak{c}\,\mathfrak{c}'\,|\,V\,V\,|\,\lambda_-\,\lambda_-^\ddagger$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c},\bar{\lambda}\,|\,\bar{\lambda}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{12}-\tfrac{3}{2}\log\tfrac{3}{2}$</td></tr><tr><td colspan="4" style="text-align:right">sum</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$1$</td></tr><tr><td colspan="6">$Q^{\mathrm{GF}}_{\mathrm{split}}$ ($t = t' = 1$, $t'' = 0$)</td></tr><tr><td>$\Gamma^{\mathrm{split}}_{\mathcal{O},\mathfrak{c}}$</td><td>$\mathfrak{c}\,\mathfrak{c}^\ddagger\,|\,\mathfrak{c}\,V^\ddagger\,|\,V\,\hat{f}_{++}$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{3}$</td></tr><tr><td>$\Gamma^{\mathrm{split}}_{\mathrm{QME},V\,V^\ddagger}$</td><td>$\mathfrak{c}\,V^\ddagger\,|\,V\,V^\ddagger\,|\,V\,\hat{f}_{++}$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{3}$</td></tr><tr><td>$\Gamma^{\mathrm{split}}_{\mathcal{O},\lambda_-}$</td><td>$\mathfrak{c}\,V^\ddagger\,|\,V\,\lambda_-^\ddagger\,|\,\lambda_-\,\lambda_-^\ddagger$</td><td style="text-align:center">$g^2$</td><td style="text-align:center">$\mathfrak{c}\,|\,\mathfrak{c}$</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$\tfrac{1}{3}$</td></tr><tr><td colspan="4" style="text-align:right">sum</td><td style="text-align:center">$\partial\mathfrak{c}\,|\,\partial\mathfrak{c}$</td><td style="text-align:center">$1$</td></tr></table>

**Table 6.2.**

The gluon–ghost pairs graph by graph.

$(\mathfrak{c}^A, \hat{f}_{++}{}_B)$, with $\mathcal{K}_{\mathfrak{c}\hat{f}_{++}} = -\frac{g^2}{16\pi^2}C^A{}_{FC}C^F{}_{BE}(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E)$.

The raw standard-gauge values carry gaugino legs.

Order fields at $x_1$, $x_2$. For each gaugino use $-2\bar{\lambda}_{\dot{a}}$ with class $\partial_{+\dot{a}}\mathfrak{c}$. In units $\frac{1}{2}\cdot\frac{1}{32\pi^2}(-4g^2)C^A{}_{FC}C^F{}_{BE}$, standard gauge gives

$$
\begin{aligned}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\mathfrak{c}}) &= \tfrac{1}{6}\,(\partial_{+\dot{a}}\mathfrak{c})(\partial_+{}^{\dot{a}}\mathfrak{c}) + \tfrac{1}{6}\,(\partial_{+\dot{a}}\mathfrak{c})(-2\bar{\lambda}^{\dot{a}}) + \big(\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}\big)\,\mathfrak{c}\,(-2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}),\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},D\,D^\ddagger}) &= \big(\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(\partial_{+\dot{a}}\mathfrak{c})(-2\bar{\lambda}^{\dot{a}}) + \big(-\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}\big)\,\mathfrak{c}\,(-2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}),\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},V\,V^\ddagger}) &= \tfrac{1}{6}\,(\partial_{+\dot{a}}\mathfrak{c})(\partial_+{}^{\dot{a}}\mathfrak{c}) + \big(\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(-2\bar{\lambda}_{\dot{a}})(\partial_+{}^{\dot{a}}\mathfrak{c}) + \big(-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})\,\mathfrak{c},\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},V;D\,V}) &= \big(\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(\partial_{+\dot{a}}\mathfrak{c})(\partial_+{}^{\dot{a}}\mathfrak{c}),\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;D\,V}) &= \big(-\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(\partial_{+\dot{a}}\mathfrak{c})(-2\bar{\lambda}^{\dot{a}}) - \tfrac{1}{6}\,\mathfrak{c}\,(-2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}),\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},V;V\,V}) &= \big(\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(\partial_{+\dot{a}}\mathfrak{c})(\partial_+{}^{\dot{a}}\mathfrak{c}) + \big(\tfrac{1}{6}+\log\tfrac{3}{2}\big)\,(-2\bar{\lambda}_{\dot{a}})(\partial_+{}^{\dot{a}}\mathfrak{c}) + \big(\tfrac{1}{12}+\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})\,\mathfrak{c},\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\lambda_-;V\,V}) &= \big(\tfrac{1}{12}-\tfrac{1}{2}\log\tfrac{3}{2}\big)\,(\partial_{+\dot{a}}\mathfrak{c})(-2\bar{\lambda}^{\dot{a}}) + \tfrac{1}{6}\,\mathfrak{c}\,(-2\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}) - \log\tfrac{3}{2}\,(-2\bar{\lambda}_{\dot{a}})(-2\bar{\lambda}^{\dot{a}}).
\end{aligned} \tag{6.5}
$$

Undifferentiated gauginos give the weights in Table 6.2, summing to $1$. The $\log\frac{3}{2}$ terms and differentiated gauginos cancel in the class.

Along $Q^{\mathrm{GF}}_{t,0}$, order the fields at $I_1$, $I_2$. The raw $\Theta_{t,0}(\mathfrak{c}^A, \hat{f}_{++}{}_B)$ differs from its class by $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})$ applied to

$$
\begin{aligned}
U_{\mathfrak{c}\hat{f}_{++}}(t) &= g^2C^A{}_{FC}C^F{}_{BE}\Big[-\tfrac{1}{4}\textcolor{#a3271f}{(1-t)}\big(4\log\tfrac{3}{2} - 1 + 2\textcolor{#a3271f}{t}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)V_+{}^{\dot{a}E}\\
&\qquad + \tfrac{1}{4}\textcolor{#a3271f}{(1-t)}\big(1 - 2\textcolor{#a3271f}{t}\log\tfrac{3}{2}\big)V_+{}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\\
&\qquad + \textcolor{#a3271f}{(1-t)^2}\log\tfrac{3}{2}\big(\bar{\lambda}_{\dot{a}}{}^C V_+{}^{\dot{a}E} - V_{+\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}\big)\Big],
\end{aligned} \tag{6.6}
$$

in units of $\frac{1}{16\pi^2}$, and along $Q^{\mathrm{GF}}_{1,t'}$ the primitive vanishes.

Every term contains $V_+ = -2P_{\mathrm{ac},0}\bar{\lambda}$. The primitive carries all $\log\frac{3}{2}$ and vanishes at $t = 1$. Thus $s_1(\mathfrak{c}^A\hat{f}_{++}{}_B)$ retains class (6.3).

The mirror pair $(\hat{f}_{++}, \mathfrak{c})$ has the reflected graphs and the weights of Table 6.1.

At order $g^3$ the external gluon couples through a three-cubic box, a quartic triangle or a triangle at the quadratic input $f^{(2)A}_{++} = \frac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^BV_+{}^{\dot{a}C}$.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$ no line ends on $V_{+\dot{a}}$ and the quartic vertex drops out. Every graph vanishes.

In $Q^{\mathrm{GF}}_{\mathrm{std}}$, on $(\mathfrak{c}, \hat{f}_{++})$ and $(\hat{f}_{++}, \mathfrak{c})$, each topology sums to zero over cuts at fixed boundary position. The $V_-$ components vanish. Each component-summed line is pole-free.

On the closed word $\operatorname{tr}(\mathfrak{c}\,\hat{f}_{++})$ the order-$g^3$ gauge difference is the nonlinear variation $\delta_1U^{(2)} := \{S^{(3)}, U^{(2)}\}_0$ of the order-$g^2$ primitive plus a multiple of the covariant completion,

$$
\begin{gathered}
\sum_{\substack{\mathrm{gaps}\\\mathrm{of\ the\ word}}}\Big(R^{(3)}_{\mathrm{std}} - R^{(3)}_{\mathrm{split}}\Big)\Big|_{\pi} = \sum_{\substack{\mathrm{gaps}\\\mathrm{of\ the\ word}}}\delta_1U^{(2)}\Big|_{\pi} + \kappa\,\mathrm{Cov}^{(3)},\\
\kappa = \tfrac{1}{4} - \log\tfrac{3}{2}\ \ \text{on}\ \operatorname{tr}(\mathfrak{c}\,\hat{f}_{++}),\quad \kappa = \tfrac{1}{2}\ \ \text{on}\ \operatorname{tr}(\bar{\phi}\hat{\psi}_+),
\end{gathered} \tag{6.7}
$$

where $\mathrm{Cov}^{(3)}$ is the order-$g^3$ projection of the exact term $s_0\mathcal{K}(V_+, J)$ of (6.10) below.

The component amplitudes are available with the order-$g^3$ graphs.

The individual order-$g^3$ attachments show the external fields and the cyclic sums.

## 6.4 Covariant completion and the physical supercharge on pairs

The kernel carries $\partial_{+\dot{a}}$, the physical supercharge $\nabla_{+\dot{a}}$.

For $X$ in $\mathcal{V}$, with generators $t_A^{\mathcal{V}}$, covariant completion gives

$$
\begin{gathered}
\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)}X \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}X,\quad
\nabla_{+\dot{a}}X := \partial_{+\dot{a}}X - \mathrm{i} g\,V_{+\dot{a}}{}^A\,t_A^{\mathcal{V}}X,\\
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^A \;\longmapsto\; -2\,\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^A .
\end{gathered} \tag{6.8}
$$

Antisymmetrizing two holomorphic covariant derivatives inserts a curvature,

$$
\big[\nabla_{+\dot{a}}, \nabla_{+\dot{b}}\big]X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\,t^{\mathcal{V}}_AX, \tag{6.9}
$$

so symmetrization completes $\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)}X$ covariantly at fixed letter number.

For a coadjoint composite $J_A$ with $s_0J_A = gC^B{}_{AE}\mathfrak{c}^EJ_B$, the primitive for one gauge-field insertion is

$$
\mathcal{K}(V_+, J) := V_{+\dot{a}}{}^A\Big(\partial_+{}^{\dot{a}}J_A + \tfrac{g}{2}C^B{}_{AE}V_+{}^{\dot{a}E}J_B\Big),\qquad
s_0\,\mathcal{K}(V_+, J) = -\big(\partial_{+\dot{a}}\mathfrak{c}^A\big)\big(\partial_+{}^{\dot{a}}J_A\big) - 2\,\bar{\lambda}_{\dot{a}}{}^A\big(\nabla_+{}^{\dot{a}}J\big)_A \tag{6.10}
$$

pointwise at every order in $g$.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$ all three-leg graphs vanish. Adding $\hbar\,\mathcal{K}(V_+, J)$ removes the ghost and sends $\partial_+J$ to $\nabla_+J$. Contracting (6.3) gives

$$
(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E) \mapsto 4\,\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}E},\quad
(\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}Z) \mapsto -2\,\bar{\lambda}_{\dot{a}}{}^E(\nabla_+{}^{\dot{a}}Z),\quad
(\partial_{+\dot{a}}Z)(\partial_+{}^{\dot{a}}Z') \mapsto (\nabla_{+\dot{a}}Z)(\nabla_+{}^{\dot{a}}Z'), \tag{6.11}
$$

for $Z, Z' \in \{\bar{\phi}_K, \hat{\psi}_+{}^K, \hat{f}_{++}{}_K\}$, and with $\mathfrak{c} = \varphi^\ddagger = 0$ this is $Q_1$ on every pair of physical letters.

### The three external-leg attachments

Keep $\mathcal E(p_1),\mathcal E^\prime(p_2)$ projected. Insert unprojected $V_\mu(p_3)$ at each cyclic position.

Use one inner planar colour face. The component calculation fixes the Fourier momenta below and the component order $\mu=0,1,2,3$.

$$
\begin{aligned}p_1&=(\mathrm i/3,-5/14,-5\mathrm i/14,1/3),\\
p_2&=(3\mathrm i/8,1/10,\mathrm i/10,3/8),\\
p_3&=(1/3,-2/7,3/5,1/4).\end{aligned}
$$

Use pure gauge vertices for two curvature inputs. For both ghost–curvature orderings include adjoint matter.

At $I_j$ take the ordered third or fourth derivative of $-S_{\rm int}$ in (4.1)–(4.4). Contract cyclically with ordinary lines $P(\varepsilon,L)=Q^{\rm GF}\int_\varepsilon^L K_t\,\mathrm dt$ and one BV pairing times $\check K_\varepsilon$. Project both letter outputs by $\pi$.

Substituting $-g$ for $g$ implements (4.16), reversing the component order-$g^3$ coefficients.

> **Three cubic vertices.**

![Three cubic vertices, $V_\mu(p_3)$ left.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-left-box.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,V_\mu(p_3)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E(p_1)},\\
I_3&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_3,\,k_4;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_4)\,I_1\,I_2\,I_3\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3,4\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{V_\mu(p_3)\mathcal E(p_1)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3,k_4)&=(q,q-p_3,q-p_3-p_1,q-p_3-p_1-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\mathfrak c,\hat f_{++})}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \left[- \frac{5}{84}\,(V_3-\mathrm i V_0)- \frac{1}{18}\,(V_1-\mathrm i V_2)\right](p_3)\,\mathfrak c(p_1)\,\hat f_{++}(p_2),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\hat f_{++},\mathfrak c)}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \left[\frac{1}{60}\,(V_3-\mathrm i V_0)- \frac{1}{16}\,(V_1-\mathrm i V_2)\right](p_3)\,\hat f_{++}(p_1)\,\mathfrak c(p_2).\end{aligned}
$$

> **Quartic vertex at $I_1$.**

![Quartic vertex at $I_1$, $V_\mu(p_3)$ left.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-left-quartic-first.png)

The fourth field derivative selects the displayed colour order.

$$
\begin{aligned}-S_{\mathrm{int}}\big|_{V^4}&=-\frac{g^2}{4}\int\!\mathrm d^4x\,\kappa_{AB}C^A{}_{CD}C^B{}_{EF}V_\mu{}^C V_\nu{}^D V^{\mu E}V^{\nu F},\\
-S_{\mathrm{int}}\big|_{V^2\bar\phi\phi}&=-g^2\int\!\mathrm d^4x\,\bar\phi_J(t_A)^J{}_K(t_B)^K{}_I\phi^I V_\mu{}^A V^{\mu B}.\end{aligned}
$$

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_1,\,k_2;\,V_\mu(p_3),\mathcal E(p_1)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{V_\mu(p_3)\mathcal E(p_1)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_3-p_1,q-p_3-p_1-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Quartic vertex at $I_2$.**

![Quartic vertex at $I_2$, $V_\mu(p_3)$ left.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-left-quartic-second.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,V_\mu(p_3)},\\
I_2&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E(p_1),\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{V_\mu(p_3)\mathcal E(p_1)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_3,q-p_3-p_1-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Quadratic curvature insertion.**

![$f^{(2)}_{++}$ on the first input, $V_\mu(p_3)$ left.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-left-curvature.png)

The curvature contracts the external and internal gluons antisymmetrically in their dotted indices.

$$
f^{(2)A}_{++}=\tfrac{g}{2} C^A{}_{BC}V_{+\dot a}{}^BV_+{}^{\dot a C}=\tfrac{g}{2} C^A{}_{BC}\big(V_{+\dot+}{}^BV_{+\dot-}{}^C-V_{+\dot-}{}^BV_{+\dot+}{}^C\big).
$$

The quadratic input emits the third field.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, f^{(2)}_{++}\big(V(p_3),V(k_1)\big)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{V_\mu(p_3)\mathcal E(p_1)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1,q-p_1-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\mathfrak c,\hat f_{++})}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \left[\left(- \frac{5 \left(2 \log\!\frac32 - 1\right)}{28}\right)(V_3-\mathrm i V_0)+\left(- \frac{2 \log\!\frac32 - 1}{6}\right)(V_1-\mathrm i V_2)\right](p_3)\,\mathfrak c(p_1)\,\hat f_{++}(p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\hat f_{++},\mathfrak c)}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \left[\left(\frac{2 \log\!\frac32 - 1}{20}\right)(V_3-\mathrm i V_0)+\left(- \frac{3 \left(2 \log\!\frac32 - 1\right)}{16}\right)(V_1-\mathrm i V_2)\right](p_3)\,\hat f_{++}(p_1)\,\mathfrak c(p_2).\end{aligned}
$$

> **Three cubic vertices.**

![Three cubic vertices, $V_\mu(p_3)$ middle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-middle-box.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,V_\mu(p_3)},\\
I_3&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_3,\,k_4;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_4)\,I_1\,I_2\,I_3\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3,4\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)V_\mu(p_3)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3,k_4)&=(q,q-p_1,q-p_1-p_3,q-p_1-p_3-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\mathfrak c,\hat f_{++})}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \mathfrak c(p_1)\,\left[- \frac{5}{84}\,(V_3-\mathrm i V_0)- \frac{1}{18}\,(V_1-\mathrm i V_2)\right](p_3)\,\hat f_{++}(p_2),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\hat f_{++},\mathfrak c)}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \hat f_{++}(p_1)\,\left[- \frac{1}{60}\,(V_3-\mathrm i V_0)+\frac{1}{16}\,(V_1-\mathrm i V_2)\right](p_3)\,\mathfrak c(p_2).\end{aligned}
$$

> **Quartic vertex at $I_1$.**

![Quartic vertex at $I_1$, $V_\mu(p_3)$ middle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-middle-quartic-first.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1),V_\mu(p_3)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)V_\mu(p_3)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1-p_3,q-p_1-p_3-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Quartic vertex at $I_2$.**

![Quartic vertex at $I_2$, $V_\mu(p_3)$ middle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-middle-quartic-second.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_2,\,k_3;\,V_\mu(p_3),\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)V_\mu(p_3)\mathcal E^\prime(p_2)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1,q-p_1-p_3-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Three cubic vertices.**

![Three cubic vertices, $V_\mu(p_3)$ right.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-right-box.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2)},\\
I_3&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_3,\,k_4;\,V_\mu(p_3)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_4)\,I_1\,I_2\,I_3\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3,4\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)\mathcal E^\prime(p_2)V_\mu(p_3)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3,k_4)&=(q,q-p_1,q-p_1-p_2,q-p_1-p_2-p_3),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\mathfrak c,\hat f_{++})}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \mathfrak c(p_1)\,\hat f_{++}(p_2)\,\left[\frac{5}{84}\,(V_3-\mathrm i V_0)+\frac{1}{18}\,(V_1-\mathrm i V_2)\right](p_3),\\
\left.\sum_{\substack{m\in\{1,2,3,4\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\hat f_{++},\mathfrak c)}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \hat f_{++}(p_1)\,\mathfrak c(p_2)\,\left[- \frac{1}{60}\,(V_3-\mathrm i V_0)+\frac{1}{16}\,(V_1-\mathrm i V_2)\right](p_3).\end{aligned}
$$

> **Quartic vertex at $I_1$.**

![Quartic vertex at $I_1$, $V_\mu(p_3)$ right.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-right-quartic-first.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1),\mathcal E^\prime(p_2)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,V_\mu(p_3)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)\mathcal E^\prime(p_2)V_\mu(p_3)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1-p_2,q-p_1-p_2-p_3),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Quartic vertex at $I_2$.**

![Quartic vertex at $I_2$, $V_\mu(p_3)$ right.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-right-quartic-second.png)

Differentiate the two loop legs first.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{4}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2),V_\mu(p_3)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)Y(-k_3)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)\mathcal E^\prime(p_2)V_\mu(p_3)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1,q-p_1-p_2-p_3),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++},\,\hat f_{++}\mathfrak c\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\ \mathrm{inputs}}&=0.\end{aligned}
$$

> **Quadratic curvature insertion.**

![$f^{(2)}_{++}$ on the second input, $V_\mu(p_3)$ right.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-g3-right-curvature.png)

The quadratic input emits the third field.

$$
\begin{aligned}
I_1&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_1,\,k_2;\,\mathcal E(p_1)},\\
I_2&=\left.\delta^{3}(-S_{\rm int})\right|_{-k_2,\,k_3;\,\mathcal E^\prime(p_2)},\\
\mathcal I_{\Gamma,m}&=\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\bigg[\, X(k_1)f^{(2)}_{++}\big(V(-k_3),V(p_3)\big)\,I_1\,I_2\,\\
&\qquad{}\times\check K_\varepsilon(k_m)\prod_{\substack{j\in\{1,2,3\}\setminus\{m\}\\\mathrm{uncut\ edges}}}P(\varepsilon,L)(k_j)\bigg]_{\mathcal E(p_1)\mathcal E^\prime(p_2)V_\mu(p_3)}.
\end{aligned}
$$

Sum the marked edges at this fixed boundary position.

$$
\begin{aligned}(k_1,k_2,k_3)&=(q,q-p_1,q-p_1-p_2),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \mathfrak c\hat f_{++}\ \mathrm{inputs}}&=0,\qquad \left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{split}}=0,\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\mathfrak c,\hat f_{++})}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \mathfrak c(p_1)\,\hat f_{++}(p_2)\,\left[\left(\frac{5 \left(2 \log\!\frac32 - 1\right)}{28}\right)(V_3-\mathrm i V_0)+\left(\frac{2 \log\!\frac32 - 1}{6}\right)(V_1-\mathrm i V_2)\right](p_3),\\
\left.\sum_{\substack{m\in\{1,2,3\}\\\mathrm{marked\ edges}}}\mathcal I_{\Gamma,m}\right|_{\mathrm{std};\ \hat f_{++}\hat f_{++}\to(\hat f_{++},\mathfrak c)}&=\frac{g^3}{16\pi^2}\\
&\quad{}\times \hat f_{++}(p_1)\,\mathfrak c(p_2)\,\left[\left(- \frac{2 \log\!\frac32 - 1}{20}\right)(V_3-\mathrm i V_0)+\left(\frac{3 \left(2 \log\!\frac32 - 1\right)}{16}\right)(V_1-\mathrm i V_2)\right](p_3).\end{aligned}
$$

For $(\mathcal E,\mathcal E^\prime)=(\mathfrak c,\hat f_{++})$, sum left and right $(V_3-\mathrm i V_0,V_1-\mathrm i V_2)$ coefficients inside the cyclic trace in units of $g^3/(16\pi^2)$.

$$
\begin{aligned}\text{left box and quadratic-letter triangle}&=\left(-\tfrac5{84},-\tfrac1{18}\right)+\left(\tfrac5{28}-\tfrac5{14}\log\tfrac32,\tfrac16-\tfrac13\log\tfrac32\right)\\
&=\left(\tfrac5{42}-\tfrac5{14}\log\tfrac32,\tfrac19-\tfrac13\log\tfrac32\right),\\
\text{right box and quadratic-letter triangle}&=-\left(\tfrac5{42}-\tfrac5{14}\log\tfrac32,\tfrac19-\tfrac13\log\tfrac32\right),\\
\mathcal A\big|_{\operatorname{tr}(\mathcal E\mathcal E^\prime V)}&=(0,0).\end{aligned}
$$

On Konishi, neighboring cuts cancel the order-$g^3$ boxes $\pm\frac{\mathrm{i}\sqrt{2}g^3}{64\pi^2}(\log\frac{4}{3})V_+{}^{\dot{a}E}\bar{\lambda}_{\dot{a}}{}^B\mathfrak{c}^A$ of $Q^{\mathrm{GF}}_{\mathrm{std}}$. The physical result contains no gauge field.

$$
\begin{aligned}\mathcal A_{\text{one cut}}&=+\frac{\mathrm i\sqrt2\,g^3}{64\pi^2}\log\frac43\,V_+{}^{\dot a E}\bar\lambda_{\dot a}{}^B\mathfrak c^A,\\
\mathcal A_{\text{adjacent cut}}&=-\frac{\mathrm i\sqrt2\,g^3}{64\pi^2}\log\frac43\,V_+{}^{\dot a E}\bar\lambda_{\dot a}{}^B\mathfrak c^A,\\
\mathcal A_{\text{one cut}}+\mathcal A_{\text{adjacent cut}}&=0.\end{aligned}
$$

## 6.5 Derivative towers, gaugino letters and the decoupling of $W$

Holomorphic derivatives insert the shifted momenta of Lemma 6.1. The split-sector averages sum to the $R_1$ average of (6.2). Standard-gauge $\log\frac{3}{2}$ terms cancel.

> **Example 6.3** (The derivative tower of the Konishi current).

For adjoint $\operatorname{tr}(\bar{\phi}\,\partial_{+\dot{c}}\hat{\psi}_+)$ at $W = \overline{W} = 0$, every $Q^{\mathrm{GF}}_{\mathrm{std}}$ cut is pole-free. Their sum multiplies the undifferentiated class by the simplex moment of (6.2). With $\varepsilon^{\dot{+}\dot{-}} = +1$ the operator counterterm is

$$
A_{\mathcal{O}} = 2\sqrt{2}\,\mathrm{i}\,g^2\,\operatorname{tr}\!\Big(V_{+\dot{c}}\big(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big) + \bar{\lambda}_{\dot{c}}\,f^{(1)}_{++}\Big); \tag{6.12}
$$

$Q_{\mathrm{BV}} A_{\mathcal{O}}$ reproduces $A_P + \{A_S, \mathcal{O}\}_0$ on $\mathfrak{c}\,\bar{\lambda}$, which is (3.24) with $A_1 = 0$.

Adding the partner whose free variation supplies the $\mathfrak{c}\,\bar{\lambda}$ terms preserves the differentiated Konishi class of $s_1$.

The chiral superpotential enters $Q^{\mathrm{GF}}_{\mathrm{std}}$ through exact terms alone.

In units of $\frac{1}{16\pi^2}$ the part of $s_1$ of order $W\overline{W}$ on $(\bar{\phi}_J, \hat{\psi}_+{}^I)$ and its primitive are

$$
\Delta_y = +\mathrm{i}\sqrt{2}\log\tfrac{3}{2}\;\overline{W}^{IKL}W_{JML}\,F^M\bar{\phi}_K = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})U_y,\qquad
U_y = \mathrm{i}\sqrt{2}\log\tfrac{3}{2}\;\overline{W}^{IKL}W_{JML}\,P_{\mathrm{ac},0}(F^M)\,\bar{\phi}_K, \tag{6.13}
$$

and on $(\bar{\phi}_I, \hat{f}_{++}{}_B)$ the part of order $gW$ is $2\sqrt{2}\,g\log\frac{3}{2}\,W_{ILM}(t_B)^M{}_N\,F^L\hat{\psi}_+{}^N$, exact in the same way.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$, $P^{\mathrm{split}}_{\phi\bullet} = 0$ removes every $W$ vertex. The class of $s_1$ is independent of $W = (\overline{W})^\dagger$.

Paper III [27], Theorem 4.10, extends the decoupling of $W$ to every loop order.
