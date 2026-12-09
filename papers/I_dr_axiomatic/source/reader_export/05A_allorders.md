# 5A The one-loop supercharge at arbitrary derivative order and coupling power

## 5A.1 The two-site kernel

By Proposition 5.3, $s_0$-cohomology reduces BPS words to holomorphic covariant jets of $\mathcal{N}=1$.

Taylor coefficients of $\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')$ in $(x' - x)^{+\dot{a}}$, $(x'' - x)^{+\dot{a}}$ give $(\partial_+^I\hat{f}_{++}{}_A)(x)(\partial_+^J\hat{f}_{++}{}_B)(x)$, with $\partial_+^I = \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}$ for multi-index $I$.

The one-loop triangle determines the derivative weights.

Its Feynman parameters range over the two-simplex

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

interpolating between $x'$ and $x''$.

> **Figure 5.3(d)**

![Figure 5.3(d). Coordinates \((r_1,r_2)\) and ordered corner outputs \((x_1,x_2)\).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-53-d-physical.png)

In order \(p_1,p_2\), read the output momenta from the shifted exponent (5.17).

$$
k' = (1 - r_1)p_1 + (1 - r_1 - r_2)p_2,\qquad
  k'' = r_1 p_1 + (r_1 + r_2)p_2,\qquad
  \mathrm{e}^{\mathrm{i} k'\cdot x' + \mathrm{i} k''\cdot x''} = \mathrm{e}^{\mathrm{i} p_1\cdot x_1 + \mathrm{i} p_2\cdot x_2}, \tag{5.17}
$$

$$
\begin{aligned}
x_1&=(1-r_1)x^\prime+r_1x^{\prime\prime},\qquad x_2=(1-r_1-r_2)x^\prime+(r_1+r_2)x^{\prime\prime},\\
p_1\cdot x_1+p_2\cdot x_2&=\big[(1-r_1)p_1+(1-r_1-r_2)p_2\big]\cdot x^\prime\\
&\quad+\big[r_1p_1+(r_1+r_2)p_2\big]\cdot x^{\prime\prime}.
\end{aligned}
$$

$$
\begin{aligned}
R_1&=\{(r_1,r_2):0\le r_1\le1,\ 0\le r_2\le1-r_1\},
\end{aligned}
$$

> **Combine $n$ denominators $D_i = (\ell + P_i)^2$ with $x_i$. Shifting by $\ell \mapsto \ell - \sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i$ gives $(\ell^2 + \Delta_x)^n$, $\Delta_x = \sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i^2 - (\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i)^2$. Under ($P_i\cdot P_j = 0$), $\Delta_x$ vanishes. Masters (5.7) are independent of it.**

> **The columns give $C^E{}_{AF}C^F{}_{BG}(\partial_{+\dot a}\hat f_{++}{}_E)_{x_1}(\partial_+{}^{\dot a}\mathfrak c^G)_{x_2}$, $-C^F{}_{AE}C^G{}_{BF}(\partial_{+\dot a}\mathfrak c^E)_{x_1}(\partial_+{}^{\dot a}\hat f_{++}{}_G)_{x_2}$ in order (5.18).**

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

$$
\begin{aligned}
\begin{array}{c|cc}\text{triangle}&\hat f_{++}(x_1),\mathfrak c(x_2)&\mathfrak c(x_1),\hat f_{++}(x_2)\\\hline \mathrm{(a)}&r_1&1-r_1-r_2\\\mathrm{(b)}&1-r_1&r_1+r_2\\\text{sum}&1&1\end{array}\\&\int_0^1\!\mathrm dr_1\int_0^{1-r_1}\!\mathrm dr_2\,r_1^i r_2^j(1-r_1-r_2)^k=\frac{i!j!k!}{(i+j+k+2)!},\quad i,j,k\in\mathbb Z_{\ge0}.
\end{aligned}
$$

> **Equal mixing-line momenta give fibre length $r_1$. By zero flux ((5.19)), the boxes and triangles each supply half the plane-wave integral.**

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

> **Lemma 5.4 (Pure-SYM BMHV triangles and $S_{\lambda\mathfrak{c}'}$ boxes localize onto $R_1$).**

At $g^2$ use (4.17) on $\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')$, $\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')$ with off-shell barred momenta $p_1, p_2$ and components $p_{i,\pm\dot{a}}$ (Figure 5.3).

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

(a) At $\mathcal O(\xi)$ the three-line graphs contract hat momentum from (4.13) with the gaugino numerator or antighost derivative, giving $\hat\ell^2$.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

The shifted barred loop momenta in $\ell$ drop out.

Assign $r_1$,$r_2$,$1 - r_1 - r_2$ in propagator order, with $(r_1, r_2) \in R_1$. Evaluate phase $\mathrm{e}^{\mathrm{i} k'\cdot x' + \mathrm{i} k''\cdot x''}$ at

$$
k' = (1 - r_1)p_1 + (1 - r_1 - r_2)p_2,\qquad
  k'' = r_1 p_1 + (r_1 + r_2)p_2,\qquad
  \mathrm{e}^{\mathrm{i} k'\cdot x' + \mathrm{i} k''\cdot x''} = \mathrm{e}^{\mathrm{i} p_1\cdot x_1 + \mathrm{i} p_2\cdot x_2}, \tag{5.17}
$$

placing the outputs at $x_1, x_2$ of (5.16) with weight affine in $(r_1, r_2)$.

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

(b) At $S_{\lambda\mathfrak c'}$ each $\mathcal O(\xi^2)$ box on $\mathfrak c^A(x')\hat f_{++}{}_B(x'')$ has equal ghost and gaugino momenta at corner $(x'',x'')$ (Figure 5.3(c)).

Their parameters sum to $r_1$. Integrating the length-$r_1$ fibre gives $R_1$.

> **Proof.**

A three-line $1/\varepsilon$ pole requires quadratic loop momentum.

At (4.13) the hats give $\hat{\ell}^2$. By (5.7), higher barred powers give $\bar{g}^{\mu\nu}$, possibly times $\Delta_x$, forbidden by charge.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

The barred $\mathrm{SU}(2)_+\times\mathrm{SU}(2)_-$ generators commute with $\gamma_5$ and the hat generators. Each graph conserves $J_L$ of $\mathrm{SU}(2)_+$ ($\pm\frac{1}{2}$ on $\pm$, $-\frac{1}{2}$ on $Q_-$).

On $(\partial_+^{m_1}\hat{f}_{++}{}_A)(\partial_+^{m_2}\hat{f}_{++}{}_B)$ the gaugino, gluon and $m_1 + m_2 + 2$ momenta carry $J_L = \frac{3}{2} + \frac{m_1+m_2}{2}$. Dotted parity selects $\bar{\lambda}_{\dot{a}}$. Saturation requires gluon $V_{+\dot{a}}$ and momenta $p_{+\dot{a}}$.

Charge saturation excludes $V_{-\dot{a}}$, $p_{-\dot{a}}$, $p_i\cdot p_j$ and $\Delta_x$, including on the ghost pair.

On $R_1$ of $\int\frac{\mathrm d^d\ell}{D_1D_{\mathrm m}D_2}=2\int_{R_1}\mathrm dr_1\,\mathrm dr_2\int\frac{\mathrm d^dl}{(l^2+\Delta_x)^3}$, $(k', k'')$ takes $(p_1+p_2, 0)$ at $(0,0)$, $(0, p_1+p_2)$ at $(1,0)$ and $(p_1, p_2)$ at $(0,1)$. Interpolation gives (5.17).

$$
k' = (1 - r_1)p_1 + (1 - r_1 - r_2)p_2,\qquad
  k'' = r_1 p_1 + (r_1 + r_2)p_2,\qquad
  \mathrm{e}^{\mathrm{i} k'\cdot x' + \mathrm{i} k''\cdot x''} = \mathrm{e}^{\mathrm{i} p_1\cdot x_1 + \mathrm{i} p_2\cdot x_2}, \tag{5.17}
$$

The two-valent vertex $S_{\lambda\mathfrak{c}'}$ conserves momentum, proving (b).

At arbitrary momenta, saturating $J_L$ in $\mathrm{SU}(2)_+$ excludes antiholomorphic outputs.

> **The off-shell remainder is the $\lambda_-$ equation of motion, shifted by the $s_0$-exact higher-derivative $\lambda^{\ddagger -}$ counterterm in (4.5).**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

At every derivative order, the $(r_1, r_2)$ terms cancel, leaving flat measure on $R_1$ (every derivative pattern, per-diagram densities).

> **Theorem 5.5 (Per-diagram merge and the bilocal supercharge on every derivative pattern).**

For compact Lie algebra $\mathfrak{g}$, the order-$g^2$ weights in Figure 5.3 sum to $1$ on $R_1$.

Modulo $\operatorname{im} s_0$, this gives $s_1[\mathfrak{c}^A(x')\,\mathfrak{c}^B(x'')] = 0$ and

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

> **At coincidence the covariant jets ((5.25)) on both outputs of (5.18) give (5.3) and open curvature tensor (5.4) through $g^4 V^3\bar\lambda$.**

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

$$
s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) = -\frac{g^2}{4\pi^2}\,C^A{}_{FD}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}. \tag{5.3}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

> **Proof.**

The exponent $N(r_1, r_2) := \mathrm{i}(p_1\cdot x_1 + p_2\cdot x_2)$ on $R_1$ gives $\partial_{r_1}N = \mathrm{i}(x'' - x')\cdot(p_1 + p_2)$ and $\partial_{r_2}N = \mathrm{i}(x'' - x')\cdot p_2$.

Step 1: pointwise merge on $\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')$.

![Figure 5.3(a). Incoming \(V_\mu(p_1)\),\(\bar\lambda_{\dot a}(p_2)\) at the gaugino–gluon vertices. Brackets give Feynman parameters. The double rail marks contact at \(x^\prime\).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-53-a-physical.png)

The Fourier factors retain the two insertion positions and generate their holomorphic jets. Mark the first curvature as drawn. Each labelled contraction has symmetry factor one. For the second mark exchange the two curvature labels and positions before applying the endpoint derivatives.

$$
\begin{aligned}
\left.\mathrm{5.3(a)}_d\right|_{A\,\mathrm{marked}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{ADH}\kappa^{HI}C_{IBC}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times (-2\mathrm i)(-\mathrm i\hat\ell_m)\,\mathrm i(\ell+p_1+p_2)_{+\dot c}\\
&\times(\sigma^R)_+{}^{\dot c}V_M{}^D(p_1)\,\Gamma^m\\
&\times\big[(\mathrm i\not\ell)\gamma^M\,\mathrm i(\not\ell+\not p_1)\gamma_R\lambda^C(p_2)\big]_+.
\end{aligned}
$$

After contact, route \(\ell,\ell+p_1,\ell+p_1+p_2\) around both vertices of weight \(g\) each. The hat pair gives off-shell integral (5.7).

$$
\begin{aligned}
&l=\ell+(1-r_1)p_1+(1-r_1-r_2)p_2
\end{aligned}
$$

In site order \(p_1,p_2\) use \(p_{+\dot a}p_+{}^{\dot a}=0\), projecting the gluon to \(\hat f_{++}(p)|_V=\mathrm i p_{+\dot a}V_+{}^{\dot a}(p)\) and \(\bar\lambda_{\dot a}(p)\) to \(-\mathrm i p_{+\dot a}\mathfrak c(p)/2\).

$$
\begin{aligned}
\left.k^{\prime\prime}_{+\dot a}p_{2,+}{}^{\dot a}\right|_{l=0}&=r_1\,p_{1,+\dot a}p_{2,+}{}^{\dot a},\\
\left.p_{1,+\dot a}k^\prime_+{}^{\dot a}\right|_{l=0}&=(1-r_1-r_2)\,p_{1,+\dot a}p_{2,+}{}^{\dot a}.
\end{aligned}
$$

$$
\begin{aligned}
&\left.s_1[\hat f_{++}{}_A(x^\prime)\hat f_{++}{}_B(x^{\prime\prime})]\right|_{\mathrm{5.3(a)},\,\mathrm{two\ sites}}\\
&=\frac{g^2}{8\pi^2}\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\Big[r_1\,C^E{}_{AF}C^F{}_{BG}\,\big(\partial_{+\dot a}\hat f_{++}{}_E\big)(x_1)\big(\partial_+{}^{\dot a}\mathfrak c^G\big)(x_2)\\
&\hspace{2.6em}-(1-r_1-r_2)\,C^F{}_{AE}C^G{}_{BF}\,\big(\partial_{+\dot a}\mathfrak c^E\big)(x_1)\big(\partial_+{}^{\dot a}\hat f_{++}{}_G\big)(x_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,(r_1,1-r_1-r_2)&=\int_0^1\!\mathrm dr_1\,\big(r_1(1-r_1),\tfrac12(1-r_1)^2\big)=\big(\tfrac16,\tfrac16\big).
\end{aligned}
$$

![Figure 5.3(b). Gaugino \(p_1\) meets the cut. Both gluons join \(V_\mu(p_2)\) at the cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-53-b-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.3(b)}_d\right|_{A\,\mathrm{marked}}={}&\underbrace{1}_{\rm symmetry}\,(-g)(\mathrm i g) C_{AHC}\kappa^{HI}C_{IDB}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times (-2\mathrm i)(-\mathrm i\hat\ell_m)\,\mathrm i(\ell+p_1+p_2)_{+\dot c}\\
&\times(\sigma^R)_+{}^{\dot c}V^{ND}(p_2)\,V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)\\
&\times\Gamma^m\big[(\mathrm i\not\ell)\gamma^P\lambda^C(p_1)\big]_+,\\
V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)={}&g_{PN}(\ell+p_1-p_2)_R+g_{NR}(\ell+p_1+2p_2)_P\\
&-g_{RP}(2\ell+2p_1+p_2)_N.
\end{aligned}
$$

Route \(\ell\),\(\ell+p_1\),\(\ell+p_1+p_2\) from the upper line. Shift as in (a) and project antisymmetric momentum products onto both orders.

$$
\begin{aligned}
\left.k^\prime_{+\dot a}p_{2,+}{}^{\dot a}\right|_{l=0}&=(1-r_1)\,p_{1,+\dot a}p_{2,+}{}^{\dot a},\\
\left.p_{1,+\dot a} k^{\prime\prime}_+{}^{\dot a}\right|_{l=0}&=(r_1+r_2)\,p_{1,+\dot a}p_{2,+}{}^{\dot a}.
\end{aligned}
$$

$$
\begin{aligned}
&\left.s_1[\hat f_{++}{}_A(x^\prime)\hat f_{++}{}_B(x^{\prime\prime})]\right|_{\mathrm{5.3(b)},\,\mathrm{two\ sites}}\\
&=\frac{g^2}{8\pi^2}\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\Big[(1-r_1)\,C^E{}_{AF}C^F{}_{BG}\,\big(\partial_{+\dot a}\hat f_{++}{}_E\big)(x_1)\big(\partial_+{}^{\dot a}\mathfrak c^G\big)(x_2)\\
&\hspace{2.6em}-(r_1+r_2)\,C^F{}_{AE}C^G{}_{BF}\,\big(\partial_{+\dot a}\mathfrak c^E\big)(x_1)\big(\partial_+{}^{\dot a}\hat f_{++}{}_G\big)(x_2)\Big].
\end{aligned}
$$

$$
\begin{aligned}
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,(1-r_1,r_1+r_2)&=\int_0^1\!\mathrm dr_1\,\big((1-r_1)^2,\tfrac12(1-r_1^2)\big)=\big(\tfrac13,\tfrac13\big).
\end{aligned}
$$

Project the shifted two-gaugino and three-gluon numerators (Figures 5.3(a), 5.3(b)) using $\bar{\lambda}_{\dot{a}}{}^G(p) \mapsto -\frac{\mathrm{i}}{2}p_{+\dot{a}}\mathfrak{c}^G(p)$ on outgoing gauginos.

The two-gaugino densities are $r_1$ on $C^E{}_{AF}C^F{}_{BG}(\partial_{+\dot{a}}\hat{f}_{++}{}_E|_{x_1})(\partial_+{}^{\dot{a}}\mathfrak{c}^G|_{x_2})$ and $1 - r_1 - r_2$ on $-C^F{}_{AE}C^G{}_{BF}(\partial_{+\dot{a}}\mathfrak{c}^E|_{x_1})(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G|_{x_2})$. The three-gluon densities are respectively $1 - r_1$ and $r_1 + r_2$.

The sum is constant pointwise on $R_1$,

$$
r_1 + (1 - r_1) = 1,\qquad (1 - r_1 - r_2) + (r_1 + r_2) = 1,
$$

which is the third line of (5.18).

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

The double insertion with $\tfrac12\{S_0,S_0\}_d$ needs another cubic vertex, hence starts at $g^3$.

Step 2. Zero boundary flux on ghost pairs.

![Figure 5.3(c1). Mixing \(S_{\lambda\mathfrak c^\prime}\), contact \(x^{\prime\prime}\), zero-momentum \(\xi\). Upper and lower legs carry (\(C\),\(p_1\)) and (\(E\),\(p_2\)).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-53-c1-physical.png)

Trace the spinor chain from the cut to the mixing vertex, as in Figure 5.1(a4). In this direction the cut-side gaugino carries $-\ell-p_1-p_2$ and the mixing-side gaugino carries $-\ell$. The two zero-momentum ghost insertions fix the two ends.

$$
\begin{aligned}
\left.\mathrm{5.3(c1)}_d\right|_{\mathrm{drawn}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{BHE}\kappa^{HI} C_{CIJ}\kappa^{JA}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{(\ell^2)^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times (+2\mathrm i)\,\mathrm i(\hat\ell+\hat p_1+\hat p_2)_m\\
&\times\Gamma^m\big[-\mathrm i(\not\ell+\not p_1+\not p_2)\gamma^R\lambda^{E}(p_2)\big]_+\\
&\times\bar\lambda^{C}(p_1)\gamma_R\,(-\mathrm i\not\ell)C_d\,\big[-\bar\xi\not\ell\big]^{\rm T}.
\end{aligned}
$$

Ghost–gaugino mixing gives common denominator \(1/\ell^2\). Under \(x_3+x_4=r_1\) on \(x_3,x_4\), integrating \(x_3\) at fixed \(r_1\) gives \(r_1\).

$$
\begin{aligned}
&\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{1}{(\ell^2)^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\[-.2em]&=6\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\int_0^{r_1}\!\mathrm dx_3\int\!\frac{\mathrm d^d l}{(2\pi)^d}\frac{1}{(l^2+\Delta_r)^4}\\
&=6\int_{R_1}\!r_1\,\mathrm dr_1\,\mathrm dr_2\int\!\frac{\mathrm d^d l}{(2\pi)^d}\frac{1}{(l^2+\Delta_r)^4}.
\end{aligned}
$$

At \(N=\mathrm i(p_1\cdot x_1+p_2\cdot x_2)\),\(K(r)=(1-r_1)p_1+(1-r_1-r_2)p_2\), projecting gauginos in diagram order gives half the density (5.19) with both boundary terms.

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

$$
\begin{aligned}
&\frac14r_1\big[3-\mathrm i(x^{\prime\prime}-x^\prime)\cdot K(r)\big]\,\mathrm e^N\\
&=\frac14\mathrm e^N-\frac14\partial_{r_1}\big[r_1(1-r_1)\mathrm e^N\big]+\frac14\partial_{r_2}\big[r_1r_2\mathrm e^N\big].
\end{aligned}
$$

At coincidence use (mixing, gluon) order. For \((\mathrm{bar},\mathrm{bar}),(\mathrm{bar},\mathrm{hat}),(\mathrm{hat},\mathrm{bar}),(\mathrm{hat},\mathrm{hat})\), Wick weights \((-1/3,1/12,-1/6,-1/12)/(-1/2)=(2/3,-1/6,1/3,1/6)\) times \(1/8\) give \((1/12,-1/48,1/24,1/48)\). Ordered ghost-pair contractions.

$$
\begin{aligned}
&-\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\,\big(\mathrm i p_{1,+\dot a}\mathfrak c^{C}(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\mathfrak c^{E}(p_2)\big)\\
&\qquad{}\times\frac14\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\mathrm e^{\mathrm i(p_1\cdot x_1+p_2\cdot x_2)}.
\end{aligned}
$$

The coincident coefficient after removing the plane wave is \(\frac14\int_{R_1}\mathrm dr_1\,\mathrm dr_2=1/8\).

![Figure 5.3(c2). Exchanged gaugino (\(E\),\(p_2\)) at mixing, internal gluon momentum \(\ell+p_2\).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-53-c2-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.3(c2)}_d\right|_{\mathrm{drawn}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{BHC}\kappa^{HI} C_{EIJ}\kappa^{JA}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{(\ell^2)^2(\ell+p_2)^2(\ell+p_1+p_2)^2}\\
&\times (+2\mathrm i)\,\mathrm i(\hat\ell+\hat p_1+\hat p_2)_m\\
&\times\Gamma^m\big[-\mathrm i(\not\ell+\not p_1+\not p_2)\gamma^R\lambda^{C}(p_1)\big]_+\\
&\times\bar\lambda^{E}(p_2)\gamma_R\,(-\mathrm i\not\ell)C_d\,\big[-\bar\xi\not\ell\big]^{\rm T}.
\end{aligned}
$$

Exchange a gluon between gaugino vertices. The fixed probes \(C,p_1\),\(E,p_2\) give \(\ell,\ell,\ell+p_2,\ell+p_2+p_1\), colour \(E\) and phase \(\exp[\mathrm i(p_2\cdot x_1+p_1\cdot x_2)]\).

$$
\begin{aligned}
l&=\ell+(1-r_1)p_2+(1-r_1-r_2)p_1,\\
\left.\frac14r_1\big[3-\mathrm i(x^{\prime\prime}-x^\prime)\cdot\big((1-r_1)p_2+(1-r_1-r_2)p_1\big)\big]\right|_{x^{\prime\prime}=x^\prime}&=\frac34r_1,\\
\frac34\int_{R_1}r_1\,\mathrm dr_1\,\mathrm dr_2&=\frac34\int_0^1r_1(1-r_1)\,\mathrm dr_1=\frac18.
\end{aligned}
$$

$$
\begin{aligned}
&-\frac{g^2}{8\pi^2}\,C^A{}_{FE}C^F{}_{BC}\,\big(\mathrm i p_{2,+\dot a}\mathfrak c^{E}(p_2)\big)\big(\mathrm i p_{1,+}{}^{\dot a}\mathfrak c^{C}(p_1)\big)\\
&\qquad{}\times\frac14\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\mathrm e^{\mathrm i(p_2\cdot x_1+p_1\cdot x_2)}.
\end{aligned}
$$

Exchanging outputs gives \(1/8+1/8=1/4\). At separated inputs exchange the phase in (c1).

On $\mathfrak c^A(x')\hat f_{++}{}_B(x'')$ both $\mathcal O(\xi)$ ghost–gaugino triangles have density $\tfrac14$ on $R_1$.

By Lemma 5.4(b), each $\mathcal{O}(\xi^2)$ box gives half of $W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2) = \tfrac{1}{2}\,r_1\big(3 - \mathrm{i}(x'' - x')\cdot\big[(1 - r_1)p_1 + (1 - r_1 - r_2)p_2\big]\big)$ against $\mathrm{e}^{N}$, with shift $x'' - x'$ of $\hat{f}_{++}{}_B(x'')$.

It satisfies

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

The normal components of $\big(-\frac{1}{2}r_1(1-r_1),\, +\frac{1}{2}r_1 r_2\big)$ on the edges of $R_1$ vanish by $r_1(1-r_1)|_{r_1=0} = 0$, $r_1 r_2|_{r_2=0} = 0$ and $\big[-r_1(1-r_1) + r_1 r_2\big]_{r_1+r_2=1} = -r_1(1 - r_1 - r_2) = 0$.

Zero flux ((5.19)) gives box sum $\tfrac12\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,\mathrm e^N$. Each triangle adds $\tfrac14$, giving unit density.

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

The pair $\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')$ follows by $x' \leftrightarrow x''$.

This gives (5.18), lines one and two. On $\mathfrak{c}^A\mathfrak{c}^B$, Lemma 4.3(b) gives $\{S_0, \mathfrak{c}\}_d = s_0\mathfrak{c}$. Ghost-number conservation by $\tfrac12\{S_0,S_0\}_d$ gives $s_1[\mathfrak{c}\mathfrak{c}] = 0$.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

Step 3: derivative patterns and plane waves.

Derivatives of (5.18) in $x'^{+\dot{b}}$,$x''^{+\dot{b}}$ include every pattern and the $\bar{\lambda}_{\dot{b}}$ channels of Proposition 5.3(2).

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

The plane wave $\mathrm{e}^{N}$ has exponent affine on $R_1$ with corner values $N_{(0,0)} = \mathrm{i}(p_1+p_2)\cdot x'$,$N_{(1,0)} = \mathrm{i}(p_1+p_2)\cdot x''$,$N_{(0,1)} = \mathrm{i} p_1\cdot x' + \mathrm{i} p_2\cdot x''$.

Integrating in $r_1$ then $r_2$ gives the exponential's second divided difference by Hermite–Genocchi,

$$
\int_{R_1}\mathrm{e}^{\mathrm{i} p_1\cdot x_1 + \mathrm{i} p_2\cdot x_2}\,\mathrm{d} r_1\,\mathrm{d} r_2
= \sum_{\substack{k\in\{(0,0),(1,0),(0,1)\}\\\mathrm{corners\ of}\ R_1}}\frac{\mathrm{e}^{N_k}}{\prod_{j\neq k}(N_k - N_j)}, \tag{5.20}
$$

generating all derivative patterns of (5.18).

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

Its coincident limit $x' = x''$ is (5.4) and (5.3) read through Proposition 5.3, because $\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{2}$.

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

$$
s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) = -\frac{g^2}{4\pi^2}\,C^A{}_{FD}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}. \tag{5.3}
$$

## 5A.2 Independent derivatives on the two inputs

At total incoming momentum $k$ the insertion derivative $\partial_{+\dot{b}}$ gives $\mathrm{i} k_{+\dot{b}}$.

Let $I=(\dot a_1,\ldots,\dot a_m)$ and $J=(\dot b_1,\ldots,\dot b_n)$ list the holomorphic derivative slots at $x^\prime$ and $x^{\prime\prime}$.

> **In each colour term of (5.18), $X_1,X_2$ are the differentiated outputs in their displayed order.**

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

> **The two affine positions in (5.16) give**

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

$$
\begin{aligned}
\partial_{x^\prime,+\dot b}&=(1-r_1)\partial_{x_1,+\dot b}+(1-r_1-r_2)\partial_{x_2,+\dot b},\\
\partial_{x^{\prime\prime},+\dot b}&=r_1\partial_{x_1,+\dot b}+(r_1+r_2)\partial_{x_2,+\dot b}.
\end{aligned}\tag{5A.1}
$$

Choose the positions $P\subseteq\{1,\ldots,m\}$ and $Q\subseteq\{1,\ldots,n\}$ whose derivatives hit $X_1$.

The complementary positions hit $X_2$.

The sublists $I_P,J_Q$ preserve slot order.

Write $a=|P|$ and $b=|Q|$.

At $x^\prime=x^{\prime\prime}=x$, the product rule gives

$$
\begin{aligned}
&\left.\partial_{x^\prime,+}^{I}\partial_{x^{\prime\prime},+}^{J}
       [X_1(x_1)X_2(x_2)]\right|_{x^\prime=x^{\prime\prime}=x}\\
&=\sum_{\substack{P\subseteq\{1,\ldots,m\},\ Q\subseteq\{1,\ldots,n\}\\\text{assignments to the first output}}}
 (1-r_1)^a(1-r_1-r_2)^{m-a}r_1^b(r_1+r_2)^{n-b}\\
&\hspace{12mm}\times(\partial_+^{I_P}\partial_+^{J_Q}X_1)(x)
             (\partial_+^{I_{P^c}}\partial_+^{J_{Q^c}}X_2)(x).
\end{aligned}\tag{5A.2}
$$

Expand each triangle numerator in $r_1^i r_2^j(1-r_1-r_2)^k$ with nonnegative $i,j,k$.

The summed density is one, hence $i=j=k=0$.

> **In the mixing boxes expand (5.19) with its full plane wave.**

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

> **The monomial integral in (5A.2) is**

$$
\begin{aligned}
&\left.\partial_{x^\prime,+}^{I}\partial_{x^{\prime\prime},+}^{J}
       [X_1(x_1)X_2(x_2)]\right|_{x^\prime=x^{\prime\prime}=x}\\
&=\sum_{\substack{P\subseteq\{1,\ldots,m\},\ Q\subseteq\{1,\ldots,n\}\\\text{assignments to the first output}}}
 (1-r_1)^a(1-r_1-r_2)^{m-a}r_1^b(r_1+r_2)^{n-b}\\
&\hspace{12mm}\times(\partial_+^{I_P}\partial_+^{J_Q}X_1)(x)
             (\partial_+^{I_{P^c}}\partial_+^{J_{Q^c}}X_2)(x).
\end{aligned}\tag{5A.2}
$$

$$
\begin{aligned}
&\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,r_1^{i+b}r_2^j
 (1-r_1-r_2)^{k+m-a}(1-r_1)^a(r_1+r_2)^{n-b}\\
&=\frac{1}{(m+n+i+j+k+2)!}
\sum_{\substack{0\le h\le a,\ 0\le l\le n-b\\\text{binomial powers}}}
\binom ah\binom{n-b}{l}\\
&\hspace{18mm}\times(i+b+l)!\,(j+h+n-b-l)!\,(k+m-h)! .
\end{aligned}\tag{5A.3}
$$

Indeed $1-r_1=r_2+(1-r_1-r_2)$.

> **Choose $h$ powers of $r_2$ and $l$ of $r_1$ in the respective binomials. This gives the exponents in (5A.3).**

$$
\begin{aligned}
&\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,r_1^{i+b}r_2^j
 (1-r_1-r_2)^{k+m-a}(1-r_1)^a(r_1+r_2)^{n-b}\\
&=\frac{1}{(m+n+i+j+k+2)!}
\sum_{\substack{0\le h\le a,\ 0\le l\le n-b\\\text{binomial powers}}}
\binom ah\binom{n-b}{l}\\
&\hspace{18mm}\times(i+b+l)!\,(j+h+n-b-l)!\,(k+m-h)! .
\end{aligned}\tag{5A.3}
$$

For nonnegative integers $i,j,k$, integrating first in $r_2=(1-r_1)t$ gives

$$
\begin{aligned}
\int_{R_1}\mathrm dr_1\,\mathrm dr_2\;r_1^i r_2^j(1-r_1-r_2)^k
&=\frac{j!\,k!}{(j+k+1)!}\int_0^1r_1^i(1-r_1)^{j+k+1}\,\mathrm dr_1\\
&=\frac{i!\,j!\,k!}{(i+j+k+2)!}.
\end{aligned}
$$

Rows assign the $x^\prime$ derivative, columns the $x^{\prime\prime}$ derivative.

> **Each entry multiplies its ordered derivative product in (5A.2).**

$$
\begin{aligned}
&\left.\partial_{x^\prime,+}^{I}\partial_{x^{\prime\prime},+}^{J}
       [X_1(x_1)X_2(x_2)]\right|_{x^\prime=x^{\prime\prime}=x}\\
&=\sum_{\substack{P\subseteq\{1,\ldots,m\},\ Q\subseteq\{1,\ldots,n\}\\\text{assignments to the first output}}}
 (1-r_1)^a(1-r_1-r_2)^{m-a}r_1^b(r_1+r_2)^{n-b}\\
&\hspace{12mm}\times(\partial_+^{I_P}\partial_+^{J_Q}X_1)(x)
             (\partial_+^{I_{P^c}}\partial_+^{J_{Q^c}}X_2)(x).
\end{aligned}\tag{5A.2}
$$

$$
\begin{aligned}
&\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,
\begin{pmatrix}1-r_1\\1-r_1-r_2\end{pmatrix}
\begin{pmatrix}r_1&r_1+r_2\end{pmatrix}
=\begin{pmatrix}1/12&5/24\\1/24&1/12\end{pmatrix},\\
&\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,(1-r_1)(r_1+r_2)
=\tfrac16+\tfrac16-\tfrac1{12}-\tfrac1{24}=\tfrac5{24}.
\end{aligned}\tag{5A.4}
$$

> **The second-input derivative multiplies both densities of the density table by $k^{\prime\prime}=r_1p_1+(r_1+r_2)p_2$ before integration.**

$$
\begin{aligned}
\begin{array}{c|cc}\text{triangle}&\hat f_{++}(x_1),\mathfrak c(x_2)&\mathfrak c(x_1),\hat f_{++}(x_2)\\\hline \mathrm{(a)}&r_1&1-r_1-r_2\\\mathrm{(b)}&1-r_1&r_1+r_2\\\text{sum}&1&1\end{array}\\&\int_0^1\!\mathrm dr_1\int_0^{1-r_1}\!\mathrm dr_2\,r_1^i r_2^j(1-r_1-r_2)^k=\frac{i!j!k!}{(i+j+k+2)!},\quad i,j,k\in\mathbb Z_{\ge0}.
\end{aligned}
$$

$$
\begin{aligned}
\int_{R_1}\mathrm dr_1\mathrm dr_2\,r_1(r_1,r_1+r_2)&=(\tfrac1{12},\tfrac18),\qquad \int_{R_1}\mathrm dr_1\mathrm dr_2\,(1-r_1)(r_1,r_1+r_2)=(\tfrac1{12},\tfrac5{24}),\\\int_{R_1}\mathrm dr_1\mathrm dr_2\,(1-r_1-r_2)(r_1,r_1+r_2)&=(\tfrac1{24},\tfrac1{12}),\qquad \int_{R_1}\mathrm dr_1\mathrm dr_2\,(r_1+r_2)(r_1,r_1+r_2)=(\tfrac18,\tfrac14),\\\text{each colour structure:}\qquad &\int_{R_1}\mathrm dr_1\mathrm dr_2\,(r_1,r_1+r_2)=(\tfrac16,\tfrac13).
\end{aligned}
$$

> **In (c), contracting barred momenta gives $\mathrm i\theta^{\prime}\cdot(p_1/12+p_2/24)$ per box orientation to (5.23) on the differentiated ghosts of (5.18).**

$$
\tfrac{1}{2}\int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;\tfrac{1}{2}r_1\big(3\,\mathrm{i}\theta'\cdot K(r) + \mathrm{i}\theta'\cdot K(r)\big)
= \int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;r_1\,\mathrm{i}\theta'\cdot K(r)
= \mathrm{i}\theta'\cdot\big(\tfrac{1}{12}\,p_1 + \tfrac{1}{24}\,p_2\big), \tag{5.23}
$$

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

Cut $\hat{f}_{++}{}_A(x')$ with $\partial_{+\dot{b}}$ on $\hat{f}_{++}{}_B(x'')$ (Figure 5.4(a)). Routing from $x'$ fixes input momenta $k' = -\ell$,$k'' = \ell + p_1 + p_2$.

> **Figure 5.4(a)**

![Figure 5.4(a). Derivative \(\mathrm i k^{\prime\prime}_{+\dot b}\) on the returning gluon at the second curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-54-a-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.4(a)}_d\right|_{A\,\mathrm{marked}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{ADH}\kappa^{HI}C_{IBC}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times \mathrm i(\ell+p_1+p_2)_{+\dot b}\,(-2\mathrm i)(-\mathrm i\hat\ell_m)\,\mathrm i(\ell+p_1+p_2)_{+\dot c}\\
&\times(\sigma^R)_+{}^{\dot c}V_M{}^D(p_1)\,\Gamma^m\\
&\times\big[(\mathrm i\not\ell)\gamma^M\,\mathrm i(\not\ell+\not p_1)\gamma_R\lambda^C(p_2)\big]_+.
\end{aligned}
$$

Incoming \(k^\prime=-\ell\),\(k^{\prime\prime}=\ell+p_1+p_2\) at \(V_\mu(p_1)\),\(\bar\lambda_{\dot a}(p_2)\) give derivative \(\mathrm i[l+r_1p_1+(r_1+r_2)p_2]_{+\dot b}\). Its \(l\) part yields the tensor integral (5.7).

The shifted loop momentum in the differentiated curvature gives the local tensor $\Delta_r\bar g_{\mu\nu}/(64\pi^2)$.

The tensor vanishes at \(\Delta_r=0\). At general momenta Lemma 5.4 kills its highest-weight projection. The affine term multiplies both Figure 5.3(a) densities.

$$
\begin{aligned}
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,r_1(r_1,r_1+r_2)&=\big(\tfrac1{12},\tfrac1{12}+\tfrac1{24}\big)=\big(\tfrac1{12},\tfrac18\big),\\
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,(1-r_1-r_2)(r_1,r_1+r_2)&=\big(\tfrac1{24},\tfrac1{24}+\tfrac1{24}\big)=\big(\tfrac1{24},\tfrac1{12}\big).
\end{aligned}
$$

Removing the common plane wave at coincidence gives the full colour and field tensor

$$
\begin{aligned}
&\left.s_1[\hat f_{++}{}_A\,\partial_{+\dot b}\hat f_{++}{}_B]\right|_{\mathrm{5.4(a)},\,\mathrm{two\ sites}}\\
&=\frac{g^2}{8\pi^2}\,C^E{}_{AF}C^F{}_{BG}\,\mathrm i\big(\tfrac1{12}p_1+\tfrac18p_2\big)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{1,+\dot a}\hat f_{++}{}_E(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\mathfrak c^G(p_2)\big)\\[-.1em]&\quad{}-\frac{g^2}{8\pi^2}\,C^F{}_{AE}C^G{}_{BF}\,\mathrm i\big(\tfrac1{24}p_1+\tfrac1{12}p_2\big)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{1,+\dot a}\mathfrak c^E(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\hat f_{++}{}_G(p_2)\big).
\end{aligned}
$$

In colour order $C^E{}_{AF}C^F{}_{BG}$, differentiate $\hat f_{++}{}_E(x_1)$ from $x^\prime$ and $\mathfrak c^G(x_2)$ from $x^{\prime\prime}$.

The weight in units $g^2/(8\pi^2)$ is

$$
\int_{R_1}\mathrm dr_1\,\mathrm dr_2\;r_1(1-r_1)(r_1+r_2)=\tfrac1{12}+\tfrac1{24}-\tfrac1{20}-\tfrac1{60}=\tfrac7{120}.
$$

> **Figure 5.4(b)**

![Figure 5.4(b). Returning gluon at the differentiated curvature, external gaugino \(p_1\) and gluon \(p_2\) at ordinary vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-54-b-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.4(b)}_d\right|_{A\,\mathrm{marked}}={}&\underbrace{1}_{\rm symmetry}\,(-g)(\mathrm i g) C_{AHC}\kappa^{HI}C_{IDB}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times \mathrm i(\ell+p_1+p_2)_{+\dot b}\,(-2\mathrm i)(-\mathrm i\hat\ell_m)\,\mathrm i(\ell+p_1+p_2)_{+\dot c}\\
&\times(\sigma^R)_+{}^{\dot c}V^{ND}(p_2)\,V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)\\
&\times\Gamma^m\big[(\mathrm i\not\ell)\gamma^P\lambda^C(p_1)\big]_+,\\
V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)={}&g_{PN}(\ell+p_1-p_2)_R+g_{NR}(\ell+p_1+2p_2)_P\\
&-g_{RP}(2\ell+2p_1+p_2)_N.
\end{aligned}
$$

Vertices \(\bar\lambda_{\dot a}(p_1)\),\(V_\mu(p_2)\) give derivative \(\mathrm i[r_1p_1+(r_1+r_2)p_2]_{+\dot b}\). The cubic vertex supplies \(1-r_1\),\(r_1+r_2\).

$$
\begin{aligned}
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,(1-r_1)(r_1,r_1+r_2)&=\big(\tfrac16-\tfrac1{12},\tfrac13-\tfrac18\big)=\big(\tfrac1{12},\tfrac5{24}\big),\\
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,(r_1+r_2)(r_1,r_1+r_2)&=\big(\tfrac1{12}+\tfrac1{24},\tfrac1{12}+\tfrac2{24}+\tfrac1{12}\big)=\big(\tfrac18,\tfrac14\big).
\end{aligned}
$$

Removing the coincident plane wave gives both orders,

$$
\begin{aligned}
&\left.s_1[\hat f_{++}{}_A\,\partial_{+\dot b}\hat f_{++}{}_B]\right|_{\mathrm{5.4(b)},\,\mathrm{two\ sites}}\\
&=\frac{g^2}{8\pi^2}\,C^E{}_{AF}C^F{}_{BG}\,\mathrm i\big(\tfrac1{12}p_1+\tfrac5{24}p_2\big)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{1,+\dot a}\hat f_{++}{}_E(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\mathfrak c^G(p_2)\big)\\[-.1em]&\quad{}-\frac{g^2}{8\pi^2}\,C^F{}_{AE}C^G{}_{BF}\,\mathrm i\big(\tfrac18p_1+\tfrac14p_2\big)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{1,+\dot a}\mathfrak c^E(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\hat f_{++}{}_G(p_2)\big).
\end{aligned}
$$

After shift $\ell = l - (1 - r_1)p_1 - (1 - r_1 - r_2)p_2$ the derivative multiplies the original numerator by $\mathrm{i}(l + r_1p_1 + (r_1 + r_2)p_2)_{+\dot{b}}$. The pole requires $\hat{l}^2$.

Contracting $l_{+\dot b}$ with barred momentum gives $\Delta_r\bar g_{\mu\nu}/(64\pi^2)$ (Figure 5.4(a)), zero at $\Delta_r=0$. Lemma 5.4 kills its general highest-weight projection.

Factor $\mathrm{i}(r_1p_1 + (r_1 + r_2)p_2)_{+\dot{b}}$ multiplies density $r_1$ of Theorem 5.5. In position space $\mathrm{i} p_{i,+\dot{b}}$ differentiates the output at $x_i$.

$$
\left.s_1\big[\hat{f}_{++}{}_A,\, \partial_{+\dot{b}}\hat{f}_{++}{}_B\big]\right|_{\text{Fig. 5.4(a)},\,\hat f(x_1)\mathfrak c(x_2)}
= \frac{g^2}{8\pi^2}\,C^E{}_{AF}C^F{}_{BG}\int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;r_1\big(r_1\,\partial_{+\dot{b}}\big|_{x_1} + (r_1 + r_2)\,\partial_{+\dot{b}}\big|_{x_2}\big)\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big). \tag{5.21}
$$

On $\hat{f}_{++}{}_A$, $\hat{l}^2$ saturates the three-line pole, giving $\mathrm{i} k'_{+\dot{b}} \mapsto \mathrm{i}((1 - r_1)p_1 + (1 - r_1 - r_2)p_2)_{+\dot{b}}$.

> **Shifts $\mathrm{e}^{\theta'\cdot\nabla}$,$\mathrm{e}^{\theta''\cdot\nabla}$ on $\hat{f}_{++}{}_A$,$\hat{f}_{++}{}_B$ place the outputs at $x' + \theta'$,$x'' + \theta''$. Summing gives divided difference (5.20).**

$$
\int_{R_1}\mathrm{e}^{\mathrm{i} p_1\cdot x_1 + \mathrm{i} p_2\cdot x_2}\,\mathrm{d} r_1\,\mathrm{d} r_2
= \sum_{\substack{k\in\{(0,0),(1,0),(0,1)\}\\\mathrm{corners\ of}\ R_1}}\frac{\mathrm{e}^{N_k}}{\prod_{j\neq k}(N_k - N_j)}, \tag{5.20}
$$

> **For $\partial_{+\dot{b}}$ on $(p_1, p_2)$, channels of (5.18) receive ($(\frac{1}{12}, \frac{1}{8})$,$(\frac{1}{12}, \frac{5}{24})$) and ($(\frac{1}{24}, \frac{1}{12})$,$(\frac{1}{8}, \frac{1}{4})$). Both sums give $(\frac{1}{6}, \frac{1}{3})$.**

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

$$
\begin{aligned}
s_1\big(\hat{f}_{++}{}_A\,\partial_{+\dot{b}}\hat{f}_{++}{}_B\big)
&= \frac{g^2}{8\pi^2}\,C^E{}_{AF}C^F{}_{BG}\Big[\tfrac{1}{6}\big(\partial_{+\dot{b}}\partial_{+\dot{a}}\hat{f}_{++}{}_E\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big) + \tfrac{1}{3}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big)\big(\partial_{+\dot{b}}\partial_+{}^{\dot{a}}\mathfrak{c}^G\big)\Big]\\
&\quad - \frac{g^2}{8\pi^2}\,C^F{}_{AE}C^G{}_{BF}\Big[\tfrac{1}{6}\big(\partial_{+\dot{b}}\partial_{+\dot{a}}\mathfrak{c}^E\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big) + \tfrac{1}{3}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big)\big(\partial_{+\dot{b}}\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big)\Big],
\end{aligned} \tag{5.22}
$$

Two second-input derivatives give $1/12$ on $x_1$, $1/8$ per mixed assignment, $1/4$ on $x_2$.

For equal directions the mixed assignments sum to $2(1/8)=1/4$.

> **In Figure 5.4(c), contracting barred $\mathrm{i} k'_{+\dot{b}}$ and $S_{\lambda\mathfrak{c}'}$ by (5.7) gives the $x'' - x'$ term of $W_{S_{\lambda\mathfrak{c}'}}$.**

In colour order $C^E{}_{AF}C^F{}_{BG}$, differentiate $\hat f_{++}{}_E(x_1)$ from $x^\prime$ and $\mathfrak c^G(x_2)$ from $x^{\prime\prime}$.

The weight in units $g^2/(8\pi^2)$ is

$$
\int_{R_1}\mathrm dr_1\,\mathrm dr_2\;(1-r_1)^2(r_1+r_2)=\tfrac5{24}-\tfrac7{120}=\tfrac3{20}.
$$

> **Figure 5.4(c1)**

![Figure 5.4(c1). Ghost momentum \(\ell\) gives input factor \(\mathrm i k^\prime_{+\dot b}=-\mathrm i\ell_{+\dot b}\). Mixing-side gaugino momentum \(p_1\).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-54-c1-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.4(c1)}_d\right|_{\mathrm{drawn}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{BHE}\kappa^{HI} C_{CIJ}\kappa^{JA}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{(\ell^2)^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times (-\mathrm i\ell_{+\dot b})\,(+2\mathrm i)\,\mathrm i(\hat\ell+\hat p_1+\hat p_2)_m\\
&\times\Gamma^m\big[-\mathrm i(\not\ell+\not p_1+\not p_2)\gamma^R\lambda^{E}(p_2)\big]_+\\
&\times\bar\lambda^{C}(p_1)\gamma_R\,(-\mathrm i\not\ell)C_d\,\big[-\bar\xi\not\ell\big]^{\rm T}.
\end{aligned}
$$

Exchange a gluon between \(\bar\lambda_{\dot a}{}^C(p_1)\) and \(\bar\lambda^{\dot a E}(p_2)\). Put \(\mathrm i k^\prime_{+\dot b}=\mathrm i[-l+K(r)]_{+\dot b}\), \(K(r)=(1-r_1)p_1+(1-r_1-r_2)p_2\). At coincidence the shift multiplies \(3r_1/4\) and the barred \(l\) contraction adds \(r_1/4\) by (5.7).

$$
\begin{aligned}
&\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\left(\tfrac34r_1+\tfrac14r_1\right)\mathrm i K(r)_{+\dot b}\\
&=\mathrm i\left[p_1\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,r_1(1-r_1)+p_2\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,r_1(1-r_1-r_2)\right]_{+\dot b}\\
&=\mathrm i\left(\frac{p_1}{12}+\frac{p_2}{24}\right)_{+\dot b}.
\end{aligned}
$$

Removing the coincident plane wave gives the projected gaugino pair

$$
\begin{aligned}
&-\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\,\mathrm i\left(\frac{p_1}{12}+\frac{p_2}{24}\right)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{1,+\dot a}\mathfrak c^{C}(p_1)\big)\big(\mathrm i p_{2,+}{}^{\dot a}\mathfrak c^{E}(p_2)\big).
\end{aligned}
$$

The ordered colour factor is $C^A{}_{FC}C^F{}_{BE}$.

> **Differentiate (5.19) at both endpoints before coincidence.**

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

Both derivatives preserve zero flux across every edge.

The sloping-edge components cancel by $-r_1(1-r_1)+r_1r_2=0$.

Before both derivatives the ordered box weight for assignment $x^\prime\to x_1$,$x^{\prime\prime}\to x_2$ is

$$
\begin{aligned}
&(\mathrm i p_1)_{+\dot b}(\mathrm i p_2)_{+\dot c}
\frac14\int_{R_1}(1-r_1)(r_1+r_2)\,\mathrm dr_1\,\mathrm dr_2\\
&\qquad=\frac{5}{96}(\mathrm i p_1)_{+\dot b}(\mathrm i p_2)_{+\dot c}.
\end{aligned}
$$

> **Figure 5.4(c2)**

![Figure 5.4(c2). Exchanged gauginos carry \(\ell+p_2\) after the first vertex and \(p_2\) at mixing.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-54-c2-physical.png)

$$
\begin{aligned}
\left.\mathrm{5.4(c2)}_d\right|_{\mathrm{drawn}}={}&\underbrace{1}_{\rm symmetry}\,(-g)^2 C_{BHC}\kappa^{HI} C_{EIJ}\kappa^{JA}\\
&\times \int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\exp\!\left[-\mathrm i\ell\!\cdot x^\prime+\mathrm i(\ell+p_1+p_2)\!\cdot x^{\prime\prime}\right]}{(\ell^2)^2(\ell+p_2)^2(\ell+p_1+p_2)^2}\\
&\times (-\mathrm i\ell_{+\dot b})\,(+2\mathrm i)\,\mathrm i(\hat\ell+\hat p_1+\hat p_2)_m\\
&\times\Gamma^m\big[-\mathrm i(\not\ell+\not p_1+\not p_2)\gamma^R\lambda^{C}(p_1)\big]_+\\
&\times\bar\lambda^{E}(p_2)\gamma_R\,(-\mathrm i\not\ell)C_d\,\big[-\bar\xi\not\ell\big]^{\rm T}.
\end{aligned}
$$

Route \(\bar\lambda_{\dot a}{}^E(p_2)\) at mixing, \(\bar\lambda^{\dot a C}(p_1)\) at the cut. Shift by \(k^\prime=-l+(1-r_1)p_2+(1-r_1-r_2)p_1\), retaining order \(C^A{}_{FE}C^F{}_{BC}\).

$$
\begin{aligned}
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\tfrac34r_1\big[(1-r_1)p_2+(1-r_1-r_2)p_1\big]&=\tfrac1{16}p_2+\tfrac1{32}p_1,\\
\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\,\tfrac14r_1\big[(1-r_1)p_2+(1-r_1-r_2)p_1\big]&=\tfrac1{48}p_2+\tfrac1{96}p_1.
\end{aligned}
$$

The fixed-probe sum is \(\mathrm i(p_1/24+p_2/12)_{+\dot b}\). In position order \(p_2\) comes first. Removing the common plane wave gives

$$
\begin{aligned}
&-\frac{g^2}{8\pi^2}\,C^A{}_{FE}C^F{}_{BC}\,\mathrm i\left(\frac{p_2}{12}+\frac{p_1}{24}\right)_{+\dot b}\\
&\qquad{}\times \big(\mathrm i p_{2,+\dot a}\mathfrak c^{E}(p_2)\big)\big(\mathrm i p_{1,+}{}^{\dot a}\mathfrak c^{C}(p_1)\big).
\end{aligned}
$$

The ordered colour factor is $C^A{}_{FE}C^F{}_{BC}$.

> **Differentiate (5.19) at both endpoints before coincidence.**

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

Both derivatives preserve zero flux across every edge.

The sloping-edge components cancel by $-r_1(1-r_1)+r_1r_2=0$.

Before both derivatives the ordered box weight for assignment $x^\prime\to x_1$,$x^{\prime\prime}\to x_2$ is

$$
\begin{aligned}
&(\mathrm i p_2)_{+\dot b}(\mathrm i p_1)_{+\dot c}
\frac14\int_{R_1}(1-r_1)(r_1+r_2)\,\mathrm dr_1\,\mathrm dr_2\\
&\qquad=\frac{5}{96}(\mathrm i p_2)_{+\dot b}(\mathrm i p_1)_{+\dot c}.
\end{aligned}
$$

$$
\tfrac{1}{2}\int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;\tfrac{1}{2}r_1\big(3\,\mathrm{i}\theta'\cdot K(r) + \mathrm{i}\theta'\cdot K(r)\big)
= \int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;r_1\,\mathrm{i}\theta'\cdot K(r)
= \mathrm{i}\theta'\cdot\big(\tfrac{1}{12}\,p_1 + \tfrac{1}{24}\,p_2\big), \tag{5.23}
$$

> **matching each triangle by the zero-flux identity (5.19), (derivative orders on the glueball pair, on the ghost pair).**

$$
W_{S_{\lambda\mathfrak{c}'}}(r_1, r_2)\,\mathrm{e}^{N}
= \tfrac{1}{2}\,\mathrm{e}^{N} + \frac{\partial}{\partial r_1}\Big(\!-\tfrac{1}{2}r_1(1 - r_1)\,\mathrm{e}^{N}\Big) + \frac{\partial}{\partial r_2}\Big(+\tfrac{1}{2}r_1 r_2\,\mathrm{e}^{N}\Big). \tag{5.19}
$$

## 5A.3 The coefficient of each power of the gauge coupling

On adjoint $X^A$, the derivative gives $\partial_{+\dot b}X^A$ and gluon vertex $gC^A{}_{BC}V_{+\dot b}{}^B X^C$. Iterating gives

$$
\begin{aligned}
(\nabla_{+\dot a}\nabla_{+\dot b}X)^A
={}&\partial_{+\dot a}\partial_{+\dot b}X^A
+gC^A{}_{BC}(\partial_{+\dot a}V_{+\dot b}{}^B)X^C\\
&+gC^A{}_{BC}\big[V_{+\dot b}{}^B\partial_{+\dot a}X^C
 +V_{+\dot a}{}^B\partial_{+\dot b}X^C\big]\\
&+g^2 C^A{}_{BC} C^C{}_{DE}V_{+\dot a}{}^B V_{+\dot b}{}^D X^E .
\end{aligned}
$$

At $g^j$ differentiate the $g^j$ coefficient or add a gluon to the $g^{j-1}$ coefficient. Symmetrize dotted slots.

$$
\begin{aligned}
\left.\frac{\partial_g^j(\nabla_{+\dot b}X)^A}{j!}\right|_{g=0}
&=\partial_{+\dot b}\left.\frac{\partial_g^j X^A}{j!}\right|_{g=0}
+C^A{}_{BC} V_{+\dot b}{}^B
\left.\frac{\partial_g^{j-1}X^C}{(j-1)!}\right|_{g=0},\qquad j\ge1,\\
\left.(\nabla_{+\dot b}X)^A\right|_{g=0}&=\partial_{+\dot b}\left.X^A\right|_{g=0}.
\end{aligned}
$$

> **Take moments of (5.18) before covariantly completing the output jets.**

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

Symmetrizing the ordered vertices gives the symmetric jet.

Exchanging adjacent covariant derivatives inserts curvature.

> **Proposition 5.6 (Symmetric covariant jets and their external-gluon vertices).**

On $X$ in finite-dimensional $(\mathcal V,\rho_{\mathcal V})$, each connection acts by $-\mathrm i g V_\mu{}^A\rho_{\mathcal V}(t_A)$ in the prescribed order.

(1) Symmetrize the ordered local vertices. Exchanging adjacent slots inserts curvature,

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

(2) On invariant pure-SYM words lift each (5.18) output to its symmetric covariant jet.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

Symmetrize the gaugino index with the derivative indices.

Without added derivatives this gives the two-site term (5.4) and trace class (5.5).

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

In an ordered string (5.24) fixes the curvature for each adjacent exchange.

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

> **Proof.**

Leibniz differentiates the gluons emitted by $\nabla$. For $k$ slots a coupling-independent output ends at $g^k$. Quadratic curvature adds one power of $g$.

In any representation $[\nabla_\mu, \nabla_\nu]X = -\mathrm{i} gf_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X$. Contracting with $\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}$ is antisymmetric in $\dot{a}\dot{b}$ and gives $-\varepsilon_{\dot{a}\dot{b}}f_{++}{}^A$ times $-\mathrm{i} g\rho_{\mathcal{V}}(t_A)X$ by (4.11) and $\varepsilon^{\dot{a}\dot{b}}\varepsilon_{\dot{a}\dot{b}} = -2$.

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

Since $\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}$ restores $\hat{s}^2 = 0$, $s_1$ induces $d_1 = [s_1]$ on $\mathrm{BPS}_1$ (Definition 4.2), the invariant ring of symmetrized covariant $f_{++}$ and $\bar{\lambda}$ jets.

Modulo words with three or more covariant letters, the two-field component fixes each symmetric two-letter coefficient.

Adjacent derivative exchange inserts curvature by (5.24).

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

Moments of (5.18) fix both weights, Figure 5.5 the connection sign. Iterate the vertex with (5.13) for dotted gauginos.

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

$$
\bar{\lambda}_{\dot{b}}{}^B = -\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B - \tfrac{1}{2}\,s_0 V_{+\dot{b}}{}^B,\qquad
  s_0\Big(\!-\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B\Big) = s_0\big(\bar{\lambda}_{\dot{b}}{}^B\big) = +g C^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E. \tag{5.13}
$$

For all loops see Paper III, Proposition 4.8.

### Ordered connection insertions in a symmetric derivative

Contract $r$ dotted slots with commuting holomorphic displacement $\theta^{\prime+\dot a}$, giving $\theta^\prime\!\cdot\partial_+=\theta^{\prime+\dot a}\partial_{+\dot a}$ and $\theta^\prime\!\cdot V_+^A=\theta^{\prime+\dot a}V_{+\dot a}{}^A$.

The contraction is unchanged by symmetrization.

Differentiate the polynomial $r$ times in $\theta^\prime$ and divide by $r!$ to recover the tensor.

Write $[g^h]$ for the Taylor coefficient $\left.\partial_g^h/h!\right|_{g=0}$.

> **For coupling-independent $X$ in representation $\rho_{\mathcal V}$ of (5.24), take $h$ connections in order $A_1,\ldots,A_h$.**

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

Of the $r-h$ remaining derivatives, $a_s$ hit connection $s$ and $b$ hit $X$.

The local rule $\nabla_\mu=\partial_\mu-\mathrm i g V_\mu{}^A\rho_{\mathcal V}(t_A)$ gives, for $0\le h\le r$,

$$
\begin{aligned}
&[g^h](\theta^\prime\!\cdot\nabla_+)^rX\\
&=(-\mathrm i)^h
\sum_{\substack{a_1,\ldots,a_h,b\ge0\\h+b+a_1+\cdots+a_h=r\\\text{derivatives on the connections and }X}}
\frac{r!}{b!\displaystyle\prod_{s=1}^{h}\big[a_s!\,(s+a_1+\cdots+a_s)\big]}\\
&\quad\times
\prod_{s=1}^{h}\left[
\Big((\theta^\prime\!\cdot\partial_+)^{a_s}(\theta^\prime\!\cdot V_+^{A_s})\Big)
\rho_{\mathcal V}(t_{A_s})\right]
(\theta^\prime\!\cdot\partial_+)^b X .
\end{aligned}\tag{5A.5}
$$

Choose $b$ of $r$ slots to differentiate $X$.

The last remaining slot contains innermost connection $A_h$.

Its $a_h$ derivatives must precede it.

Remove them and $A_h$, and repeat for $A_{h-1},\ldots,A_1$.

This gives the integer multiplicity

$$
\binom rb\prod_{s=1}^{h}\binom{s-1+a_1+\cdots+a_s}{a_s}
=\frac{r!}{b!\displaystyle\prod_{s=1}^{h}\big[a_s!\,(s+a_1+\cdots+a_s)\big]}.
$$

> **In (5A.5) the matrix product runs left to right from $s=1$ to $h$.**

$$
\begin{aligned}
&[g^h](\theta^\prime\!\cdot\nabla_+)^rX\\
&=(-\mathrm i)^h
\sum_{\substack{a_1,\ldots,a_h,b\ge0\\h+b+a_1+\cdots+a_h=r\\\text{derivatives on the connections and }X}}
\frac{r!}{b!\displaystyle\prod_{s=1}^{h}\big[a_s!\,(s+a_1+\cdots+a_s)\big]}\\
&\quad\times
\prod_{s=1}^{h}\left[
\Big((\theta^\prime\!\cdot\partial_+)^{a_s}(\theta^\prime\!\cdot V_+^{A_s})\Big)
\rho_{\mathcal V}(t_{A_s})\right]
(\theta^\prime\!\cdot\partial_+)^b X .
\end{aligned}\tag{5A.5}
$$

At $h=0$ the empty product gives one, leaving $(\theta^\prime\!\cdot\partial_+)^rX$.

For $h>r$ the coefficient vanishes.

Split an ordered dotted input into its symmetrization and the difference. Apply the symmetric kernel to the symmetrized term.

> **For two slots (5.24) gives**

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

$$
\begin{aligned}
\nabla_{+\dot a}\nabla_{+\dot b}X
&=\nabla_{+(\dot a}\nabla_{+\dot b)}X+\tfrac12[\nabla_{+\dot a},\nabla_{+\dot b}]X\\
&=\nabla_{+(\dot a}\nabla_{+\dot b)}X+
\tfrac{\mathrm i g}{2}\,\varepsilon_{\dot a\dot b}\,
 f_{++}{}^A\rho_{\mathcal V}(t_A)X .
\end{aligned}
$$

For $r$ slots, subtract each of the $r!$ permutations from the input and weight the sum by $1/r!$.

> **Resolve each permutation into adjacent exchanges using (5.24).**

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

Left derivatives act by Leibniz on the inserted curvature and remaining word.

Each commutator removes two slots. Iteration leaves symmetric jets and explicit curvatures.

> **For each inserted curvature use $f_{++}{}^A=\hat f_{++}{}^A-2\mathrm i\kappa^{AB}\lambda^{\ddagger-}{}_B$ from (4.12).**

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

Apply the two-site kernel to the completed-letter terms.

> **For raw antifield terms retain each power of $g$ in (4.17).**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

![Figure 5A.1(a). One connection on a twice-differentiated gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-5a-local-one-gluon.png)

For $X=\bar\lambda_{\dot a}$ the adjoint connection gives $g C^A{}_{BC}V_{+\dot b}{}^B\bar\lambda_{\dot a}{}^C$.

The external gluon and gaugino carry $q$,$p$.

Removing plane wave $\exp(\mathrm i(p+q)\cdot x)$, the two connection placements give

$$
\begin{aligned}
&\left.[g](\theta^\prime\!\cdot\nabla_+)^2\bar\lambda_{\dot a}{}^A
 \right|_{V^B(q)\bar\lambda^C(p)}
=C^A{}_{BC}(\theta^\prime\!\cdot V_+^B)(q)\bar\lambda_{\dot a}{}^C(p)\\
&\quad\times\mathrm i\theta^{\prime+\dot b}
 \big[(p+q)_{+\dot b}+p_{+\dot b}\big]
=\mathrm i C^A{}_{BC}\theta^{\prime+\dot b}(2p+q)_{+\dot b}
    (\theta^\prime\!\cdot V_+^B)(q)\bar\lambda_{\dot a}{}^C(p).
\end{aligned}
$$

![Figure 5A.1(b). Two ordered connections on a three-times-differentiated gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-5a-local-two-gluons.png)

Take $V^B(q_1),V^D(q_2),\bar\lambda^E(p)$ as distinct probes.

Colour order $B,D$ leaves one ordinary derivative.

Its positions before, between and after the connections give

$$
\begin{aligned}
&\left.[g^2](\theta^\prime\!\cdot\nabla_+)^3\bar\lambda_{\dot a}{}^A
\right|_{V^B(q_1)V^D(q_2)\bar\lambda^E(p)}\\
&=\mathrm i C^A{}_{BH}C^H{}_{DE}(\theta^\prime\!\cdot V_+^B)(q_1)
(\theta^\prime\!\cdot V_+^D)(q_2)\bar\lambda_{\dot a}{}^E(p)\\
&\quad\times\theta^{\prime+\dot b}
\big[(p+q_1+q_2)_{+\dot b}+(p+q_2)_{+\dot b}+p_{+\dot b}\big]
+\big((B,q_1)\leftrightarrow(D,q_2)\big),\\
&(p+q_1+q_2)+(p+q_2)+p=3p+q_1+2q_2 .
\end{aligned}
$$

### One-loop coefficients at fixed derivative and coupling degree

> **Multiply each term of (5A.2) by the signed colour tensor of (5.18).**

$$
\begin{aligned}
&\left.\partial_{x^\prime,+}^{I}\partial_{x^{\prime\prime},+}^{J}
       [X_1(x_1)X_2(x_2)]\right|_{x^\prime=x^{\prime\prime}=x}\\
&=\sum_{\substack{P\subseteq\{1,\ldots,m\},\ Q\subseteq\{1,\ldots,n\}\\\text{assignments to the first output}}}
 (1-r_1)^a(1-r_1-r_2)^{m-a}r_1^b(r_1+r_2)^{n-b}\\
&\hspace{12mm}\times(\partial_+^{I_P}\partial_+^{J_Q}X_1)(x)
             (\partial_+^{I_{P^c}}\partial_+^{J_{Q^c}}X_2)(x).
\end{aligned}\tag{5A.2}
$$

$$
\begin{aligned}
s_1\big[\mathfrak{c}^A(x')\,\hat{f}_{++}{}_B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^A{}_{FC}C^F{}_{BE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\mathfrak{c}^B(x'')\big] &= -\frac{g^2}{8\pi^2}\,C^F{}_{AC}C^B{}_{FE}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\big(\partial_{+\dot{a}}\mathfrak{c}^C\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big|_{x_2}\big),\\
s_1\big[\hat{f}_{++}{}_A(x')\,\hat{f}_{++}{}_B(x'')\big] &= \frac{g^2}{8\pi^2}\int_{R_1}\mathrm{d} r_1\,\mathrm{d} r_2\;\Big[C^E{}_{AF}C^F{}_{BG}\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big)\\
&\qquad\qquad\qquad\qquad\qquad\quad - C^F{}_{AE}C^G{}_{BF}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\hat{f}_{++}{}_G\big|_{x_2}\big)\Big].
\end{aligned} \tag{5.18}
$$

> **Use the factorial weight (5A.3) with $i=j=k=0$.**

$$
\begin{aligned}
&\int_{R_1}\mathrm dr_1\,\mathrm dr_2\,r_1^{i+b}r_2^j
 (1-r_1-r_2)^{k+m-a}(1-r_1)^a(r_1+r_2)^{n-b}\\
&=\frac{1}{(m+n+i+j+k+2)!}
\sum_{\substack{0\le h\le a,\ 0\le l\le n-b\\\text{binomial powers}}}
\binom ah\binom{n-b}{l}\\
&\hspace{18mm}\times(i+b+l)!\,(j+h+n-b-l)!\,(k+m-h)! .
\end{aligned}\tag{5A.3}
$$

> **Apply lift (5.25) to each output jet, including the contracted kernel derivative.**

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

A ghost jet with $k\ge1$ derivatives gives $-2$ times a gaugino with $k-1$ covariant derivatives. Symmetrize its spinor and derivative indices together.

Curvature jets retain every derivative.

For lifted factors $X_1(g),X_2(g)$ the coefficient at $g^j$ is

Use $\kappa$ to move the curvature's adjoint index.

> **Its constant and linear terms in $g$ follow from (4.11) and (4.12).**

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

$$
\begin{aligned}
[g^j]\big(g^2 X_1(g)X_2(g)\big)
&=\sum_{\substack{h_1,h_2\ge0,\ h_1+h_2=j-2\\\text{coupling powers on the two outputs}}}
 ([g^{h_1}]X_1(g))([g^{h_2}]X_2(g)),\\
[g^0]\hat f_{++}{}^A&=\partial_{+\dot a}V_+{}^{\dot a A}+2\mathrm i\kappa^{AB}\lambda^{\ddagger-}{}_B,\\
[g^1]\hat f_{++}{}^A&=\tfrac12 C^A{}_{BC}V_{+\dot a}{}^B V_+{}^{\dot a C}.
\end{aligned}\tag{5A.6}
$$

> **For $[g^h](\theta^\prime\!\cdot\nabla_+)^r\hat f_{++}$ use (5A.5) with $h$ connections on $[g^0]\hat f_{++}$ and $h-1$ on $[g^1]\hat f_{++}$.**

$$
\begin{aligned}
&[g^h](\theta^\prime\!\cdot\nabla_+)^rX\\
&=(-\mathrm i)^h
\sum_{\substack{a_1,\ldots,a_h,b\ge0\\h+b+a_1+\cdots+a_h=r\\\text{derivatives on the connections and }X}}
\frac{r!}{b!\displaystyle\prod_{s=1}^{h}\big[a_s!\,(s+a_1+\cdots+a_s)\big]}\\
&\quad\times
\prod_{s=1}^{h}\left[
\Big((\theta^\prime\!\cdot\partial_+)^{a_s}(\theta^\prime\!\cdot V_+^{A_s})\Big)
\rho_{\mathcal V}(t_{A_s})\right]
(\theta^\prime\!\cdot\partial_+)^b X .
\end{aligned}\tag{5A.5}
$$

An out-of-range insertion number gives zero.

The generators act on the entire curvature.

Differentiate both factors of its quadratic term.

Let $m,n$ count additional input derivatives.

The kernel adds two dotted output derivatives.

Subtract one slot per ghost-to-gaugino conversion. Add the intrinsic coupling power for a quadratic curvature.

A gauge-invariant word's two-site class admits the powers

$$
\begin{array}{c|c|c}
\text{ordered input letters}&\text{remaining connection slots}&\text{possible powers }g^j\\ \hline
\mathfrak c,\mathfrak c&\text{zero kernel}&\text{none}\\
\mathfrak c,\hat f_{++}\ \text{or}\ \hat f_{++},\mathfrak c&m+n&2\le j\le m+n+2\\
\hat f_{++},\hat f_{++}&m+n+1&2\le j\le m+n+4
\end{array}\tag{5A.7}
$$

> **For input $\bar\lambda_{\dot b}$, (5.13) contributes $-\tfrac12$ and one extra ghost derivative in cohomology.**

$$
\bar{\lambda}_{\dot{b}}{}^B = -\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B - \tfrac{1}{2}\,s_0 V_{+\dot{b}}{}^B,\qquad
  s_0\Big(\!-\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B\Big) = s_0\big(\bar{\lambda}_{\dot{b}}{}^B\big) = +g C^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E. \tag{5.13}
$$

Thus $\hat f_{++},\bar\lambda$ and $\bar\lambda,\hat f_{++}$ have $j\le m+n+3$ for $m,n$ additional physical derivatives.

Two gaugino inputs give zero here.

Keep spectators ordered and include the two-site Koszul sign of the one-loop specialization of the fan formula.

One derivative at $x^\prime$ on inputs $\mathfrak c^A,\hat f_{++}{}_B$ gives flat moments $1/3$,$1/6$.

Each output ghost derivative contributes $-2$ in the physical representative.

Parentheses symmetrize dotted slots with unit weight.

Raising the second contraction with $\varepsilon^{\dot a\dot d}$ gives

$$
\begin{aligned}
&\left.s_1\big[(\nabla_{+\dot b}\mathfrak c)^A\hat f_{++}{}_B\big]\right|_{\mathrm{two\ sites}}\\
&\equiv-\frac{g^2}{2\pi^2}C^A{}_{FC}C^F{}_{BE}
\left[\tfrac13(\nabla_{+(\dot b}\bar\lambda_{\dot a)})^C\bar\lambda^{\dot a E}
+\tfrac16\bar\lambda_{\dot a}{}^C\varepsilon^{\dot a\dot d}
(\nabla_{+(\dot b}\bar\lambda_{\dot d)})^E\right],\\
&\left.s_1\big[(\nabla_{+\dot b}\mathfrak c)^A\hat f_{++}{}_B\big]\right|_{\mathrm{two\ sites},\,g^3}\\
&\equiv-\frac{g^3}{2\pi^2}C^A{}_{FC}C^F{}_{BE}
\left[\tfrac13 C^C{}_{HL} V_{+(\dot b}{}^H\bar\lambda_{\dot a)}{}^L\bar\lambda^{\dot a E}
+\tfrac16\bar\lambda_{\dot a}{}^C\varepsilon^{\dot a\dot d}
C^E{}_{HL}V_{+(\dot b}{}^H\bar\lambda_{\dot d)}{}^L\right].
\end{aligned}\tag{5A.8}
$$

> **At $m=n=0$ the mixed and curvature pairs give (5.3) and (5.4).**

$$
s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) = -\frac{g^2}{4\pi^2}\,C^A{}_{FD}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}. \tag{5.3}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

> **In raw ghost–curvature representative (5.2), $g^3\lambda^{\ddagger-}\mathfrak c\mathfrak c$ occurs at $m=n=0$.**

$$
\begin{aligned}
  s_1\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) &= -\mathfrak{c}^A\,s_1(\hat{f}_{++}{}_B) + \frac{\mathrm{i} g^3}{16\pi^2}\,C^A{}_{EG}C_{BDH}C^{GH}{}_F\,\lambda^{\ddagger -D}\mathfrak{c}^E\mathfrak{c}^F\\
  &\quad + \frac{g^2}{16\pi^2}\,C^A{}_{EG}\kappa^{GH}C_{BDH}\Big[\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\mathfrak{c}^E + \bar{\lambda}^{\dot{a}D}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big) + 2\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}\Big].
  \end{aligned} \tag{5.2}
$$

> **Finite change (4.5) relates the representatives.**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

## 5A.4 External gluons and the raw BMHV amplitudes

A gluon probes the first connection term of Proposition 5.6.

> **Attach the gluon at a cubic or quartic bulk vertex, or through $g\partial_g\hat{f}_{++}$, cut (4.13), or $g$ in $\nabla_{+\dot{b}}$ at the insertion.**

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

Given dimensions $\Delta_{\mathrm{can}}(V) = \Delta_{\mathrm{can}}(\bar{\phi}) = 1$, $\Delta_{\mathrm{can}}(\lambda) = \Delta_{\mathrm{can}}(\psi) = \frac{3}{2}$, $\Delta_{\mathrm{can}}(\mathfrak{c}) = 0$, $\Delta_{\mathrm{can}}(\hat{f}_{++}) = 2$, $\Delta_{\mathrm{can}}(\xi) = -\frac{1}{2}$, an order-$\xi^k$ graph of $s_1\mathcal{O}$ with external fields $\Phi_1, \dots, \Phi_m$ has

$$
\omega = \Delta_{\mathrm{can}}(\mathcal{O}) + \tfrac{k}{2} - \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{external\ fields}}}\Delta_{\mathrm{can}}(\Phi_i) \tag{5.26}
$$

powers of external momenta. A $1/\varepsilon$ pole requires $\omega \ge 0$.

Each gluon increases the $g$ power and lowers $\omega$ by one. Thus $\hat{f}_{++}{}_B$ and $\mathfrak{c}^A\hat{f}_{++}{}_B$ at $g^2, g^3, g^4$ have $\omega = 1, 0, -1$; $\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ at $g^n$ has $\omega = 4 - n$; outputs $\bar{\phi}\bar{\lambda}V^{N_{V,\mathrm{ext}}}$ of $\bar{\phi}_I\hat{f}_{++}{}_B$ have $\omega = 1 - N_{V,\mathrm{ext}}$.

> **Each of $m+n$ added input derivatives raises the dimension in (5.26) by one.**

$$
\omega = \Delta_{\mathrm{can}}(\mathcal{O}) + \tfrac{k}{2} - \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{external\ fields}}}\Delta_{\mathrm{can}}(\Phi_i) \tag{5.26}
$$

Let $j$ count external gluons in these three raw channels.

For two curvatures, one of the $j$ gluons belongs to the linear curvature.

Counting the external dimensions gives

$$
\begin{array}{c|c|c}
\text{input and external fields}&\text{coupling power}&\omega\\ \hline
\mathfrak c\,\hat f_{++}\ \longrightarrow\ \bar\lambda\,\mathfrak c\,V^{j}\ (\xi)
 &g^{2+j}&2+m+n+\tfrac12-\tfrac32-j=m+n+1-j\\
\mathfrak c\,\hat f_{++}\ \longrightarrow\ \bar\lambda\,\bar\lambda\,V^{j}\ (\xi^2)
 &g^{2+j}&2+m+n+1-3-j=m+n-j\\
\hat f_{++}\,\hat f_{++}\ \longrightarrow\ \bar\lambda\,V^{j}\ (\xi),\quad j\ge1
 &g^{1+j}&4+m+n+\tfrac12-\tfrac32-j=m+n+3-j
\end{array}
$$

A negative $\omega$ kills the local residue.

At $m=n=0$ the maximal powers are respectively $g^3$, $g^2$ and $g^4$.

For the undifferentiated ghost–curvature pair, Figure 5.5 gives the order-$g^3$ one-gluon terms.

> **Couple $V_{+\dot a}$ to gaugino, gluon and ghost via the kinetic vertex, cubic tensor Section 2 and antighost derivative, respectively.**

$$
\begin{aligned}
&g_{\mu\rho}(p-\ell)_\sigma+g_{\rho\sigma}(2\ell+p)_\mu-g_{\sigma\mu}(\ell+2p)_\rho
 =V_{\mu\rho\sigma}(p,\ell,-p-\ell),\\
\text{(a1)}:&\quad \tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma},\qquad
\text{(a2)}:\quad-\ell_\mu(\ell+p)_\nu,\\
\text{(a3)}:&\quad-\tfrac12\operatorname{tr}(\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)),\qquad
\text{(a4)}:\quad\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2}=0 .
\end{aligned}
$$

$$
\begin{aligned}
\begin{pmatrix}\mathrm{a1}\\\mathrm{a2}\end{pmatrix}&=\frac{g^3 C_2(\mathfrak g)}{16\pi^2}C_{BDE}V_{+\dot a}{}^E\bar\lambda^{\dot aD}\begin{pmatrix}1\\3/4+3/4\end{pmatrix},\\\begin{pmatrix}\mathrm{b1}\\\mathrm{b2}\\\mathrm{b3}\end{pmatrix}&=\frac{g^3}{16\pi^2}V_{+\dot a}{}^F\bar\lambda^{\dot aD}\mathfrak c^E\begin{pmatrix}C^A{}_{EG}C_{BFH}C_D{}^{GH}\\-C^A{}_{EG}C_{BDH}C_F{}^{GH}\\(1/6-1/6)C^A{}_{FG}C_{BDH}C_E{}^{GH}\end{pmatrix}.
\end{aligned}
$$

On $\hat{f}_{++}{}_B$ graph $g^2$ gives equation of motion $-2g^2C_2(\mathfrak{g})(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})_B$. At $g^3$ attach a gluon to either line, in units $\frac{g^3C_2(\mathfrak{g})}{16\pi^2}C_{BDE}V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D}$.

> **Figure 5.5(a1)**

![Figure 5.5(a1). Gaugino-line triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55a1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\hat g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(-2\mathrm i g\, C^H{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,H}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{V_+{}^E(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(2)}}.
\end{aligned}
$$

(4.13) contributes $-2\mathrm i g\, C^M{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,M}$. The vertex from $\tfrac g2 C_{GHI}\bar\lambda^G\gamma^M V_M{}^H\lambda^I$ in (3.2) joins momenta $\ell$, $\ell+p_1$ and $\ell+p_1+p_2$ at degree zero.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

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

The barred gaugino numerators give trace $d-4$ on the hat line.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac12(d-4)\bar l^2,\\
s_1(\hat f_{++}{}_B)\big|_{\mathrm{(a1)}}&=\frac{g^3 C_2(\mathfrak g)}{16\pi^2}C_{BDE}V_{+\dot a}{}^E\bar\lambda^{\dot a D}.
\end{aligned}
$$

> **Figure 5.5(a2i)**

![Figure 5.5(a2i). Three-gluon triangle, gaugino vertex first.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55a2u-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\hat g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(-2\mathrm i g\, C^H{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,H}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^D(p_1)_{(1)}\,V_+{}^E(p_2)_{(2)}}.
\end{aligned}
$$

Cubic gauge term $g C_{GHI}(\partial_M V_N{}^G)V^{M H}V^{N I}$ gives the three cyclic momentum differences ordered three-gluon tensor of Section 2.

$$
\begin{aligned}
&g_{\mu\rho}(p-\ell)_\sigma+g_{\rho\sigma}(2\ell+p)_\mu-g_{\sigma\mu}(\ell+2p)_\rho
 =V_{\mu\rho\sigma}(p,\ell,-p-\ell),\\
\text{(a1)}:&\quad \tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma},\qquad
\text{(a2)}:\quad-\ell_\mu(\ell+p)_\nu,\\
\text{(a3)}:&\quad-\tfrac12\operatorname{tr}(\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)),\qquad
\text{(a4)}:\quad\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2}=0 .
\end{aligned}
$$

The cubic momentum difference is hatted. The gauge-line contraction gives $d-4$.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac12\hat l^2-\tfrac14(d-4)\bar l^2,\\
s_1(\hat f_{++}{}_B)\big|_{\mathrm{(a2i)}}&=\tfrac34\,\frac{g^3 C_2(\mathfrak g)}{16\pi^2}C_{BDE}V_{+\dot a}{}^E\bar\lambda^{\dot a D}.
\end{aligned}
$$

> **Figure 5.5(a2ii)**

![Figure 5.5(a2ii). Three-gluon triangle, three-gluon vertex first.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55a2v-edges.png)

$$
\begin{aligned}
&[\hbar^1]\tfrac12\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(-\not\ell-\not p_2-\not p_1) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{(\ell+p_2+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(-\ell-p_2-p_1)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(\ell+p_2+p_1)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_2)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(-\ell-p_2)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(\ell+p_2)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}\hat g_{M_{2}N_{2}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(-\ell)_{(0)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(\ell)_{(2)}}\\
&\quad\times\Big\{\big(-2\mathrm i g\, C^H{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,H}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^D(p_1)_{(1)}\,V_+{}^E(p_2)_{(2)}}.
\end{aligned}
$$

Reversal changes both momentum and colour signs, preserving the product.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac12\hat l^2-\tfrac14(d-4)\bar l^2,\\
s_1(\hat f_{++}{}_B)\big|_{\mathrm{(a2ii)}}&=\tfrac34\,\frac{g^3 C_2(\mathfrak g)}{16\pi^2}C_{BDE}V_{+\dot a}{}^E\bar\lambda^{\dot a D}.
\end{aligned}
$$

$$
\underbrace{1}_{\text{gaugino line (a1)}} + \underbrace{\tfrac{3}{4} + \tfrac{3}{4}}_{\text{gluon line (a2)}} = \frac{5}{2} = \underbrace{2}_{-2g^2 C_2(\mathfrak{g})(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})_B} + \underbrace{\tfrac{1}{2}}_{\text{residual of~\text{(5.1)}}}, \tag{5.27}
$$

where $2$ is the order-$g^3$ covariant equation-of-motion term.

Attach a gluon to each ghost-pair triangle line. In units $\frac{g^3}{16\pi^2}V_{+\dot{a}}{}^F\bar{\lambda}^{\dot{a}D}\mathfrak{c}^E$ the colour tensors give

> **Figure 5.5(b1)**

![Figure 5.5(b1). Gluon on the gaugino line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55b1-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{-\hbar\delta^{J_{3}}{}_{H_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(2\mathrm i\mathfrak c^A\Gamma^m\hat\partial_m\lambda_{+,B}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{V_+{}^F(p_1)_{(1)}\,\bar\lambda^D(p_2)_{(2)}\,\mathfrak c^E(p_3)_{(3)}}.
\end{aligned}
$$

Insert $V_+{}^F$ between gaugino propagators and sum both orientations.

In the gauge-fixed action the coupling $-g C^G{}_{HI}V_M{}^H\mathfrak c^I\partial^M\mathfrak c^\prime_G$ gives incoming antighost factor $\mathrm i p^M$ for $p$. Use gaugino rule (a1).

$$
\begin{aligned}
S_0(\vartheta)&=S_0+\vartheta\sum_{\substack{\Lambda\in\{V,\lambda,\mathfrak c,\mathfrak c'\}\\\mathrm{fields}}}\int\mathrm d^dx\,
 [-(x^N\partial_N+\Delta_d(\Phi^\Lambda))\Phi^\Lambda]\Phi^\ddagger_\Lambda,\\
S_0&=\int\mathrm d^dx\,\Big[\tfrac14\kappa_{AB}F^A_{MN}F^{MN B}
+\tfrac12\kappa_{AB}\bar\lambda^A\gamma^M(\nabla_M\lambda)^B
+\tfrac12\kappa_{AB}(\partial^M V_M{}^A)(\partial^N V_N{}^B)\\
&\quad-(\nabla_M\mathfrak c)^A(V^{M\ddagger}{}_A+\partial^M\mathfrak c'_A)
+\tfrac12\kappa_{AB}\mathfrak c'^{\ddagger A}\mathfrak c'^{\ddagger B}
-\kappa_{AB}(\partial^M V_M{}^A)\mathfrak c'^{\ddagger B}\\
&\quad+\tfrac{g}{2}C^A{}_{BC}\mathfrak c^B\mathfrak c^C\mathfrak c^\ddagger_A
+g C^A{}_{BC}\mathfrak c^B\lambda_{\mathcal A}{}^C\lambda^{\ddagger\mathcal A}{}_A\Big].
\end{aligned}
$$

$$
\begin{aligned}
\text{contracted numerator}&=-2\hat l^2\bar l^2-2(\hat l^2)^2,\\
s_1(\mathfrak c^A\hat f_{++}{}_B)\big|_{\mathrm{(b1)}}&=\frac{g^3}{16\pi^2}V_{+\dot a}{}^F\bar\lambda^{\dot a D}\mathfrak c^EC^A{}_{EG}C_{BFH}C_D{}^{GH}.
\end{aligned}
$$

> **Figure 5.5(b2)**

![Figure 5.5(b2). Gluon on the gauge line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55b2-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{-\hbar\delta^{J_{3}}{}_{H_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(2\mathrm i\mathfrak c^A\Gamma^m\hat\partial_m\lambda_{+,B}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^D(p_1)_{(1)}\,V_+{}^F(p_2)_{(2)}\,\mathfrak c^E(p_3)_{(3)}}.
\end{aligned}
$$

Incoming $V_+{}^F$ joins three-gluon vertex. Its ordered momentum differences multiply the colour tensor with $F$.

$$
\begin{aligned}
&g_{\mu\rho}(p-\ell)_\sigma+g_{\rho\sigma}(2\ell+p)_\mu-g_{\sigma\mu}(\ell+2p)_\rho
 =V_{\mu\rho\sigma}(p,\ell,-p-\ell),\\
\text{(a1)}:&\quad \tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma},\qquad
\text{(a2)}:\quad-\ell_\mu(\ell+p)_\nu,\\
\text{(a3)}:&\quad-\tfrac12\operatorname{tr}(\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)),\qquad
\text{(a4)}:\quad\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2}=0 .
\end{aligned}
$$

$$
\begin{aligned}
\text{contracted numerator}&=+2\hat l^2\bar l^2+2(\hat l^2)^2,\\
s_1(\mathfrak c^A\hat f_{++}{}_B)\big|_{\mathrm{(b2)}}&=-\frac{g^3}{16\pi^2}V_{+\dot a}{}^F\bar\lambda^{\dot a D}\mathfrak c^EC^A{}_{EG}C_{BDH}C_F{}^{GH}.
\end{aligned}
$$

> **Figure 5.5(b3i)**

![Figure 5.5(b3i). Ghost-line attachment, barred exchange.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55b3b-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}\bar g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\hbar\delta^{J_{2}}{}_{H_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{-\hbar\delta^{J_{3}}{}_{H_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(2\mathrm i\mathfrak c^A\Gamma^m\hat\partial_m\lambda_{+,B}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^D(p_1)_{(1)}\,\mathfrak c^E(p_2)_{(2)}\,V_+{}^F(p_3)_{(3)}}.
\end{aligned}
$$

Contract antighost momentum with the barred gaugino vertex. Generic ghost denominators differ.

$$
\begin{aligned}
\text{contracted numerator}&=-\tfrac12\hat l^2\bar l^2,\\
s_1(\mathfrak c^A\hat f_{++}{}_B)\big|_{\mathrm{(b3i)}}&=\tfrac{1}{6}\,\frac{g^3}{16\pi^2}V_{+\dot a}{}^F\bar\lambda^{\dot a D}\mathfrak c^EC^A{}_{FG}C_{BDH}C_E{}^{GH}.
\end{aligned}
$$

> **Figure 5.5(b3ii)**

![Figure 5.5(b3ii). Ghost-line attachment, hatted exchange.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-55b3h-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}\hat g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{-\hbar\delta^{J_{2}}{}_{H_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{-\hbar\delta^{J_{3}}{}_{H_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \mathfrak c^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \mathfrak c\prime_{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(2\mathrm i\mathfrak c^A\Gamma^m\hat\partial_m\lambda_{+,B}\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(+g(\partial^M\mathfrak c'_A) C^A{}_{BC}V_M{}^B\mathfrak c^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^D(p_1)_{(1)}\,\mathfrak c^E(p_2)_{(2)}\,V_+{}^F(p_3)_{(3)}}.
\end{aligned}
$$

Hatted antighost derivative $\hat l_m$ flips the barred sign at fixed colour.

$$
\begin{aligned}
\text{contracted numerator}&=+\tfrac12\hat l^2\bar l^2,\\
s_1(\mathfrak c^A\hat f_{++}{}_B)\big|_{\mathrm{(b3ii)}}&=-\tfrac{1}{6}\,\frac{g^3}{16\pi^2}V_{+\dot a}{}^F\bar\lambda^{\dot a D}\mathfrak c^EC^A{}_{FG}C_{BDH}C_E{}^{GH}.
\end{aligned}
$$

$$
\begin{aligned}
\tfrac16\,C^A{}_{FG}C_{BDH}C_E{}^{GH}-\tfrac16\,C^A{}_{FG}C_{BDH}C_E{}^{GH}&=0,\\
C^H{}_{BF}C^G{}_{HD}-C^H{}_{BD}C^G{}_{HF}&=C^G{}_{BH}C^H{}_{FD},\\
C^A{}_{EG}\big(C_{BFH}C_D{}^{GH}-C_{BDH}C_F{}^{GH}\big)&=C^A{}_{EG}C_{BH}{}^G C^H{}_{FD}.
\end{aligned}
$$

$$
\begin{aligned}
\text{(b1) gaugino line} &: \; +C^A{}_{EG}C_{BFH}C_D{}^{GH},\qquad
\text{(b2) gluon line} : \; -C^A{}_{EG}C_{BDH}C_F{}^{GH},\\
\text{(b3) ghost line} &: \; \big(+\tfrac{1}{6} - \tfrac{1}{6}\big)\,C^A{}_{FG}C_{BDH}C_E{}^{GH} = 0,\\
\text{sum} &: \; C^A{}_{EG}\big(C_{BFH}C_D{}^{GH} - C_{BDH}C_F{}^{GH}\big) = C^A{}_{EG}C_{BH}{}^G C^H{}_{FD},
\end{aligned} \tag{5.28}
$$

The last equality follows from Jacobi.

> **The order-$g^3$ term of $\frac{g^2}{16\pi^2}C^A{}_{EG}\kappa^{GH}C_{BDH}(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D\mathfrak{c}^E$ in (5.2) completes $\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}D} \mapsto (\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$. The order-$g^3\xi^2$ boxes vanish since $\omega = -1$.**

$$
\begin{aligned}
  s_1\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) &= -\mathfrak{c}^A\,s_1(\hat{f}_{++}{}_B) + \frac{\mathrm{i} g^3}{16\pi^2}\,C^A{}_{EG}C_{BDH}C^{GH}{}_F\,\lambda^{\ddagger -D}\mathfrak{c}^E\mathfrak{c}^F\\
  &\quad + \frac{g^2}{16\pi^2}\,C^A{}_{EG}\kappa^{GH}C_{BDH}\Big[\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\mathfrak{c}^E + \bar{\lambda}^{\dot{a}D}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big) + 2\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}\Big].
  \end{aligned} \tag{5.2}
$$

This gives the first gluon of Proposition 5.6's covariant jet.

### Raw BMHV coefficient with fixed external fields

> **For each raw component choose probes $\Phi_1,\ldots,\Phi_m$ and finite term $(\mathcal O)_1$ in (4.17).**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

In pure Yang–Mills theory $S_0(g)$ is quadratic in $g$.

In the connected Wick expansion about $S_0(0)$ retain zero-coupling mixing at its prescribed supersymmetry-ghost degree.

With $s$ linear $g$ vertices, $t$ quadratic $g$ vertices and $u$ marked powers, one has $u+s+2t=j$.

> **Thus the loop part of (4.17) at $g^j$ is**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

$$
\begin{aligned}
&\lim_{\varepsilon\to0}
\sum_{\substack{u,s,t\ge0\\u+s+2t=j\\\text{insertion and interaction powers}}}
\frac{(-1)^{s+t}}{u!\,s!\,t!\,2^t\hbar^{s+t}}\;
\left\langle\Phi_1\cdots\Phi_m\,
 (\partial_g S_0|_0)^s(\partial_g^2 S_0|_0)^t\right.\\
&\quad\left.\times\left.\partial_g^u
\left(\{S_0,\mathcal O\}_d-s_0\mathcal O
 -\frac{1}{2\hbar}\{S_0,S_0\}_d\mathcal O\right)\right|_0
\right\rangle_{S_0(0),\,\mathrm{one\ loop,\ local}\ x}.
\end{aligned}\tag{5A.9}
$$

A bar with subscript $0$ denotes $g=0$.

Expand differentiated inputs by the connection rule before Wick contraction.

Each ordinary derivative supplies its input momentum.

> **Add $\hbar[g^j]\langle\Phi_1\cdots\Phi_m(\{\delta S_1,\mathcal O\}+s_0(\mathcal O)_1-(s_0\mathcal O)_1)\rangle_{\rm tree}$ and match external-field tensors on the left of (4.17).**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

The local projection (4.17) selects bridgeless one-loop subgraphs at the insertion.

Of $N$ distinct denominators, propagator $i$ has external shift $q_i$, positive integer power $\nu_i$ and Feynman parameter $x_i$.

The simplex integral uses $\mathrm dx_1\cdots\mathrm dx_{N-1}$ with $x_i\ge0$ and $x_N=1-x_1-\cdots-x_{N-1}\ge0$.

Rescale the Schwinger parameters of the denominators by their sum to obtain

$$
\begin{aligned}
\nu&=\sum_{\substack{1\le i\le N\\\mathrm{propagators}}}\nu_i,\qquad
l=\ell+\sum_{\substack{1\le i\le N\\\mathrm{propagators}}}x_i q_i,\\
\Delta&=\sum_{\substack{1\le i<j\le N\\\mathrm{propagator\ pairs}}}x_ix_j(q_i-q_j)^2,\\
\prod_{i=1}^N\frac{1}{[(\ell+q_i)^2]^{\nu_i}}
&=\frac{\Gamma(\nu)}{\prod_{i=1}^N\Gamma(\nu_i)}
\int_{\mathrm{simplex}}
\frac{\prod_{i=1}^N x_i^{\nu_i-1}}{(l^2+\Delta)^\nu}\,\mathrm dx_1\cdots\mathrm dx_{N-1}.
\end{aligned}
$$

Expand in shifted loop momentum $l$.

Let $h$ count contractions $\hat l^2$ and $2t$ count barred loop indices.

For Euclidean momenta and interior $\Delta>0$, integrating over $d=4-2\varepsilon$ gives

$$
\begin{aligned}
&\int\frac{\mathrm d^d l}{(2\pi)^d}
 \frac{(\hat l^2)^h\,\bar l_{\mu_1}\cdots\bar l_{\mu_{2t}}}{(l^2+\Delta)^\nu}\\
&=\frac{\Gamma(\frac{d-4}{2}+h)}{\Gamma(\frac{d-4}{2})}\,
\frac{\Gamma(\nu-h-t-\frac d2)\,\Delta^{d/2+h+t-\nu}}
 {2^t(4\pi)^{d/2}\Gamma(\nu)}
\sum_{\substack{\mathcal P\\\text{pairings of the }2t\text{ slots}}}
\prod_{\{i,k\}\in\mathcal P}\bar g_{\mu_i\mu_k}.
\end{aligned}\tag{5A.10}
$$

Average $2s$ free evanescent indices in $d-4$ dimensions at fixed $\hat l^2$.

Each metric contraction contributes $d-4+2s-2$ between ranks $2s$ and $2s-2$.

Iterating gives

$$
\left\langle\hat l_{m_1}\cdots\hat l_{m_{2s}}\right\rangle_{\rm angles}
=\frac{(\hat l^2)^s}{\prod_{i=0}^{s-1}(d-4+2i)}
\sum_{\substack{\mathcal P\\\text{pairings of the }2s\text{ evanescent slots}}}
\prod_{\{i,k\}\in\mathcal P}\hat g_{m_i m_k}.
$$

An odd evanescent rank vanishes by reflection.

> **At even rank substitute shift $s$ for $h$ in (5A.10). Combine gamma functions at finite $\varepsilon$.**

$$
\begin{aligned}
&\int\frac{\mathrm d^d l}{(2\pi)^d}
 \frac{(\hat l^2)^h\,\bar l_{\mu_1}\cdots\bar l_{\mu_{2t}}}{(l^2+\Delta)^\nu}\\
&=\frac{\Gamma(\frac{d-4}{2}+h)}{\Gamma(\frac{d-4}{2})}\,
\frac{\Gamma(\nu-h-t-\frac d2)\,\Delta^{d/2+h+t-\nu}}
 {2^t(4\pi)^{d/2}\Gamma(\nu)}
\sum_{\substack{\mathcal P\\\text{pairings of the }2t\text{ slots}}}
\prod_{\{i,k\}\in\mathcal P}\bar g_{\mu_i\mu_k}.
\end{aligned}\tag{5A.10}
$$

In the Schwinger parameter $\tau$, the scalar Gaussian gives $(4\pi\tau)^{-d/2}$.

Each barred pair gives $\bar g_{\mu\nu}/(2\tau)$.

> **Applying $(-\partial_\tau)^h$ to the evanescent Gaussian gives the ratio in (5A.10) times $\tau^{-h}$.**

$$
\begin{aligned}
&\int\frac{\mathrm d^d l}{(2\pi)^d}
 \frac{(\hat l^2)^h\,\bar l_{\mu_1}\cdots\bar l_{\mu_{2t}}}{(l^2+\Delta)^\nu}\\
&=\frac{\Gamma(\frac{d-4}{2}+h)}{\Gamma(\frac{d-4}{2})}\,
\frac{\Gamma(\nu-h-t-\frac d2)\,\Delta^{d/2+h+t-\nu}}
 {2^t(4\pi)^{d/2}\Gamma(\nu)}
\sum_{\substack{\mathcal P\\\text{pairings of the }2t\text{ slots}}}
\prod_{\{i,k\}\in\mathcal P}\bar g_{\mu_i\mu_k}.
\end{aligned}\tag{5A.10}
$$

With fully contracted evanescent indices in (5A.10) take $h\ge1$ and $L=h+t+2-\nu\ge0$.

The two Laurent factors have limits

$$
\begin{aligned}
\lim_{\varepsilon\to0}\frac{\Gamma(h-\varepsilon)}
 {\varepsilon\Gamma(-\varepsilon)}&=-(h-1)!,&
\lim_{\varepsilon\to0}\varepsilon\Gamma(\varepsilon-L)&=\frac{(-1)^L}{L!},\\
\lim_{\varepsilon\to0}\frac{\Gamma(h-\varepsilon)}{\Gamma(-\varepsilon)}
\frac{\Gamma(\varepsilon-L)\Delta^{L-\varepsilon}}
 {2^t(4\pi)^{2-\varepsilon}\Gamma(\nu)}
&=\frac{(-1)^{L+1}(h-1)!\Delta^L}{2^t(4\pi)^2(\nu-1)!\,L!}.
\end{aligned}
$$

> **With fully contracted evanescent indices, $h\ge1$ and $L(5A.10).**

$$
\begin{aligned}
&\int\frac{\mathrm d^d l}{(2\pi)^d}
 \frac{(\hat l^2)^h\,\bar l_{\mu_1}\cdots\bar l_{\mu_{2t}}}{(l^2+\Delta)^\nu}\\
&=\frac{\Gamma(\frac{d-4}{2}+h)}{\Gamma(\frac{d-4}{2})}\,
\frac{\Gamma(\nu-h-t-\frac d2)\,\Delta^{d/2+h+t-\nu}}
 {2^t(4\pi)^{d/2}\Gamma(\nu)}
\sum_{\substack{\mathcal P\\\text{pairings of the }2t\text{ slots}}}
\prod_{\{i,k\}\in\mathcal P}\bar g_{\mu_i\mu_k}.
\end{aligned}\tag{5A.10}
$$

> **The finite coefficients $-1/(32\pi^2)$ at $(\nu,h,t)=(3,1,0)$ and $-\bar g_{\mu\nu}/(192\pi^2)$ at $(4,1,1)$ reproduce (5.7).**

For $h=0$ retain Laurent coefficients and spin-trace factors $d-4$ through subtraction.

> **Add the tree terms of (4.17) to the finite representative.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

With two free evanescent indices, perform the angular reduction before taking the limit.

Before projection $1/(d-4)$ cancels the radial zero, giving

$$
\begin{aligned}
\int\frac{\mathrm d^d l}{(2\pi)^d}\frac{\hat l_m\hat l_n}{(l^2+\Delta)^4}
&=\frac{\hat g_{mn}}{d-4}
\int\frac{\mathrm d^d l}{(2\pi)^d}\frac{\hat l^2}{(l^2+\Delta)^4}\\
&=\frac{\hat g_{mn}\,\Gamma(3-d/2)\Delta^{d/2-3}}{12(4\pi)^{d/2}} .
\end{aligned}
$$

Retain external evanescent components through subtraction.

Project the combined insertions and counterterms onto physical fields.

For a finite nonzero residue at $L\ge0$ expand $\Delta^L$ and the shifted numerator in parameters.

At parameter powers $a_i\ge0$ the beta integrals cancel the Feynman normalization.

$$
\frac{\Gamma(\nu)}{\prod_{i=1}^N\Gamma(\nu_i)}
\int_{\mathrm{simplex}}\!
 \prod_{i=1}^N x_i^{\nu_i+a_i-1}\,\mathrm dx_1\cdots\mathrm dx_{N-1}
=\frac{(\nu-1)!}{(\nu+a_1+\cdots+a_N-1)!}
\prod_{i=1}^N\frac{(\nu_i+a_i-1)!}{(\nu_i-1)!}.
$$

## 5A.5 Antiholomorphic derivatives and exact descendants

The amplitudes Section 5.4 determine the one-loop action on exact descendants.

> **Theorem 5.7 (Antiholomorphic covariant derivatives and $s_0$-exact descendants).**

Let $\mathcal{O} = s_0\mathcal{W}$ contain an antiholomorphic derivative ($\nabla_{-\dot{a}} = \frac{\mathrm{i}}{2}\{Q_-, \bar{Q}_{\dot{a}}\}$ gives $\nabla_{-\dot{a}}\mathcal{M} = s_0(\frac{\mathrm{i}}{2}\bar{Q}_{\dot{a}}\mathcal{M})$ on a $s_0$-closed invariant $\mathcal{M}$), or a contractible doublet such as $(\phi^I, -\mathrm{i}\sqrt{2}\psi_-{}^I)$, $(\bar{\psi}_{\dot{a}I}, -2\mathrm{i}(\nabla_{-\dot{a}}\bar{\phi})_I)$ (§6).

Then nilpotency $\hat{s}^2 = 0$ forces

$$
s_1(\mathcal{O}) = s_1(s_0\mathcal{W}) = -s_0\big(s_1\mathcal{W}\big) \;\in\; \operatorname{im} s_0,\qquad
  \mathcal{O} + \hbar\,s_1\mathcal{W} + \cdots = \hat{s}\mathcal{W}, \tag{5.31}
$$

Thus $s_1(\mathcal{O})$ is $s_0$-exact, $d_1[\mathcal{O}] = 0$. The doublet $(\mathcal{W}, \hat{s}\mathcal{W})$ contracts in $(\mathrm{BPS}_r, d_r)_{r \ge 1}$ at every order.

> **Proof.**

The coefficient of $\hbar$ in $\hat s^2=0$ is $s_1s_0+s_0s_1=0$.

Apply it to $\mathcal W$ to obtain (5.31).

$$
s_1(\mathcal{O}) = s_1(s_0\mathcal{W}) = -s_0\big(s_1\mathcal{W}\big) \;\in\; \operatorname{im} s_0,\qquad
  \mathcal{O} + \hbar\,s_1\mathcal{W} + \cdots = \hat{s}\mathcal{W}, \tag{5.31}
$$

Applying it to $V_{-\dot a}$ gives the ghost derivative in (5.29).

$$
\begin{gathered}
  s_1\big(V_{-\dot{a}}{}^A\big) = 0,\quad
  s_1\big(\lambda_-{}^A\big) = 0,\quad
  s_1\big(\lambda_+{}^A\big) = 0,\quad
  s_1\big(D^A\big) = 0,\\[2pt]
  s_1\big((\nabla_{-\dot{a}}\mathfrak{c})^A\big) = 0,\quad
  s_1\big(-D^A + \mathrm{i}f_{\bar{+}\bar{-}}{}^A\big) = 0,\quad
  s_1\big(\mathrm{i}f_{\bar{-}\bar{-}}{}^A\big) = 0.
  \end{gathered} \tag{5.29}
$$

$$
s_1(\mathcal{O}) = s_1(s_0\mathcal{W}) = -s_0\big(s_1\mathcal{W}\big) \;\in\; \operatorname{im} s_0,\qquad
  \mathcal{O} + \hbar\,s_1\mathcal{W} + \cdots = \hat{s}\mathcal{W}, \tag{5.31}
$$

Section 6.6 verifies this cancellation per graph for non-BPS $\bar{\phi}_I(\nabla_{-\dot{a}}\phi)^I$.
