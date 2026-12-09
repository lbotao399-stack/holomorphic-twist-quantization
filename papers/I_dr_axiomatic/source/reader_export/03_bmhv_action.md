# 3 Restored supersymmetry: the BMHV action of pure $\mathcal{N}=1$ SYM at one loop

Use BMHV regularization [7, 5, 6] in the Ward identity of §2.

The antifield dependence of the breaking fixes the restoring counterterm.

## 3.1 The BMHV BV action and its master-equation breaking

Split each $d$-dimensional index as $g^{MN} = \bar{g}^{\mu\nu}\oplus\hat{g}^{mn}$ with $\hat{g}^m{}_m = d - 4$ (2.10).

Split $\ell=\bar\ell+\hat\ell$ using $\ell^2 = \bar{\ell}^2 + \hat{\ell}^2$ and decompose external $p$,$M$ likewise.

> **Continue $S_0$ with weight $\mathrm{e}^{-S_0/\hbar}$ and bracket $\{-,-\}_d$ to $d = 4 - 2\varepsilon$ by (2.21). The restriction $S = S_0|_{d=4}$ generates $s_0 = \{S, -\}$.**

$$
\begin{gathered}
(\gamma^M)_{\mathcal{A}}{}^{\mathcal{B}} := \big(\bar{\gamma}^\mu \otimes \delta_{\hat{\alpha}}{}^{\hat{\beta}},\; \gamma_5 \otimes \Gamma^m\big),\qquad
C_d^{\mathcal{A}\mathcal{B}} := C^{\alpha\beta}\hat{C}^{\hat{\alpha}\hat{\beta}},\qquad
(S^{MN})_{\mathcal{A}}{}^{\mathcal{B}} := -\tfrac{\mathrm{i}}{4}[\gamma^M, \gamma^N]_-{}_{\mathcal{A}}{}^{\mathcal{B}},\\
\{\Gamma^m, \Gamma^n\} = 2\hat{g}^{mn}\mathbf{1},\qquad
\hat{C}^{\hat{\alpha}\hat{\beta}} = \hat{C}^{\hat{\beta}\hat{\alpha}},\qquad
\hat{C}^{\hat{\alpha}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\beta}} = -\hat{C}^{\hat{\beta}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\alpha}},\qquad
\operatorname{tr}_{\widehat{\mathcal{S}}}\mathbf{1} = 1,
\end{gathered} \tag{2.21}
$$

The computations use

$$
\begin{gathered}
\gamma^M = \big(\bar{\gamma}^\mu\otimes\mathbf{1},\; \gamma_5\otimes\Gamma^m\big),\qquad
\Gamma^m\Gamma^n + \Gamma^n\Gamma^m = 2\hat{g}^{mn}\mathbf{1},\\
\hat{C}^{\hat{\alpha}\hat{\beta}} = \hat{C}^{\hat{\beta}\hat{\alpha}},\qquad
\hat{C}^{\hat{\alpha}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\beta}} = -\hat{C}^{\hat{\beta}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\alpha}},\qquad
\operatorname{tr}_{\widehat{\mathcal{S}}}\mathbf{1} = 1.
\end{gathered} \tag{3.1}
$$

Majorana symmetry requires $(C_d\gamma^M)^T=C_d\gamma^M$. On a hat index and the fixed unit ghost spinor $s_0$,

$$
\begin{aligned}
C_d\hat\gamma^m&=(C\gamma_5)\otimes(\hat C\Gamma^m),&
(C\gamma_5)^T&=-C\gamma_5,\\
(C_d\hat\gamma^m)^T=C_d\hat\gamma^m
&\quad\Longrightarrow\quad(\hat C\Gamma^m)^T=-\hat C\Gamma^m,&
s_0^T\hat C\Gamma^m s_0&=0 .
\end{aligned}
$$

The hat generators are \(\hat{\gamma}^m = \gamma_5\otimes\Gamma^m\), and the Majorana conjugate is \(\bar{\lambda}^{\mathcal{A}A} = \lambda_{\mathcal{B}}{}^AC_d^{\mathcal{B}\mathcal{A}}\).

Pair the odd translation ghost \(a^M\) (\(\mathrm{gh}(a^M) = +1\)) with \(a^\ddagger_M\) (\(\mathrm{gh}(a^\ddagger_M) = -2\), \(\{a^\ddagger_M, a^N\}_d = \delta_M{}^N\)).

The commuting ghost is $\xi_{\mathcal{A}} = \xi_\alpha\otimes s_{0,\hat{\alpha}}$ with unit spinor $s_{0,\hat{\alpha}}\hat{C}^{\hat{\alpha}\hat{\beta}}s_{0,\hat{\beta}} = 1$ and $\bar{\xi}^{\mathcal{A}} = \xi_{\mathcal{B}}C_d^{\mathcal{B}\mathcal{A}}$.

The shift $\Psi_{\mathrm F} = -\int\mathrm{d}^dx\,\mathfrak{c}'_A(\partial^M V_M{}^A + \frac{1}{2}B'^A)$ and elimination of $B'^A = -\partial^M V_M{}^A + \mathfrak{c}'^{\ddagger A}$ give the gauge-fixed gluon antifield $\widehat{V}^{M\ddagger}{}_A := V^{M\ddagger}{}_A + \partial^M\mathfrak{c}'_A$.

In Appendix A conventions the BMHV action is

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

The source integrals generate gauge BRST, supersymmetry with gauge closure, and translations. The last varies the constant ghost.

\(+(\bar{\xi}\gamma^M\xi)a^\ddagger_M\) implements \(\{S_0, a^M\}_d = \bar{\xi}\gamma^M\xi\). The constant \(a^M, a^\ddagger_M\) have no propagators.

At $d = 4$ the Fierz identity implies $\{S, S\} = 0$ on all fields and antifields.

Gauge BRST gives $\{S_0, S_0\}_d|_{\xi=0} = 0$ in $d = 4 - 2\varepsilon$ dimensions.[1] The $V^{M\ddagger}{}_A, \mathfrak{c}^\ddagger_A, \mathfrak{c}'^{\ddagger A}, a^\ddagger_M$ components of $\{S_0, S_0\}_d$ vanish at every $d$.

> **[1] The chiralities of real-adjoint $\lambda_{\mathcal{A}}{}^A$ share a generator, giving $\{S_0, S_0\}_d|_{\xi=0} = 0$ without $\gamma_5$ projectors.**

For chiral $\mathcal{R}$, $[\gamma_5, \hat{\gamma}^m] = 0$ breaks $(d-4)$-dimensional gauge invariance, supporting $\{S_0, S_0\}_d|_{\xi=0}$ on $(d-4)$.

See §6 for arbitrary $\mathcal{R}$ and [4, 6, 20, 26] for electroweak BMHV.

The remaining master-equation breaking is the odd Fierz-evanescent functional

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

Vary the connection in (2.6). Squared field variations multiply antifields. Gauge and translation closure give $(\bar\xi\gamma^M\xi)\nabla_M\lambda$ on the gaugino.

$$
\begin{aligned}
\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M\lambda^C\,Q_\xi V_M{}^B
 &=-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B),\\
Q_\xi F^A_{MN}&=-\mathrm i\bar\xi\big(\gamma_N(\nabla_M\lambda)^A-\gamma_M(\nabla_N\lambda)^A\big),\\
Q_\xi^2\lambda^A
 &=\big(2\mathrm i S^{MN}\xi\bar\xi\gamma_N+
              \gamma_5\xi\bar\xi\gamma_5\gamma^M\big)(\nabla_M\lambda)^A,\\
2\mathrm i S^{MN}&=\gamma^M\gamma^N-g^{MN}\mathbf1,\\
\left.Q_\xi^2D^A\right|_{\lambda^2}
 &=g C^A{}_{BC}(Q_\xi V_M{}^B)(\bar\xi\gamma_5\gamma^M\lambda^C).
\end{aligned}
$$

> **At $d=4$ the symmetrization in Appendix A vanishes. Odd exchange cancels colour exchange. Apply Section 2.1 to the gaugino antifield. Symmetrize both gauginos at the auxiliary antifield.**

$$
(\sigma^\mu)_{a\dot{a}}(\bar{\sigma}_\mu)^{\dot{b}b} = -2\delta_a{}^b\delta_{\dot{a}}{}^{\dot{b}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}. \tag{A.5}
$$

$$
\begin{aligned}
\xi\bar\xi&=\tfrac14(\bar\xi\gamma_\nu\xi)\gamma^\nu+\tfrac12(\bar\xi S_{\mu\nu}\xi)S^{\mu\nu},\\
2\mathrm i S^{\rho\nu}\xi\bar\xi\gamma_\nu
+\gamma_5\xi\bar\xi\gamma_5\gamma^\rho
&=-(\bar\xi\gamma^\rho\xi)\mathbf1_4,\\
Q_\xi^2\lambda^A
&=\big(2\mathrm i S^{\rho\nu}\xi\bar\xi\gamma_\nu+
\gamma_5\xi\bar\xi\gamma_5\gamma^\rho\big)(\nabla_\rho\lambda)^A
=-(\bar\xi\gamma^\rho\xi)(\nabla_\rho\lambda)^A .
\end{aligned}
$$

$$
\begin{aligned}
(C\bar\gamma^\mu)^{(\alpha\beta}(C\bar\gamma_\mu)^{\gamma)\delta}&=0,\\
2\mathrm i S^{\mu\nu}\xi\bar\xi\bar\gamma_\nu+
 \gamma_5\xi\bar\xi\gamma_5\bar\gamma^\mu
 &=-(\bar\xi\bar\gamma^\mu\xi)\mathbf1_4,\\
(\bar\xi\bar\gamma_\mu)^{(\alpha}
 (\bar\xi\gamma_5\bar\gamma^\mu)^{\beta)}&=0 .
\end{aligned}
$$

Mixed Weyl pairings have opposite skew metrics. Equal chirality kills the vector pairing. In the third identity opposite $\gamma_5$ signs cancel mixed terms, leaving $\xi^a\xi_a=0$ or $\bar\xi_{\dot a}\bar\xi^{\dot a}=0$.

At \(d \neq 4\) the cubic Fierz defect precedes antifield defects \(\lambda^\ddagger\),\(D^\ddagger\).

The $1/\varepsilon$ pole times the evanescent numerator gives a finite Ward insertion.

## 3.2 One-loop self-energies, BRST transversality and the minimal counterterm

We use $d$-dimensional propagators with $\mathcal N_{\rm loop}=\Gamma(2-d/2)/(4\pi)^{d/2}$, $\Delta_x=x(1-x)p^2$ and $I_0(p^2)=\int_0^1\mathrm dx\,\Delta_x^{d/2-2}$. Take Euclidean $p^2>0$.

Figure 3.1 gives the one-loop gauge and gaugino two- and three-point graphs.

> **Figure 3.1 (a1)**

![Figure 3.1 (a1). The gauge loop with two three-gluon vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-a1-physical.png)

On $V_M{}^A(p),V_N{}^B(-p)$ strip $\hbar$ from the amputated $\Pi^{AB,MN}$ of (3.4). Contract the two $V_{MPQ}$ vertices with $\kappa^{AB}$. Their adjoint contraction is $C_2(\mathfrak g)$ in $d=4-2\varepsilon$ dimensions.

$$
\begin{array}{l|rr}
\Pi_{VV}^{AB,MN}/[g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)]
   &p^2 g^{MN}&p^Mp^N\\ \hline
\text{(a1) gluon, exchange factor }1/2 &(6d-5)/[4(d-1)]&(6-7d)/[4(d-1)]\\
\text{(a2) closed ghost}&1/[4(d-1)]&(d-2)/[4(d-1)]\\
\text{(a3) closed Majorana, factor }-1/2&-(d-2)/(d-1)&(d-2)/(d-1)\\
\text{(a4) scaleless tadpole}&0&0
\end{array}\tag{3.4}
$$

$$
\begin{aligned}
V_{MPQ}(p,k,-k-p)&=g_{MP}(p-k)_Q+g_{PQ}(2k+p)_M-g_{QM}(k+2p)_P,\\
\Pi_{\rm (a1)}^{AB,MN}&=\tfrac12 g^2 C_2(\mathfrak g)\kappa^{AB}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{V^M{}_{PQ}(p,k,-k-p)V^{N,PQ}(p,k,-k-p)}{k^2(k+p)^2}.
\end{aligned}
$$

$$
\begin{aligned}
\tfrac12 V^M{}_{PQ}V^{N,PQ}={}&\tfrac12g^{MN}[(p-k)^2+(k+2p)^2]+\tfrac{d-2}{2}(2k+p)^M(2k+p)^N\\
&-\tfrac12[(p-k)^M(k+2p)^N+(p-k)^N(k+2p)^M].
\end{aligned}
$$

At $p^2>0$ combine denominators with $x\in[0,1]$,$\Delta_x=x(1-x)p^2$ and shift by $xp$. Average the even quadratic moment rotationally.

$$
\begin{aligned}
\frac1{k^2(k+p)^2}&=\int_0^1\!\frac{\mathrm dx}{[(k+xp)^2+\Delta_x]^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M k^N}{(k^2+\Delta_x)^2}&=\frac{g^{MN}}{d}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^2}{(k^2+\Delta_x)^2}=\frac{g^{MN}\mathcal N_{\rm loop}}{2-d}\Delta_x^{d/2-1},\\
\frac1{I_0(p^2)}\int_0^1\!x(1-x)\Delta_x^{d/2-2}\,\mathrm dx&=\frac{\Gamma(d/2)^2\Gamma(d-2)}{\Gamma(d)\Gamma(d/2-1)^2}=\frac{d-2}{4(d-1)}.
\end{aligned}
$$

$$
\begin{aligned}
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M(k+p)^N}{k^2(k+p)^2}&=\mathcal N_{\rm loop}\int_0^1\!\mathrm dx\,\Delta_x^{d/2-2}\bigg[\frac{\Delta_x}{2-d}g^{MN}-x(1-x)p^Mp^N\bigg].
\end{aligned}
$$

Shift the gluon denominators in the vector bubble.

$$
\begin{aligned}
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M}{k^2(k+p)^2}&=-\tfrac12p^M\mathcal N_{\rm loop}I_0(p^2),\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M(k+p)^N}{k^2(k+p)^2}&=-\frac{\mathcal N_{\rm loop}I_0(p^2)}{4(d-1)}[p^2 g^{MN}+(d-2)p^Mp^N].
\end{aligned}
$$

$$
\begin{aligned}
\Pi_{\rm (a1)}^{AB,MN}&=\frac{g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)}{4(d-1)}\big[(6d-5)p^2g^{MN}+(6-7d)p^Mp^N\big],\\
\left.\frac{(6d-5,6-7d)}{4(d-1)}\right|_{d=4}&=(\tfrac{19}{12},-\tfrac{11}{6}).
\end{aligned}
$$

> **Figure 3.1 (a2)**

![Figure 3.1 (a2). The closed Faddeev–Popov ghost loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-a2-physical.png)

$\partial\mathfrak c^{\prime}V\mathfrak c$ at each vertex gives $k^M(k+p)^N$, with a minus from ghost closure.

$$
\begin{aligned}
\Pi_{\rm (a2)}^{AB,MN}&=-g^2 C_2(\mathfrak g)\kappa^{AB}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M(k+p)^N}{k^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M(k+p)^N}{k^2(k+p)^2}&=-\frac{\mathcal N_{\rm loop}I_0(p^2)}{4(d-1)}[p^2g^{MN}+(d-2)p^Mp^N],\\
\Pi_{\rm (a2)}^{AB,MN}&=\frac{g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)}{4(d-1)}\big[p^2g^{MN}+(d-2)p^Mp^N\big],\\
\left.\frac{(1,d-2)}{4(d-1)}\right|_{d=4}&=(\tfrac1{12},\tfrac16).
\end{aligned}
$$

> **Figure 3.1 (a3)**

![Figure 3.1 (a3). The closed Majorana gaugino loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-a3-physical.png)

The Majorana loop contributes $-1/2$ times a four-matrix trace.

$$
\begin{aligned}
\Pi_{\rm (a3)}^{AB,MN}&=-\tfrac12g^2 C_2(\mathfrak g)\kappa^{AB}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\operatorname{tr}[\gamma^M\not k\gamma^N(\not k+\not p)]}{k^2(k+p)^2},\\
\operatorname{tr}[\gamma^M\not k\gamma^N(\not k+\not p)]&=4[k^M(k+p)^N+k^N(k+p)^M-g^{MN}k\cdot(k+p)],\\
2k\cdot(k+p)&=k^2+(k+p)^2-p^2.
\end{aligned}
$$

$$
\begin{aligned}
\Pi_{\rm (a3)}^{AB,MN}&=-g^2C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)\frac{d-2}{d-1}(p^2g^{MN}-p^Mp^N),\\
\left.\frac{d-2}{d-1}(-1,1)\right|_{d=4}&=(-\tfrac23,\tfrac23).
\end{aligned}
$$

> **Figure 3.1 (a4)**

![Figure 3.1 (a4). The quartic gauge-vertex tadpole.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-a4-physical.png)

Contract the two gluons of $F^2/4$. The colour contractions cancel $1/2$, leaving trace $d-1$.

$$
\begin{aligned}
\Pi_{\rm (a4)}^{AB,MN}&=-g^2C_2(\mathfrak g)\kappa^{AB}(d-1)g^{MN}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac1{k^2}=0,\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac1{k^2}&=t^{d-2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac1{k^2}\qquad(t>0).
\end{aligned}
$$

Add the (a1)–(a4) tensor coefficients in order $p^2g^{MN},p^Mp^N$.

$$
\begin{aligned}
\frac{(6d-5,6-7d)+(1,d-2)+4(d-2)(-1,1)}{4(d-1)}&=\frac{d+2}{2(d-1)}(1,-1),\\
\Pi_{VV,\mathrm{1\text{-}loop}}^{AB,MN}&=g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)\frac{d+2}{2(d-1)}(p^2g^{MN}-p^Mp^N),\\
p_M\Pi_{VV,\mathrm{1\text{-}loop}}^{AB,MN}&=0.
\end{aligned}
$$

> **Figure 3.1 (b1)**

![Figure 3.1 (b1). The gaugino inverse propagator.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-b1-physical.png)

Reverse $k\mapsto-k-p$ in the upper arc to obtain the spinor order in $\gamma^M\gamma^N\gamma_M=(2-d)\gamma^N$. The sign is that of the inverse propagator.

$$
\begin{aligned}
\gamma^M\not k\gamma_M&=(2-d)\not k,\qquad\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\gamma^M\not k\gamma_M}{k^2(k+p)^2}=\tfrac{d-2}{2}\not p\, \mathcal N_{\rm loop}I_0(p^2),\\
\frac{(\Gamma_{\lambda\lambda}^{(1)})_{\rm (b1)}}{\Gamma_{\lambda\lambda}^{(0)}}&=g^2C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)\tfrac{d-2}{2}.
\end{aligned}
$$

> **Figure 3.1 (b2)**

![Figure 3.1 (b2). The ghost inverse propagator.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-b2-physical.png)

Differentiate both antighosts at the ghost vertices. Tree normalization removes $p^2$.

$$
\begin{aligned}
\frac{(\Gamma_{\mathfrak c^{\prime}\mathfrak c}^{(1)})_{\rm (b2)}}{\Gamma_{\mathfrak c^{\prime}\mathfrak c}^{(0)}}&=-\frac{g^2 C_2(\mathfrak g)}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p\cdot(k+p)}{k^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p\cdot(k+p)}{k^2(k+p)^2}&=\tfrac12p^2 \mathcal N_{\rm loop}I_0(p^2),\qquad \frac{(\Gamma_{\mathfrak c^{\prime}\mathfrak c}^{(1)})_{\rm (b2)}}{\Gamma_{\mathfrak c^{\prime}\mathfrak c}^{(0)}}=-\tfrac12g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2).
\end{aligned}
$$

> **Figure 3.1 (b3)**

![Figure 3.1 (b3). The gaugino–gluon vertex with two internal gluons.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-b3-physical.png)

At $p_1+p_2+p_3=0$ remove tree factors from $\bar\lambda^C(p_2)V_M{}^A(p_1)\lambda^B(p_3)$. The triangle gives colour $C_2(\mathfrak g)/2$ and quadratic loop numerator.

$$
\begin{aligned}
\frac{g^2 C_2(\mathfrak g)}2\int\!\frac{\mathrm d^d k}{(2\pi)^d}&\frac{V_{MNP}(p_1,-k-p_1,k)\,\gamma^N(\not k+\not p_1+\not p_2)\gamma^P}{k^2(k+p_1)^2(k+p_1+p_2)^2},\\
V_{MNP}(0,-k,k)\gamma^N\not k\gamma^P&=2k^2\gamma_M+2(d-2)k_M\not k,\\
k_M\not k&\ \longmapsto\ \frac{k^2}{d}\gamma_M,\qquad \frac12\left[2+\frac{2(d-2)}d\right]_{d=4}=\frac32.
\end{aligned}
$$

The pole multiplies the tree vertex by $3\hbar g^2 C_2(\mathfrak g)/(32\pi^2\varepsilon)$.

> **Figure 3.1 (b4)**

![Figure 3.1 (b4). Minimal-subtraction insertions on the gluon and gaugino lines.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-31-b4-physical.png)

From the two-point poles read $Z_3$,$Z_2$ for (3.5). The quadratic counterterm kernels are

$$
\begin{aligned}
Z_3-1&=\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},&
Z_2-1&=-\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},\\
Z_{\mathfrak c}Z_{\mathfrak c'}-1&=\frac{\hbar g^2 C_2(\mathfrak g)}{32\pi^2\varepsilon},&
Z_g-1&=-\frac{3\hbar g^2 C_2(\mathfrak g)}{32\pi^2\varepsilon}.
\end{aligned}\tag{3.5}
$$

$$
\begin{aligned}
(Z_3-1)(p^2g^{MN}-p^Mp^N)&=+\frac{\hbar g^2 C_2(\mathfrak g)}{16\pi^2\varepsilon}(p^2g^{MN}-p^Mp^N),\\
(Z_2-1)\,\mathrm i\not p&=-\frac{\hbar g^2 C_2(\mathfrak g)}{16\pi^2\varepsilon}\,\mathrm i\not p.
\end{aligned}
$$

Over $k^2(k+p)^2$ the gluon, ghost and Majorana numerators are $\tfrac12 V^M{}_{PQ}V^{N,PQ}$, $-k^M(k+p)^N$ and $-\tfrac12\operatorname{tr}[\gamma^M\not k\gamma^N(\not k+\not p)]$.

> **Contract the vertices in Section 2.5 and shift $k\mapsto k-xp$ in denominators $k^2(k+p)^2$:**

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
\int_0^1 x\,\Delta_x^{d/2-2}\mathrm dx&=\tfrac12 I_0(p^2),&
\int_0^1 x^2\Delta_x^{d/2-2}\mathrm dx&=\frac{d}{4(d-1)}I_0(p^2),\\
\int\frac{\mathrm d^dk}{(2\pi)^d}\frac{k^M(k+p)^N}{k^2(k+p)^2}
 &=-\frac{\mathcal N_{\rm loop} I_0(p^2)}{4(d-1)}
          \big[p^2g^{MN}+(d-2)p^Mp^N\big].
\end{aligned}
$$

Contract both cubic gluon tensors before loop reduction.

$$
\begin{aligned}
\tfrac12 V^{M}{}_{PQ}V^{N,PQ}
={}&\tfrac12g^{MN}\big[(p-k)^2+(k+2p)^2\big]
+\tfrac{d-2}{2}(2k+p)^M(2k+p)^N\\
&-\tfrac12\big[(p-k)^M(k+2p)^N+(p-k)^N(k+2p)^M\big].
\end{aligned}
$$

$$
\begin{array}{l|rr}
\Pi_{VV}^{AB,MN}/[g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)]
   &p^2 g^{MN}&p^Mp^N\\ \hline
\text{(a1) gluon, exchange factor }1/2 &(6d-5)/[4(d-1)]&(6-7d)/[4(d-1)]\\
\text{(a2) closed ghost}&1/[4(d-1)]&(d-2)/[4(d-1)]\\
\text{(a3) closed Majorana, factor }-1/2&-(d-2)/(d-1)&(d-2)/(d-1)\\
\text{(a4) scaleless tadpole}&0&0
\end{array}\tag{3.4}
$$

Combine the self-energies on the transverse external tensor.

$$
\begin{aligned}
\text{(a1--a4)}_{VV}&=\frac{\hbar g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)}{4(d-1)}\kappa_{AB}V_M{}^A(-p)\\&\quad\times\left[\begin{pmatrix}6d-5\\1\\-4(d-2)\\0\end{pmatrix}p^2g^{MN}+\begin{pmatrix}6-7d\\d-2\\4(d-2)\\0\end{pmatrix}p^Mp^N\right]V_N{}^B(p),\\(6d-5)+1-4(d-2)&=2(d+2),\qquad (6-7d)+(d-2)+4(d-2)=-2(d+2).
\end{aligned}
$$

$$
\Pi^{AB,MN}_{VV,\mathrm{1\text{-}loop}}
=g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)
\frac{d+2}{2(d-1)}(p^2g^{MN}-p^Mp^N),\qquad
p_M\Pi^{AB,MN}_{VV,\mathrm{1\text{-}loop}}=0 .
$$

Longitudinal poles of (a1,a2) are $-1/4$,$+1/4$. The gaugino loop is transverse. For $\Gamma=\Gamma^{(0)}+\hbar\Gamma^{(1)}+\mathcal O(\hbar^2)$ use $\gamma^M\not k\gamma_M=(2-d)\not k$,$\int k^M/[k^2(k+p)^2]=-\tfrac12p^M\int 1/[k^2(k+p)^2]$.

$$
\frac{\Gamma_{\lambda\lambda}^{(1)}}{\Gamma_{\lambda\lambda}^{(0)}}
=g^2 C_2(\mathfrak g)\mathcal N_{\rm loop} I_0(p^2)\frac{d-2}{2},
\qquad
\frac{\Gamma_{\mathfrak c'\mathfrak c}^{(1)}}{\Gamma_{\mathfrak c'\mathfrak c}^{(0)}}
=-\tfrac12 g^2 C_2(\mathfrak g)\mathcal N_{\rm loop} I_0(p^2).
$$

Restoring scale $\mu$, the scalar bubble expands as

$$
\mu^{2\varepsilon}\mathcal N_{\rm loop}I_0(p^2)
=\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)^2}{(4\pi)^{2-\varepsilon}\Gamma(2-2\varepsilon)}
\left(\frac{\mu^2}{p^2}\right)^\varepsilon
=\frac{1}{16\pi^2}\left[\frac1\varepsilon+2-\gamma_{\rm EM}+\ln\frac{4\pi\mu^2}{p^2}\right]
+\mathcal O(\varepsilon).
$$

Subtract $1/\varepsilon$ minimally. Combining graphs and field counterterms in Section 2.5,(2.14a) gives

The kinetic terms acquire the inverse-propagator formula. Triangles $3/2$ and $1/2$ give $(1/2+3/2)\hbar \frac{\alpha_{\mathfrak g}}{\varepsilon}$ times $\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C$. (b4) uses (2.14a).

$$
\begin{aligned}
Z_3-1&=\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},&
Z_2-1&=-\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},\\
Z_{\mathfrak c}Z_{\mathfrak c'}-1&=\frac{\hbar g^2 C_2(\mathfrak g)}{32\pi^2\varepsilon},&
Z_g-1&=-\frac{3\hbar g^2 C_2(\mathfrak g)}{32\pi^2\varepsilon}.
\end{aligned}\tag{3.5}
$$

Expand the bare action at $V_{\rm B}=Z_3^{1/2}V$,$\lambda_{\rm B}=Z_2^{1/2}\lambda$,$g_{\rm B}=\mu^\varepsilon Z_g g$ for the gaugino factor $2g$. Apply gauge BRST $s_{\rm BRST}V_\mu=-\nabla_\mu\mathfrak c$,$s_{\rm BRST}\lambda=g[\mathfrak c,\lambda]$ with the graded bracket through first order in $\hbar$.

$$
\begin{aligned}
Z_2 Z_g Z_3^{1/2}-1
 &=(Z_2-1)+(Z_g-1)+\tfrac12(Z_3-1)
 =-\frac{2\hbar \alpha_{\mathfrak g}}{\varepsilon},\\
s_{\rm BRST}\big(\partial_\mu\lambda+2g[V_\mu,\lambda]\big)
 &-g[\mathfrak c,\partial_\mu\lambda+2g[V_\mu,\lambda]]
 =-g[\partial_\mu\mathfrak c,\lambda].
\end{aligned}
$$

> **The isolated field term retains the ghost derivative. Differentiate the master equation for the full pole counterterm (3.12) and apply graded Jacobi.**

$$
S_{\rm ct}^{\rm MS,full}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}
\left[-\tfrac32 g\frac{\partial S}{\partial g}
+\left\{S,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda
 -\mathcal N_{\mathfrak c}-\tfrac12\mathcal F_{D^\ddagger\lambda^\ddagger}\right\}\right].
\tag{3.12}
$$

$$
\{S,g\partial_g S\}=\tfrac12 g\partial_g\{S,S\}=0,\qquad
\{S,\{S,\mathcal F\}\}=\tfrac12\{\{S,S\},\mathcal F\}=0,\qquad
\{S,S_{\rm ct}^{\rm MS,full}\}=0 .
$$

Finite counterterms restore supersymmetry.

> ****

![BRST variation (a1). The derivative of the ghost in the gauge variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-a1-physical.png)

Fourier transformation of $-\partial_M\mathfrak c^A(p)$ supplies $-\mathrm i p_M$. Contract it with the external antighost.

$$
\begin{aligned}
\langle(-\partial_M\mathfrak c^A)(p)\mathfrak c^{\prime}_B(-p)\rangle_0&=-\mathrm i p_M\frac{\hbar\delta^A{}_B}{p^2}.
\end{aligned}
$$

> ****

![BRST variation (a2). The divergence of the gluon in the antighost variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-a2-physical.png)

At $-p$ vertex $-\partial^N V_{NB}$ gives $+\mathrm i p^N$. Contract its gauge indices with the Feynman-gauge propagator.

$$
\begin{aligned}
\langle V_M{}^A(p)(-\partial^N V_{NB})(-p)\rangle_0&=\frac{\hbar\delta^A{}_B g_{MN}}{p^2}(+\mathrm i p^N)=+\frac{\mathrm i\hbar\delta^A{}_B p_M}{p^2}.\\
\mathrm{(a1)}+\mathrm{(a2)}&=0.
\end{aligned}
$$

> ****

![BRST variation (a3). The ghost self-energy on the derivative insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-a3-physical.png)

The source is $-\partial_M\mathfrak c^A$ and the second probe is $\mathfrak c^{\prime}_B$. The two ordinary ghost vertices give $p\cdot(k+p)$. Keeping both external bridges gives

$$
\begin{aligned}
\mathrm{(a3)}_M{}^A{}_B&=\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\,\frac{p_M}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p\cdot(k+p)}{k^2(k+p)^2},\\
&=\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\,p_M\,\tfrac12\mathcal N_{\rm loop}I_0(p^2).
\end{aligned}
$$

> ****

![BRST variation (a4). Quadratic gauge–ghost term in the gauge variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-a4-physical.png)

The operator $-gC^A{}_{DE}V_M{}^D\mathfrak c^E$ supplies the free index $M$. The derivative at the ordinary ghost vertex supplies the internal ghost momentum.

$$
\begin{aligned}
\mathrm{(a4)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(k+p)_M}{k^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(k+p)_M}{k^2(k+p)^2}&=\tfrac12p_M \mathcal N_{\rm loop}I_0(p^2),\\
\mathrm{(a4)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\tfrac12p_M \mathcal N_{\rm loop}I_0(p^2).
\end{aligned}
$$

> ****

![BRST variation (b1). Closed ghost loop on the antighost divergence.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-b1-physical.png)

Attach $+\mathrm i p^N$ to the Figure 3.1 ghost loop. The external propagators give $(p^2)^{-2}$ in convention (3.4).

$$
\begin{array}{l|rr}
\Pi_{VV}^{AB,MN}/[g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)]
   &p^2 g^{MN}&p^Mp^N\\ \hline
\text{(a1) gluon, exchange factor }1/2 &(6d-5)/[4(d-1)]&(6-7d)/[4(d-1)]\\
\text{(a2) closed ghost}&1/[4(d-1)]&(d-2)/[4(d-1)]\\
\text{(a3) closed Majorana, factor }-1/2&-(d-2)/(d-1)&(d-2)/(d-1)\\
\text{(a4) scaleless tadpole}&0&0
\end{array}\tag{3.4}
$$

$$
\begin{aligned}
\mathrm{(b1)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2g^2C_2(\mathfrak g)\delta^A{}_B}{(p^2)^2}\,p^N\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-k_M(k+p)_N}{k^2(k+p)^2},\\
p^N\big[\tfrac{1}{4(d-1)}p^2g_{MN}+\tfrac{d-2}{4(d-1)}p_Mp_N\big]&=\tfrac14\,p^2p_M,\\
\mathrm{(b1)}_M{}^A{}_B&=-\tfrac14\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\,p_M \mathcal N_{\rm loop}I_0(p^2).
\end{aligned}
$$

> ****

![BRST variation (b2). The gluon loop on the antighost divergence.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-b2-physical.png)

Attach $+\mathrm i p^N$ to the Figure 3.1 gluon loop. External propagators give $(p^2)^{-2}$. Both cubic tensors use $(p,k,-k-p)$ in convention (3.4).

$$
\begin{array}{l|rr}
\Pi_{VV}^{AB,MN}/[g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)]
   &p^2 g^{MN}&p^Mp^N\\ \hline
\text{(a1) gluon, exchange factor }1/2 &(6d-5)/[4(d-1)]&(6-7d)/[4(d-1)]\\
\text{(a2) closed ghost}&1/[4(d-1)]&(d-2)/[4(d-1)]\\
\text{(a3) closed Majorana, factor }-1/2&-(d-2)/(d-1)&(d-2)/(d-1)\\
\text{(a4) scaleless tadpole}&0&0
\end{array}\tag{3.4}
$$

$$
\begin{aligned}
\mathrm{(b2)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2g^2C_2(\mathfrak g)\delta^A{}_B}{(p^2)^2}\,p^N\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\tfrac12 V_{MPQ}V_N{}^{PQ}}{k^2(k+p)^2},\\
p^N\big[\tfrac{6d-5}{4(d-1)}p^2g_{MN}+\tfrac{6-7d}{4(d-1)}p_Mp_N\big]&=-\tfrac14\,p^2p_M,\\
\mathrm{(b2)}_M{}^A{}_B&=+\tfrac14\frac{\mathrm i\hbar^2 g^2 C_2(\mathfrak g)\delta^A{}_B}{p^2}\,p_M \mathcal N_{\rm loop}I_0(p^2).
\end{aligned}
$$

> ****

![BRST variation (b3). The Majorana loop on the antighost divergence.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-b3-physical.png)

Attach $+\mathrm i p^N$ to the Figure 3.1 Majorana loop. The external propagators give $(p^2)^{-2}$ in convention (3.4).

$$
\begin{array}{l|rr}
\Pi_{VV}^{AB,MN}/[g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop} I_0(p^2)]
   &p^2 g^{MN}&p^Mp^N\\ \hline
\text{(a1) gluon, exchange factor }1/2 &(6d-5)/[4(d-1)]&(6-7d)/[4(d-1)]\\
\text{(a2) closed ghost}&1/[4(d-1)]&(d-2)/[4(d-1)]\\
\text{(a3) closed Majorana, factor }-1/2&-(d-2)/(d-1)&(d-2)/(d-1)\\
\text{(a4) scaleless tadpole}&0&0
\end{array}\tag{3.4}
$$

$$
\begin{aligned}
\mathrm{(b3)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2g^2C_2(\mathfrak g)\delta^A{}_B}{(p^2)^2}\,p^N\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-\tfrac12\operatorname{tr}[\gamma_M\not k\gamma_N(\not k+\not p)]}{k^2(k+p)^2},\\
p^N\big[-\tfrac{d-2}{d-1}p^2g_{MN}+\tfrac{d-2}{d-1}p_Mp_N\big]&=0,\\
\mathrm{(b3)}_M{}^A{}_B&=0.
\end{aligned}
$$

> ****

![BRST variation (b4). The transverse finite gauge counterterm.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-br-b4-physical.png)

The quadratic part of $\hbar a S_V$ inserts $\hbar a(p^2g_{MN}-p_Mp_N)$ into the gauge line. Contract the divergence at the right endpoint.

$$
\begin{aligned}
\mathrm{(b4)}_M{}^A{}_B&=-\frac{\mathrm i\hbar^2 a\delta^A{}_B}{(p^2)^2}\,p^N(p^2g_{MN}-p_Mp_N)=0,\\
\tfrac12-\tfrac12-\tfrac14+\tfrac14+0&=0.
\end{aligned}
$$

At order $\xi^0$ test the pure BRST variation $\delta\langle V_\mu{}^A\mathfrak{c}'_B\rangle = \langle\{S_0,V_\mu{}^A\}_d(p)\,\mathfrak{c}'_B(-p)\rangle + \langle V_\mu{}^A(p)\,\{S_0,\mathfrak{c}'_B\}_d(-p)\rangle$ of the gluon–antighost correlator.

External gluon and antighost momenta $p$,$-p$ give insertions $-\partial_\mu\mathfrak c^A-g C^A{}_{DE}V_\mu{}^D\mathfrak c^E$,$-\partial^\nu V_{\nu B}$. Route the bubble as $k,k+p$.

$$
\begin{aligned}
\big(\text{a3},\text{a4},\text{b1},\text{b2},\text{b3}\big)_{\mu}{}^A{}_B&=\frac{\mathrm i\hbar^2 g^2C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)}{p^2}\delta^A{}_B p_\mu\big(\tfrac12,-\tfrac12,-\tfrac14,\tfrac14,0\big),\\-\frac{1}{d-2}\left[\frac{d(2d-3)}4-\frac{d^2-d-1}{2}\right]&=\frac14,\qquad \tfrac12-\tfrac12-\tfrac14+\tfrac14+0=0.
\end{aligned}
$$

Trees (a1,a2) cancel, $\big(-\frac{\mathrm{i}}{p^2} + \frac{\mathrm{i}}{p^2}\big)\hbar\delta^A{}_B p_\mu = 0$. The bare sum (a3)–(b3) vanishes in every dimension $d$.

$$
\begin{aligned}
\delta\big\langle V_\mu{}^A(p)\,\mathfrak{c}'_B(-p)\big\rangle_{\mathrm{1\text{-}loop}} &= \hbar^2\delta^A{}_B p_\mu\,\frac{\mathrm{i} g^2 C_2(\mathfrak{g})\mathcal{N}_{\mathrm{loop}}}{p^2}\int_0^1\mathrm{d} x\,\Delta_x^{\frac{d}{2}-2}\\
  &\quad\times\Big[\underbrace{+\tfrac{1}{2}}_{\text{(a3) }\langle(-\partial_\mu\mathfrak{c})\mathfrak{c}'\rangle} + \underbrace{(-x)}_{\text{(a4) }\langle(-gCV_\mu\mathfrak{c})\mathfrak{c}'\rangle} + \underbrace{-\tfrac{1}{4}}_{\text{(b1) ghost }\langle V_\mu(-\partial\cdot V)\rangle}\\
  &\qquad + \underbrace{-\tfrac{(2d-3)(d-1)x^2-(d^2-d-1)x}{d-2}}_{\text{(b2) gluon }\langle V_\mu(-\partial\cdot V)\rangle} + \underbrace{0}_{\text{(b3) gaugino}}\Big] \equiv 0.
\end{aligned} \tag{3.6}
$$

The finite counterterm (b4) preserves \(\delta\langle V_\mu\mathfrak{c}'\rangle = 0\) iff its quadratic vertex is transverse to \(p^\nu\). The kinetic term completes to \(\tfrac a4 F^A_{\mu\nu}F_A^{\mu\nu}\).

Dimensional regularization preserves gauge BRST here because $\left.\{S_0,S_0\}_d\right|_{\xi=0}=0$ for every $d$. Integrating the five entries of (3.6) with the moments above gives $I_0(p^2)(\tfrac12-\tfrac12-\tfrac14+\tfrac14+0)=0$.

## 3.3 The supersymmetry Ward identity and the restoring counterterm

The supersymmetry identity is tested on the gluon–gaugino two-point function at order $\xi^1$, using all diagrams of Figure 3.2.

> **Figure 3.2**

![Figure 3.2 (T1). The gaugino self-energy after varying the gauge field.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-T1-physical.png)

Insert $Q_\xi V_M{}^A=-\mathrm i\bar\xi\gamma_M\lambda^A$ with commuting $\xi$ and component $\mathcal A$. In (3.7), $K_1$,$K_2$ multiply $p_M\xi_{\mathcal A}$,$-(\gamma_M\not p\,\xi)_{\mathcal A}$. Right amputation restores $\gamma_M\xi$. Loop reversal gives $\not k$.

$$
\begin{aligned}
\Big[\langle \{S_0,V_M{}^A\}_d(p)\lambda_{\mathcal A}{}^B(-p)\rangle
 +\langle V_M{}^A(p)\{S_0,\lambda_{\mathcal A}{}^B\}_d(-p)\rangle\Big]_{\xi^1}
 =\hbar\kappa^{AB}\big[K_1p_M\xi_{\mathcal A}-K_2(\gamma_M\not p\,\xi)_{\mathcal A}\big].
\end{aligned}\tag{3.7}
$$

$$
\begin{aligned}
\mathrm{(T1)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(\gamma^N\not k\gamma_N\gamma_M\xi)_{\mathcal A}}{k^2(k+p)^2},\\
&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\tfrac{d-2}{2}(\not p\gamma_M\xi)_{\mathcal A},\\
\not p\gamma_M&=2p_M-\gamma_M\not p,\qquad (K_1^{(1)},K_2^{(1)})\big|_{\rm T1}=(d-2,\tfrac{d-2}{2})\,\frac{g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)}{p^2}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (T2a). Linear curvature on the ghost loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-T2a-physical.png)

Attaching the propagator to $-S^{PQ}\xi(\partial_PV_Q-\partial_QV_P)$ gives $(p^N-\gamma^N\not p)\xi$. Insert the signed ghost numerator of Figure 3.1.

$$
\begin{aligned}
\mathrm{(T2a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2g^2 C_2(\mathfrak g)\kappa^{AB}}{(p^2)^2}\\
&\quad\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-k_M(k+p)_N}{k^2(k+p)^2}[(p^N-\gamma^N\not p)\xi]_{\mathcal A},\\
p_N(p^N-\gamma^N\not p)&=p^2-\not p\,\not p=0,\\
\mathrm{(T2a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\frac{1}{4(d-1)}\,(p_M\xi-\gamma_M\not p\,\xi)_{\mathcal A},\qquad\left.\frac{1}{4(d-1)}\right|_{d=4}=\tfrac1{12}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (T2b). Linear curvature on the gluon loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-T2b-physical.png)

Attaching the propagator to $-S^{PQ}\xi(\partial_PV_Q-\partial_QV_P)$ gives $(p^N-\gamma^N\not p)\xi$. Insert the symmetrized gluon numerator of Figure 3.1 at $(p,k,-k-p)$.

$$
\begin{aligned}
\mathrm{(T2b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2g^2 C_2(\mathfrak g)\kappa^{AB}}{(p^2)^2}\\
&\quad\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\tfrac12 V_{MPQ}V_N{}^{PQ}}{k^2(k+p)^2}[(p^N-\gamma^N\not p)\xi]_{\mathcal A},\\
p_N(p^N-\gamma^N\not p)&=p^2-\not p\,\not p=0,\\
\mathrm{(T2b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\frac{6d-5}{4(d-1)}\,(p_M\xi-\gamma_M\not p\,\xi)_{\mathcal A},\qquad\left.\frac{6d-5}{4(d-1)}\right|_{d=4}=\tfrac{19}{12}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (T2c). Linear curvature on the Majorana gaugino loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-T2c-physical.png)

Attaching the propagator to $-S^{PQ}\xi(\partial_PV_Q-\partial_QV_P)$ gives $(p^N-\gamma^N\not p)\xi$. Insert the signed Majorana numerator of Figure 3.1.

$$
\begin{aligned}
\mathrm{(T2c)}_{M\mathcal A}^{AB}&=\frac{\hbar^2g^2 C_2(\mathfrak g)\kappa^{AB}}{(p^2)^2}\\
&\quad\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-\tfrac12\operatorname{tr}[\gamma_M\not k\gamma_N(\not k+\not p)]}{k^2(k+p)^2}[(p^N-\gamma^N\not p)\xi]_{\mathcal A},\\
p_N(p^N-\gamma^N\not p)&=p^2-\not p\,\not p=0,\\
\mathrm{(T2c)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)-\frac{d-2}{d-1}\,(p_M\xi-\gamma_M\not p\,\xi)_{\mathcal A},\qquad\left.-\frac{d-2}{d-1}\right|_{d=4}=-\tfrac23.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (T3). Quadratic curvature variation and the three-gluon vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-T3-physical.png)

The antisymmetric pair in $-gS^{PQ}\xi C^B{}_{DE}V_P{}^D V_Q{}^E$ contracts the ordinary three-gluon momentum tensor.

$$
\begin{aligned}
\mathrm{(T3)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\tfrac14[\gamma^P,\gamma^Q]V_{MPQ}(p,k,-k-p)\xi}{k^2(k+p)^2}\bigg|_{\mathcal A},\\
\tfrac14[\gamma^P,\gamma^Q]V_{MPQ}&=\tfrac14[\gamma_M,\not p-\not k]+\tfrac14[\gamma_M,\not k+2\not p]\\
&=\tfrac34[\gamma_M,\not p]=-\tfrac32(p_M-\gamma_M\not p),\\
\mathrm{(T3)}_{M\mathcal A}^{AB}&=-\tfrac32\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)(p_M\xi-\gamma_M\not p\,\xi)_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G1a). The ghost self-energy before the ghost–gaugino mixing.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G1a-physical.png)

The ghost vertices give $p\cdot(k+p)$. The bridge derivative of $-\mathrm i\bar\xi\gamma^R\lambda\,\partial_R\mathfrak c^{\prime}$ cancels the gaugino numerator by $\not p\,\not p=p^2$. The source supplies $p_M$.

$$
\begin{aligned}
\mathrm{(G1a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p_M[p\cdot(k+p)]\xi_{\mathcal A}}{p^2k^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p\cdot(k+p)}{k^2(k+p)^2}&=\tfrac12p^2\mathcal N_{\rm loop}I_0(p^2),\\
\mathrm{(G1a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,\tfrac12p_M\xi_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G1b). The ghost–gaugino mixing inside the loop after the derivative insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G1b-physical.png)

Insert $-\partial_M\mathfrak c^A$ between a ghost–gluon and a gaugino–gluon vertex. The ghost derivative carries $p$. The mixing and upper gaugino carry $k+p$.

$$
\begin{aligned}
\mathrm{(G1b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{p_M[\not p\,\not p\,(\not k+\not p)(\not k+\not p)\xi]_{\mathcal A}}{p^2k^2[(k+p)^2]^2},\\
\not p\,\not p&=p^2,\qquad(\not k+\not p)^2=(k+p)^2,\\
\mathrm{(G1b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,p_M\xi_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G1c). The gaugino self-energy after a ghost–gaugino mixing on the bridge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G1c-physical.png)

Join the derivative source to the mixing and both gaugino–gluon vertices. Reverse the loop to match routing $k$ in Figure 3.1(b1).

$$
\begin{aligned}
\mathrm{(G1c)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-p_M[\gamma^N\not k\gamma_N\not p\,\xi]_{\mathcal A}}{p^2k^2(k+p)^2},\\
\gamma^N\not k\gamma_N&=(2-d)\not k,\qquad\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\not k}{k^2(k+p)^2}=-\tfrac12\not p\,\mathcal N_{\rm loop}I_0(p^2),\\
\mathrm{(G1c)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,-\tfrac{d-2}{2}p_M\xi_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G2a). Ghost attachment to the quadratic gauge BRST variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G2a-physical.png)

Source $-gC^A{}_{DE}V_M{}^D\mathfrak c^E$ leaves $M$ free. Differentiate the internal antighost. The right mixing derivative contracts with the gaugino numerator.

$$
\begin{aligned}
\mathrm{(G2a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-(k+p)_M\xi_{\mathcal A}}{k^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(k+p)_M}{k^2(k+p)^2}&=\tfrac12p_M\mathcal N_{\rm loop}I_0(p^2),\\
\mathrm{(G2a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,-\tfrac12p_M\xi_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G2b). Gaugino attachment to the quadratic gauge BRST variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G2b-physical.png)

Insert crossed source $-gC^A{}_{DE}V_M{}^D\mathfrak c^E$ at ordinary gaugino index $M$. Mixing derivative and adjacent gaugino supply the same slashed momentum. Reversing the spinor chain gives $-\not p\gamma_M\xi$.

$$
\begin{aligned}
\mathrm{(G2b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-[\not p\gamma_M(\not k+\not p)^2\xi]_{\mathcal A}}{k^2[(k+p)^2]^2},\\
(\not k+\not p)^2&=(k+p)^2,\qquad-\not p\gamma_M=-2p_M+\gamma_M\not p,\\
\mathrm{(G2b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,(-2p_M\xi+\gamma_M\not p\,\xi)_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G3a). Ghost route to the nonlinear gaugino BRST variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G3a-physical.png)

The gaugino variation contains $gC^B{}_{CE}\mathfrak c^C\lambda^E$. The upper ghost supplies the momentum $k+p$ at the differentiated antighost. The mixed lower path contains the spin contraction $\not k\not k=k^2$.

$$
\begin{aligned}
\mathrm{(G3a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{-(k+p)_M(\not k\not k\,\xi)_{\mathcal A}}{(k^2)^2(k+p)^2},\\
\not k\not k&=k^2,\qquad\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(k+p)_M}{k^2(k+p)^2}=\tfrac12p_M\mathcal N_{\rm loop}I_0(p^2),\\
\mathrm{(G3a)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,-\tfrac12p_M\xi_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (G3b). Gaugino route to the nonlinear gaugino BRST variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-G3b-physical.png)

Keep $gC^B{}_{CE}\mathfrak c^C\lambda^E$ at the right endpoint and connect the incoming gauge field to $\gamma_M$ at the left. The lower-path $\not k\not k$ cancels one propagator. The upper path leaves $\not k+\not p$.

$$
\begin{aligned}
\mathrm{(G3b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{[(\not k+\not p)\gamma_M\not k\not k\,\xi]_{\mathcal A}}{(k^2)^2(k+p)^2},\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\not k+\not p}{k^2(k+p)^2}&=\tfrac12\not p\,\mathcal N_{\rm loop}I_0(p^2),\qquad\tfrac12\not p\gamma_M=p_M-\tfrac12\gamma_M\not p,\\
\mathrm{(G3b)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\,(p_M\xi-\tfrac12\gamma_M\not p\,\xi)_{\mathcal A}.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (R1). The regulated master-equation defect on the two probes.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-R1-physical.png)

The cubic gaugino in $\tfrac12\{S_0,S_0\}_d$ of (3.3) gives $-\mathrm ig C_{ABC}(\bar\lambda^A\gamma^P\lambda^C)(\bar\xi\gamma_P\lambda^B)/2$. One attachment closes a trace. Loop reversal equates the two open chains, cancelling their Majorana half. Integrate in $d$ dimensions and subtract before barred projection.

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

$$
\begin{aligned}
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\not k\gamma_N(\not k+\not p)}{k^2(k+p)^2}&=\frac{d-2}{2(d-1)}\mathcal N_{\rm loop}I_0(p^2)(p^2\gamma_N-p_N\not p),\\
-\tfrac12\gamma_P\operatorname{tr}(\gamma^P\gamma_N)-\gamma_P\gamma_N\gamma^P&=-2\gamma_N-(2-d)\gamma_N=(d-4)\gamma_N.
\end{aligned}
$$

In units $g^2 C_2(\mathfrak g)\mathcal N_{\rm loop} I_0(p^2)/p^2$ all twelve probe variations share a tensor. Add ordered $K_1^{(1)}$,$K_2^{(1)}$ coefficients from five T and seven G graphs.

$$
\begin{aligned}
\mathrm{T1\text{–}T3}={}&(d-2,\tfrac{d-2}2)\\
&+\left[\tfrac{1+6d-5}{4(d-1)}-\tfrac{d-2}{d-1}-\tfrac32\right](1,1),\\
\mathrm{G1a\text{–}G3b}={}&\left(\tfrac12+1-\tfrac{d-2}{2}-\tfrac12-2-\tfrac12+1,-1+\tfrac12\right)=(\tfrac{1-d}2,-\tfrac12),\\
\left.(\mathrm T,\mathrm G)\right|_{d=4}&=\big((\tfrac32,\tfrac12),(-\tfrac32,-\tfrac12)\big),\\
\mathrm T+\mathrm G&=\frac{(d-2)(d-4)}{2(d-1)}(1,1).
\end{aligned}
$$

$$
\begin{aligned}
\mathrm{(R1)}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}}{p^2}\mathcal N_{\rm loop}I_0(p^2)\frac{(d-2)(d-4)}{2(d-1)}(p_M\xi-\gamma_M\not p\,\xi)_{\mathcal A},\\
\left.\lim_{d\to4}\mathrm{(R1)}_{\mu\alpha}^{AB}\right|_{\rm phys}&=-\frac{\hbar^2g^2 C_2(\mathfrak g)\kappa^{AB}}{24\pi^2 p^2}(p_\mu\xi-\bar\gamma_\mu\bar{\not p}\xi)_\alpha.
\end{aligned}
$$

> **Figure 3.2**

![Figure 3.2 (R2). The finite restoring counterterm on the Ward variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-32-R2-physical.png)

In the three tree Ward graphs $\delta S_{\rm recover\ susy}=\hbar(a S_V+b S_\lambda)$ varies the gauge and gaugino kinetic terms and the mixing. Gauge invariance fixes their common transverse tensor.

$$
\begin{aligned}
\delta\langle V_\mu V_\nu\rangle_{S_V}&=-\frac{\hbar^2 a}{p^2}\left(\bar g_{\mu\nu}-\frac{p_\mu p_\nu}{p^2}\right),\\
\mathrm{(R2)}_{\mu\alpha}^{AB}&=\frac{\hbar^2\kappa^{AB}}{p^2}\big[-b(-2p_\mu+\bar\gamma_\mu\bar{\not p})\\
&\qquad-a(p_\mu-\bar\gamma_\mu\bar{\not p})-bp_\mu\big]\xi\big|_\alpha,\\
&=\frac{\hbar^2\kappa^{AB}}{p^2}(b-a)(p_\mu\xi-\bar\gamma_\mu\bar{\not p}\xi)_\alpha,\\
b-a&=\frac{g^2 C_2(\mathfrak g)}{24\pi^2},\qquad \left.\mathrm{(R1)}\right|_{\rm phys}+\mathrm{(R2)}=0.
\end{aligned}
$$

At the two external vertices insert $-(\nabla_M\mathfrak c)^A-\mathrm i\bar\xi\gamma_M\lambda^A$ and $-S^{PQ}\xi F^B_{PQ}+\gamma_5\xi D^B+g C^B{}_{CE}\mathfrak c^C\lambda^E$ on $\langle V_M{}^A(p)\lambda_{\mathcal A}{}^B(-p)\rangle$. The mixing vertex contracts a gaugino with an antighost and a constant $\xi(0)$.

Keep regulated vector and spinor indices $M$,$\mathcal A$. Denote the two form factors by $K_i=K_i^{(0)}+\hbar K_i^{(1)}+\mathcal O(\hbar^2)$. At first order in commuting $\xi$,

$$
\begin{aligned}
\Big[\langle \{S_0,V_M{}^A\}_d(p)\lambda_{\mathcal A}{}^B(-p)\rangle
 +\langle V_M{}^A(p)\{S_0,\lambda_{\mathcal A}{}^B\}_d(-p)\rangle\Big]_{\xi^1}
 =\hbar\kappa^{AB}\big[K_1p_M\xi_{\mathcal A}-K_2(\gamma_M\not p\,\xi)_{\mathcal A}\big].
\end{aligned}\tag{3.7}
$$

Here $\not p=\gamma^Np_N$ and $\gamma_M$ is the full BMHV matrix. With a barred external component, $\bar g_\mu{}^M\gamma_M=\bar\gamma_\mu\otimes\mathbf1$. Taking a barred momentum as well gives $\not p=\bar\gamma^\nu p_\nu\otimes\mathbf1$.

Contracting the tensor with $p^M$ gives $(K_1-K_2)p^2\xi$ since $\not p^2=p^2\mathbf1$.

> **The tree values $K_1=K_2=0$ follow by adding (2.3) and (2.5).**

$$
\text{(a)} = \hbar\kappa^{AB}\,\frac{-2p_\mu\xi_\sigma + (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(b)} = \hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma - (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(a)} + \text{(b)} = -\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2} \neq 0. \tag{2.3}
$$

$$
\text{(c)} = \big\langle(-\partial_\mu\mathfrak{c}^A)(p)\,\lambda_\sigma{}^B(-p)\big\rangle_{0,S_{\lambda\mathfrak{c}'}} = (+\mathrm{i} p_\mu)\Big(\frac{\delta^A{}_C}{p^2}\Big)\Big(-\frac{\mathrm{i}\hbar\kappa^{CB}}{p^2}\Big)\xi_\delta\big(C^{\delta\alpha}(\not{p}^2)_\alpha{}^\gamma C_{\gamma\sigma}\big) = +\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2}, \tag{2.5}
$$

> **Figure 3.2(T1)–(G3b) gives pure-$Q_\xi$ (T1–T3) with $\mathcal{T}_1 + \mathcal{T}_2^{\mathrm{lin}} + \mathcal{T}_2^{\mathrm{quad}}$ and poles $(+\tfrac32,+\tfrac12)$ in $K_1, K_2$, and BRST–$S_{\lambda\mathfrak{c}'}$ (G1a–G3b) with $\mathcal{G}_1^{\mathrm{lin}} + \mathcal{G}_1^{\mathrm{quad}} + \mathcal{G}_2$ and opposite poles $(-\tfrac32,-\tfrac12)$. Here $S_{\lambda\mathfrak{c}'}$ is the gaugino–antighost vertex (2.4).**

$$
S_{\lambda\mathfrak{c}'} := -\mathrm{i}\int\mathrm{d}^4x\,\bar{\xi}^\alpha(\gamma_\nu)_\alpha{}^\beta\lambda_\beta{}^A\,\partial^\nu\mathfrak{c}'_A. \tag{2.4}
$$

Their $d$-dimensional sum is UV-finite with nonzero $d \to 4$ limit.

For (3.8) set the translation ghost to zero. Gauge-ghost terms in the two variations enter at $\xi$ through (2.4).

$$
\begin{aligned}
\{S_0,V_M{}^A\}_d&=-(\nabla_M\mathfrak c)^A-\mathrm i\bar\xi\gamma_M\lambda^A,\\
\{S_0,\lambda^B\}_d&=-S^{NP}\xi F^B_{NP}+\gamma_5\xi D^B
                        +g C^B{}_{CE}\mathfrak c^C\lambda^E .
\end{aligned}
$$

Divide each Figure 3.2 graph by $g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)/p^2$. In ghost graphs $x$ integrates to $1/2$. The linear curvature selects the transverse gluon self-energy.

$$
\begin{aligned}
\mathrm{T1}:\quad &\tfrac{d-2}{2}\not p\,\gamma_M\xi
    =\tfrac{d-2}{2}(2p_M-\gamma_M\not p)\xi,\\
\mathrm{T3}:\quad &\tfrac14[\gamma^P,\gamma^Q]V_{MPQ}(p,k,-k-p)
 =\tfrac14[\gamma_M,\not p-\not k]+\tfrac14[\gamma_M,\not k+2\not p]\\
 &=\tfrac34[\gamma_M,\not p]=-\tfrac32(p_M-\gamma_M\not p).
\end{aligned}
$$

$$
\begin{aligned}
\begin{pmatrix}\mathrm{T1}\\\mathrm{T2a}\\\mathrm{T2b}\\\mathrm{T2c}\\\mathrm{T3}\end{pmatrix}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)}{p^2}\left[\begin{pmatrix}d-2\\1/[4(d-1)]\\(6d-5)/[4(d-1)]\\-(d-2)/(d-1)\\-3/2\end{pmatrix}p_M\xi_{\mathcal A}-\begin{pmatrix}(d-2)/2\\1/[4(d-1)]\\(6d-5)/[4(d-1)]\\-(d-2)/(d-1)\\-3/2\end{pmatrix}(\gamma_M\not p\xi)_{\mathcal A}\right].
\end{aligned}
$$

Retain external-field order in ghost–gaugino mixing graphs.

$$
\begin{aligned}
\begin{pmatrix}\mathrm{G1a}\\\mathrm{G1b}\\\mathrm{G1c}\\\mathrm{G2a}\\\mathrm{G2b}\\\mathrm{G3a}\\\mathrm{G3b}\end{pmatrix}_{M\mathcal A}^{AB}&=\frac{\hbar^2 g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)}{p^2}\left[\begin{pmatrix}1/2\\1\\-(d-2)/2\\-1/2\\-2\\-1/2\\1\end{pmatrix}p_M\xi_{\mathcal A}-\begin{pmatrix}0\\0\\0\\0\\-1\\0\\1/2\end{pmatrix}(\gamma_M\not p\xi)_{\mathcal A}\right].
\end{aligned}
$$

$$
\begin{array}{l|cc}
\text{panel and contracted lines}&K_1&K_2\\\hline
\mathrm{T1}\quad\lambda\text{ self-energy}&d-2&(d-2)/2\\
\mathrm{T2a}\quad\text{ghost loop}&1/[4(d-1)]&1/[4(d-1)]\\
\mathrm{T2b}\quad\text{gluon loop}&(6d-5)/[4(d-1)]&(6d-5)/[4(d-1)]\\
\mathrm{T2c}\quad\text{Majorana loop}&-(d-2)/(d-1)&-(d-2)/(d-1)\\
\mathrm{T3}\quad F_{MN}\big|_{V^2}&-3/2&-3/2\\\hline
\mathrm{G1a}\quad-\partial_M\mathfrak c&1/2&0\\
\mathrm{G1b}\quad-\partial_M\mathfrak c&1&0\\
\mathrm{G1c}\quad-\partial_M\mathfrak c&-(d-2)/2&0\\
\mathrm{G2a}\quad-g[V_M,\mathfrak c]&-1/2&0\\
\mathrm{G2b}\quad-g[V_M,\mathfrak c]&-2&-1\\
\mathrm{G3a}\quad g[\mathfrak c,\lambda]&-1/2&0\\
\mathrm{G3b}\quad g[\mathfrak c,\lambda]&1&1/2
\end{array}
$$

Add the two independent Ward tensor coefficients separately.

$$
\begin{aligned}
K_1:\quad &\frac{2d^2-8d+9}{2(d-1)}-\frac{d-1}{2}
   =\frac{(d-2)(d-4)}{2(d-1)},\\
K_2:\quad &\frac{d^2-5d+7}{2(d-1)}-\tfrac12
   =\frac{(d-2)(d-4)}{2(d-1)},\\
&\lim_{\varepsilon\to0}
\frac{(d-2)(d-4)}{2(d-1)}\,\mathcal N_{\rm loop} I_0(p^2)
=\frac{2}{6}\frac{-2}{16\pi^2}=-\frac1{24\pi^2}.
\end{aligned}
$$

$$
\begin{aligned}
K_1^{(1)}(d) &= +K_2^{(1)}(d) = \frac{g^2 C_2(\mathfrak{g})\mathcal{N}_{\mathrm{loop}}}{p^2}\int_0^1\mathrm{d} x\,\Big[\frac{2(4d-7)}{d-2}x^2 - \frac{15d-28}{d-2}x + \frac{d+6}{2}\Big]\Delta_x^{\frac{d}{2}-2}\\
&= \frac{g^2 C_2(\mathfrak{g})\mathcal{N}_{\mathrm{loop}}}{p^2}\,\frac{(d-2)(d-4)}{2(d-1)}\,I_0(p^2) \;\xrightarrow{d=4-2\varepsilon\to 4}\; -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2 p^2} \neq 0.
\end{aligned} \tag{3.8}
$$

In (2.8) the insertion $V_M{}^A\lambda_{\mathcal A}{}^B$ is odd. Placing the odd defect first gives $+\hbar^{-1}\langle\tfrac12\{S_0,S_0\}_d V_M{}^A\lambda_{\mathcal A}{}^B\rangle=-\hbar^{-1}\langle V_M{}^A\lambda_{\mathcal A}{}^B\tfrac12\{S_0,S_0\}_d\rangle$.

> **Contracting two gauginos of the \(\mathcal{O}(\xi^1)\) cubic vertex in \(\tfrac12\{S_0,S_0\}_d\) (3.3) with the bulk \(g\bar{\lambda}\gamma^N V_N\lambda\) vertex forms a UV-divergent gaugino bubble (Figure 3.2(R1)).**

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

In (R1) the three defect slots yield one spinor trace and two equal open chains by loop reversal. Contract their common numerator with the preceding bubble tensor.

$$
\begin{aligned}
\int\frac{\mathrm d^dk}{(2\pi)^d}
\frac{\not k\gamma_N(\not k+\not p)}{k^2(k+p)^2}
&=\frac{(d-2)\mathcal N_{\rm loop}I_0(p^2)}{2(d-1)}
                     (p^2\gamma_N-p_N\not p),\\
-\tfrac12\gamma_M\operatorname{tr}(\gamma^M\gamma_N)
-\gamma_M\gamma_N\gamma^M
&=-2\gamma_N-(2-d)\gamma_N=(d-4)\gamma_N .
\end{aligned}
$$

Use trace $\operatorname{tr}\mathbf1=4$. The equal open attachments cancel Majorana factor $1/2$. The same sandwich acts on $\not p$. External propagators restore numerator $(p_M-\gamma_M\not p)\xi$ and factor $1/p^2$ of (3.8).

With external $V_N{}^A(p)$,$\lambda_A(-p)$ the defect–cubic Wick contraction gives $+\mathrm i\hbar g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p^2)(d-4)(d-2)/[2(d-1)]$ times $\bar\xi(p^2\gamma^N-p^N\not p)\lambda_A\, V_N{}^A$. The term linear in $\nabla^\mu F_{\mu\nu}$ is $-(p^2g_{\nu\rho}-p_\nu p_\rho)V^\rho$, giving the local insertion

$$
+\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}
\int\mathrm d^4x\,(\nabla^\mu F_{\mu\nu})_A(\mathrm i\bar\xi\bar\gamma^\nu\lambda^A).
$$

Restrict first to the pure-field sector ($\Phi^\ddagger = \mathfrak{c}' = D = 0$).

With $S_V := \frac{1}{4}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu}$ and $S_\lambda := \frac{1}{2}\int\mathrm{d}^4x\,\bar{\lambda}^{\alpha A}(\bar{\gamma}^\mu)_\alpha{}^\beta(\nabla_\mu\lambda_\beta)^A$, the gauge-invariant finite counterterm family (Figure 3.2(R2))

$$
\delta S_{\mathrm{recover\ susy}} = \hbar\big(a\,S_V + b\,S_\lambda\big),\qquad
a - b = -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2}, \tag{3.9}
$$

> **Choose $a=-g^2C_2(\mathfrak g)/(24\pi^2)$ and $b=0$. Transversality preserves the gauge Ward identity. Inserting the quadratic counterterm between free propagators fixes the supersymmetry sign. In (3.7) units the tree shifts (2.3) and (2.5) are**

$$
\text{(a)} = \hbar\kappa^{AB}\,\frac{-2p_\mu\xi_\sigma + (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(b)} = \hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma - (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(a)} + \text{(b)} = -\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2} \neq 0. \tag{2.3}
$$

$$
\text{(c)} = \big\langle(-\partial_\mu\mathfrak{c}^A)(p)\,\lambda_\sigma{}^B(-p)\big\rangle_{0,S_{\lambda\mathfrak{c}'}} = (+\mathrm{i} p_\mu)\Big(\frac{\delta^A{}_C}{p^2}\Big)\Big(-\frac{\mathrm{i}\hbar\kappa^{CB}}{p^2}\Big)\xi_\delta\big(C^{\delta\alpha}(\not{p}^2)_\alpha{}^\gamma C_{\gamma\sigma}\big) = +\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2}, \tag{2.5}
$$

$$
\begin{aligned}
\delta\langle V_\mu V_\nu\rangle_{S_V}
  &=-\frac{\hbar^2 a}{p^2}\left(\bar g_{\mu\nu}-\frac{p_\mu p_\nu}{p^2}\right),\\
\hbar^{-2}\delta\langle s(V_\mu{}^A\lambda^B)\rangle_{\rm ct}
 &=\frac{\kappa^{AB}}{p^2}\big[
    -b(-2p_\mu+\bar\gamma_\mu\not p)
    -a(p_\mu-\bar\gamma_\mu\not p)-b p_\mu\big]\xi\\
 &=\frac{\kappa^{AB}}{p^2}(b-a)(p_\mu-\bar\gamma_\mu\not p)\xi .
\end{aligned}
$$

Equation (3.9) supplies $b-a=+g^2C_2(\mathfrak g)/(24\pi^2)$ and cancels (3.8) for every $p^2>0$.

The breaking of \(H^1(\mathscr{O}_{\mathrm{loc}}, s_0)\) is exact. Supersymmetry is restored at one loop and admits all-order restoration [22,8] (Paper III [32], §4).

> **After the two families are added, (R1) has coefficient $-\hbar^2 g^2 C_2/(24\pi^2 p^2)$ and (R2) has $\hbar^2(b-a)/p^2$, both multiplying $\kappa^{AB}(p_M\xi-\bar\gamma_M\not p\xi)_{\mathcal A}$ for physical external legs. Substitution of (3.9) gives zero.**

$$
\delta S_{\mathrm{recover\ susy}} = \hbar\big(a\,S_V + b\,S_\lambda\big),\qquad
a - b = -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2}, \tag{3.9}
$$

## 3.4 All one-loop subgraphs of the master equation, fields and antifields included

Removing a bridge factors off a lower-point insertion. All internal lines of a bridgeless one-loop graph lie on its loop. Expand Section 2.3 with Section 3.5.

$$
\begin{aligned}
S_{\rm tot}&=S_0+\hbar S_{\rm ct}^{\rm MS,full}+\hbar\delta S_1+\mathcal O(\hbar^2),\\
\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d
 &=\tfrac12\{S_0,S_0\}_d+\hbar\{S_0,S_{\rm ct}^{\rm MS,full}\}_d
            +\hbar\{S_0,\delta S_1\}_d+\mathcal O(\hbar^2).
\end{aligned}
$$

> **Take $d\to4$ after integration and subtraction.
On physical fields and antifields the four-dimensional pole counterterm gives $\{S,S_{\rm ct}^{\rm MS,full}\}=0$ by (3.12).
In loops a contracted hat metric gives $(d-4)\Gamma(2-d/2)=-2\varepsilon\Gamma(\varepsilon)\to-2$.**

$$
S_{\rm ct}^{\rm MS,full}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}
\left[-\tfrac32 g\frac{\partial S}{\partial g}
+\left\{S,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda
 -\mathcal N_{\mathfrak c}-\tfrac12\mathcal F_{D^\ddagger\lambda^\ddagger}\right\}\right].
\tag{3.12}
$$

The master equation gives $\lim_{\varepsilon\to 0}\left.\tfrac12\{S_0,S_0\}_d\right|_{\mathrm{1\text{-}loop,irr}} + \hbar\{S, \delta S_1\} = 0$. In divergent bridgeless subgraphs $(d-4)\times\frac{1}{\varepsilon} \to -2$ leaves a local ghost-number-$+1$ operator of dimension at most four.

At \(\mathcal{O}(\xi^0)\) the regulator preserves gauge BRST and $\left.\tfrac12\{S_0,S_0\}_d\right|_{\xi=0}=0$, excluding defect subgraphs.

> **At $\mathcal{O}(\xi^1)$ the $V\lambda$ bubble (Figure 3.2(R1)), $VV\lambda$ triangle and $VVV\lambda$ box give $+\hbar\frac{g^2C_2(\mathfrak{g})}{24\pi^2}\{S,S_V\}$, completing (3.8) covariantly and fixing $a - b$ in (3.9). The $\lambda^3$ triangle vanishes since $\operatorname{Sym}^3((\tfrac{1}{2},0)\oplus(0,\tfrac{1}{2}))$ and $\xi$ lack a $\mathrm{Spin}(4)$-invariant pairing. With antifields every $\mathcal{O}(\xi^1)$ subgraph is reducible or UV-convergent.**

$$
\begin{aligned}
K_1^{(1)}(d) &= +K_2^{(1)}(d) = \frac{g^2 C_2(\mathfrak{g})\mathcal{N}_{\mathrm{loop}}}{p^2}\int_0^1\mathrm{d} x\,\Big[\frac{2(4d-7)}{d-2}x^2 - \frac{15d-28}{d-2}x + \frac{d+6}{2}\Big]\Delta_x^{\frac{d}{2}-2}\\
&= \frac{g^2 C_2(\mathfrak{g})\mathcal{N}_{\mathrm{loop}}}{p^2}\,\frac{(d-2)(d-4)}{2(d-1)}\,I_0(p^2) \;\xrightarrow{d=4-2\varepsilon\to 4}\; -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2 p^2} \neq 0.
\end{aligned} \tag{3.8}
$$

$$
\delta S_{\mathrm{recover\ susy}} = \hbar\big(a\,S_V + b\,S_\lambda\big),\qquad
a - b = -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2}, \tag{3.9}
$$

> **Figure 3.3 (a)**

![Figure 3.3 (a). Hat-gluon exchange between the gaugino antifield and the gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-33-a-physical.png)

Insert (3.3) at antifield component $\mathcal A$. The cubic action supplies a minus sign, colour $-C_2(\mathfrak g)$ and the gaugino line $-\mathrm i\not k/k^2$. Here $\mathbf1$ is spinor identity.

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

$$
\begin{aligned}
\left.\mathrm{(a)}_d\right|_p={}&-\mathrm i\hbar g^2 C_2(\mathfrak g)\lambda^{\ddagger\mathcal A}{}_A(-p)\\
&\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{1}{k^2(p-k)^2}\Big[\Big((\hat\gamma^m\gamma^N\xi)\bar\xi\gamma_N-\xi\bar\xi\hat\gamma^m\\
&\qquad+(\gamma_5\xi)\bar\xi\gamma_5\hat\gamma^m+(\bar\xi\hat\gamma^m\xi)\mathbf 1\Big)\not k\,\hat\gamma_m\lambda^A(p)\Big]_{\mathcal A}.
\end{aligned}
$$

$$
\begin{aligned}
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M}{k^2(p-k)^2}&=\frac{p^M}{2}\mathcal N_{\rm loop}I_0(p^2)\qquad(k\longleftrightarrow p-k),\\
s_0^{\mathrm T}\hat C\Gamma^m s_0&=0,\qquad s_0^{\mathrm T}\hat C\Gamma^m\Gamma^n s_0=\tfrac12s_0^{\mathrm T}\hat C\{\Gamma^m,\Gamma^n\}s_0=\hat g^{mn}.
\end{aligned}
$$

On the physical antifield $(\hat C\Gamma^m)^{\mathrm T}=-\hat C\Gamma^m$ cancels the first two matrices. The last vanishes. Project $\bar\xi\gamma_5\hat\gamma^m$ onto $\bar{\not p}=\bar\gamma^\mu p_\mu$,$\hat{\not p}=\hat\gamma^m p_m$ before taking the limit.

$$
\begin{aligned}
\hat\gamma^m\bar{\not p}\hat\gamma_m&=-\bar{\not p}\hat\gamma^m\hat\gamma_m=-(d-4)\bar{\not p},\\
\hat\gamma^m\hat{\not p}\hat\gamma_m&=(2-(d-4))\hat{\not p}=(6-d)\hat{\not p},\\
\left.\mathrm{(a)}_d\right|_{\lambda^\ddagger\text{ along }s_0}&=-\frac{\mathrm i\hbar g^2 C_2(\mathfrak g)}2\mathcal N_{\rm loop}I_0(p^2)\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A(-p)\big)\\
&\quad\times\bar\xi\gamma_5\big[-(d-4)\bar{\not p}+(6-d)\hat{\not p}\big]\lambda^A(p).
\end{aligned}
$$

> **Subtract the full tensor before projecting spinors and momentum. The Fourier derivative $\mathrm i p_\mu$ acts on the gaugino. The gluon completes $\partial_\mu\lambda$ to $\nabla_\mu\lambda$ in (3.10).**

$$
\begin{aligned}
\lim_{\varepsilon\to0}\left.\tfrac12\{S_0,S_0\}_d\right|_{\mathrm{1\text{-}loop},\,\Phi^\ddagger\ne0}
=-\hbar \alpha_{\mathfrak g}\int\!\mathrm d^4x\,
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\Big[\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A
+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A\Big].
\end{aligned}\tag{3.10}
$$

$$
\begin{aligned}
d&=4-2\varepsilon,\qquad\lim_{\varepsilon\to0}\frac{d-4}{2}\mathcal N_{\rm loop}I_0(p^2)=-\frac1{16\pi^2},\\
\left.\mathrm{(a)}\right|_{\rm ren,phys}&=-\frac{\hbar g^2 C_2(\mathfrak g)}{16\pi^2}\int\mathrm d^4x\,\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)\,\bar\xi\gamma_5\bar\gamma^\mu\partial_\mu\lambda^A.
\end{aligned}
$$

> **Figure 3.3 (b)**

![Figure 3.3 (b). Hat-gluon exchange ending on the auxiliary antifield.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-33-b-physical.png)

The second vertex comes from $(\bar\xi\gamma_5\gamma^M\nabla_M\lambda)^A D^\ddagger_A$ in (3.2). Colour exchange gives $C_{EBC}=-C_{CBE}$ and the right endpoint $-\hat\gamma_m\gamma_5\xi D^{\ddagger A}(p)$ in the order of (a).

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

Contract the hat-gluon line with the auxiliary-antifield vertex.

$$
\begin{aligned}
\left.\mathrm{(b)}_d\right|_p={}&-\mathrm i\hbar g^2 C_2(\mathfrak g)\lambda^{\ddagger\mathcal A}{}_A(-p)\\
&\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{1}{k^2(p-k)^2}\Big[\Big((\hat\gamma^m\gamma^N\xi)\bar\xi\gamma_N-\xi\bar\xi\hat\gamma^m\\
&\qquad+(\gamma_5\xi)\bar\xi\gamma_5\hat\gamma^m+(\bar\xi\hat\gamma^m\xi)\mathbf 1\Big)\not k\,(-\hat\gamma_m\gamma_5\xi)D^{\ddagger A}(p)\Big]_{\mathcal A}.
\end{aligned}
$$

$$
\begin{aligned}
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{k^M}{k^2(p-k)^2}&=\frac{p^M}{2}\mathcal N_{\rm loop}I_0(p^2),\\
\left.\mathrm{(b)}_d\right|_{\lambda^\ddagger\text{ along }s_0}={}&-\frac{\mathrm i\hbar g^2 C_2(\mathfrak g)}2 \mathcal N_{\rm loop}I_0(p^2)\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A(-p)\big)\\
&\times\bar\xi\gamma_5\big[-(d-4)\bar{\not p}+(6-d)\hat{\not p}\big](-\gamma_5\xi)D^{\ddagger A}(p).
\end{aligned}
$$

> **Apply $\gamma_5^2=1$,$\{\gamma_5,\bar\gamma^\mu\}=0$ after subtraction. The extra gluon supplies the connection in (3.10).**

$$
\begin{aligned}
\lim_{\varepsilon\to0}\left.\tfrac12\{S_0,S_0\}_d\right|_{\mathrm{1\text{-}loop},\,\Phi^\ddagger\ne0}
=-\hbar \alpha_{\mathfrak g}\int\!\mathrm d^4x\,
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\Big[\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A
+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A\Big].
\end{aligned}\tag{3.10}
$$

$$
\begin{aligned}
-\bar\xi\gamma_5\bar{\not p}\gamma_5\xi&=\bar\xi\bar{\not p}\xi,\qquad\lim_{\varepsilon\to0}\frac{d-4}{2}\mathcal N_{\rm loop}I_0(p^2)=-\frac1{16\pi^2},\\
\left.\mathrm{(b)}\right|_{\rm ren,phys}&=-\frac{\hbar g^2 C_2(\mathfrak g)}{16\pi^2}\int\mathrm d^4x\,\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)\,(\bar\xi\bar\gamma^\mu\xi)\,\partial_\mu D^{\ddagger A}.
\end{aligned}
$$

![Figure 3.3 (c). Auxiliary-antifield loop with one external gluon.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-33-c-physical.png)

> **Insert $-\mathrm i g C^D{}_{EF}(\bar\xi\gamma_5\gamma^R\lambda^F)(\bar\xi\gamma_R\lambda^E)D^\ddagger_D$ from (3.3). Between colours $F$,$E$ momentum $q$ gives $\mathrm i\hbar\,\not q C_d\,\kappa^{FH}/q^2$. Ordinary vertices carry $-g/\hbar$.**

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

The defect matrices enclose $M_{\rm odd}$.

$$
\begin{aligned}
M_{\rm odd}&=\gamma^R\not k\gamma^{M_1}(\not k+\not p_1)\gamma_R.
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathrm{(c)}_d\right|_{\rm ordered}={}&\hbar(-\mathrm i g)(-g)\mathrm i^2C^D{}_{EF}\kappa^{FH}C_{HAI}\kappa^{IE}\\
&\times D^\ddagger_D(-p_1)V_{M_1}{}^{A}(p_1)\\
&\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\bar\xi\gamma_5 M_{\rm odd}\xi}{k^2(k+p_1)^2}.
\end{aligned}
$$

Reverse the defect slots and shift $k\mapsto-k-p_1$. Colour cancels the exchange sign. Transposition moves $\gamma_5$, giving the anticommutator.

After subtraction odd hat momenta vanish. Hat pairs commute through $\gamma_5$, leaving an odd barred chain.

$$
\begin{aligned}
\gamma_5M_{\rm odd}\big|_{\rm phys}&=(-1)^{5}M_{\rm odd}\gamma_5\big|_{\rm phys}=-M_{\rm odd}\gamma_5\big|_{\rm phys},\\
\left.\bar\xi(\gamma_5M_{\rm odd}+M_{\rm odd}\gamma_5)\xi\right|_{\rm phys}&=0,\qquad\left.\mathrm{(c)}\right|_{\rm ren,phys}=0.
\end{aligned}
$$

![Figure 3.3 (d). Auxiliary-antifield loop with two external gluons.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-33-d-physical.png)

> **Insert $-\mathrm i g C^D{}_{EF}(\bar\xi\gamma_5\gamma^R\lambda^F)(\bar\xi\gamma_R\lambda^E)D^\ddagger_D$ from (3.3). Between colours $F$,$E$ momentum $q$ gives $\mathrm i\hbar\,\not q C_d\,\kappa^{FH}/q^2$. Ordinary vertices carry $-g/\hbar$.**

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

The defect matrices enclose $M_{\rm odd}$.

$$
\begin{aligned}
M_{\rm odd}&=\gamma^R\not k\gamma^{M_1}(\not k+\not p_1)\gamma^{M_2}(\not k+\not p_1+\not p_2)\gamma_R.
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathrm{(d)}_d\right|_{\rm ordered}={}&\hbar(-\mathrm i g)(-g)^2\mathrm i^3C^D{}_{EF}\kappa^{FH}C_{HAI}\kappa^{IJ}C_{JBK}\kappa^{KE}\\
&\times D^\ddagger_D(-p_1-p_2)V_{M_1}{}^{A}(p_1)V_{M_2}{}^{B}(p_2)\\
&\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\bar\xi\gamma_5 M_{\rm odd}\xi}{k^2(k+p_1)^2(k+p_1+p_2)^2}.
\end{aligned}
$$

Reversing $(2,1)$ and shifting $k\mapsto-k-p_1-p_2$ reverses three colour and three momentum signs. Transposition moves $\gamma_5$ to the opposite end.

After subtraction odd hat momenta vanish. Hat pairs commute through $\gamma_5$, leaving an odd barred chain.

$$
\begin{aligned}
\gamma_5M_{\rm odd}\big|_{\rm phys}&=(-1)^{7}M_{\rm odd}\gamma_5\big|_{\rm phys}=-M_{\rm odd}\gamma_5\big|_{\rm phys},\\
\left.\bar\xi(\gamma_5M_{\rm odd}+M_{\rm odd}\gamma_5)\xi\right|_{\rm phys}&=0,\qquad\left.\mathrm{(d)}\right|_{\rm ren,phys}=0.
\end{aligned}
$$

![Figure 3.3 (e). Auxiliary-antifield loop with three external gluons.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch3-33-e-physical.png)

> **Insert $-\mathrm i g C^D{}_{EF}(\bar\xi\gamma_5\gamma^R\lambda^F)(\bar\xi\gamma_R\lambda^E)D^\ddagger_D$ from (3.3). Between colours $F$,$E$ momentum $q$ gives $\mathrm i\hbar\,\not q C_d\,\kappa^{FH}/q^2$. Ordinary vertices carry $-g/\hbar$.**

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

The defect matrices enclose $M_{\rm odd}$.

$$
\begin{aligned}
M_{\rm odd}&=\gamma^R\not k\gamma^{M_1}(\not k+\not p_1)\gamma^{M_2}(\not k+\not p_1+\not p_2)\\
&\qquad\times \gamma^{M_3}(\not k+\not p_1+\not p_2+\not p_3)\gamma_R.
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathrm{(e)}_d\right|_{\rm ordered}={}&\hbar(-\mathrm i g)(-g)^3\mathrm i^4C^D{}_{EF}\kappa^{FH}C_{HAI}\kappa^{IJ}C_{JBK}\kappa^{KL}C_{LCN}\kappa^{NE}\\
&\times D^\ddagger_D(-p_1-p_2-p_3)V_{M_1}{}^{A}(p_1)V_{M_2}{}^{B}(p_2)V_{M_3}{}^{C}(p_3)\\
&\times\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{\bar\xi\gamma_5 M_{\rm odd}\xi}{k^2(k+p_1)^2(k+p_1+p_2)^2(k+p_1+p_2+p_3)^2}.
\end{aligned}
$$

Pair $(1,2,3)$ with $(3,2,1)$, $(1,3,2)$ with $(2,3,1)$, and $(2,1,3)$ with $(3,1,2)$. Under $k\mapsto-k-p_1-p_2-p_3$ four colour and four momentum signs cancel. Transposition moves $\gamma_5$ to the other end.

After subtraction odd hat momenta vanish. Hat pairs commute through $\gamma_5$, leaving an odd barred chain.

$$
\begin{aligned}
\gamma_5M_{\rm odd}\big|_{\rm phys}&=(-1)^{9}M_{\rm odd}\gamma_5\big|_{\rm phys}=-M_{\rm odd}\gamma_5\big|_{\rm phys},\\
\left.\bar\xi(\gamma_5M_{\rm odd}+M_{\rm odd}\gamma_5)\xi\right|_{\rm phys}&=0,\qquad\left.\mathrm{(e)}\right|_{\rm ren,phys}=0.
\end{aligned}
$$

In (a,b) route gaugino $k$ and hat gluon $p-k$. The defect row $\bar\xi\gamma_5\hat\gamma^m$ meets $\hat\gamma_m\lambda^A$ or $-\hat\gamma_m\gamma_5\xi D^{\ddagger A}$, respectively.

> **At $\mathcal{O}(\xi^{\ge 2})$ the $D^\ddagger V^n$ loops vanish by $\{\bar{\gamma}^\mu, \gamma_5\} = 0$, the hat-gluon exchanges on the $\lambda^\ddagger$ line cancel within (3.3), and the $(\gamma_5\xi)(\bar{\xi}\gamma_5\hat{\gamma}^m\nabla_m\lambda)$ term leaves**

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

Two ghosts enter the gaugino antifield. Project onto $s_0$ after reduction. The $\gamma^m\gamma^N\xi$ and $-\xi$ terms of (3.3) cancel by

$$
s_0^T\hat C\Gamma^m\Gamma^n s_0
=\tfrac12s_0^T\hat C\{\Gamma^m,\Gamma^n\}s_0
=\hat g^{mn},\qquad \bar\xi\hat\gamma^m\xi=0 .
$$

The cut row $\bar\xi\gamma_5\hat\gamma^m$ meets $\hat\gamma_m\lambda^A$ or the $D^\ddagger$ vertex $-\hat\gamma_m\gamma_5\xi D^{\ddagger A}$. Exchanging its colour slots gives $C_{EBC}=-C_{CBE}$. For incoming $p$,

$$
\begin{aligned}
\int\!\frac{\mathrm d^dk}{(2\pi)^d}\frac{k^M}{k^2(p-k)^2}
&=\tfrac12p^M\mathcal N_{\rm loop}I_0(p^2),\\
\bar\xi\gamma_5\hat\gamma^m\not{\bar p}\hat\gamma_m
 & =-(d-4)\bar\xi\gamma_5\not{\bar p},\\
\bar\xi\gamma_5\not{\bar p}
  \big[\lambda^A-\gamma_5\xi D^{\ddagger A}\big]
 &=\bar\xi\gamma_5\not{\bar p}\lambda^A+
       (\bar\xi\not{\bar p}\xi)D^{\ddagger A},\\
\lim_{\varepsilon\to0}\frac{d-4}{2}\mathcal N_{\rm loop}I_0(p^2)
&=-\frac1{16\pi^2}.
\end{aligned}
$$

The action gives a minus sign, colour $-C_2(\mathfrak g)$, propagator $-\mathrm i\not k/k^2$ and hat contraction $+(d-4)\mathrm i\bar{\not p}/2$. Fourier transform $\mathrm i p_\mu$ to $\partial_\mu$. BRST completes (3.10).

In Figure 3.3(c–e) exchange the defect gauginos to obtain $\bar\xi(\gamma_5 M_{\rm odd}+M_{\rm odd}\gamma_5)\xi$ with spinor chain $M_{\rm odd}$. With $n$ external gluons, $n$ vertices and $n+1$ propagator numerators lie between the endpoints. After hat pairing an odd barred chain anticommutes with $\gamma_5$. At $n=0$ the tadpole is scaleless. At $n>3$ the UV degree $3-n$ is negative.

$$
\begin{aligned}
\lim_{\varepsilon\to0}\left.\tfrac12\{S_0,S_0\}_d\right|_{\mathrm{1\text{-}loop},\,\Phi^\ddagger\ne0}
=-\hbar \alpha_{\mathfrak g}\int\!\mathrm d^4x\,
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\Big[\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A
+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A\Big].
\end{aligned}\tag{3.10}
$$

The field–antifield order in (3.2) fixes the derivative sign in (2.6).

$$
\begin{aligned}
\begin{pmatrix}\mathrm a\\\mathrm b\end{pmatrix}&=-\hbar \alpha_{\mathfrak g}\int\mathrm d^4x\,\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)\begin{pmatrix}\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A\\(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A\end{pmatrix},\\\text{(c,d,e)}&:\quad n=1,2,3,\qquad\bar\xi\big(\gamma_5 M_{\rm odd}+M_{\rm odd}\gamma_5\big)\xi=0.
\end{aligned}
$$

$$
\begin{aligned}
(\gamma_5\xi)^TC&=\bar\xi\gamma_5,\\
(\gamma_5\xi)_\alpha\frac{\delta_l}{\delta\lambda_\alpha{}^A}
 \int\mathrm d^4x\,(\bar\xi\gamma_5\bar\gamma^\mu\nabla_\mu\lambda)^B D^\ddagger_B
 &=-\bar\xi\gamma_5\bar\gamma^\mu\gamma_5\xi\,(\nabla_\mu D^\ddagger)_A\\
 &=+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)_A .
\end{aligned}
$$

The kinetic term gives $\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)_A$. $\widehat V^\ddagger$ gives $\bar\xi\bar\gamma_\mu\gamma_5\xi=0$. Gauge rotations cancel and translations integrate away. Differentiate the even antifield square twice.

$$
-\left\{S,\frac{\hbar g^2 C_2(\mathfrak g)}{32\pi^2}
\int\mathrm d^4x\,\kappa^{AB}
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\big((\gamma_5\xi)_\beta\lambda^{\ddagger\beta}{}_B\big)\right\}.
$$

For the separate subgraphs see Section 3.1.6.

## 3.5 The full one-loop counterterm space

At finite $d$ the index $M$ is barred or hatted. In pure SYM at $\xi=0$ the vertex $\gamma^M$ contains no $\gamma_5$ in the trace. Equation (3.4) gives a common kinetic pole with mixed component $\Pi_{VV}^{AB,\mu n}=-g^2 C_2(\mathfrak g)\kappa^{AB}\mathcal N_{\rm loop}I_0(p^2)(d+2)\bar p^\mu\hat p^n/[2(d-1)]$. Keep internal hats through subtraction, then take $d\to4$. Source vertices with $\gamma_5$ retain the split of (3.10).

At fixed Feynman gauge, $O(4)$, parity and colour invariance allow field terms and antifield monomials at $\mathcal{O}(\xi^0)$, $\mathcal{O}(\xi^1)$ and $\mathcal{O}(\xi^2)$.

The local canonical generators have ghost number $-1$ [22], including $\{S, \mathcal{F}_{\mathrm{gf}}\} = -\frac{1}{2}\int\mathrm{d}^4x\,(\partial^\mu V_\mu{}^A - \mathfrak{c}'^{\ddagger A})^2$:

$$
\begin{aligned}
\widehat{\mathcal{N}}_V &:= \!\int\!\mathrm{d}^4x\,V_\mu{}^A\widehat{V}^{\mu\ddagger}{}_A, &
\mathcal{N}_\lambda &:= \!\int\!\mathrm{d}^4x\,\lambda_\alpha{}^A\lambda^{\ddagger\alpha}{}_A, &
\mathcal{N}_D &:= \!\int\!\mathrm{d}^4x\,D^A D^\ddagger_A,\\
\mathcal{N}_{\mathfrak{c}} &:= \!\int\!\mathrm{d}^4x\,\mathfrak{c}^A\mathfrak{c}^\ddagger_A, &
\mathcal{F}_{D^\ddagger\lambda^\ddagger} &:= \!\int\!\mathrm{d}^4x\,\kappa^{AB}\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)\,D^\ddagger_B, &
\mathcal{F}_{\mathrm{gf}} &:= \tfrac{1}{2}\!\int\!\mathrm{d}^4x\,\mathfrak{c}'_A\big(\partial^\mu V_\mu{}^A - \mathfrak{c}'^{\ddagger A}\big).
\end{aligned} \tag{3.11}
$$

The $s_0$-invariant counterterm absorbs all $1/\varepsilon$ poles of fields and antifields,

$$
S_{\rm ct}^{\rm MS,full}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}
\left[-\tfrac32 g\frac{\partial S}{\partial g}
+\left\{S,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda
 -\mathcal N_{\mathfrak c}-\tfrac12\mathcal F_{D^\ddagger\lambda^\ddagger}\right\}\right].
\tag{3.12}
$$

In (3.12) vary $D^A$, $\lambda^A$ by $-(\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha A}$, $-(\gamma_5\xi)D^{\ddagger A}$ in the kinetic, auxiliary and source terms. Invariance cancels the gauge terms. Translations integrate to zero.

$$
\begin{aligned}
\{S,\mathcal F_{D^\ddagger\lambda^\ddagger}\}=\int\mathrm d^4x\,\Big[
&D^A(\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A
 +(\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A)D^\ddagger_A\\
&-\kappa^{AB}\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
               \big((\gamma_5\xi)_\beta\lambda^{\ddagger\beta}{}_B\big)\\
&+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A D^\ddagger_A\Big].
\end{aligned}
$$

$$
\begin{array}{l|ccc}
\text{operator in }16\pi^2\varepsilon S_{\rm ct}^{\rm MS,full}/[g^2 C_2(\mathfrak g)]&
  \{\!S,\mathcal N_\lambda/2\!\}&\{\!S,-\mathcal F_{D^\ddagger\lambda^\ddagger}/2\!\}&\text{sum}\\\hline
D^A(\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A&+1/2&-1/2&0\\
(\bar\xi\gamma_5\bar{\not\partial}\lambda^A)D^\ddagger_A&-1/2&-1/2&-1
\end{array}
$$

Vary $\lambda$ in $(\bar\xi\gamma_5\bar\gamma^\mu\nabla_\mu\lambda)^A D^\ddagger_A$. With both sources present the odd auxiliary antifield gives $(\nabla_\mu D^\ddagger)^A D^\ddagger_A=-D^{\ddagger A}(\nabla_\mu D^\ddagger)_A$.

Let $\delta Z_3^{\rm fin},\delta Z_2^{\rm fin},\delta Z_D^{\rm fin}$ be squared field-factor shifts for $V,\lambda,D$ and $\delta Z_g^{\rm fin}$ the relative coupling shift. Equation (3.5) gives $\mathfrak c_{\rm B}=Z_{\mathfrak c}\mathfrak c$. Shifting $D^A$ by $(\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha A}$ contributes $\delta Z_{D^\ddagger\lambda^\ddagger}^{\rm fin}$ including $\hbar$. The finite directions are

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

Here

$$
\delta S_{\rm recover\ susy}^{\rm part}
=-\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}S_V
+\frac{\hbar g^2 C_2(\mathfrak g)}{32\pi^2}\int\mathrm d^4x\,\kappa^{AB}
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\big((\gamma_5\xi)_\beta\lambda^{\ddagger\beta}{}_B\big).
$$

is the particular restoring counterterm determined by $\tfrac12\{S_0,S_0\}_d$ (§3.4).

The coupling changes by $g\mapsto(1+\delta Z_g^{\rm fin})g$. If the gauge parameter is varied, $\xi_f=1+\delta\xi_f$ gives $1/(2\xi_f)=\tfrac12(1-\delta\xi_f)+\mathcal O(\hbar^2)$. The bracket with $\mathcal F_{\rm gf}$ in (3.11) therefore carries $+\delta\xi_f$ in (3.13).

For quadratic coefficients $a,b$ in (3.9), field factors $1+\delta Z_3^{\rm fin}/2$ or $1+\delta Z_2^{\rm fin}/2$ give

$$
\begin{aligned}
\hbar a&=-\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}+\delta Z_3^{\rm fin},&
\hbar b&=\delta Z_2^{\rm fin},\\
\delta Z_3^{\rm fin}=\delta Z_2^{\rm fin}
&\quad\Longrightarrow\quad a-b=-\frac{g^2 C_2(\mathfrak g)}{24\pi^2},\\
\delta Z_3^{\rm fin}=\delta Z_2^{\rm fin}=-2\delta Z_g^{\rm fin}
&\quad\Longrightarrow\quad\hbar(a+b)=-\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}-4\delta Z_g^{\rm fin}.
\end{aligned}\tag{3.14}
$$

A counterterm $\{S, \mathcal{F}_{\mathrm{fin}}\}$ is $s_0$-exact.

The source $(\bar\xi\bar\gamma_\mu\lambda^A)\widehat V^{\mu\ddagger}{}_A$ acquires $1+(\delta Z_2^{\rm fin}-\delta Z_3^{\rm fin})/2$. Canonical partners have reciprocal factors.[2]

Modulo canonical transformations, $g\frac{\partial S}{\partial g} \in H^0(\mathscr{O}_{\mathrm{loc}}, s_0)$ multiplies $1/g^2$ by $1-2\delta Z_g^{\rm fin}$ at fixed $(gV_\mu,g\lambda_\alpha,gD)$.

> **[2] With $\{\mathcal N_\Phi,\Phi\}=\Phi$ and $\{\mathcal N_\Phi,\Phi^\ddagger\}=-\Phi^\ddagger$, adding $\{S,-\tfrac12\delta Z_\Phi^{\rm fin}\mathcal N_\Phi\}$ sends $(1+\delta Z_\Phi^{\rm fin}/2)\Phi$ and $(1-\delta Z_\Phi^{\rm fin}/2)\Phi^\ddagger$ into $S$ to first order. The gluon factor $+\hbar g^2C_2(\mathfrak g)/(32\pi^2\varepsilon)$ enters its kinetic term twice.**

An exact breaking is removed by a finite counterterm. A nonzero class in $H^1(\mathscr{O}_{\mathrm{loc}}, s_0)$ is an anomaly.

The restored QME implies $\hat{s}$ squares to zero. Observables are $\hat{s}$-closed modulo $\hat{s}$-exact terms.
