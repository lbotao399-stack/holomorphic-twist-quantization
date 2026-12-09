# 5 The one-loop supercharge on undifferentiated pure $\mathcal N=1$ Yang–Mills letters

> **Apply (4.17) to undifferentiated pure Yang–Mills letters.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

The one-loop output contains covariant derivatives.

> **Use Chapter 5A for independent input derivatives.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

The two-field term $\partial_{+\dot a}\bar\lambda^{\dot a B}$ fixes the ordinary derivative. One gluon tests $g C^B{}_{DE} V_{+\dot a}{}^D\bar\lambda^{\dot a E}$ in $(\nabla_{+\dot a}\bar\lambda^{\dot a})^B$ one power of $g$ higher.

## 5.1 The letters $(\mathfrak c^A,\hat f_{++}{}^B)$

On a simple factor $\alpha_{\mathfrak g}=g^2C_2(\mathfrak g)/(16\pi^2)$, hence $g^2C_2(\mathfrak g)/(4\pi^2)=4\alpha_{\mathfrak g}$ with adjoint Casimir $C_2(\mathfrak g)$.

> **With invariant metric $\hat f_{++}{}_B=\kappa_{BC}\hat f_{++}{}^C$ and counterterm given below it in (3.13) the chiral ghost gives $(\gamma_5\xi_0)_\alpha=(-1,0,0,0)_\alpha$.**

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
\delta S_{\rm recover\ susy}^{\rm part}
=-\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}S_V
+\frac{\hbar g^2 C_2(\mathfrak g)}{32\pi^2}\int\mathrm d^4x\,\kappa^{AB}
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\big((\gamma_5\xi)_\beta\lambda^{\ddagger\beta}{}_B\big).
$$

Fields $S_V$,$(\lambda^{\ddagger+})^2$ pair with $V^\ddagger$,$\lambda_+$, respectively. Neither conjugate occurs in $\mathcal O$ of $\mathfrak c^A,\hat f_{++}{}_B,\bar\lambda_{\dot a}{}^C$ and its holomorphic jets.

$$
\begin{aligned}
\frac{\delta_l\mathcal O}{\delta V^{\mu\ddagger}{}_A(x)}&=0,\qquad
\frac{\delta_l\mathcal O}{\delta\lambda_+{}^A(x)}=0,\\
\{\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}},\mathcal O\}
&=\int\mathrm d^4x\left[
\frac{\delta_r\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}}{\delta\lambda^{\ddagger+}{}_A(x)}
\frac{\delta_l\mathcal O}{\delta\lambda_+{}^A(x)}
-\frac{\delta_r\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}}{\delta V_\mu{}^A(x)}
\frac{\delta_l\mathcal O}{\delta V^{\mu\ddagger}{}_A(x)}\right]=0 .
\end{aligned}
$$

> **In (4.17) the operator bracket, bulk insertion and finite change give $\{S_0,\mathcal O\}_d-s_0\mathcal O$, $-\{S_0,S_0\}_d\,\mathcal O/(2\hbar)$ and $s_0(\mathcal O)_1-(s_0\mathcal O)_1$.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

> **Set $a^M=0$. Insert $\xi=\xi_0\otimes s_0$ into (3.2) with fixed unit spinor $s_{0,\hat\alpha}$. For chiral $s_0$ the physical $\bar\xi_0\bar\gamma^\mu\xi_0$ vanishes. The matrices $\Gamma^m$ of (3.1) obey**

$$
\begin{aligned}
 &s_{0,\hat\alpha}(\hat C\Gamma^m)^{\hat\alpha\hat\beta}s_{0,\hat\beta}
 =-s_{0,\hat\beta}(\hat C\Gamma^m)^{\hat\beta\hat\alpha}s_{0,\hat\alpha}=0,\\
 &\bar\zeta^{\mathcal A}(\hat\gamma^m)_{\mathcal A}{}^{\mathcal B}\xi_{\mathcal B}
 =(\zeta_{4,\alpha}C^{\alpha\beta}(\gamma_5)_\beta{}^\delta\xi_\delta)
 s_{0,\hat\alpha}(\hat C\Gamma^m)^{\hat\alpha\hat\beta}s_{0,\hat\beta}=0,\\
 &\bar\zeta^{\mathcal A}(\hat\gamma^{[m}\hat\gamma^{n]})_{\mathcal A}{}^{\mathcal B}\xi_{\mathcal B}
 =(\zeta_{4,\alpha}C^{\alpha\beta}\xi_\beta)
 s_{0,\hat\alpha}(\hat C\Gamma^{[m}\Gamma^{n]})^{\hat\alpha\hat\beta}s_{0,\hat\beta}=0 .
\end{aligned}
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

Split the Clifford contraction into barred and hatted parts.

$$
\begin{gathered}
\gamma^M = \big(\bar{\gamma}^\mu\otimes\mathbf{1},\; \gamma_5\otimes\Gamma^m\big),\qquad
\Gamma^m\Gamma^n + \Gamma^n\Gamma^m = 2\hat{g}^{mn}\mathbf{1},\\
\hat{C}^{\hat{\alpha}\hat{\beta}} = \hat{C}^{\hat{\beta}\hat{\alpha}},\qquad
\hat{C}^{\hat{\alpha}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\beta}} = -\hat{C}^{\hat{\beta}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\alpha}},\qquad
\operatorname{tr}_{\widehat{\mathcal{S}}}\mathbf{1} = 1.
\end{gathered} \tag{3.1}
$$

$$
\begin{aligned}
\{S_0,\mathfrak c^A\}_d
 &=\left.\frac{\delta_r S_0}{\delta\mathfrak c^\ddagger_A}\right|_{a=0}
 =\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C
  +(\bar\xi\gamma^M\xi)V_M{}^A
 =\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C,\\
\{S_0,\bar\lambda_{\dot a}{}^A\}_d
 &=gC^A{}_{BC}\mathfrak c^B\bar\lambda_{\dot a}{}^C
   +\bar\zeta_{\dot a}{}^{\mathcal A}
       (-S^{MN}\xi F^A_{MN}+\gamma_5\xi D^A)_{\mathcal A}\\
 &=gC^A{}_{BC}\mathfrak c^B\bar\lambda_{\dot a}{}^C .
\end{aligned}
$$

> **Project with $\bar\zeta_{\dot a}{}^{\mathcal A}$. Chirality removes $S^{\mu\nu}$,$\gamma_5$ on $\xi_0$ and the preceding bilinears remove $S^{\mu m}$,$S^{mn}$. On $\hat f_{++}{}_A=\kappa_{AB} f_{\bar+\bar+}{}^B+2\mathrm i\lambda^{\ddagger-}{}_A$ the kinetic bracket is**

$$
\begin{aligned}
 C^{-\beta}(\bar\gamma^\mu)_\beta{}^\delta(\nabla_\mu\lambda)_{\delta A}
 &=\varepsilon^{-+}\,\mathrm i(\sigma^\mu)_{+\dot a}(\nabla_\mu\bar\lambda^{\dot a})_A
 =-\mathrm i(\nabla_{+\dot a}\bar\lambda^{\dot a})_A,\\
 C^{-\beta}(\gamma_5)_\beta{}^\delta&=-\delta_+{}^\delta,\\
 2\mathrm i\,\{S_0,\lambda^{\ddagger-}{}_A\}_d\big|_{\rm kinetic}
 &=2\mathrm i\left[-\mathrm i(\nabla_{+\dot a}\bar\lambda^{\dot a})_A
 -s_{0,\hat\alpha}(\hat C\Gamma^m)^{\hat\alpha\hat\beta}
       (\hat\nabla_m\lambda)_{(+,\hat\beta)A}\right].
\end{aligned}
$$

> **The kinetic bracket cancels the physical curvature variation, leaving evanescent $\Gamma^m(\hat\nabla_m\lambda_+)_A$ and hence (4.13).**

$$
\begin{aligned}
 \{S_0,\hat f_{++}{}_A\}_d
 &=\{S_0,\kappa_{AB}f_{\bar{+}\bar{+}}{}^B\}_d
     +2\mathrm i\{S_0,\lambda^{\ddagger-}{}_A\}_d\\
 &=g C^C{}_{AB}\mathfrak c^B\hat f_{++}{}_C
   -2(\nabla_{+\dot a}\bar\lambda^{\dot a})_A
   +2(\nabla_{+\dot a}\bar\lambda^{\dot a})_A
   -2\mathrm i\,\Gamma^m(\hat\nabla_m\lambda_+)_A\\
 &=s_0\hat f_{++}{}_A-2\mathrm i\,\Gamma^m(\hat\nabla_m\lambda_+)_A .
\end{aligned}
$$

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

> **After contact use the propagators of Figure 5.1 with parameters $R_1$.**

$$
R_1 := \big\{(r_1, r_2) \in \mathbb{R}_{\ge 0}^2 : r_1 + r_2 \le 1\big\},\qquad
x_1 := x' + r_1(x'' - x'),\qquad
x_2 := x' + (r_1 + r_2)(x'' - x'), \tag{5.16}
$$

Graph values appear in one-loop engine, per-graph split and master integrals.

> **Theorem 5.1 (One-loop BMHV supercharge $s_1$ on $(\mathfrak{c}^A, \hat{f}_{++}{}^B)$ to all orders in $g$).**

For compact \(\mathfrak{g}\), at \(\hbar\,\delta S_1 = \delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}\) in prescription \((\mathcal{O})_1 = 0\), raw (4.17) satisfies \(s_1(\mathfrak{c}^A) = 0\),\(s_1(\mathfrak{c}^A\mathfrak{c}^B) = 0\) at all \(g\) powers (Figure 5.1).

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

(1) Single letter $\hat{f}_{++}{}_B$ (panel (b1)).

On $\hat{f}_{++}{}_B$ every order-$g^{\ge 4}$ graph has UV degree $\omega \le -1$ and vanishes as $\varepsilon \to 0$.

The order-$g^2$ hat-gluon bubble and order-$g^3$ hat-gluon triangles, including hat-gaugino and BRST–$\lambda^{\ddagger -}$ exchange, give

$$
s_1(\hat{f}_{++}{}_B) = -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + \frac{g^3 C_2(\mathfrak{g})}{32\pi^2}\,C_{BDE}\Big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \mathrm{i}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big). \tag{5.1}
$$

The first term is the \(s_0\)-exact gaugino equation of motion. The full residual satisfies \(s_0(s_1\hat{f}_{++}{}_B) + s_1(s_0\hat{f}_{++}{}_B) = 0\).

Shift each letter covariantly using (4.12),$(s_0\hat f_{++}{}_B)_1=g C^C{}_{BD}\mathfrak c^D(\hat f_{++}{}_C)_1$. Gauge rotations cancel in (4.5).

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
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

$$
\begin{aligned}
 s_0\lambda^{\ddagger-}{}_B-gC^C{}_{BD}\mathfrak c^D\lambda^{\ddagger-}{}_C
 &=-\mathrm i(\nabla_{+\dot a}\bar\lambda^{\dot a})_B,\\
 (\hat f_{++}{}_B)_1=-\tfrac{\mathrm i}{2}\alpha_{\mathfrak g}\lambda^{\ddagger-}{}_B
 \quad&\Longrightarrow\quad (s_1'-s_1)\hat f_{++}{}_B
 =-\tfrac12\alpha_{\mathfrak g}(\nabla_{+\dot a}\bar\lambda^{\dot a})_B,\\
 (\hat f_{++}{}_B)_1=2\mathrm i\alpha_{\mathfrak g}\lambda^{\ddagger-}{}_B
 \quad&\Longrightarrow\quad (s_1'-s_1)\hat f_{++}{}_B
 =2\alpha_{\mathfrak g}(\nabla_{+\dot a}\bar\lambda^{\dot a})_B.
\end{aligned}
$$

The second choice removes the equation of motion in (5.1). Both shifts preserve its $g^3 C_2(\mathfrak g) C_{BDE}(V_{+\dot a}{}^E\bar\lambda^{\dot a D}-\mathrm i\mathfrak c^D\lambda^{\ddagger-E})/(32\pi^2)$ term.

$$
s_1(\hat{f}_{++}{}_B) = -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + \frac{g^3 C_2(\mathfrak{g})}{32\pi^2}\,C_{BDE}\Big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \mathrm{i}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big). \tag{5.1}
$$

(2) On $\mathfrak c^A\hat f_{++}{}_B$, even parity of $\hat f_{++}$ equates the coincident orders.

At $g^3\xi^2$ and $g^{\ge 4}$ every graph vanishes by $\omega \le -1$.

At $g^3\xi$ the barred ($+\frac{1}{6}$) and hatted ($-\frac{1}{6}$) ghost boxes cancel in units $+1$ (§5A.4).

Combining (a3,a4,b1) with order-$g^3$ boxes (b2) gives

$$
\begin{aligned}
  s_1\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) &= -\mathfrak{c}^A\,s_1(\hat{f}_{++}{}_B) + \frac{\mathrm{i} g^3}{16\pi^2}\,C^A{}_{EG}C_{BDH}C^{GH}{}_F\,\lambda^{\ddagger -D}\mathfrak{c}^E\mathfrak{c}^F\\
  &\quad + \frac{g^2}{16\pi^2}\,C^A{}_{EG}\kappa^{GH}C_{BDH}\Big[\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)^D\mathfrak{c}^E + \bar{\lambda}^{\dot{a}D}\big(\partial_{+\dot{a}}\mathfrak{c}^E\big) + 2\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}\Big].
  \end{aligned} \tag{5.2}
$$

Extend (4.5) with \((\hat{f}_{++}{}_B)_1 = \frac{\mathrm{i} g^2 C_2(\mathfrak{g})}{8\pi^2}\lambda^{\ddagger -}{}_B\) to pairs via \((\mathfrak{c}^A\hat{f}_{++}{}_B)_1 = \mathfrak{c}^A(\hat{f}_{++}{}_B)_1 - \frac{g^2}{16\pi^2}C^A{}_{EG}\kappa^{GH}C_{BDH}\big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} + \mathrm{i}\lambda^{\ddagger -D}\mathfrak{c}^E\big)\). Removing the equation of motion in \(s_1(\hat{f}_{++}{}_B)\) gives, modulo \(\operatorname{im} s_0\),

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

The gaugino antifield under $s_0$ gives its equation of motion. Varying $V_{+\dot a}$ in $V_{+\dot a}{}^E\bar\lambda^{\dot aD}$ gives $-(\nabla_{+\dot a}\mathfrak c)^E\bar\lambda^{\dot aD}-2\bar\lambda_{\dot a}{}^E\bar\lambda^{\dot aD}$ by (4.12), supplying $s_1(\mathcal O)_1-(s'_1\mathcal O)_1$ in two-loop transport (4.5).

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

$$
s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) = -\frac{g^2}{4\pi^2}\,C^A{}_{FD}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}. \tag{5.3}
$$

(3) Field-strength pair $\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ and the glueball $\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ (panels (a1), (a2), (b3), (b4)).

On $\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ the $-\frac{1}{2\hbar}\{S_0,S_0\}_d$ and external-$\lambda^{\ddagger -}$ two-site graphs vanish, also by $\omega \le -1$ at $g^{\ge 5}$.

At $g^2$, (a1,a2) give $\frac{1}{3}$,$\frac{2}{3}$ on the open pair. With (b1) they give the off-shell $\lambda_-$ equations of motion.

The equivariant two-site term on an invariant word modulo $s_0$-exact terms is

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

Keep $A,B$ free. Lowering the dotted index fixes the second sign. On $s_0$ both ends rotate.

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

On physical $V^3\bar\lambda$ multiply the $\nabla_{+\dot a}$ connection by the quadratic curvature in (4.11).

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{g^4,\mathrm{two\ sites},\,V^3\bar\lambda}
\equiv{}&-\frac{g^4}{16\pi^2}C^L{}_{IM}C^M{}_{JK}\\
&\times\Big[C^E{}_{AF}C^F{}_{BG}\kappa_{EL}
 V_{+\dot a}{}^I V_{+\dot b}{}^J V_+{}^{\dot b K}\bar\lambda^{\dot a G}\\
&\quad+C^F{}_{AE}C^G{}_{BF}\kappa_{GL}
 \bar\lambda^{\dot a E} V_{+\dot a}{}^I V_{+\dot b}{}^J V_+{}^{\dot b K}\Big].
\end{aligned}
$$

The one-site $s_1(\hat f_{++}{}_A)\hat f_{++}{}_B+\hat f_{++}{}_A s_1(\hat f_{++}{}_B)$ acts by (5.1) on each letter. For (5.4) set ghosts and antifields to zero. Retain one dotted gaugino and up to three gluons at free $A,B$.

$$
s_1(\hat{f}_{++}{}_B) = -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + \frac{g^3 C_2(\mathfrak{g})}{32\pi^2}\,C_{BDE}\Big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \mathrm{i}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big). \tag{5.1}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

> **Open colour at $g^2$ on $\bar\lambda^C(p_1),\, V^D(p_2)$**

Insert $(\mathrm i/2)\hat f_{++}$ divided by $(\mathrm i/2)^2=-1/4$ per site, giving $-4$. Summing signed stabilizers over $A,B$ with $g^2/(16\pi^2)$ reduces 14 ordered Wick contractions to four tensors.

$$
\begin{aligned}&C{}_{A}{}_{C}{}_{H} C{}_{B}{}_{D}{}^{H}\\&\times\Big[-\frac{1}{3}\,(\bar\lambda_{\dot a}{}^{C}(p_{1})_+{}^{\dot a})(V_{+\dot b}{}^{D}(p_{1})_+{}^{\dot b})\\ &\quad{}-\frac{8}{3}\,(\bar\lambda_{\dot a}{}^{C}(p_{1})_+{}^{\dot a})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\\ &\quad{}-2\,(\bar\lambda_{\dot a}{}^{C}(p_{2})_+{}^{\dot a})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\Big].\end{aligned}
$$

$$
\begin{aligned}&C{}_{A}{}_{H}{}_{I} C{}_{C}{}^{H}{}^{I} \kappa{}_{B}{}_{D}\\&\times\Big[2\,(\bar\lambda_{\dot a}{}^{C}(p_{1})_+{}^{\dot a})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\Big].\end{aligned}
$$

> **Open colour at $g^3$ on $\bar\lambda^C(p_1),\, V^D(p_2),\, V^E(p_3)$**

Permute $A,B$ and both gluon momenta with their slots. Signed stabilizers and $g^3/(16\pi^2)$ reduce 110 ordered Wick contractions to 14 tensors.

$$
\begin{aligned}&C{}_{A}{}_{C}{}_{H} C{}_{B}{}_{D}{}_{I} C{}_{E}{}^{H}{}^{I}\\&\times\Big[\frac{5}{2}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{1})_+{}^{\dot b})\\ &\quad{}-\frac{13}{6}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{1})_+{}^{\dot b})\\ &\quad{}+\frac{4}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{2})_+{}^{\dot b})\\ &\quad{}+\frac{1}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\\ &\quad{}+\frac{10}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{3})_+{}^{\dot b})\\ &\quad{}-\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{3})_+{}^{\dot b})\Big].\end{aligned}
$$

Interchanging the two gluons reverses the signs within each momentum pair.

$$
\begin{aligned}&C{}_{A}{}_{C}{}_{H} C{}_{B}{}^{H}{}_{I} C{}_{D}{}_{E}{}^{I}\\&\times\Big[-\frac{1}{6}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{1})_+{}^{\dot b})\\ &\quad{}+\frac{1}{6}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{1})_+{}^{\dot b})\\ &\quad{}-\frac{1}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{2})_+{}^{\dot b})\\ &\quad{}+\frac{1}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\\ &\quad{}-\frac{1}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{3})_+{}^{\dot b})\\ &\quad{}+\frac{1}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{3})_+{}^{\dot b})\Big].\end{aligned}
$$

The colour contraction changes the paired gluon legs.

$$
\begin{aligned}&C{}_{A}{}_{D}{}_{E} C{}_{B}{}_{H}{}_{I} C{}_{C}{}^{H}{}^{I}\\&\times\Big[-\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{1})_+{}^{\dot b})\\ &\quad{}+\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{1})_+{}^{\dot b})\Big].\end{aligned}
$$

$$
\begin{aligned}&C{}_{A}{}_{D}{}_{H} C{}_{B}{}_{E}{}_{I} C{}_{C}{}^{H}{}^{I}\\&\times\Big[-\frac{1}{2}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{1})_+{}^{\dot b})\\ &\quad{}+\frac{1}{2}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{1})_+{}^{\dot b})\\ &\quad{}-\frac{1}{6}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{2})_+{}^{\dot b})\\ &\quad{}+\frac{4}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{2})_+{}^{\dot b})\\ &\quad{}-\frac{4}{3}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{3})_+{}^{\dot b})\\ &\quad{}+\frac{1}{6}\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}(p_{3})_+{}^{\dot b})\Big].\end{aligned}
$$

Exchange gluon momenta with their colour slots.

$$
\begin{aligned}&C{}_{A}{}_{H}{}_{I} C{}_{C}{}^{H}{}_{J} C{}_{D}{}^{I}{}^{J} \kappa{}_{B}{}_{E}\\&\times\Big[5\mathrm i\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}(p_{3})_+{}^{\dot b})\Big].\end{aligned}
$$

> **Open colour at $g^4$ on $\bar\lambda^C(p_1),\, V^D(p_2),\, V^E(p_3),\, V^G(p_4)$**

Both $A,B$ orders and six gluon permutations, with signed stabilizers and $g^4/(16\pi^2)$, reduce 588 ordered Wick contractions to 42 tensors.

$$
\begin{aligned}&C{}_{A}{}_{C}{}_{H} C{}_{B}{}_{D}{}_{I} C{}_{E}{}_{G}{}_{J} C{}^{H}{}^{I}{}^{J}\\&\times\Big[-\frac{1}{4}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}V_+{}^{\dot b G})\Big].\end{aligned}
$$

$$
\begin{aligned}&C{}_{A}{}_{C}{}_{H} C{}_{B}{}_{D}{}_{I} C{}_{E}{}^{H}{}_{J} C{}_{G}{}^{I}{}^{J}\\&\times\Big[-\frac{3}{2}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}V_+{}^{\dot b G})\\ &\quad{}+\frac{11}{6}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}V_+{}^{\dot b G})\Big].\end{aligned}
$$

Exchanging contracted gluons interchanges the field products.

$$
\begin{aligned}&C{}_{A}{}_{D}{}_{E} C{}_{B}{}_{H}{}_{I} C{}_{C}{}^{H}{}_{J} C{}_{G}{}^{I}{}^{J}\\&\times\Big[\frac{5}{2}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}V_+{}^{\dot b G})\\ &\quad{}-\frac{5}{2}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}V_+{}^{\dot b G})\Big].\end{aligned}
$$

$$
\begin{aligned}&C{}_{A}{}_{D}{}_{H} C{}_{B}{}_{E}{}_{I} C{}_{C}{}^{H}{}_{J} C{}_{G}{}^{I}{}^{J}\\&\times\Big[-\frac{11}{6}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}V_+{}^{\dot b G})\\ &\quad{}-\frac{2}{3}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a E})(V_{+\dot b}{}^{D}V_+{}^{\dot b G})\Big].\end{aligned}
$$

These contractions complete the ordered four-field coefficient.

$$
\begin{aligned}&C{}_{A}{}_{D}{}_{H} C{}_{B}{}_{I}{}_{J} C{}_{C}{}^{H}{}^{I} C{}_{E}{}_{G}{}^{J}\\&\times\Big[-\frac{1}{6}\,(\bar\lambda_{\dot a}{}^{C}V_+{}^{\dot a D})(V_{+\dot b}{}^{E}V_+{}^{\dot b G})\Big].\end{aligned}
$$

Contract $A,B$ with $\kappa^{AB}$ to close the operator.

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

> **The first term of (5.5) survives. By $s_0(\kappa^{AB}\hat f_{++}{}_A\hat f_{++}{}_B)=0$, redefinition $(\kappa^{AB}\hat f_{++}{}_A\hat f_{++}{}_B)_1=-\mathcal B_{\rm glue}^{(1)}$ subtracts exact $s_0\mathcal B_{\rm glue}^{(1)}$ ((4.5)).**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

On $\mathbb C^2$ count cubic vertices $V$ and edges $E$. Cut, propagator and vertex integration have degrees two, one and minus two. At $n$ loops,

$$
\begin{aligned}
2+(E-1)&=2V,\qquad n=E-(V+1)+1=E-V,\\
V&=n+1,\qquad E=2n+1,\\
\#\{(r_0,\ldots,r_n):\, r_i\in\{1,\ldots,m\}\text{ distinct}\}
&=0\quad\text{if }m<n+1 .
\end{aligned}
$$

> **The $n+1$ spokes of fan formula of Paper III, Corollary 6.2 need distinct letters. The fan thus vanishes on one letter at positive loop order and on two at $n\ge2$, modulo (4.5).**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

with the local operator

$$
\mathcal{B}_{\mathrm{glue}}^{(1)} = \mathrm{i}\,\alpha_{\mathfrak g}\Big[\tfrac{4}{3}\,f_{++}{}^B\lambda^{\ddagger -}{}_B - \tfrac{2}{3}\,V_{+\dot{a}}{}^B\big(\nabla_+{}^{\dot{a}}\lambda^{\ddagger -}\big)_B + \tfrac{g}{2}\,C^E{}_{CD}V_{+\dot{a}}{}^C V_+{}^{\dot{a}D}\lambda^{\ddagger -}{}_E\Big], \tag{5.6}
$$

whose ghost dependence comes entirely from \(s_0V_{+\dot{a}}{}^B = -(\nabla_{+\dot{a}}\mathfrak{c})^B - 2\bar{\lambda}_{\dot{a}}{}^B\) and the coadjoint rotation of \(\lambda^{\ddagger -}\) in \(s_0\mathcal{B}_{\mathrm{glue}}^{(1)}\).

> **Under the trace, completed letter $\hat f_{++}{}^A=f_{++}{}^A+2\mathrm i\kappa^{AB}\lambda^{\ddagger-}{}_B$ of (4.12) is $s_0$-closed. Shifting $\hat f_{++}$ adds (4.5).**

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
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

Antiholomorphic $V_{-\dot{a}}$, chiral $\lambda_a$ and $\partial_{-\dot{a}}$ cancel at every $g$ power.

Setting $\Phi^\ddagger = \mathfrak{c} = 0$ gives $Q_1(\kappa_{AB}f_{++}{}^Af_{++}{}^B) = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\kappa_{AB}(\nabla_{+\dot{a}}f_{++})^A\bar{\lambda}^{\dot{a}B}$ to all orders in $g$.

Paper II derives each entry by heat regularization and twisting (Proposition 6.2).

> **Proof.**

Master integrals.

Decompose the loop momentum as $\ell = \bar{\ell} + \hat{\ell}$.

By ($\omega

Shift the full $d$-dimensional loop. Then $\Gamma^m\Gamma^n\hat\ell_m\hat\ell_n=\hat\ell^2$ by (3.1). Project external evanescent indices out after pole subtraction.

$$
\begin{gathered}
\gamma^M = \big(\bar{\gamma}^\mu\otimes\mathbf{1},\; \gamma_5\otimes\Gamma^m\big),\qquad
\Gamma^m\Gamma^n + \Gamma^n\Gamma^m = 2\hat{g}^{mn}\mathbf{1},\\
\hat{C}^{\hat{\alpha}\hat{\beta}} = \hat{C}^{\hat{\beta}\hat{\alpha}},\qquad
\hat{C}^{\hat{\alpha}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\beta}} = -\hat{C}^{\hat{\beta}\hat{\gamma}}(\Gamma^m)_{\hat{\gamma}}{}^{\hat{\alpha}},\qquad
\operatorname{tr}_{\widehat{\mathcal{S}}}\mathbf{1} = 1.
\end{gathered} \tag{3.1}
$$

Covariance under $O(d)$ gives $\int\hat{\ell}^m\hat{\ell}^n f(\ell^2) = \frac{\hat{g}^{mn}}{d}\int\ell^2 f(\ell^2)$ with $\hat{g}^{mn}\hat{g}_{mn} = d-4$, and the four-index average $\ell_M\ell_N\ell_P\ell_Q \mapsto \frac{(\ell^2)^2}{d(d+2)}(g_{MN}g_{PQ} + g_{MP}g_{NQ} + g_{MQ}g_{NP})$.

With $(d-4)\Gamma(2-\frac{d}{2}) = -2\varepsilon\,\Gamma(\varepsilon) \to -2$, the two master integrals are

$$
\begin{gathered}
\lim_{d\to 4}\int\frac{\mathrm{d}^d\ell}{(2\pi)^d}\,\frac{\hat{\ell}^2}{(\ell^2+\Delta)^3}
= \lim_{d\to 4}\frac{(d-4)\,\Gamma(2-\frac{d}{2})}{4(4\pi)^{d/2}}\,\Delta^{\frac{d}{2}-2}
= -\frac{1}{32\pi^2},\\
\lim_{d\to 4}\int\frac{\mathrm{d}^d\ell}{(2\pi)^d}\,\frac{\hat{\ell}^2\,\bar{\ell}_\mu\bar{\ell}_\nu}{(\ell^2+\Delta)^4} = \lim_{d\to 4}\frac{(d-4)\,\Gamma(2-\frac{d}{2})}{24(4\pi)^{d/2}}\,\Delta^{d/2-2}\bar{g}_{\mu\nu} = -\frac{\bar{g}_{\mu\nu}}{192\pi^2},
\end{gathered} \tag{5.7}
$$

for every $\Delta > 0$.

The residues are $\Delta$-independent. Multiplying the momentum and field tensors gives the finite order-$d\to4$ operator.

Step 1. The single curvature $\hat f_{++}{}_B$, panel (b1).

In (4.13) the evanescent vertex sends $-2\mathrm i\Gamma^m\hat\partial_m$ to $2\Gamma^m\hat q_m$ on $\lambda_{+,B}(q)\mathrm e^{\mathrm iqx}$. Zero tadpole momentum gives $2\Gamma^m\hat q_m|_{q=0}=0$. Covariant completion produces the bubble.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

![Linear vertex at the marked curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-insertion-linear-directed.png)

In (4.13) differentiate the incoming gaugino. The constant supersymmetry ghost carries zero momentum.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

$$
-2\mathrm i\Gamma^m\hat\partial_m\!\left(\lambda_{+,B}(q)\mathrm e^{\mathrm iqx}\right)=2\Gamma^m\hat q_m\,\lambda_{+,B}(q)\mathrm e^{\mathrm iqx}.
$$

![Gluon–gaugino vertex at the marked curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-insertion-nonlinear-directed.png)

The connection in $\hat\nabla_m$ emits one gluon. Lowering the gaugino's adjoint index gives

$$
-2\mathrm i g C^M{}_{BN}\Gamma^m\hat V_m{}^N(p)\lambda_{+,M}(q)\,\mathrm e^{\mathrm i(p+q)x}.
$$

![Figure 5.1(b1). Nonlinear operator bracket on one curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-b1-physical.png)

The $-2\mathrm ig C^M{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,M}$ contact has unit weight. Route $\ell$ through the hat gluon, $\ell+p_1$ through the gaugino.

Contract $\hat V_m$ with the gluon, $\lambda_+$ with the first Majorana slot, $+$ with external $\lambda^C(p_1)$. The vertex contributes minus (3.2).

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

$$
\begin{aligned}
\mathrm{(b1)}_d={}&(-2\mathrm i g)(-g)\,C^M{}_{BN}\kappa^{NV}C_{MVC}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\Gamma^m\big[-\mathrm i(\not\ell+\not p_1)\hat\gamma_m\lambda^C(p_1)\big]_+}{\ell^2(\ell+p_1)^2},\\
C^M{}_{BN}\kappa^{NV}C_{MVC}&=-C_2(\mathfrak g)\kappa_{BC}.
\end{aligned}
$$

On the solid line of momentum $q=\ell+p_1$, $\hat\gamma_m=\gamma_5\otimes\Gamma_m$. The barred $\not q$ anticommutes with $\gamma_5$. Its hat part contains two $\gamma_5$ factors.

$$
\begin{aligned}
\Gamma^m\Gamma_m&=d-4,\qquad \Gamma^m\Gamma^n\Gamma_m=(6-d)\Gamma^n,\\
\Gamma^m[\not q\,\hat\gamma_m\lambda]_+&=-(d-4)[\bar{\not q}\lambda]_++(6-d)\Gamma^n\hat q_n\lambda_+,\\
\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(\ell+p_1)^M}{\ell^2(\ell+p_1)^2}&=\frac{p_1^M}{2}\,\mathcal N_{\rm loop}I_0(p_1^2).
\end{aligned}
$$

Evaluate $\mathcal N_{\rm loop}I_0(p_1^2)$ at full Euclidean $p_1^2>0$ (§3.2). Subtract before projection removes $\Gamma^n\hat p_{1,n}$.

$$
\begin{aligned}
\mathrm{(b1)}_d={}&g^2 C_2(\mathfrak g)\mathcal N_{\rm loop}I_0(p_1^2)\\
&\times\big[(d-4)(\bar{\not p}_1\lambda_B)_+-(6-d)\Gamma^n\hat p_{1,n}\lambda_{+,B}\big],\\
\lim_{d\to4}(d-4)\mathcal N_{\rm loop}I_0(p_1^2)&=-\frac{2}{16\pi^2},\qquad(\bar{\not p}_1\lambda_B)_+=\mathrm i p_{1,+\dot a}\bar\lambda^{\dot a}{}_B.
\end{aligned}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_B)\right|_{g^2}&=-2\alpha_{\mathfrak g}(\partial_{+\dot a}\bar\lambda^{\dot a})_B,\\
\left.\mathrm{(b1)}\right|_{\text{both curvature letters}}&=-4\alpha_{\mathfrak g}\,\kappa_{AB}(\partial_{+\dot b}V_+{}^{\dot b A})(\partial_{+\dot a}\bar\lambda^{\dot aB}).
\end{aligned}
$$

Including (a1,a2), the respective two-field coefficients of the class, $f_{++}\partial\bar\lambda$ and $V_+\partial\partial\bar\lambda$ in (5.9) are $4/3+8/3=4$,$8/3+8/3-4=4/3$,$-2/3$.

$$
\begin{aligned}
\text{(a1)}\quad &\tfrac43\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B,\\
\text{(a2)}\quad &\tfrac83\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B-\tfrac23\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B,\\
\text{(b1), both letters}\quad &-4\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B .
\end{aligned}\tag{5.9}
$$



Join $-2\mathrm i g C^M{}_{BN}\Gamma^m\hat V_m{}^N\lambda_{+,M}$ to the hat-gaugino vertex at $g^2$. At $g^3$ add gaugino, three-gluon and ghost–antifield triangles.

$$
16\pi^2\,s_1(\hat{f}_{++}{}_B)
= -2g^2 C_2(\mathfrak{g})\big(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + g^3 C_2(\mathfrak{g})\,C_{BDE}\Big[\big(1 + \tfrac{3}{4} + \tfrac{3}{4}\big)V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \tfrac{\mathrm{i}}{2}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big].
$$

The coefficient $\frac{5}{2} = 2 + \frac{1}{2}$ assembles $-2(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})_B$ plus the residual $+\frac{1}{2}$ of (5.1).

$$
s_1(\hat{f}_{++}{}_B) = -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + \frac{g^3 C_2(\mathfrak{g})}{32\pi^2}\,C_{BDE}\Big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \mathrm{i}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big). \tag{5.1}
$$

Step 2. Ghost–curvature pair $\mathfrak c^A\hat f_{++}{}_B$, panels (a3,a4,b2).

On $\mathfrak c^A\hat f_{++}{}_B$, Leibniz gives $+2\mathrm i\,\mathfrak c^A\Gamma^m(\hat\nabla_m\lambda_+)_B$. Bulk terms vanish on $\bar\lambda\mathfrak c$ at $g^2\xi$ and cancel by colour on $\bar\lambda\bar\lambda$ at $g^2\xi^2$, leaving operator boxes.

![Figure 5.1(a3). Ghost–gaugino triangle on the ordered ghost–curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-a3-physical.png)

The antighost–gauge–ghost vertex is $-\mathrm i g\,C^A{}_{IE}\,p_{\mathfrak c^{\prime},R}/\hbar$. Crossing one external fermion gives the antighost minus sign.

$$
\begin{aligned}
\left.\mathrm{(a3)}_d\right|_{\rm drawn}={}&-(-g)(-\mathrm ig)C_{BHD}\kappa^{HI}C^A{}_{IE}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(+2\mathrm i)(-\mathrm i\hat\ell_m)}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times(-\ell-p_1-p_2)_R\,\Gamma^m\big[(\mathrm i\not\ell)\gamma^R\lambda^D(p_1)\big]_+\,\mathfrak c^E(p_2).
\end{aligned}
$$

Insert $\not\ell\,\not\ell=\ell^2$ in $\not\ell(\not\ell+\not p_1+\not p_2)$ and retain the hat pair $\hat\ell^2[(\bar{\not p}_1+\bar{\not p}_2)\lambda^D]_+$. Shift as in (a1) and subtract before projection.

$$
\begin{aligned}
(-2)\left(-\tfrac1{32\pi^2}\right)\,2\int_{R_1}\mathrm dr_1\,\mathrm dr_2&=\tfrac1{16\pi^2},\\
[(\bar{\not p}_1+\bar{\not p}_2)\lambda^D]_+&=\mathrm i(p_1+p_2)_{+\dot a}\bar\lambda^{\dot aD}.
\end{aligned}
$$

The odd first letter gives $+2\mathrm i\,\mathfrak c^A\Gamma^m(\hat\nabla_m\lambda_+)_B$. No order-$g^2\xi$ bulk graph emits $\bar\lambda,\mathfrak c$. Each external assignment has simplex moment $1/6$. Adding gives

$$
\begin{aligned}
\mathrm{(a3)}&=\frac{g^2}{16\pi^2}\,C^A{}_{EG}\kappa^{GH}C_{BDH}\,\partial_{+\dot a}\big(\bar\lambda^{\dot aD}\mathfrak c^E\big),\\
\partial_{+\dot a}\big(\bar\lambda^{\dot aD}\mathfrak c^E\big)&=(\partial_{+\dot a}\bar\lambda^{\dot aD})\mathfrak c^E+\bar\lambda^{\dot aD}\partial_{+\dot a}\mathfrak c^E.
\end{aligned}
$$

![Figure 5.1(a4). Gaugino–antighost mixing box on the ghost–curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-a4-physical.png)

The bracket and $S_{\lambda\mathfrak c^{\prime}}$ in (2.4) supply one ghost each. At $p_1,p_2$ the mixing propagators share a denominator.

$$
S_{\lambda\mathfrak{c}'} := -\mathrm{i}\int\mathrm{d}^4x\,\bar{\xi}^\alpha(\gamma_\nu)_\alpha{}^\beta\lambda_\beta{}^A\,\partial^\nu\mathfrak{c}'_A. \tag{2.4}
$$

Crossing two gauginos gives positive sign. At mixing, $\mathfrak c^{\prime}$ carries $-\ell-p_1-p_2$, hence $-S_{\lambda\mathfrak c^{\prime}}/\hbar$ gives $\bar\xi(\not\ell+\not p_1+\not p_2)/\hbar$. Use continued Majorana row $\bar\lambda^E=\lambda^E C_d^{-1}$ and mixing-row transpose $\mathrm T$.

$$
\begin{aligned}
\left.\mathrm{(a4)}_d\right|_{\rm drawn}={}&(-g)^2 C_{BHD}\kappa^{HI}C_{EIJ}\kappa^{JA}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(+2\mathrm i)(-\mathrm i\hat\ell_m)}{\ell^2(\ell+p_1)^2\big[(\ell+p_1+p_2)^2\big]^2}\\
&\times\Gamma^m\big[(\mathrm i\not\ell)\gamma^R\lambda^D(p_1)\big]_+\\
&\times\bar\lambda^E(p_2)\gamma_R\,\mathrm i(\not\ell+\not p_1+\not p_2)C_d\\
&\times\big[\bar\xi(\not\ell+\not p_1+\not p_2)\big]^{\rm T}.
\end{aligned}
$$

$$
\begin{aligned}
\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{1}{\ell^2(\ell+p_1)^2\big[(\ell+p_1+p_2)^2\big]^2}&=6\int_{R_1}\!r_1\,\mathrm dr_1\,\mathrm dr_2\int\!\frac{\mathrm d^d l}{(2\pi)^d}\frac{1}{(l^2+\Delta_r)^4},\\
\ell&=l-(r_1+r_2)p_1-r_1p_2,\\
\int_0^{r_1}\mathrm dx&=r_1,\qquad\int_{R_1}r_1\,\mathrm dr_1\,\mathrm dr_2=\tfrac16.
\end{aligned}
$$

Weights $1-r_1-r_2,r_2,r_1$ on $\ell^2,(\ell+p_1)^2,(\ell+p_1+p_2)^2$ give $\Delta_r=(1-r_1-r_2)r_2p_1^2+r_2r_1p_2^2+(1-r_1-r_2)r_1(p_1+p_2)^2$. Combine repeated parameters into $r_1$. Sum both orientations using the second master in (5.7).

$$
\begin{aligned}
\mathrm{(a4)}&=\frac{g^2}{16\pi^2}\,C^A{}_{EG}\kappa^{GH}C_{BDH}\,2\bar\lambda_{\dot a}{}^D\bar\lambda^{\dot aE}.
\end{aligned}
$$

All sixteen order-$g^2\xi^2$ bulk contractions cancel per colour chain, leaving the operator cut.

$$
\begin{aligned}
-\tfrac16+\tfrac1{12}+\tfrac16-\tfrac1{12}-\tfrac16+\tfrac16+\tfrac1{12}-\tfrac1{12}&=0.
\end{aligned}
$$

![Figure 5.1(b2). Gaugino-line gluon on the ghost–curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-b2-physical.png)

Attach the external gluon and $\lambda^D$ to consecutive gaugino vertices. Incoming antighost momentum at the last vertex is $-\ell-p_1-p_2-p_3$.

$$
\begin{aligned}
\left.\mathrm{(b2)}_d\right|_{\rm drawn}={}&-(-g)^2(-\mathrm ig)C_{BFH}\kappa^{HI}C_{IJD}\kappa^{JK}C^A{}_{KE}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(+2\mathrm i)(-\mathrm i\hat\ell_m)}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2(\ell+p_1+p_2+p_3)^2}\\
&\times(-\ell-p_1-p_2-p_3)_R\,V_M{}^F(p_1)\,\Gamma^m\\
&\times\big[(\mathrm i\not\ell)\gamma^M\mathrm i(\not\ell+\not p_1)\gamma^R\lambda^D(p_2)\big]_+\,\mathfrak c^E(p_3).
\end{aligned}
$$

Factor $g^3V_{+\dot a}{}^F\bar\lambda^{\dot aD}\mathfrak c^E/(16\pi^2)$ in (5.28). Raising the ghost index gives $C^A{}_{EG}=\kappa^{AH}C_{HEG}$. Each row attaches the gluon to a different species.

$$
\begin{aligned}
\text{(b1) gaugino line} &: \; +C^A{}_{EG}C_{BFH}C_D{}^{GH},\qquad
\text{(b2) gluon line} : \; -C^A{}_{EG}C_{BDH}C_F{}^{GH},\\
\text{(b3) ghost line} &: \; \big(+\tfrac{1}{6} - \tfrac{1}{6}\big)\,C^A{}_{FG}C_{BDH}C_E{}^{GH} = 0,\\
\text{sum} &: \; C^A{}_{EG}\big(C_{BFH}C_D{}^{GH} - C_{BDH}C_F{}^{GH}\big) = C^A{}_{EG}C_{BH}{}^G C^H{}_{FD},
\end{aligned} \tag{5.28}
$$

$$
\begin{aligned}
\text{gaugino line}\quad&+C^A{}_{EG}C_{BFH}C_D{}^{GH},\\
\text{gluon line}\quad&-C^A{}_{EG}C_{BDH}C_F{}^{GH},\\
\text{ghost line}\quad&\big(\tfrac16-\tfrac16\big)C^A{}_{FG}C_{BDH}C_E{}^{GH}=0,\\
C^A{}_{EG}\big(C_{BFH}C_D{}^{GH}-C_{BDH}C_F{}^{GH}\big)&=C^A{}_{EG}C_{BH}{}^G C^H{}_{FD}.
\end{aligned}
$$

The $\mathcal O(\xi)$ triangles and $\mathcal O(\xi^2)$ boxes each give half the order-$g^2$ two-site term,

$$
16\pi^2\,s_1\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big)\Big|_{g^2,\,\mathrm{pair}}
= g^2 C^A{}_{EG}\kappa^{GH}C_{BDH}\Big[\underbrace{\partial_{+\dot{a}}\big(\bar{\lambda}^{\dot{a}D}\mathfrak{c}^E\big)}_{\text{(a3) }\mathcal{O}(\xi)} + \underbrace{2\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}}_{\text{(a4) }\mathcal{O}(\xi^2)}\Big].
$$

At $g^3\xi$ the boxes ($+1$,$-1$) covariantize $\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}D} \mapsto (\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$ by Jacobi (§5A.4). The two-ghost-vertex box cancels, $+\frac{1}{6} - \frac{1}{6} = 0$. The connected antifield box supplies $\lambda^{\ddagger -}\mathfrak{c}\mathfrak{c}$.

Adding $s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1$ and reading $\bar{\lambda}^{\dot{a}D}\partial_{+\dot{a}}\mathfrak{c}^E$ through $\partial_{+\dot{a}}\mathfrak{c}^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$ modulo $\operatorname{im} s_0$ (Proposition 5.3) gives (5.3).

$$
s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) = -\frac{g^2}{4\pi^2}\,C^A{}_{FD}C^F{}_{BE}\,\bar{\lambda}_{\dot{a}}{}^D\bar{\lambda}^{\dot{a}E}. \tag{5.3}
$$

Step 3: $\hat{f}_{++}{}_A\hat{f}_{++}{}_B$ and $\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B$, panels (a1), (a2), (b3), (b4).

![Figure 5.1(a1). Two gaugino–gluon vertices on the curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-a1-physical.png)

The $x$ insertion contacts the action at $y$. At $x$ incoming momentum opposes the outgoing sum.

The bracket (4.13) replaces one curvature by $-2\mathrm i\,\Gamma^m\hat\partial_m\lambda_+$. Integrating the unit contact over $y$ identifies $y=x$, leaving three propagators.

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

Cut $A$, retaining $B$. Flow $q$ from $-q$ to $+q$ gives tail-first $\mathrm i\not q\,C_d/q^2$ in (2.1). Insert $-1/\hbar$. In amputated $\hbar$, $+$ selects the row of $\lambda^C$. $\partial_{+\dot b}V_+{}^{\dot b}$ differentiates the other letter.

$$
\begin{gathered}
\big\langle V_\mu{}^A(p)\,V_\nu{}^B(-p)\big\rangle_0 = \frac{\hbar\kappa^{AB}g_{\mu\nu}}{p^2},\qquad
\big\langle\lambda_\beta{}^A(p)\,\lambda_\sigma{}^B(-p)\big\rangle_0 = -\frac{\mathrm{i}\hbar\kappa^{AB}\not{p}{}_\beta{}^\gamma C_{\gamma\sigma}}{p^2},\\
\big\langle\mathfrak{c}^A(p)\,\mathfrak{c}'_C(-p)\big\rangle_0 = \frac{\hbar\delta^A{}_C}{p^2},\qquad
\big\langle V_\mu{}^A(p)\,D^B(-p)\big\rangle_0 = 0.
\end{gathered} \tag{2.1}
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

Insert both gaugino–gluon vertices at the marked curvature.

$$
\begin{aligned}
\left.\mathrm{(a1)}_d\right|_{\rm drawn}={}&(-g)^2 C_{ADH}\kappa^{HI}C_{IBC}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(-2\mathrm i)(-\mathrm i\hat\ell_m)\mathrm i(\ell+p_1+p_2)_{+\dot b}}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times(\sigma^R)_+{}^{\dot b}V_M{}^D(p_1)\,\Gamma^m\\
&\times\big[(\mathrm i\not\ell)\gamma^M\mathrm i(\not\ell+\not p_1)\gamma_R\lambda^C(p_2)\big]_+.
\end{aligned}
$$

$$
\begin{aligned}
\int\!\mathrm d^d y\,\delta^{(d)}(y-x)e^{\mathrm iq\cdot y}&=e^{\mathrm iq\cdot x},\\
\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{1}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}&=2\int_{R_1}\!\mathrm dr_1\,\mathrm dr_2\int\!\frac{\mathrm d^d l}{(2\pi)^d}\frac{1}{(l^2+\Delta_r)^3},\\
\ell&=l-(1-r_1)p_1-(1-r_1-r_2)p_2.
\end{aligned}
$$

Set $R_1=\{r_1,r_2\ge0,\ r_1+r_2\le1\}$. For $r_1,r_2,1-r_1-r_2$, $\Delta_r=r_1r_2p_1^2+r_2(1-r_1-r_2)p_2^2+r_1(1-r_1-r_2)(p_1+p_2)^2$. Shifting gives $\hat\ell^m=\hat l^m-(1-r_1)\hat p_1^m-(1-r_1-r_2)\hat p_2^m$. $l\mapsto-l$ removes odd terms. Keep external hats through subtraction.

The hat contraction $\hat l^2$ gives (5.7). In both (5.18) orders, integrating densities $r_1$,$1-r_1-r_2$ gives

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
\int_{R_1} r_1\,\mathrm dr_1\,\mathrm dr_2&=\int_{R_1}(1-r_1-r_2)\,\mathrm dr_1\,\mathrm dr_2=\tfrac16,\\
\frac{1/6}{1/2}&=\tfrac13.
\end{aligned}
$$

Extract $\bar\lambda_{\dot1}{}^C(p_2)V_{+\dot1}{}^D(p_1)p_{1,+\dot2}^2$ for one mark. The two traversals in units $g^2/(16\pi^2)$ give

$$
\begin{aligned}
\big(-\tfrac13-\tfrac13\big)C_{ADH}C_{BCI}\kappa^{HI}={}&-\tfrac23 C_{ADH}C_{BCI}\kappa^{HI}.
\end{aligned}
$$

On the contracted pair use $\alpha_{\mathfrak g}=g^2 C_2(\mathfrak g)/(16\pi^2)$ from (5.8). Summing both marks gives the off-shell two-field term in (5.9),

$$
\begin{aligned}
&\alpha_{\mathfrak g}\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big),
\end{aligned} \tag{5.8}
$$

$$
\begin{aligned}
\text{(a1)}\quad &\tfrac43\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B,\\
\text{(a2)}\quad &\tfrac83\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B-\tfrac23\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B,\\
\text{(b1), both letters}\quad &-4\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B .
\end{aligned}\tag{5.9}
$$

$$
\begin{aligned}
\left.\mathrm{(a1)}\right|_{V\bar\lambda}={}&\alpha_{\mathfrak g}\kappa_{AB}\Big[\tfrac43(\partial_{+\dot a}\partial_{+\dot b}V_+{}^{\dot b A})\bar\lambda^{\dot aB}\\
&+\tfrac83(\partial_{+\dot b}V_+{}^{\dot b A})(\partial_{+\dot a}\bar\lambda^{\dot a B})\Big].
\end{aligned}
$$

![Figure 5.1(a2). Gaugino–gluon and three-gluon vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-a2-physical.png)

As in (a1), the cut inserts a linear hat derivative. Two cubic vertices join one gaugino and two gluons. Identifying $y=x$ leaves $3-3+1=1$ loop momentum with denominator $\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2$.

At the lower vertex the incoming momenta are $\ell+p_1,p_2,-\ell-p_1-p_2$. For $k+p+q=0$, cubic $F^2/4$ in $\exp(-S_0/\hbar)$ gives $\mathrm i g C_{ABC}V_{MNR}(k,p,q)/\hbar$.

$$
\begin{aligned}
V_{MNR}(k,p,q)&=g_{MN}(k-p)_R+g_{NR}(p-q)_M+g_{RM}(q-k)_N.
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathrm{(a2)}_d\right|_{\rm drawn}={}&(-g)(\mathrm ig) C_{AHC}\kappa^{HI}C_{IDB}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(-2\mathrm i)(-\mathrm i\hat\ell_m)\mathrm i(\ell+p_1+p_2)_{+\dot b}}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\\
&\times(\sigma^R)_+{}^{\dot b}V^{ND}(p_2)\,V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)\\
&\times\Gamma^m\big[(\mathrm i\not\ell)\gamma^P\lambda^C(p_1)\big]_+.
\end{aligned}
$$

$$
\begin{aligned}
\int_{R_1}(1-r_1)\,\mathrm dr_1\,\mathrm dr_2&=\int_{R_1}(r_1+r_2)\,\mathrm dr_1\,\mathrm dr_2=\tfrac13,\\
\frac{1/3}{1/2}&=\tfrac23,\qquad \tfrac13+\tfrac23=1.
\end{aligned}
$$

Reverse external fields and extract $\bar\lambda_{\dot1}{}^C(p_1)V_{+\dot1}{}^D(p_2)p_{2,+\dot2}^2$. Barred and hat gluons give $-7/12$,$-1/12$ in units $g^2/(16\pi^2)$.

$$
\begin{aligned}
2\big(-\tfrac7{12}-\tfrac1{12}\big)C_{ACH}C_{BDI}\kappa^{HI}={}&-\tfrac43 C_{ACH}C_{BDI}\kappa^{HI}.
\end{aligned}
$$

The three-gluon part of (5.9) differentiates the gaugino equation of motion,

$$
\begin{aligned}
\text{(a1)}\quad &\tfrac43\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B,\\
\text{(a2)}\quad &\tfrac83\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B-\tfrac23\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B,\\
\text{(b1), both letters}\quad &-4\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B .
\end{aligned}\tag{5.9}
$$

$$
\begin{aligned}
\left.\mathrm{(a2)}\right|_{V\bar\lambda}={}&\alpha_{\mathfrak g}\kappa_{AB}\Big[\tfrac83(\partial_{+\dot a}\partial_{+\dot b}V_+{}^{\dot b A})\bar\lambda^{\dot a B}\\
&+\tfrac83(\partial_{+\dot b}V_+{}^{\dot b A})(\partial_{+\dot a}\bar\lambda^{\dot a B})\\
&-\tfrac23 V_{+\dot a}{}^A\partial_+{}^{\dot a}(\partial_{+\dot b}\bar\lambda^{\dot bB})\Big].
\end{aligned}
$$

One odd $\hat{\ell}_m$ kills external-$\lambda^{\ddagger -}$ triangles. Colour antisymmetry gives $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B) = 0$.

At $\mathfrak c=\Phi^\ddagger=0$, $s_0\lambda^{\ddagger-}{}_B=-\mathrm i(\nabla_{+\dot a}\bar\lambda^{\dot a})_B$. Its variation in (5.6) gives three equation-of-motion terms.

$$
\mathcal{B}_{\mathrm{glue}}^{(1)} = \mathrm{i}\,\alpha_{\mathfrak g}\Big[\tfrac{4}{3}\,f_{++}{}^B\lambda^{\ddagger -}{}_B - \tfrac{2}{3}\,V_{+\dot{a}}{}^B\big(\nabla_+{}^{\dot{a}}\lambda^{\ddagger -}\big)_B + \tfrac{g}{2}\,C^E{}_{CD}V_{+\dot{a}}{}^C V_+{}^{\dot{a}D}\lambda^{\ddagger -}{}_E\Big], \tag{5.6}
$$

The first term represents the class. The rest are $s_0$ acting on (5.6).

At $\mathfrak{c} = \Phi^\ddagger = 0$ the right-hand side of (5.5) is therefore

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

$$
\begin{aligned}
&\alpha_{\mathfrak g}\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big),
\end{aligned} \tag{5.8}
$$

and at $g^2$ the three families in Figure 5.1 give, in units $\alpha_{\mathfrak g}$,

$$
\begin{aligned}
\text{(a1)}\quad &\tfrac43\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B,\\
\text{(a2)}\quad &\tfrac83\,\kappa(\nabla_+f_{++})\bar\lambda+\tfrac83\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B-\tfrac23\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B,\\
\text{(b1), both letters}\quad &-4\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B .
\end{aligned}\tag{5.9}
$$

Graphs (a1,a2) supply shares $\frac{1}{3}$,$\frac{2}{3}$ of class (5.4). All three families give coefficient $+\frac{4}{3} = \frac{8}{3} + \frac{8}{3} - 4$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$. Only (a2) gives $-\frac{2}{3}$.

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

Contract (5.4) with $\kappa^{AB}$ using $\kappa^{AB}C^E{}_{AF}C^F{}_{BG} = \kappa^{AB}C^F{}_{AG}C^E{}_{BF} = -C_2(\mathfrak{g})\delta^E{}_G$. Both terms add.

At $g^3$, (b3) cancels $V_{-\dot{a}}$,$\lambda_a$,$\partial_{-\dot{a}}$ and fixes coefficient $+\frac{g}{2}$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ (§5.2).

![Figure 5.1(b3). One gaugino and two three-gluon vertices on the contracted curvature pair.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-b3-physical.png)

Mark $A$ in $\kappa^{AB}\hat f_{++}{}_A\hat f_{++}{}_B$. Emit $\lambda^C$ at the gaugino vertex and $V^D,V^E$ at cubic gluon vertices with incoming momenta in $V_{MNR}$.

$$
\begin{aligned}
\left.\mathrm{(b3)}_d\right|_{\rm drawn}={}&(-g)(\mathrm ig)^2\kappa^{AB}C_{AHC}\kappa^{HI}C_{IDJ}\kappa^{JK}C_{KEB}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(-2\mathrm i)(-\mathrm i\hat\ell_m)\mathrm i(\ell+p_1+p_2+p_3)_{+\dot b}}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2(\ell+p_1+p_2+p_3)^2}\\
&\times(\sigma^T)_+{}^{\dot b}V^{ND}(p_2)V^{SE}(p_3)\,\Gamma^m\big[(\mathrm i\not\ell)\gamma^P\lambda^C(p_1)\big]_+\\
&\times V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)\\
&\times V^R{}_{ST}(\ell+p_1+p_2,p_3,-\ell-p_1-p_2-p_3).
\end{aligned}
$$

Differentiate the numerator and inverse denominators once. The denominator derivatives multiply the degree-five zero-momentum numerator. Extract $\Delta>0$ in (5.7).

$$
\begin{aligned}
\left.\frac{1}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2(\ell+p_1+p_2+p_3)^2}\right|_{\text{linear in }p_i}&=-\frac{2\ell\cdot(3p_1+2p_2+p_3)}{(\ell^2)^5}.
\end{aligned}
$$

Fix order $\bar\lambda^C(p_1),V^D(p_2),V^E(p_3)$ on $A$. Project $\kappa^{AB}C_{ACH}C_{BEJ}C_D{}^{HJ}$ onto $\bar\lambda_{\dot1}{}^C(p_1)V_{+\dot1}{}^D(p_2)V_{+\dot2}{}^E(p_3)p_{1,+\dot2}$. In units $g^3/(16\pi^2)$ both orientations give

$$
\begin{aligned}
2\left(-\tfrac{\mathrm i}{16}-\tfrac{7\mathrm i}{48}+\tfrac{\mathrm i}{8}+0\right)&=2\left(-\tfrac{3\mathrm i+7\mathrm i-6\mathrm i}{48}\right)=-\tfrac{\mathrm i}{6}.
\end{aligned}
$$

Columns multiply $\kappa_{AB}(\nabla_{+\dot a} f_{++})^A\bar\lambda^{\dot aB}$,$\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B$,$V_{+\dot a}{}^B(\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c}))_B$ with $(\nabla_{+\dot c}\bar\lambda^{\dot c})^B=(\nabla_{+\dot a}\bar\lambda^{\dot a})^B$. Summing external placements and marks in units (5.11) gives

$$
\begin{aligned}
&\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big)\Big|_{VV\bar{\lambda}}
 \\&= \Big(3\,\kappa(\nabla_+f_{++})\bar{\lambda}\\&\quad - \tfrac{2}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B + \tfrac{1}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B\Big)\Big|_{VV\bar{\lambda}};
\end{aligned} \tag{5.11}
$$

$$
\begin{aligned}
\text{three gaugino vertices}\quad &\big(0,-\tfrac43,\tfrac43\big),\\
\text{two gaugino and one three-gluon}\quad &\big(\tfrac23,2,-1\big),\\
\text{one gaugino and two three-gluon}\quad &\big(\tfrac23,\tfrac73,-1\big),\\
\text{all boxes}\quad &\big(\tfrac43,3,-\tfrac23\big).
\end{aligned}
$$

Group 110 off-shell $g^3$ contractions by vertex and curvature degree. The bulk double insertion vanishes.

$$
\begin{aligned}
\text{boxes}+\text{quartic triangles}\quad&=\big(\tfrac43,3,-\tfrac23\big)+(3,4,-1),\\
\text{curvature triangles}+\text{hat-gluon triangles}\quad&=\big(-\tfrac13,-\tfrac23,1\big)+(-5,-15,5),\\
\text{bubbles}\quad&=(4,8,-4),\\
\text{sum}\quad&=\big(3,-\tfrac23,\tfrac13\big).
\end{aligned}
$$

Figure 5.1(b4) gives $-7/48+19/48-30/48=-3/8$. In (5.5) the class contributes $-1/2$, the first exact terms $+1/6-1/6=0$, and cubic (5.6) contributes $+1/8$, fixing projection $-1/2+1/8=-3/8$.

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

$$
\mathcal{B}_{\mathrm{glue}}^{(1)} = \mathrm{i}\,\alpha_{\mathfrak g}\Big[\tfrac{4}{3}\,f_{++}{}^B\lambda^{\ddagger -}{}_B - \tfrac{2}{3}\,V_{+\dot{a}}{}^B\big(\nabla_+{}^{\dot{a}}\lambda^{\ddagger -}\big)_B + \tfrac{g}{2}\,C^E{}_{CD}V_{+\dot{a}}{}^C V_+{}^{\dot{a}D}\lambda^{\ddagger -}{}_E\Big], \tag{5.6}
$$

![Figure 5.1(b4). Pentagon on the contracted pair, four-field projection.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch5-51-b4-physical.png)

The cut $A$ and curvature $B$ are linear. Successive cubic vertices emit $V^D,V^E,V^G$.

$$
\begin{aligned}
\left.\mathrm{(b4)}_d\right|_{\rm drawn}={}&(-g)(\mathrm ig)^3\kappa^{AB}C_{AHC}\kappa^{HI}C_{IDJ}\kappa^{JK}C_{KEL}\kappa^{LQ}C_{QGB}\\
&\times\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{(-2\mathrm i)(-\mathrm i\hat\ell_m)\mathrm i(\ell+p_1+p_2+p_3+p_4)_{+\dot b}}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2(\ell+p_1+p_2+p_3)^2(\ell+p_1+p_2+p_3+p_4)^2}\\
&\times(\sigma^W)_+{}^{\dot b}V^{ND}(p_2)V^{SE}(p_3)V^{UG}(p_4)\\
&\times\Gamma^m\big[(\mathrm i\not\ell)\gamma^P\lambda^C(p_1)\big]_+\\
&\times V_{PNR}(\ell+p_1,p_2,-\ell-p_1-p_2)\\
&\times V^R{}_{ST}(\ell+p_1+p_2,p_3,-\ell-p_1-p_2-p_3)\\
&\times V^T{}_{UW}(\ell+p_1+p_2+p_3,p_4,-\ell-p_1-p_2-p_3-p_4).
\end{aligned}
$$

Five propagators and degree-six numerator leave a momentum-independent logarithm.

$$
\begin{aligned}
V_{MNR}(\ell,0,-\ell)&=g_{MN}\ell_R+g_{NR}\ell_M-2g_{RM}\ell_N,\\
\int\!\frac{\mathrm d^d l}{(2\pi)^d}\frac{\hat l^2\bar l_\mu\bar l_\nu\bar l_\rho\bar l_\sigma}{(l^2+\Delta)^5}&={\frac{(d-4)\mathcal N_{\rm loop}\Delta^{d/2-2}}{192}}\\
&\quad\times(\bar g_{\mu\nu}\bar g_{\rho\sigma}+\bar g_{\mu\rho}\bar g_{\nu\sigma}+\bar g_{\mu\sigma}\bar g_{\nu\rho}).
\end{aligned}
$$

Mark $A$ in cyclic order $\bar\lambda^C(p_1),V^D(p_2),V^E(p_3),V^G(p_4)$. Project $\bar\lambda_{\dot1}{}^C V_{+\dot1}{}^D V_{+\dot2}{}^E V_{+\dot2}{}^G$ onto $\kappa^{AB}C_{ACH}C_{BGJ}C_D{}^H{}_K C_E{}^{JK}$. Sum seven polarizations and the equal reverse traversal in units $g^4/(16\pi^2)$.

$$
\begin{aligned}
2\left(-\tfrac{17}{96}+\tfrac{11}{96}-\tfrac1{48}+0-\tfrac1{24}+0-\tfrac1{24}\right)&=-\tfrac13.
\end{aligned}
$$

At fixed mark and order the full external Weyl tensor is

$$
\begin{aligned}
\left.\mathrm{(b4)}\right|_{A\,\mathrm{marked},\,CDEG}={}&-\frac{g^4}{48\pi^2}\,\kappa^{AB}C_{ACH}C_{BGJ}C_D{}^H{}_K C_E{}^{JK}\\
&\times \big(V_{+\dot a}{}^D V_+{}^{\dot a E}\big)\big(\bar\lambda_{\dot b}{}^C V_+{}^{\dot b G}\big).
\end{aligned}
$$

Use the curvatures of (4.11) and variations of (4.13). On $\bar\lambda^C V^D V^E V^G$ the structures have rank one. Both quadratic-site choices enter the middle line.

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

$$
\begin{aligned}
\text{linear, linear}\quad&=\tfrac7{18}(-\tfrac38)=-\tfrac7{48},\\
\text{one linear, one quadratic}\quad&=-\tfrac{19}{18}(-\tfrac38)=+\tfrac{19}{48},\\
\text{quadratic, quadratic}\quad&=\tfrac53(-\tfrac38)=-\tfrac{30}{48},\\
-\tfrac7{48}+\tfrac{19}{48}-\tfrac{30}{48}&=-\tfrac38.
\end{aligned}
$$

Projecting the class and three $s_0$-exact structures in (5.5),(5.6) gives

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

$$
\mathcal{B}_{\mathrm{glue}}^{(1)} = \mathrm{i}\,\alpha_{\mathfrak g}\Big[\tfrac{4}{3}\,f_{++}{}^B\lambda^{\ddagger -}{}_B - \tfrac{2}{3}\,V_{+\dot{a}}{}^B\big(\nabla_+{}^{\dot{a}}\lambda^{\ddagger -}\big)_B + \tfrac{g}{2}\,C^E{}_{CD}V_{+\dot{a}}{}^C V_+{}^{\dot{a}D}\lambda^{\ddagger -}{}_E\Big], \tag{5.6}
$$

$$
\begin{aligned}
-\tfrac12+\tfrac16-\tfrac16+\tfrac18&=-\tfrac38,\qquad\\
\left.\tfrac g2 C^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\right|_{VVV\bar\lambda}={}&\tfrac{g^2}{2} C^E{}_{CD}C_{EFH}V_{+\dot a}{}^C V_+{}^{\dot a D}V_{+\dot b}{}^F\bar\lambda^{\dot bH}.
\end{aligned}
$$

## 5.2 Order-$g^3$ graphs on the glueball and the completion of $\mathcal{B}_{\mathrm{glue}}^{(1)}$

The order-$g^3$ glueball graphs with one gaugino and two gluons fix the nonlinear parts of $\nabla_{+\dot{a}}\hat{f}_{++}$ and the $\lambda_-$ field equation.

At general off-shell momenta sum boxes, quartic-vertex triangles, curvature triangles, hat-gluon triangles and bubbles.

> **One relation among the four structures of (5.8) fixes the last $\mathcal{B}_{\mathrm{glue}}^{(1)}$ coefficient from three-field data.**

$$
\begin{aligned}
&\alpha_{\mathfrak g}\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big),
\end{aligned} \tag{5.8}
$$

> **Lemma 5.2 (A total-derivative relation among the glueball structures).**

To all orders in $g$,

$$
\begin{aligned}
&\kappa(\nabla_+f_{++})\bar{\lambda} + 2\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\\&=  \partial_{+\dot{a}}\Big(\kappa_{AB}\big(\partial_{+\dot{b}}V_+{}^{\dot{b}A}\big)\bar{\lambda}^{\dot{a}B} + V_+{}^{\dot{a}B}\big(\partial_{+\dot{b}}\bar{\lambda}^{\dot{b}}\big)_B\Big),
\end{aligned} \tag{5.10}
$$

so its cubic and higher parts vanish. The first three structures remain independent at two and three fields.

> **Proof.**

Invariance of $\kappa$ and Leibniz (4.11) give $\partial_{+\dot{a}}(\kappa_{AB}f_{++}{}^A\bar{\lambda}^{\dot{a}B} + V_+{}^{\dot{a}B}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B)$. By $X^{\dot{a}}Y^{\dot{b}} - X^{\dot{b}}Y^{\dot{a}} = \varepsilon^{\dot{a}\dot{b}}X_{\dot{c}}Y^{\dot{c}}$ the antisymmetric gluons kill its cubic term.

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

Two- and three-field matrix elements establish independence.

At three fields eliminate $\frac{1}{2}gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E$ by the lemma. Order $g^3$ on $(\bar{\lambda}, V, V)$ fixes the $VV\lambda^{\ddagger -}$ coefficient of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ after order $g^2$ fixes the other two.

The order-$g^3$ graphs fix coefficient $\frac{g}{2}$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ and exclude an explicit ghost term.

In units of $\frac{g^nC_2(\mathfrak{g})}{16\pi^2}$, at $\mathfrak{c} = \Phi^\ddagger = 0$ the order-$g^3$ graphs give

$$
\begin{aligned}
&\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big)\Big|_{VV\bar{\lambda}}
 \\&= \Big(3\,\kappa(\nabla_+f_{++})\bar{\lambda}\\&\quad - \tfrac{2}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B + \tfrac{1}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B\Big)\Big|_{VV\bar{\lambda}};
\end{aligned} \tag{5.11}
$$

Replacing $\frac{g}{6}$ by $\frac{g}{2}$ would require $(\frac{11}{3}, \frac{2}{3}, -\frac{1}{3})$ on the right.

At $g^4$ on $(\bar{\lambda}, V, V, V)$ the structures have rank one. Pentagons and boxes sum to $-\frac{3}{8} = -\frac{1}{2} + \frac{1}{8}$ (Theorem 5.1), fixing $\frac{1}{24}$ instead of $\frac{1}{8}$ for $\frac{g}{6}$.

On a ghost and $\lambda^{\ddagger -}$, the BRST-antifield and ghost–gluon graphs give the $s_0\mathcal{B}_{\mathrm{glue}}^{(1)}$ components at $g^2$,$g^3$,

$$
\mathrm{i}\Big[\tfrac{2}{3}\big(\partial_{+\dot{a}}\mathfrak{c}\big)^B\big(\partial_+{}^{\dot{a}}\lambda^{\ddagger -}\big)_B + \big(\tfrac{2}{3} - 2\cdot\tfrac{1}{2}\big)\,g\,C^E{}_{CD}\big(\partial_{+\dot{a}}\mathfrak{c}^C\big)V_+{}^{\dot{a}D}\lambda^{\ddagger -}{}_E\Big], \tag{5.12}
$$

where $\frac{g}{6}$ reverses the second sign. This exhausts the order-$\mathcal{O}(\xi^1)$ ghost channels.[4]

> **[4] The $\mathcal{O}(\xi^2)$ channels contain $\tfrac12\{S_0,S_0\}_d$ antifields or antighost mixing. The $s_0$-closed difference in (5.5) vanishes on every $\mathcal{O}(\xi^1)$ channel.**

$$
s_1\big(\kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)
  = \frac{g^2 C_2(\mathfrak{g})}{4\pi^2}\,\kappa_{AB}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)^A\bar{\lambda}^{\dot{a}B} + s_0\Big(\mathcal{B}_{\mathrm{glue}}^{(1)}\Big), \tag{5.5}
$$

> **At $g^3$ boxes, curvature triangles and hat-gluon triangles on (5.11) sum respectively to $(\frac{4}{3}, 3, -\frac{2}{3})$,$(-\frac{1}{3}, -\frac{2}{3}, 1)$,$(-5, -15, 5)$, each gauge covariant (off-shell graphs of this section).**

$$
\begin{aligned}
&\Big(4\,\kappa(\nabla_+f_{++})\bar{\lambda} + \tfrac{4}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B\\&\quad - \tfrac{2}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B + \tfrac{1}{2}\,gC^E{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}(\nabla_{+\dot c}\bar\lambda^{\dot c})_E\Big)\Big|_{VV\bar{\lambda}}
 \\&= \Big(3\,\kappa(\nabla_+f_{++})\bar{\lambda}\\&\quad - \tfrac{2}{3}\,\kappa_{AB}f_{++}{}^A(\nabla_{+\dot c}\bar\lambda^{\dot c})^B + \tfrac{1}{3}\,V_{+\dot a}{}^B\nabla_+{}^{\dot a}(\nabla_{+\dot c}\bar\lambda^{\dot c})_B\Big)\Big|_{VV\bar{\lambda}};
\end{aligned} \tag{5.11}
$$

> **At $g^3$ the open one-site sum is $s_1(\hat{f}_{++}{}_A)\hat{f}_{++}{}_B + \hat{f}_{++}{}_As_1(\hat{f}_{++}{}_B)$ with (5.1). The two-site sum covariantizes (5.4) modulo $s_0$-exact terms and residual (5.1), (open-index evaluation).**

$$
s_1(\hat{f}_{++}{}_B) = -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}\big(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)_B + \frac{g^3 C_2(\mathfrak{g})}{32\pi^2}\,C_{BDE}\Big(V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D} - \mathrm{i}\,\mathfrak{c}^D\lambda^{\ddagger -E}\Big). \tag{5.1}
$$

$$
\begin{aligned}
\left.s_1(\hat f_{++}{}_A\hat f_{++}{}_B)\right|_{\mathrm{two\ sites}}
{}\equiv{}&-\frac{g^2}{8\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}(\nabla_{+\dot a}\hat f_{++})_E\bar\lambda^{\dot aG}\\
&\hspace{13mm}+C^F{}_{AE}C^G{}_{BF}\bar\lambda^{\dot aE}(\nabla_{+\dot a}\hat f_{++})_G\Big].
\end{aligned}\tag{5.4}
$$

## 5.3 The non-abelian equivalence $\bar{\lambda}_{\dot{b}}{}^B \equiv -\frac{1}{2}(\nabla_{+\dot{b}}\mathfrak{c})^B$ and the physical $Q_1$

Physical ghost-number-zero operators use $\bar{\lambda}_{\dot{b}}{}^B$ and $f_{++}{}^A$.

On $\hat{f}_{++}{}_A\bar{\lambda}_{\dot{b}}{}^B$ the relation between $\bar{\lambda}_{\dot{b}}{}^B$ and $(\nabla_{+\dot{b}}\mathfrak{c})^B$ transfers the derivative to the partner (Figure 5.2).

At momenta $p_1,p_2$ and colours $C,E$, $\bar\lambda_{\dot a}$ represents $-\tfrac12\nabla_{+\dot a}\mathfrak c$. Without gluons the derivative acts on either letter.

> **In (d) attach the gluon to a line or quadratic curvature. Their sum is first order in $gV_+$ in both derivatives of (5.15).**

$$
s_1\big(\hat{f}_{++}{}_A\bar{\lambda}_{\dot{b}}{}^B\big)\Big|_{\mathrm{pair}}
  \equiv \frac{g^2}{32\pi^2}\,C^F{}_{AC}C^B{}_{FE}\Big[\tfrac{1}{3}\big(\nabla_{+\dot{b}}\nabla_{+\dot{a}}\mathfrak{c}\big)^C\big(\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^E + \tfrac{2}{3}\big(\nabla_{+\dot{a}}\mathfrak{c}\big)^C\big(\nabla_{+\dot{b}}\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^E\Big], \tag{5.15}
$$

> **Proposition 5.3 (Non-abelian equivalence $\bar{\lambda}_{\dot{b}}{}^B \equiv -\frac{1}{2}(\nabla_{+\dot{b}}\mathfrak{c})^B$ and BMHV diagram check).**

In the four-dimensional BV complex, with $s_0 V_{+\dot{b}}{}^B = -(\nabla_{+\dot{b}}\mathfrak{c})^B - 2\bar{\lambda}_{\dot{b}}{}^B$ (4.12):

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

(1) Covariant derivative versus contracted soldering.

At open colour $B$ and coupling $g$, $\bar{\lambda}_{\dot{b}}{}^B$ represents $-\frac{1}{2}$ times $(\nabla_{+\dot{b}}\mathfrak{c})^B = \partial_{+\dot{b}}\mathfrak{c}^B + g C^B{}_{DE}V_{+\dot{b}}{}^D\mathfrak{c}^E$.

$$
\bar{\lambda}_{\dot{b}}{}^B = -\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B - \tfrac{1}{2}\,s_0 V_{+\dot{b}}{}^B,\qquad
  s_0\Big(\!-\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B\Big) = s_0\big(\bar{\lambda}_{\dot{b}}{}^B\big) = +g C^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E. \tag{5.13}
$$

Inserting (5.13) in (5.3),(5.4) expresses the classes in covariant ghost derivatives modulo $\operatorname{im} s_0$.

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

$$
\begin{aligned}
  s_1'\big(\mathfrak{c}^A\hat{f}_{++}{}_B\big) &\equiv -\frac{g^2}{16\pi^2}\,C^A{}_{FD}C^F{}_{BE}\big(\nabla_{+\dot{a}}\mathfrak{c}\big)^D\big(\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^E,\\
  s_1\big(\hat{f}_{++}{}_A\hat{f}_{++}{}_B\big)\Big|_{\mathrm{pair}} &\equiv \frac{g^2}{16\pi^2}\Big[C^E{}_{AF}C^F{}_{BG}\big(\nabla_{+\dot{a}}\hat{f}_{++}\big)_E\big(\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^G - C^F{}_{AE}C^G{}_{BF}\big(\nabla_{+\dot{a}}\mathfrak{c}\big)^E\big(\nabla_+{}^{\dot{a}}\hat{f}_{++}\big)_G\Big].
  \end{aligned}
$$

For a bosonic $s_0$-covariant coadjoint $J_B$ ($s_0 J_B = +g C^E{}_{BD}\mathfrak{c}^D J_E$, e.g. $J_B = \hat{f}_{++}{}_B$), the Maurer–Cartan term $\frac{1}{2}$ in $s_{\mathrm{BRST}}\mathfrak{c}^B = +\frac{g}{2}C^B{}_{DE}\mathfrak{c}^D\mathfrak{c}^E$ cancels the connection between $J_B$ and $\mathfrak{c}^B$ in $s_0(J_B V_{+\dot{b}}{}^B)$. The derivative transfers by $\mathcal{K}(V_+, J) = V_{+\dot{a}}{}^A\big(\partial_+{}^{\dot{a}}J_A + \frac{g}{2}C^D{}_{AE}V_+{}^{\dot{a}E}J_D\big)$:

$$
J_B\bar{\lambda}_{\dot{b}}{}^B + \tfrac{1}{2}\,J_B\big(\partial_{+\dot{b}}\mathfrak{c}^B\big) = -\tfrac{1}{2}\,s_0\big(J_B V_{+\dot{b}}{}^B\big),\qquad
  s_0\mathcal{K}(V_+, J) = -\big(\partial_{+\dot{a}}\mathfrak{c}^A\big)\big(\partial_+{}^{\dot{a}}J_A\big) - 2\bar{\lambda}_{\dot{a}}{}^A\big(\nabla_+{}^{\dot{a}}J\big)_A. \tag{5.14}
$$

(2) Direct BMHV diagram check on $\hat{f}_{++}{}_A\bar{\lambda}_{\dot{b}}{}^B$.

At $g^2$ the gaugino probes $p_1, p_2$ exclude three-gluon triangles.

Labels $(0),(1),\ldots$ specify independent Fourier fields at each vertex, starting at the composite. Ordered left derivatives select the propagator endpoints. Retain the subscripted external monomial in order. Differentiating incoming $k$ gives $\mathrm i k$.

> **Proposition 5.3 (continued).**

![Figure 5.2(a). Curvature cut and two incoming gauginos.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52a-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{\big(-2\mathrm i\Gamma^m(\hat\partial_m\lambda_{+,A})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

Insert $-2\mathrm i\,\Gamma^m\hat\partial_m\lambda_{+,A}\,\bar\lambda_{\dot b}{}^B$ from (4.13) and $\tfrac g2 C_{GHI}\bar\lambda^G\gamma^M V_M{}^H\lambda^I$ from (3.2). Both Majorana placements absorb $1/2$. Each (5.13) leg contributes $-\mathrm i p_{i,+\dot a}/2$.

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

Use the covariant external gaugino representative.

$$
\bar{\lambda}_{\dot{b}}{}^B = -\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B - \tfrac{1}{2}\,s_0 V_{+\dot{b}}{}^B,\qquad
  s_0\Big(\!-\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B\Big) = s_0\big(\bar{\lambda}_{\dot{b}}{}^B\big) = +g C^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E. \tag{5.13}
$$

$$
\begin{aligned}
l&=\ell+(1-r_1)p_1+(1-r_1-r_2)p_2,\\
\Delta&=r_2 p_1^2+(1-r_1-r_2)(p_1+p_2)^2-\big[(1-r_1)p_1+(1-r_1-r_2)p_2\big]^2.
\end{aligned}
$$

In order $C^F{}_{AC}C^B{}_{FE}$ both gluon polarizations give $-\hat l^2$ from derivative and propagator. Their linear numerators are

$$
\begin{aligned}
\bar V_\mu:\quad &r_1 p_{1,+\dot b}+(r_1+r_2)p_{2,+\dot b},\\
\hat V_m:\quad &\tfrac12(1-r_1-r_2)p_{2,+\dot b}.
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(a)},\,\mathrm{pair}}&\equiv -\frac{\mathrm i g^2}{16\pi^2}C^F{}_{AC}C^B{}_{FE}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\left(\tfrac16 p_{1,+\dot b}+\tfrac5{12}p_{2,+\dot b}\right)\mathfrak c^C(p_1)\mathfrak c^E(p_2).
\end{aligned}
$$

![Figure 5.2(b). Bulk cut on the cubic gaugino insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52b-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{[-\hbar^{-1}\big(-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B)\big)_{(2)}]\,\big(\kappa_{AH}(\partial_{+\dot a}V_+{}^{\dot a H})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}}.
\end{aligned}
$$

Cubic $-\tfrac1{2\hbar}\{S_0,S_0\}_d$ in (3.3) inserts $+\mathrm i g C_{GHI}(\bar\lambda^G\gamma^M\lambda^I)(\bar\xi\gamma_M\lambda^H)/(2\hbar)$ with unit contact. Both outputs carry $p_1,p_2$.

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

In order $C^F{}_{AC}C^B{}_{FE}$ the curvature emits the upper gluon. Shift as in (a) and extract $-\hat l^2$ from both contractions.

$$
\begin{aligned}
M=\mu:\quad &-(1-r_1-r_2)p_{2,+\dot b},\\
M=m:\quad &+\tfrac12(1-r_1-r_2)p_{2,+\dot b},
\end{aligned}
$$

$$
\begin{aligned}
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(b)},\,\mathrm{pair}}&\equiv -\frac{\mathrm i g^2}{16\pi^2}C^F{}_{AC}C^B{}_{FE}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}\left(-\tfrac1{12}p_{2,+\dot b}\right)\mathfrak c^C(p_1)\mathfrak c^E(p_2),\\
\left(\tfrac16,\tfrac5{12}\right)+\left(0,-\tfrac1{12}\right)&=\left(\tfrac16,\tfrac13\right).
\end{aligned}
$$

![Figure 5.2(c). Order-$g$ pole mixing of the unvaried composite.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52c-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times\Big\{\big(\kappa_{AH}(\partial_{+\dot a}V_+{}^{\dot a H})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}}.
\end{aligned}
$$

At incoming $k$ insert $\mathrm i k_{+\dot a}V_+{}^{\dot a}{}_A(k)$ for linear curvature vertex, coupled to (3.2). Shift $l=\ell+x p_1$ leaves $2x(1-x)p_{1,+\dot b}p_{1,+\dot a}\bar\lambda^{\dot a C}(p_1)$ in the pole. Assign $x$ to the returning gaugino.

$$
\begin{aligned}
 \left.\hat f_{++}{}^A\right|_V(p)&=\mathrm i p_{+\dot a}V_+{}^{\dot a A}(p),\qquad
 \left.\hat f_{++}{}^A\right|_{VV}(x)=\tfrac g2 C^A{}_{BC}V_{+\dot a}{}^B V_+{}^{\dot a C}(x),\\
 \left.\hat f_{++}{}^A\right|_{V(p_1)V(p_2)}&=g C^A{}_{BC}V_{+\dot a}{}^B(p_1)V_+{}^{\dot a C}(p_2).
\end{aligned}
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

The returning gaugino fixes the momentum tensor in the pole.

$$
\begin{aligned}
[\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B]_{\text{one loop, pole}}&=\frac{g C_A{}^B{}_C}{16\pi^2\varepsilon}\int_0^1\!2x(1-x)\,\mathrm dx\;p_{1,+\dot b}p_{1,+\dot a}\bar\lambda^{\dot a C}(p_1)\\
&=\frac{g C_A{}^B{}_C}{48\pi^2\varepsilon}\,p_{1,+\dot b}p_{1,+\dot a}\bar\lambda^{\dot a C}(p_1).
\end{aligned}
$$

The opposite-sign subtraction completes covariantly in $\operatorname{im}s_0$ through $\partial_{+\dot b}(\nabla_{+\dot a}\bar\lambda^{\dot a})$.

Operator and bulk triangles give $\frac{1}{6}p_{1,+\dot{b}} + \frac{5}{12}p_{2,+\dot{b}}$ (Figure 5.2(a)) and $-\frac{1}{12}p_{2,+\dot{b}}$ (Figure 5.2(b)). Figure 5.2(c) adds $s_0$-exact $\partial_{+\dot{b}}(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})$ to $[\hat{f}_{++}{}_A\bar{\lambda}_{\dot{b}}{}^B]$.

Including order-$g^3$ boxes and the quadratic-curvature attachment of Figure 5.2(d), modulo $\operatorname{im} s_0$,

![Figure 5.2(d1). Operator cut, gluon on the upper gaugino line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52da-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(-2\mathrm i\Gamma^m(\hat\partial_m\lambda_{+,A})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{V_+{}^F(p_1)_{(1)}\,\bar\lambda^C(p_2)_{(2)}\,\bar\lambda^E(p_3)_{(3)}}.
\end{aligned}
$$

At the curvature cut, insert the cubic vertex on the gaugino line before its first output.

The local $\bar\lambda\bar\lambda V$ coefficient has momentum degree zero. Insert positive radial mass $\Delta$ and average at fixed $l^2$.

The $\hat l^2\bar l^2$ and $(\hat l^2)^2$ terms in the gaugino box carry radial weights $-1/3$ and $-1/6$, respectively, in units of $1/(16\pi^2)$.

In (d1)–(d7) columns multiply $\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}$,$V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E$ in fermion order $C,E$.

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\bar l^2\big(-2,\,3\big)+(\hat l^2)^2\big(0,\,2\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d1)},\,C,E}&=\frac{g^3}{16\pi^2}C_{AFG}C^B{}_{EH}C_C{}^{GH}\, \big(\tfrac{2}{3},\,-\tfrac{4}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d2). Operator cut, gluon on the exchanged gauge line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52d-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\hbar\kappa^{H_{2}J_{2}}g_{M_{2}N_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta V_{N_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta V_{M_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(-2\mathrm i\Gamma^m(\hat\partial_m\lambda_{+,A})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,V_+{}^F(p_2)_{(2)}\,\bar\lambda^E(p_3)_{(3)}}.
\end{aligned}
$$

Contract exchanged-gluon vertex three-gluon momentum tensor with both gaugino currents before angular averaging.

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
\text{contracted numerator}&=\hat l^2\bar l^2\big(-2,\,-1\big)+(\hat l^2)^2\big(0,\,-2\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d2)},\,C,E}&=\frac{g^3}{16\pi^2}C_{ACG}C^B{}_{EH}C_F{}^{GH}\, \big(\tfrac{2}{3},\,\tfrac{2}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d3). Operator cut, gluon on the returning gaugino line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52dc-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{0}J_{0}}\big[(\not\ell) C_d\big]_{\mathcal A_{0}\mathcal B_{0}}}{\ell^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{\big(-2\mathrm i\Gamma^m(\hat\partial_m\lambda_{+,A})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}\,V_+{}^F(p_3)_{(3)}}.
\end{aligned}
$$

Insert the extra gaugino vertex on the returning segment in fermion order $C,E$.

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\bar l^2\big(2,\,-3\big)+(\hat l^2)^2\big(4,\,-4\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d3)},\,C,E}&=\frac{g^3}{16\pi^2}C_{ACG}C^B{}_{FH}C_E{}^{GH}\, \big(-\tfrac{4}{3},\,\tfrac{5}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d4). Bulk cut, gluon on the curvature gauge line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52dd-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\hbar\kappa^{H_{1}J_{1}}g_{M_{1}N_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta V_{N_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta V_{M_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{[-\hbar^{-1}\big(-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B)\big)_{(3)}]\,\big(\kappa_{AH}(\partial_{+\dot a}V_+{}^{\dot a H})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(g C_{ABC}(\partial_M V_N{}^A)V^{MB}V^{NC}\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{V_+{}^F(p_1)_{(1)}\,\bar\lambda^C(p_2)_{(2)}\,\bar\lambda^E(p_3)_{(3)}}.
\end{aligned}
$$

Split the curvature gluon at the cubic vertex. Barred and hat bulk terms have opposite signs.

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\bar l^2\big(0,\,1\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d4)},\,C,E}&=\frac{g^3}{16\pi^2}C_{AFG}C^B{}_{EH}C_C{}^{GH}\, \big(0,\,-\tfrac{1}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d5). Bulk cut, gluon between the two outgoing gauginos.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52de-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{[-\hbar^{-1}\big(-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B)\big)_{(3)}]\,\big(\kappa_{AH}(\partial_{+\dot a}V_+{}^{\dot a H})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(2)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,V_+{}^F(p_2)_{(2)}\,\bar\lambda^E(p_3)_{(3)}}.
\end{aligned}
$$

The curvature gluon meets the vertex emitting $\bar\lambda^C$. Insert external $V_+{}^F$ between this vertex and the bulk vertex emitting $\bar\lambda^E$.

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\bar l^2\big(0,\,1\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d5)},\,C,E}&=\frac{g^3}{16\pi^2}C_{ACG}C^B{}_{EH}C_F{}^{GH}\, \big(0,\,-\tfrac{1}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d6). Bulk cut, gluon on the returning gaugino line.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52df-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(3)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{3}J_{3}}\big[(\not\ell+\not p_1+\not p_2+\not p_3) C_d\big]_{\mathcal A_{3}\mathcal B_{3}}}{(\ell+p_1+p_2+p_3)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{3}}{}^{J_{3}}(\ell+p_1+p_2+p_3)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{3}}{}^{H_{3}}(-\ell-p_1-p_2-p_3)_{(3)}}\\
&\quad\times\Big\{[-\hbar^{-1}\big(-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B)\big)_{(2)}]\,\big(\kappa_{AH}(\partial_{+\dot a}V_+{}^{\dot a H})\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(3)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}\,V_+{}^F(p_3)_{(3)}}.
\end{aligned}
$$

The bulk insertion lies between the vertex emitting $\bar\lambda^C$ and the additional gaugino–gluon vertex, reversing their order from (d5).

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\bar l^2\big(0,\,1\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d6)},\,C,E}&=\frac{g^3}{16\pi^2}C_{ACG}C^B{}_{FH}C_E{}^{GH}\, \big(0,\,-\tfrac{1}{3}\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

![Figure 5.2(d7). Bulk cut, gluon on the nonlinear curvature.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-bmhv-52dg-edges.png)

$$
\begin{aligned}
&[\hbar^1]\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\
&\quad\times \frac{\hbar\kappa^{H_{0}J_{0}}g_{M_{0}N_{0}}}{\ell^2}\frac{\delta_l}{\delta V_{N_{0}}{}^{J_{0}}(\ell)_{(1)}}\frac{\delta_l}{\delta V_{M_{0}}{}^{H_{0}}(-\ell)_{(0)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{1}J_{1}}\big[(\not\ell+\not p_1) C_d\big]_{\mathcal A_{1}\mathcal B_{1}}}{(\ell+p_1)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{1}}{}^{J_{1}}(\ell+p_1)_{(2)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{1}}{}^{H_{1}}(-\ell-p_1)_{(1)}}\\
&\quad\times \frac{\mathrm i\hbar \kappa^{H_{2}J_{2}}\big[(\not\ell+\not p_1+\not p_2) C_d\big]_{\mathcal A_{2}\mathcal B_{2}}}{(\ell+p_1+p_2)^2}\frac{\delta_l}{\delta \lambda_{\mathcal B_{2}}{}^{J_{2}}(\ell+p_1+p_2)_{(0)}}\frac{\delta_l}{\delta \lambda_{\mathcal A_{2}}{}^{H_{2}}(-\ell-p_1-p_2)_{(2)}}\\
&\quad\times\Big\{[-\hbar^{-1}\big(-\tfrac{\mathrm i g}{2}C_{ABC}(\bar\lambda^A\gamma^M\lambda^C)(\bar\xi\gamma_M\lambda^B)\big)_{(2)}]\,\big(\tfrac g2 C_{AFG}V_{+\dot a}{}^F V_+{}^{\dot aG}\bar\lambda_{\dot b}{}^B\big)_{(0)}\\
&\quad\times\big[-\hbar^{-1}\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^M V_M{}^B\lambda^C\big)_{(1)}\big]\\
&\quad\Big\}\Big|_{\bar\lambda^C(p_1)_{(1)}\,\bar\lambda^E(p_2)_{(2)}\,V_+{}^F(p_3)_{(0)}}.
\end{aligned}
$$

Term $g$ of $\hat f_{++}$ emits $V_+{}^F$. Both orientations give half the second contraction.

At quadratic curvature vertex the two gluon assignments agree because colour and dotted-spinor exchange both reverse sign.

$$
\begin{aligned}
 \left.\hat f_{++}{}^A\right|_V(p)&=\mathrm i p_{+\dot a}V_+{}^{\dot a A}(p),\qquad
 \left.\hat f_{++}{}^A\right|_{VV}(x)=\tfrac g2 C^A{}_{BC}V_{+\dot a}{}^B V_+{}^{\dot a C}(x),\\
 \left.\hat f_{++}{}^A\right|_{V(p_1)V(p_2)}&=g C^A{}_{BC}V_{+\dot a}{}^B(p_1)V_+{}^{\dot a C}(p_2).
\end{aligned}
$$

$$
\begin{aligned}
\left.\hat f_{++}{}_A\right|_{VV}&=\tfrac g2 C_{AFG}V_{+\dot a}{}^F V_+{}^{\dot a G},\\
\left.\hat f_{++}{}_A\right|_{V(p_3)V(-\ell)}&=g C_{AFG}V_{+\dot a}{}^F(p_3)V_+{}^{\dot a G}(-\ell).
\end{aligned}
$$

Spinor projection gives the two coefficients

$$
\begin{aligned}
\text{contracted numerator}&=\hat l^2\big(0,\,-2\big),\\
s_1(\hat f_{++}{}_A\bar\lambda_{\dot b}{}^B)\big|_{\mathrm{(d7)},\,C,E}&=\frac{g^3}{16\pi^2}C_{AFG}C^B{}_{EH}C_C{}^{GH}\, \big(0,\,1\big)\begin{pmatrix}\bar\lambda_{\dot b}{}^C V_{+\dot a}{}^F\bar\lambda^{\dot a E}\\
V_{+\dot a}{}^F\bar\lambda^{\dot a C}\bar\lambda_{\dot b}{}^E\end{pmatrix}.
\end{aligned}
$$

$$
\begin{aligned}
\begin{pmatrix}\mathrm a\\\mathrm b\end{pmatrix}_{g^2,\,\mathrm{pair}}&\equiv\frac{g^2}{16\pi^2}C^F{}_{AC}C^B{}_{FE}\left[\begin{pmatrix}1/6\\0\end{pmatrix}(\partial_{+\dot b}\partial_{+\dot a}\mathfrak c^C)(\partial_+{}^{\dot a}\mathfrak c^E)+\begin{pmatrix}5/12\\-1/12\end{pmatrix}(\partial_{+\dot a}\mathfrak c^C)(\partial_{+\dot b}\partial_+{}^{\dot a}\mathfrak c^E)\right],\\\big(\tfrac16,\tfrac5{12}\big)+\big(0,-\tfrac1{12}\big)&=\big(\tfrac16,\tfrac13\big),\qquad [\partial_{+\dot b}(\nabla_{+\dot a}\bar\lambda^{\dot a})]=0\quad\text{in cohomology}.
\end{aligned}
$$

The gluon terms covariantize the gaugino derivative.

$$
s_1\big(\hat{f}_{++}{}_A\bar{\lambda}_{\dot{b}}{}^B\big)\Big|_{\mathrm{pair}}
  \equiv \frac{g^2}{32\pi^2}\,C^F{}_{AC}C^B{}_{FE}\Big[\tfrac{1}{3}\big(\nabla_{+\dot{b}}\nabla_{+\dot{a}}\mathfrak{c}\big)^C\big(\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^E + \tfrac{2}{3}\big(\nabla_{+\dot{a}}\mathfrak{c}\big)^C\big(\nabla_{+\dot{b}}\nabla_+{}^{\dot{a}}\mathfrak{c}\big)^E\Big], \tag{5.15}
$$

which equals \(-\frac{1}{2}s_1\big[\hat{f}_{++}{}_A(\nabla_{+\dot{b}}\mathfrak{c})^B\big]\) identically.



Operator and bulk insertions give $(1/6,\,5/12-1/12)=(1/6,\,1/3)$ on the gauginos. The ordinary bubble differentiates their equation of motion.

> **Proof.**

(1) $s_{\mathrm{BRST}}(\nabla_{+\dot{b}}\mathfrak{c})^B = -s_{\mathrm{BRST}}^2V_{+\dot{b}}{}^B = 0$,$Q_-(\nabla_{+\dot{b}}\mathfrak{c})^B = -2gC^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E$ give the second equation of (5.13). Solving the last of (4.12) for $\bar{\lambda}_{\dot{b}}{}^B$ gives the first.

$$
\bar{\lambda}_{\dot{b}}{}^B = -\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B - \tfrac{1}{2}\,s_0 V_{+\dot{b}}{}^B,\qquad
  s_0\Big(\!-\tfrac{1}{2}\big(\nabla_{+\dot{b}}\mathfrak{c}\big)^B\Big) = s_0\big(\bar{\lambda}_{\dot{b}}{}^B\big) = +g C^B{}_{DE}\mathfrak{c}^D\bar{\lambda}_{\dot{b}}{}^E. \tag{5.13}
$$

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

Multiplying by $J_B$ cancels the $s_0(J_BV_{+\dot{b}}{}^B)$ connections, giving (5.14). For $\mathcal{K}(V_+, J)$, Jacobi cancels $(\partial_+\mathfrak{c})V_+J$ against $g^2\mathfrak{c} V_+V_+J$.

$$
J_B\bar{\lambda}_{\dot{b}}{}^B + \tfrac{1}{2}\,J_B\big(\partial_{+\dot{b}}\mathfrak{c}^B\big) = -\tfrac{1}{2}\,s_0\big(J_B V_{+\dot{b}}{}^B\big),\qquad
  s_0\mathcal{K}(V_+, J) = -\big(\partial_{+\dot{a}}\mathfrak{c}^A\big)\big(\partial_+{}^{\dot{a}}J_A\big) - 2\bar{\lambda}_{\dot{a}}{}^A\big(\nabla_+{}^{\dot{a}}J\big)_A. \tag{5.14}
$$

Inserting $\bar{\lambda} = -\frac{1}{2}\nabla_+\mathfrak{c}$ into (5.3) and (5.4) gives the displayed classes.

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

(2) Integrating Figure 5.2(a) and panel (b) by (5.7), then applying $\bar{\lambda}_{\dot{a}}{}^C(p) \mapsto -\frac{\mathrm{i}}{2}p_{+\dot{a}}\mathfrak{c}^C(p)$, gives the sum $\frac{1}{6}(p_{1,+\dot{b}} + 2p_{2,+\dot{b}})(-p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}})$.

Ratio $\frac{1}{3}:\frac{2}{3}$ equals bilocal ratio $\int_{R_1}r_1\,\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{6}$ to $\int_{R_1}(r_1 + r_2)\,\mathrm{d} r_1\,\mathrm{d} r_2 = \frac{1}{3}$ (Theorem 5.5). Order-$g^3$ attachments covariantize both derivatives (Theorem 5.1).

## 5.4 Elementary non-BPS letters

The remaining inputs are $V_{-\dot a}{}^A,\lambda_\pm{}^A,D^A$, their elementary descendants, and products with one ghost.

On $\lambda_+{}^A$ the counterterm cancels the antifield bubble. Nilpotence fixes the box on non-$s_0$-closed $\mathfrak{c}^A\lambda_+{}^B$.

> **One-loop variations of the elementary non-BPS fields.**

In BMHV dimensional regularization at $\hbar\,\delta S_1 = \delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}$ and $(\mathcal{O})_1 = 0$:

Single letters.

Every elementary non-BPS letter and classical $s_0$-descendant, including $(\nabla_{-\dot{a}}\mathfrak{c})^A = -s_0 V_{-\dot{a}}{}^A$, has zero one-loop variation across all fields and antifields.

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

Ghost-paired inputs.

On ghost-paired composites, $s_1(\mathfrak{c}^A V_{-\dot{b}}{}^B)$, $s_1(\mathfrak{c}^A(\nabla_{-\dot{b}}\mathfrak{c})^B)$ and $s_1(\mathfrak{c}^A\lambda_-{}^B)$ vanish.

On non-$s_0$-closed $\mathfrak{c}^A\lambda_+{}^B$, the $\mathcal{O}(\xi^2)$ box from $S_{\lambda\mathfrak{c}'}$ and $\tfrac12\{S_0,S_0\}_d$ gives at $g^2$

$$
s_1\big(\mathfrak{c}^A\lambda_+{}^B\big) = -\frac{\mathrm{i} g^2}{32\pi^2}\,C^A{}_{DG}\kappa^{GH}C^B{}_{CH}\,\bar{\lambda}^{\dot{a}C} V_{-\dot{a}}{}^D. \tag{5.30}
$$

> **Proof.**

Lemma 4.3(b) gives $\{S_0,\Phi\}_d=s_0\Phi$,$V_{-\dot a}{}^A$. For $D^A$ external gaugino projection kills the evanescent term. Internal the $D^\ddagger_A$ vertex retains one projection.

$$
\begin{aligned}
 \{S_0,D^A\}_d-s_0D^A
 &=\bar\xi^{\mathcal A}(\gamma_5\hat\gamma^m)_{\mathcal A}{}^{\mathcal B}
       (\hat\nabla_m\lambda)_{\mathcal B}{}^A\\
 &=\xi_\alpha C^{\alpha\beta}
 s_{0,\hat\alpha}(\hat C\Gamma^m)^{\hat\alpha\hat\beta}
       (\hat\nabla_m\lambda)_{(\beta,\hat\beta)}{}^A,\\
 \left.(\{S_0,D^A\}_d-s_0D^A)\right|_{\lambda_{(\beta,\hat\beta)}{}^A
 =\lambda_\beta{}^A s_{0,\hat\beta}}&=0,\\
 s_{0,\hat\alpha}(\hat C\Gamma^m\Gamma^n)^{\hat\alpha\hat\beta}s_{0,\hat\beta}
 &=\hat g^{mn}s_{0,\hat\alpha}\hat C^{\hat\alpha\hat\beta}s_{0,\hat\beta}
 +s_{0,\hat\alpha}(\hat C\Gamma^{[m}\Gamma^{n]})^{\hat\alpha\hat\beta}s_{0,\hat\beta}
 =\hat g^{mn}.
\end{aligned}
$$

For $V_{-\dot{a}}{}^A$,$\lambda_-{}^A$,$D^A$ the one-loop terms $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,\Phi$,$\{\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}, \Phi\}$ vanish. $S_V$ starts at valence two and $((\gamma_5\xi_0)_\alpha\lambda^{\ddagger\alpha})^2 = (\lambda^{\ddagger +})^2$ brackets only with $\lambda_+$.

On $\lambda_+{}^A$ the $\mathcal{O}(\xi^2)$ antifield bubble (3.10) gives $-\alpha_{\mathfrak g}\kappa^{AB}\lambda^{\ddagger +}{}_B$, cancelled by finite counterterm contribution $+\alpha_{\mathfrak g}\kappa^{AB}\lambda^{\ddagger +}{}_B$.

$$
\begin{aligned}
\lim_{\varepsilon\to0}\left.\tfrac12\{S_0,S_0\}_d\right|_{\mathrm{1\text{-}loop},\,\Phi^\ddagger\ne0}
=-\hbar \alpha_{\mathfrak g}\int\!\mathrm d^4x\,
\big((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A\big)
\Big[\bar\xi\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^A
+(\bar\xi\bar\gamma^\mu\xi)(\nabla_\mu D^\ddagger)^A\Big].
\end{aligned}\tag{3.10}
$$

Ghost number kills $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,(\mathfrak{c}\Phi)$ at $\mathcal{O}(\xi)$, chirality the box of $S_{\lambda\mathfrak{c}'}$,$\tfrac12\{S_0,S_0\}_d$ on $\mathfrak{c}^AV_{-\dot{b}}{}^B$,$\mathfrak{c}^A\lambda_-{}^B$. Both orientations on $\mathfrak{c}^A\lambda_+{}^B$ give (5.30).

$$
s_1\big(\mathfrak{c}^A\lambda_+{}^B\big) = -\frac{\mathrm{i} g^2}{32\pi^2}\,C^A{}_{DG}\kappa^{GH}C^B{}_{CH}\,\bar{\lambda}^{\dot{a}C} V_{-\dot{a}}{}^D. \tag{5.30}
$$

$$
s_1\big((\nabla_{-\dot a}\mathfrak c)^A\big)=-s_1(s_0 V_{-\dot a}{}^A)=s_0(s_1 V_{-\dot a}{}^A)=0.
$$
