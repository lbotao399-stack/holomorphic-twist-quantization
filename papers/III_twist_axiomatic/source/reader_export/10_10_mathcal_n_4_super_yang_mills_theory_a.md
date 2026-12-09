# 10 $\mathcal{N}=4$ super Yang–Mills theory at one loop

In $\mathcal{N}=1$ the coefficient of $\operatorname{tr}_\mathcal{R}(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$ in $Q_1$ on $\bar{\phi}_I\hat{\psi}_+{}^I$ is the Konishi anomaly [51, Proposition 5.2, 2.12].

For superconformal primary $\mathcal{O}$ of dimension $\Delta_{\mathcal{O}}$, $\{Q, S\} = D + M + R$ and radial adjunction $Q(\xi)^\dagger = -S(\bar{\xi})$ [13] give

$$
\big\|Q(\xi)\mathcal{O}\big\|^2 = (\xi,\bar{\xi})\,\big(\Delta_{\mathcal{O}} - \Delta_{\mathrm{BPS}}(\xi,\mathcal{O})\big)\,\|\mathcal{O}\|^2, \tag{10.1}
$$

Spin and $R$-charges fix $\Delta_{\mathrm{BPS}}$. A classically BPS primary lifts at one loop iff $\gamma$ is nonzero.

Corollary 4.3 gives all-order Poincaré supersymmetry in $\mathcal{N}=4$ with $\mathfrak{g} = \mathfrak{su}(N)$ [48, 44].

The $\mathfrak{psl}(4|4)$ generators are translations $P_b$, conformal boosts $K_b$, rotations $M_\omega$, dilatations $\Delta$ ($= 2x^\mu\partial_\mu$) and $\mathfrak{sl}(4)_R$ generators $R_r$. For $W\cong\mathbb{C}^4$, $\xi\in\Sigma = S_+\otimes W\oplus S_-\otimes W^*$ and $\eta\in\Sigma^* = S_+\otimes W^*\oplus S_-\otimes W$ label $Q(\xi)$ and $S(\eta)$,

$$
\begin{gathered}
[\Delta,\xi] = -\xi,\qquad [\Delta,\eta] = +\eta,\qquad [\xi_1,\xi_2] = P_{\Gamma(\xi_1,\xi_2)},\\
[\xi,\eta] = \tfrac{1}{2}(\xi,\eta)\,\Delta + M_{\xi\eta} + R_{\xi\eta},\qquad [K_b,P_{b'}] = (b,b')\,\Delta - 2M_{b\wedge b'}.
\end{gathered} \tag{10.2}
$$

With constant ghosts $c^x$, $S + S^{(1)} + S^{(2)}$ satisfies the $Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}}$ master equation. Reduced action $S$ [20] has closure term $S^{(2)}$. In Feynman gauge local $\hbar F_1$ gives one-loop equivariance $\hat{s} = s_{\mathrm{ext}} + \hbar s_1 + \mathcal{O}(\hbar^2)$, $\hat{s}_L(\mathcal{O}_R[L]) = (\hat{s}\,\mathcal{O})_R[L]$ [S.10.1].

> **Definition 10.1** (One-loop superconformal components).

For local $\mathcal{O}$ expand $\hat{s}\,\mathcal{O} = \hat{s}^{(0)}\mathcal{O} + \sum_{\substack{x\\\mathrm{basis\ of\ }\mathfrak{psl}(4|4)}} c^x\,X_\hbar(x)\,\mathcal{O} + \mathcal{O}(c^2)$.

Here $X_\hbar(x) = X_0(x) + \hbar X_1(x) + \mathcal{O}(\hbar^2)$, $\hat{s}^{(0)}$ is renormalized BRST and $X_0(x)$ the classical action.

Write $Q_\hbar(\xi) := X_\hbar(\xi),\ S_\hbar(\eta) := X_\hbar(\eta)$, with order-$\hbar$ components $Q_1, S_1$, and $D_1 := X_1(\Delta),\ K_1(b) := X_1(K_b)$.

For one-loop anomalous dimension $\gamma$, $D_1 = 2\gamma$.

The cutoff, gauge fixing and $F_1$ imply $X_1(P_b) = X_1(M_\omega) = X_1(R_r) = 0$.

On dimension-graded classical BRST cohomology $\mathbb{V} = \bigoplus_w\mathbb{V}_w$ at the origin set $\rho_\hbar(x) := -X_\hbar(x) = \rho_0(x) + \hbar\rho_1(x)$.

Coupling rigidity requires $S - S^{(2)}$ and hypercharge $G_B$ to span dimension-four, degree-zero local $s_{\mathrm{ext}}$-cohomology. Outer derivation $B$ has eigenvalues $+1$ on $S_\pm\otimes W$, $-1$ on $S_\pm\otimes W^*$ and $0$ on even generators.

> **Proposition 10.2** (What the one-loop components determine).

Take a one-loop equivariant $S_{\mathrm{int}}[L]$ with $X_1(P_b) = X_1(M_\omega) = X_1(R_r) = 0$.

(1) Algebra.

$\rho_\hbar$ is a representation of $\mathfrak{psl}(4|4)$ on $\mathbb{V}\otimes\mathbb{C}[\hbar]/(\hbar^2)$.

For $\xi,\xi'\in\Sigma$, $\eta\in\Sigma^*$, $b,b'\in\mathbb{C}^4$,

$$
\begin{gathered}
  \{Q_1(\xi), S_0(\eta)\} + \{Q_0(\xi), S_1(\eta)\} = -\tfrac{1}{2}(\xi,\eta)\,D_1,\qquad
  \{Q_1(\xi), Q_0(\xi')\} + \{Q_0(\xi), Q_1(\xi')\} = 0,\\
  [K_1(b), P_0(b')] = -(b,b')\,D_1,\qquad [D_1, Q_0(\xi)] = [D_1, S_0(\eta)] = 0.
  \end{gathered} \tag{10.3}
$$

(2) Scheme changes.

Under coupling rigidity, finite counterterms, order-$\hbar$ field changes, closed $F_1$ shifts and regulator changes send $\rho_1$ to $\rho_1 + [\rho_0, e] - a\,\rho_0\circ B$ for weight-preserving $e\in\operatorname{End}(\mathbb{V})$ and $a\in\mathbb{C}$. This includes QME-restored heat kernels and dimensional reduction.

Thus $D_1$ and all its eigenpairs on $\mathbb{V}_w$ are invariant.

(3) Lifting.

For $c_0\in\mathbb{V}_{w_0}$ satisfying $D_1c_0 = 2\gamma\,c_0$, $S_0(\eta)c_0 = S_1(\eta)c_0 = 0$, one has $S_0(\eta)\,Q_1(\xi)\,c_0 + S_1(\eta)\,Q_0(\xi)\,c_0 = -\gamma\,(\xi,\eta)\,c_0$. With $Q_0(\xi)c_0 = 0$ and $\gamma(\xi,\eta)\neq 0$ this implies $Q_1(\xi)c_0\neq 0$.

(4) Protection.

For a simple $\rho_0$-direct summand $\mathbb{M}\subset\mathbb{V}$ generated in lowest dimension, let $\rho_1^{\mathbb{M}}$ denote the $\mathbb{M}\to\mathbb{M}$ block of $\rho_1$.

If $D_1|_{\mathbb{M}} = 0$, then $\rho_1^{\mathbb{M}} = [\rho_0, e_{\mathbb{M}}]$ for weight-preserving $e_{\mathbb{M}}$. One finite counterterm removes the one-loop components on $\mathbb{M}$.

> *Proof sketch.*

(1) At ghost arity two $\hat{s}^2 = 0$ gives $[X_\hbar(x), X_\hbar(y)\} = -X_\hbar([x,y])$ on $\mathbb{V}$ with sign from $[\Delta,\xi] = -\xi$. Its $\hbar$-coefficient gives the $\rho_1$ cocycle in (10.2).

$$
\begin{gathered}
[\Delta,\xi] = -\xi,\qquad [\Delta,\eta] = +\eta,\qquad [\xi_1,\xi_2] = P_{\Gamma(\xi_1,\xi_2)},\\
[\xi,\eta] = \tfrac{1}{2}(\xi,\eta)\,\Delta + M_{\xi\eta} + R_{\xi\eta},\qquad [K_b,P_{b'}] = (b,b')\,\Delta - 2M_{b\wedge b'}.
\end{gathered} \tag{10.2}
$$

(2) Proposition 2.9 gives canonical transformations. Rigidity reduces the counterterm to $s_{\mathrm{ext}}\varphi + a_g(S - S^{(2)}) + a\,G_B$.

(3) Evaluate (1) on $c_0$.

(4) Apply Whitehead’s first lemma and Poincaré–Birkhoff–Witt.

Proof in §S.10.2.

> For the norm (10.1) with $Q^\dagger = S$ use $\langle\mathcal{O}_1,\mathcal{O}_2\rangle := \lim_{L\to\infty}\mathcal{C}_L(\mathcal{O}_1,\mathcal{O}_2)|_{\Phi=0}$ at disjoint supports. The two-source coefficient $\mathcal{C}_L$ is $-\hbar^{-1}$ times the connected correlator.

$$
\big\|Q(\xi)\mathcal{O}\big\|^2 = (\xi,\bar{\xi})\,\big(\Delta_{\mathcal{O}} - \Delta_{\mathrm{BPS}}(\xi,\mathcal{O})\big)\,\|\mathcal{O}\|^2, \tag{10.1}
$$

> **Proposition 10.3** (Two-point Ward identity).

Assume one-loop equivariant $S_{\mathrm{int}}[L]$ and disjoint gauge-invariant ghost-number-zero insertions $\mathcal{O}_1$, $\mathcal{O}_2$ obeying $\hat{s}^{(0)}\mathcal{O}_a = \mathcal{O}(\hbar^2)$.

Along $Y$ suppose $\mathcal{O}_{a,R}[L]$, $(\hat{s}\mathcal{O}_a)_R[L]$, $\mathcal{C}_L(\mathcal{O}_1,\mathcal{O}_2)$ converge in ghost arity one as $L\to\infty$.

$$
\big\langle X_\hbar(Y)\mathcal{O}_1,\,\mathcal{O}_2\big\rangle + (-1)^{|Y||\mathcal{O}_1|}\big\langle\mathcal{O}_1,\,X_\hbar(Y)\mathcal{O}_2\big\rangle = \mathcal{O}(\hbar^2). \tag{10.4}
$$

> *Proof sketch.*

At separation $d$ the cutoff-$\varepsilon$ defect of $J_1J_2$ has order $\mathrm{e}^{-d^2/(8\varepsilon)}$. At $L$, $\Phi = 0$ and $Y$-arity one, adjoint linear terms vanish. Now $K_L\to 0$ as $L\to\infty$ gives the identity.

Proof in §S.10.3.

The limit exists along $P_b$, $M_\omega$, $R_r$, $\Delta$, $Q(\xi)$ and $S(\eta)$. Along $K_b$ there is $\log L$ growth.

Reflection compatibility gives $Q^\dagger = S$ except along $K_b$ [10.3]. Radial $S_1 = -Q_1^{\mathrm{adj}} + [S_0, \mathrm{Gram}_0^{-1}\mathrm{Gram}_1]$ and $D_1 = D_1^{\mathrm{adj}} + [D_0, \mathrm{Gram}_0^{-1}\mathrm{Gram}_1]$ were checked on twist-two families only [S.10.4].

Finite-scale $K_b$, longer operators and two loops remain open.

For Konishi $\mathcal{K} := \kappa_{AB}\phi_m{}^A\phi_m{}^B$ and half-BPS $\mathcal{O}_Y := Y^{mn}\kappa_{AB}\phi_m{}^A\phi_n{}^B$, $D_1\mathcal{O}_Y = 0$ and $D_1\mathcal{K} = 2\gamma_{\mathcal{K}}\mathcal{K}$ with $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$ [43]. For $\xi = u_+\otimes w$ and $\xi' = u_-\otimes w$ the one-loop graphs give

$$
\big[Q_1(\xi)\,Q_0(\xi')\mathcal{K}\big] = \frac{\gamma_{\mathcal{K}}}{2}\,\big[B_V\big],\qquad B_V = \kappa_{AB}\,Q_0(\xi)V_\mu{}^A\,Q_0(\xi')V^{\mu B},\qquad \big[Q_1(\xi)\,Q_0(\xi')\mathcal{O}_Y\big] = 0, \tag{10.5}
$$

> **Dimensional-reduction triangle for (10.5).**

![The scalar carries $q$ to the Yukawa vertex. Gauginos through the Fierz vertex carry $q-p_1$ and $q-p_1-p_2$. Both ghosts have zero momentum.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-fierz.png)

The insertion is $Q_0(\xi')\mathcal K=2\phi_m{}^A(\xi'{}^{\mathsf T}\bar\sigma_m\lambda^A)$ and the local Fierz vertex is Paper I, (7.4).

$$
\mathcal F(\xi)=\tfrac12g C_{ABC}\int\mathrm d^dx\,(\lambda^A\bar\sigma^M\lambda^C)(\xi^{\mathsf T}\bar\sigma_M\lambda^B).
$$

For nonexceptional momenta the gaugino numerators give the common $(4-d)^{-1}$ coefficient in $R$.

$$
\begin{aligned}
&\lim_{d\to4}(4-d)\int\frac{\mathrm d^d q}{(2\pi)^d}\frac{(q-p_1-p_2)^\rho(q-p_1)^\sigma}{q^2(q-p_1)^2(q-p_1-p_2)^2}\\
&=\left.\frac{g^{\rho\sigma}}{d}\frac{2}{(4\pi)^2}\right|_{d=4}=\frac{g^{\rho\sigma}}{32\pi^2}.
\end{aligned}
$$

$$
Q_1(\xi)Q_0(\xi')\mathcal K=\left.\partial_dR[\mathcal F(\xi)\,Q_0(\xi')\mathcal K]\right|_{d=4}.
$$

Continue the four-dimensional $\mathcal K$. The Yukawa vertex emits $\lambda^A(p_1)$, the Fierz vertex $\lambda^B(p_2)$. The three placements are Paper I, (7.8).

$$
\begin{aligned}
&\frac{g^2N}{32\pi^2}\,\kappa_{AB}\,\delta^{mn}\,g_{\rho\sigma}\\
&\quad\times\left\{\begin{aligned}
\mathrm{(i)}\;&[\xi'{}^{\mathsf T}\bar\sigma_n\sigma^\rho\bar\sigma^M\sigma^\sigma\bar\sigma_m\lambda^A(p_1)] [\xi^{\mathsf T}\bar\sigma_M\lambda^B(p_2)],\\
\mathrm{(ii)}\;&[\xi'{}^{\mathsf T}\bar\sigma_n\sigma^\rho\bar\sigma^M\lambda^B(p_2)] [\xi^{\mathsf T}\bar\sigma_M\sigma^\sigma\bar\sigma_m\lambda^A(p_1)],\\
\mathrm{(iii)}\;&[\xi'{}^{\mathsf T}\bar\sigma_n\sigma^\rho\bar\sigma_M\xi] [(\lambda^B(p_2))^{\mathsf T}\bar\sigma^M\sigma^\sigma\bar\sigma_m\lambda^A(p_1)].
\end{aligned}\right.
\end{aligned}
$$

At $d=4$ the first two placements cancel and the third vanishes. The Ward identity leaves $-\lim_{d\to4}(R(d)-R(4))/(4-d)=\partial_dR(4)$. The six-scalar trace selects $B_V$ for the ghosts in (10.5).

$$
\begin{aligned}
\big[Q_1(\xi)Q_0(\xi')\mathcal K\big]&=6\frac{g^2N}{16\pi^2}[B_V]=\frac{3g^2N}{8\pi^2}[B_V]=\frac{\gamma_{\mathcal K}}{2}[B_V],\\
\operatorname{tr}Y=0\quad&\Longrightarrow\quad\big[Q_1(\xi)Q_0(\xi')\mathcal O_Y\big]=0.
\end{aligned}
$$

modulo $(s^{(0)}_{\mathrm{ext}} + Q_0(\xi))$-exact terms and coboundaries (Proposition 10.2(2)). The protected module is $\mathbf{20}'$.

Twist-two spectra $\frac{g^2N}{\pi^2}h(j)$ reproduce Minahan–Zarembo [48]. Equation (10.3) holds on the tested families (data).

On chiral bilinears with square-zero $\xi\in S_+\otimes W$, $d_1$ agrees with [11] up to $\hbar$ normalization.
