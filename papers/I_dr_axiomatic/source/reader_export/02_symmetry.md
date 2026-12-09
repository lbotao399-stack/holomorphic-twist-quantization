# 2 Symmetries after quantization: Ward identities and the quantum master equation

Renormalized Ward identities define quantum symmetry.

The BV master equation fixes $s_1, \dots, s_n$.

For scale and chiral $\mathrm{U}(1)_R$ symmetry see §§2.5–2.6.

## 2.1 Tree-level breakdown of the naive supersymmetry Ward identity

Use flat $\mathbb{R}^4$ with $g_{\mu\nu} = \delta_{\mu\nu}$ (Appendix A; [25]).

Classical supersymmetry requires $\delta_{\mathrm{susy}}\langle\mathcal{O}_1(x_1)\cdots\mathcal{O}_m(x_m)\rangle = 0$ at each insertion.

Gauge fixing violates this at \(g = 0\) in every \(O(4)\)-covariant gauge.

Take Majorana gaugino $\lambda_\alpha{}^A = (\lambda_a{}^A, \bar{\lambda}^{\dot{a}A})_\alpha$ ($\alpha \in \{1,2,3,4\}$), charge conjugation $C^{\alpha\beta}$, $C_{\alpha\beta} = -C^{\alpha\beta}$, and row $\bar{\lambda}^{\alpha A} := \lambda_\beta{}^A C^{\beta\alpha}$ in pure $\mathcal{N}=1$ SYM.

Appendix A gives the Dirac matrices \((\gamma^\mu)_\alpha{}^\beta\), chirality \((\gamma_5)_\alpha{}^\beta = \operatorname{diag}(\mathbf{1}_2, -\mathbf{1}_2)_\alpha{}^\beta\) and generator \(S^{\mu\nu} := -\frac{\mathrm{i}}{4}[\gamma^\mu, \gamma^\nu]_-\).

Gauge fixing \(+\frac{1}{2}\kappa_{AB}(\partial^\mu V_\mu{}^A)(\partial^\nu V_\nu{}^B)\), auxiliary term \(-\frac{1}{2}\kappa_{AB}D^AD^B\), Fourier convention \(\Phi(x) = \int\frac{\mathrm{d}^4p}{(2\pi)^4}\mathrm{e}^{\mathrm{i} p\cdot x}\Phi(p)\), ghost \(\mathfrak{c}^A\) and antighost \(\mathfrak{c}'_A\) give

$$
\begin{gathered}
\big\langle V_\mu{}^A(p)\,V_\nu{}^B(-p)\big\rangle_0 = \frac{\hbar\kappa^{AB}g_{\mu\nu}}{p^2},\qquad
\big\langle\lambda_\beta{}^A(p)\,\lambda_\sigma{}^B(-p)\big\rangle_0 = -\frac{\mathrm{i}\hbar\kappa^{AB}\not{p}{}_\beta{}^\gamma C_{\gamma\sigma}}{p^2},\\
\big\langle\mathfrak{c}^A(p)\,\mathfrak{c}'_C(-p)\big\rangle_0 = \frac{\hbar\delta^A{}_C}{p^2},\qquad
\big\langle V_\mu{}^A(p)\,D^B(-p)\big\rangle_0 = 0.
\end{gathered} \tag{2.1}
$$

For constant commuting $\xi_\delta$ with $\bar{\xi}^\alpha := \xi_\delta C^{\delta\alpha}$,

$$
Q_\xi V_\mu{}^A = -\mathrm{i}\bar{\xi}^\alpha(\gamma_\mu)_\alpha{}^\beta\lambda_\beta{}^A,\qquad
Q_\xi\lambda_\sigma{}^B = -(S^{\rho\tau})_\sigma{}^\delta\xi_\delta\,f_{\rho\tau}{}^B + (\gamma_5)_\sigma{}^\delta\xi_\delta\,D^B, \tag{2.2}
$$

$$
Q_\xi D^A=\bar\xi^\alpha(\gamma_5\gamma^\mu)_\alpha{}^\beta(\nabla_\mu\lambda_\beta)^A.
$$

$f_{\rho\tau}{}^B$ is the field strength of Appendix A.

> **Off-shell closure on the vector multiplet**

Charge-conjugation antisymmetry gives $\bar\xi\xi=\bar\xi\gamma_5\xi=\bar\xi\gamma_\mu\gamma_5\xi=0$ for commuting $\xi$.

$$
\begin{aligned}
Q_\xi^2 V_\mu{}^A
&=\tfrac14\bar\xi\gamma_\mu[\gamma^\rho,\gamma^\tau]\xi\, f_{\rho\tau}{}^A
-\mathrm i\bar\xi\gamma_\mu\gamma_5\xi\,D^A\\
&=(\bar\xi\gamma^\nu\xi) f_{\mu\nu}{}^A .
\end{aligned}
$$

Project $\xi\bar\xi$ onto $\gamma^\nu$ and $S^{\mu\nu}$ using Clifford completeness.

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
Q_\xi^2D^A={}&-\bar\xi\gamma_5\gamma^\rho S^{\mu\nu}\xi\,(\nabla_\rho f_{\mu\nu})^A
 -(\bar\xi\gamma^\rho\xi)(\nabla_\rho D)^A\\
&-\mathrm ig C^A{}_{BC}(\bar\xi\gamma_\rho\lambda^B)(\bar\xi\gamma_5\gamma^\rho\lambda^C)
=-(\bar\xi\gamma^\rho\xi)(\nabla_\rho D)^A .
\end{aligned}
$$

Bianchi gives $\nabla_{[\rho}f_{\mu\nu]}=0$. Weyl completeness (Appendix A) symmetrized in colour gives $(\bar\xi\gamma_\mu)^{(\alpha}(\bar\xi\gamma_5\gamma^\mu)^{\beta)}=0$.

$$
(\sigma^\mu)_{a\dot{a}}(\bar{\sigma}_\mu)^{\dot{b}b} = -2\delta_a{}^b\delta_{\dot{a}}{}^{\dot{b}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\varepsilon_{ab}\varepsilon_{\dot{a}\dot{b}}. \tag{A.5}
$$

> **Figure 2.1 (a)**

![Figure 2.1 (a). Gluon variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-tree-a-physical.png)

Insert $Q_\xi V_\mu^A=-\mathrm i\bar\xi^\alpha(\gamma_\mu)_\alpha{}^\beta\lambda_\beta^A$ on the $V_\mu^A(p)$–$\lambda_\sigma^B(-p)$ correlator with $\xi(0)$.

$$
\begin{aligned}\langle(Q_\xi V_\mu^A)(p)\lambda_\sigma^B(-p)\rangle_0&=(-\mathrm i)\bar\xi^\alpha(\gamma_\mu)_\alpha{}^\beta\frac{-\mathrm i\hbar\kappa^{AB}(\not p)_\beta{}^\gamma C_{\gamma\sigma}}{p^2},\\C\gamma_\mu C^{-1}&=-\gamma_\mu^{\mathsf T},\qquad C\not p C^{-1}=-(\not p)^{\mathsf T},\\\langle(Q_\xi V_\mu^A)(p)\lambda_\sigma^B(-p)\rangle_0&=-\frac{\hbar\kappa^{AB}}{p^2}(\not p\gamma_\mu\xi)_\sigma.\end{aligned}
$$

> **Figure 2.1 (b)**

![Figure 2.1 (b). Gaugino variation.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-tree-b-physical.png)

At $\xi(0)$ insert $Q_\xi\lambda^B$ with incoming $-p$ opposite the probe $V_\mu^A(p)$.

$$
\begin{aligned}(Q_\xi\lambda^B)(-p)\big|_{g=0}&=2\mathrm i p_\rho S^{\rho\tau}\xi V_\tau^B(-p)+\gamma_5\xi D^B(-p),\\\langle V_\mu^A(p)D^B(-p)\rangle_0&=0,\qquad \langle V_\mu^A(p)V_\tau^B(-p)\rangle_0=\hbar\kappa^{AB}g_{\mu\tau}/p^2,\\\langle V_\mu^A(p)(Q_\xi\lambda_\sigma^B)(-p)\rangle_0&=\frac{\hbar\kappa^{AB}}{2p^2}\big([\not p,\gamma_\mu]\xi\big)_\sigma.\end{aligned}
$$

> **Figure 2.1 (c)**

![Figure 2.1 (c). Gauge-fixing ghost–gaugino mixing.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-tree-c-physical.png)

Contract $-\partial_\mu\mathfrak c^A(p)$ with the antighost of $S_{\lambda\mathfrak c'}$ and the gaugino with $\lambda_\sigma^B(-p)$. Antighost-first order gives $-\hbar^{-1}\delta^C{}_{C^\prime}\xi_\delta C^{\delta\alpha}(\not p)_\alpha{}^\beta$.

$$
\begin{aligned}\langle(-\partial_\mu\mathfrak c^A)(p)\lambda_\sigma^B(-p)\rangle_{0,S_{\lambda\mathfrak c'}}&=(+\mathrm i p_\mu)\frac{\delta^A{}_C}{p^2}\frac{-\mathrm i\hbar\kappa^{CB}}{p^2}\xi_\delta C^{\delta\alpha}(\not p^2)_\alpha{}^\gamma C_{\gamma\sigma},\\\not p^2=p^2\mathbf1\qquad &\Longrightarrow\qquad \langle(-\partial_\mu\mathfrak c^A)(p)\lambda_\sigma^B(-p)\rangle_{0,S_{\lambda\mathfrak c'}}=+\frac{\hbar\kappa^{AB}}{p^2}p_\mu\xi_\sigma.\end{aligned}
$$

At zero source momentum $\langle V_\mu{}^A(p)\lambda_\sigma{}^B(-p)\rangle$ has common line momentum $p$.

> **Use the two variations in (2.2) in (a,b) and $-\hbar^{-1}\delta^C{}_{C^{\prime}}\xi_\delta C^{\delta\alpha}(\not p)_\alpha{}^\beta$ at $-p$,$p$ in (c).**

$$
Q_\xi V_\mu{}^A = -\mathrm{i}\bar{\xi}^\alpha(\gamma_\mu)_\alpha{}^\beta\lambda_\beta{}^A,\qquad
Q_\xi\lambda_\sigma{}^B = -(S^{\rho\tau})_\sigma{}^\delta\xi_\delta\,f_{\rho\tau}{}^B + (\gamma_5)_\sigma{}^\delta\xi_\delta\,D^B, \tag{2.2}
$$

$$
\begin{aligned}
\text{(a)}&=-\frac{\hbar\kappa^{AB}}{p^2}(\not p\gamma_\mu\xi)_\sigma,\qquad \text{(b)}=\frac{\hbar\kappa^{AB}}{2p^2}([\not p,\gamma_\mu]\xi)_\sigma,\\\text{(c)}&=+\hbar\kappa^{AB}\frac{p_\mu(\not p\not p\xi)_\sigma}{(p^2)^2}=+\frac{\hbar\kappa^{AB}}{p^2}p_\mu\xi_\sigma,\\\text{(a)+(b)+(c)}&=\frac{\hbar\kappa^{AB}}{p^2}\big[-\tfrac12\{\not p,\gamma_\mu\}\xi+p_\mu\xi\big]_\sigma=0.
\end{aligned}
$$

At off-shell \(p_\mu\), use \(\not{p}\gamma_\mu = 2p_\mu\mathbf{1}_4 - \gamma_\mu\not{p}\) on both variations of \(\langle V_\mu{}^A(p)\,\lambda_\sigma{}^B(-p)\rangle_0\) (Figure 2.1(a)).

> **The two Wick contractions in Figure 2.1**

$$
\begin{aligned}
\text{(a)}&=\big\langle(Q_\xi V_\mu{}^A)(p)\,\lambda_\sigma{}^B(-p)\big\rangle_0
=-\frac{\hbar\kappa^{AB}}{p^2}(\not p\gamma_\mu\xi)_\sigma,\\
&\hspace{6mm} C\gamma_\mu C^{-1}=-\gamma_\mu^{\mathsf T},\qquad
  C\not p C^{-1}=-(\not p)^{\mathsf T},\qquad (-\mathrm i)^2=-1,\\
(Q_\xi\lambda^B)(-p)\big|_{g=0}&=2\mathrm i p_\rho S^{\rho\tau}\xi V_\tau{}^B(-p)+\gamma_5\xi D^B(-p),\\
\text{(b)}&=\big\langle V_\mu{}^A(p)\,(Q_\xi\lambda_\sigma{}^B)(-p)\big\rangle_0
=\frac{\hbar\kappa^{AB}}{2p^2}\big([\not p,\gamma_\mu]\xi\big)_\sigma .
\end{aligned}
$$

The mixed line kills $D$. $\not p\gamma_\mu+\gamma_\mu\not p=2p_\mu\mathbf1_4$ fixes the numerator.

$$
\text{(a)} = \hbar\kappa^{AB}\,\frac{-2p_\mu\xi_\sigma + (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(b)} = \hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma - (\gamma_\mu\not{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(a)} + \text{(b)} = -\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2} \neq 0. \tag{2.3}
$$

Gauge fixing leaves a longitudinal term.[2.1]

> **[2.1] Gauge-fixing variation gives the local supercurrent breaking modulo field equations and a divergence.**

$$
Q_\xi\!\left[\tfrac12\kappa_{AB}(\partial\!\cdot V^A)(\partial\!\cdot V^B)\right]
=-\mathrm i\kappa_{AB}(\partial\!\cdot V^A)\partial^\nu(\bar\xi\gamma_\nu\lambda^B).
$$

The ghost vertex in $s\Psi_{\mathrm F}$ cancels this term.

The pair $s_{\mathrm{BRST}}\mathfrak c'_A=B'_A$, $s_{\mathrm{BRST}}B'_A=0$ contributes $s_{\mathrm{BRST}}\Psi_{\mathrm F}$ to the action.

Assign ghost number $+1$ to commuting $\xi_\alpha$. Add the gauge and translation terms of $Q_\xi^2$.

The gauge and supersymmetry variations of the gauge fermion give

$$
\begin{aligned}
\Psi_{\mathrm F}&=-\int\mathrm d^4x\,\mathfrak c'_A(\partial^\mu V_\mu{}^A+\tfrac12\kappa^{AB}B'_B),\\
s V_\mu{}^A&=-(\nabla_\mu\mathfrak c)^A-\mathrm i\bar\xi\gamma_\mu\lambda^A
\quad\text{at zero translation ghost},\\
s\Psi_{\mathrm F}&=\int\mathrm d^4x\,\big[-B'_A\partial^\mu V_\mu{}^A-\tfrac12\kappa^{AB}B'_AB'_B
 +(\partial^\mu\mathfrak c'_A)(\nabla_\mu\mathfrak c)^A\big]+S_{\lambda\mathfrak c'} .
\end{aligned}
$$

$$
S_{\lambda\mathfrak{c}'} := -\mathrm{i}\int\mathrm{d}^4x\,\bar{\xi}^\alpha(\gamma_\nu)_\alpha{}^\beta\lambda_\beta{}^A\,\partial^\nu\mathfrak{c}'_A. \tag{2.4}
$$

Incoming \(\mathfrak{c}'_C(-p)\),\(\lambda_\beta{}^{C'}(p)\),\(\xi\) give \(-\frac{1}{\hbar}\delta^C{}_{C'}\,\xi_\delta C^{\delta\alpha}\not{p}{}_\alpha{}^\beta\) (Figure 2.1(c)).

In $sV_\mu{}^A$ the term $-\partial_\mu\mathfrak{c}^A$ gives Figure 2.1(c):

$$
\text{(c)} = \big\langle(-\partial_\mu\mathfrak{c}^A)(p)\,\lambda_\sigma{}^B(-p)\big\rangle_{0,S_{\lambda\mathfrak{c}'}} = (+\mathrm{i} p_\mu)\Big(\frac{\delta^A{}_C}{p^2}\Big)\Big(-\frac{\mathrm{i}\hbar\kappa^{CB}}{p^2}\Big)\xi_\delta\big(C^{\delta\alpha}(\not{p}^2)_\alpha{}^\gamma C_{\gamma\sigma}\big) = +\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2}, \tag{2.5}
$$

so that $\text{(a)} + \text{(b)} + \text{(c)} = 0$ for all off-shell $p_\mu$.

BV encodes gauge transformations, global symmetries and field equations.

## 2.2 The formal BV path integral and the quantum master equation

In $\int\mathcal{D}\Phi\,\mathrm{e}^{-S_{\mathrm{phys}}[\Phi]/\hbar}$ the shift $\Phi^\Lambda \mapsto \Phi^\Lambda + \epsilon(x)R^\Lambda[\Phi](x)$ integrates $\frac{\delta_l}{\delta\Phi^\Lambda(x)}\big(R^\Lambda\mathcal{O}_1\cdots\mathcal{O}_m\mathrm{e}^{-S_{\mathrm{phys}}/\hbar}\big)$ to zero. Vary insertion, action and measure with Jacobian $\delta_lR^\Lambda/\delta\Phi^\Lambda$ [16].

> **Figure 2.2 (a)**

![Figure 2.2 (a). Action–operator cut.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bv-a-physical.png)

For $S\supset\int\mathrm d^dx\,R^\Lambda(x)\Phi^\ddagger_\Lambda(x)$ and antifield-independent $\mathcal O$, the $\Phi^\ddagger_\Lambda(k)$–$\Phi^\Lambda(-k)$ cut has unit kernel.

$$
\begin{aligned}\int\mathrm d^dy\,\delta^{(d)}(x-y)\frac{\delta_l\mathcal O}{\delta\Phi^\Lambda(y)}&=\frac{\delta_l\mathcal O}{\delta\Phi^\Lambda(x)},\\\{S,\mathcal O\}\big|_{\Phi^\ddagger=0}&=\sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm d^dx\,R^\Lambda(x)\frac{\delta_l\mathcal O}{\delta\Phi^\Lambda(x)}=s_0\mathcal O.\end{aligned}
$$

> **Figure 2.2 (b)**

![Figure 2.2 (b). Coincident Jacobian cut.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bv-b-physical.png)

Both derivatives act on $S$. The cut carries $(k,-k)$, free $k$ and the sign of (2.6).

$$
\begin{aligned}-\hbar\Delta_{\rm BV}S&=-\hbar\sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\Phi^\Lambda|+1}\int\mathrm d^dx\,\frac{\delta_l}{\delta\Phi^\Lambda(x)}\frac{\delta_l S}{\delta\Phi^\ddagger_\Lambda(x)},\\\delta^{(d)}(0)&=\int\frac{\mathrm d^dk}{(2\pi)^d}\,1=0\qquad\text{for this scaleless contact in dimensional regularization}.\end{aligned}
$$

> **Figure 2.2 (c)**

![Figure 2.2 (c). Action–action cut.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bv-c-physical.png)

The cut $\delta^{(d)}(x-y)$ pairs $\Phi^\ddagger_\Lambda(k)$ and $\Phi^\Lambda(-k)$ in two copies of $S$. Exchanging copies doubles it.

$$
\begin{aligned}\tfrac12\{S,S\}&=\tfrac12\!\sum_{\substack{\Lambda\\\mathrm{fields}}}\!\int\mathrm d^dx\left(\frac{\delta_r S}{\delta\Phi^\ddagger_\Lambda}\frac{\delta_l S}{\delta\Phi^\Lambda}-\frac{\delta_r S}{\delta\Phi^\Lambda}\frac{\delta_l S}{\delta\Phi^\ddagger_\Lambda}\right),\\\text{master-equation defect}&=\tfrac12\{S,S\}-\hbar\Delta_{\rm BV}S.\end{aligned}
$$

The local cut $\delta^{(4)}(x-y)$ has Fourier kernel $1$ and one free closing momentum.

$$
\begin{aligned}
\text{(a)}&=\{S,\mathcal O\},\qquad \text{(b)}=\Delta_{\rm BV}S,\qquad\text{(c)}=\tfrac12\{S,S\},\\\delta^{(d)}(0)&=\int\frac{\mathrm d^d k}{(2\pi)^d}\,1=0\quad\text{in dimensional regularization},\qquad \text{(c)}-\hbar\,\text{(b)}=\tfrac12\{S,S\}-\hbar\Delta_{\rm BV}S.
\end{aligned}
$$

Couple opposite-parity sources $\Phi^\ddagger_\Lambda(x)$ of ghost number $-1 - \mathrm{gh}(\Phi^\Lambda)$ to form $S = S_{\mathrm{phys}} + \int\mathrm{d}^4x\,R^\Lambda[\Phi]\Phi^\ddagger_\Lambda + \mathcal{O}((\Phi^\ddagger)^2)$.

$$
\{F, G\} := \sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm{d}^4x\,\Big(\frac{\delta_r F}{\delta\Phi^\ddagger_\Lambda}\frac{\delta_l G}{\delta\Phi^\Lambda} - \frac{\delta_r F}{\delta\Phi^\Lambda}\frac{\delta_l G}{\delta\Phi^\ddagger_\Lambda}\Big),\qquad
\Delta_{\mathrm{BV}} := \sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\Phi^\Lambda|+1}\int\mathrm{d}^4x\,\frac{\delta_l}{\delta\Phi^\Lambda(x)}\frac{\delta_l}{\delta\Phi^\ddagger_\Lambda(x)}. \tag{2.6}
$$

$s_0\mathcal O:=\{S,\mathcal O\}$ generates field variations and antifield equations.

In the path integral the quantum operator is $s\mathcal O:=\{S,\mathcal O\}-\hbar\Delta_{\mathrm{BV}}\mathcal O$.

$$
\Delta_{\mathrm{BV}}(FG)=(\Delta_{\mathrm{BV}}F)G+(-1)^{|F|}F\Delta_{\mathrm{BV}}G+(-1)^{|F|}\{F,G\}.
$$

Acting on the weight gives

$$
\hbar\Delta_{\mathrm{BV}}\,\mathrm{e}^{-S/\hbar} = \frac{1}{\hbar}\Big(\tfrac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S\Big)\mathrm{e}^{-S/\hbar}, \tag{2.7}
$$

The quantum master equation is \(\frac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S = 0\).

Figure 2.2 joins two vertices by the bracket and closes one by the Laplacian.

$$
\begin{aligned}
\frac{\delta_l(R^\Lambda\Phi^\ddagger_\Lambda)}{\delta\Phi^\ddagger_\Lambda}
&=(-1)^{(|\Phi^\Lambda|+1)|R^\Lambda|}R^\Lambda
=(-1)^{|\Phi^\Lambda|+1}R^\Lambda,\\
\Delta_{\mathrm{BV}}\!\int\mathrm d^4x\,R^\Lambda\Phi^\ddagger_\Lambda
&=\sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm d^4x\,
(-1)^{|\Phi^\Lambda|+1}(-1)^{|\Phi^\Lambda|+1}\frac{\delta_l R^\Lambda}{\delta\Phi^\Lambda}
=\sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm d^4x\,\frac{\delta_l R^\Lambda}{\delta\Phi^\Lambda}.
\end{aligned}
$$

Commuting the antifield derivative past $R^\Lambda$ gives the sign ($|\Phi^\Lambda|+1$).

The gauge fermion imposes $\Phi^\ddagger_\Lambda = \delta_l\Psi/\delta\Phi^\Lambda$ on $\mathcal{L}$.

> **Expand $\Delta_{\mathrm{BV}}(\mathcal{O}_{\mathrm{tot}}\mathrm{e}^{-S/\hbar})$ on $\mathcal{O}_{\mathrm{tot}} := \mathcal{O}_1\cdots\mathcal{O}_m$ using (2.7):**

$$
\hbar\Delta_{\mathrm{BV}}\,\mathrm{e}^{-S/\hbar} = \frac{1}{\hbar}\Big(\tfrac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S\Big)\mathrm{e}^{-S/\hbar}, \tag{2.7}
$$

$$
\big\langle s\mathcal{O}_{\mathrm{tot}}\big\rangle - \frac{(-1)^{|\mathcal{O}_{\mathrm{tot}}|}}{\hbar}\Big\langle\mathcal{O}_{\mathrm{tot}}\big(\tfrac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S\big)\Big\rangle = 0, \tag{2.8}
$$

The Ward identity \(\langle\delta\mathcal{O}_{\mathrm{tot}}\rangle - \frac{1}{\hbar}\int\mathrm{d}^4x\,\epsilon(x)\langle(\partial_\mu j^\mu)\mathcal{O}_{\mathrm{tot}}\rangle = 0\) decouples exact insertions between physical states by the QME.

Coincident derivatives in $\Delta_{\mathrm{BV}}$ require regularizing $\frac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S$.

## 2.3 Regularization and the renormalized master equation

With regulator $\varepsilon$ take $S_{\mathrm{tot}}(\varepsilon) = S_{\mathrm{reg}}(\varepsilon) + \sum_{\substack{\ell\ge 1\\\mathrm{loop\ orders}}}\hbar^\ell S_{\mathrm{ct}}^{(\ell)}(\varepsilon)$ and the operations $\{-,-\}_d$, $\Delta_d$ on $\delta^{(d)}(x-y)$.

On elementary fields the renormalized master equation reads

$$
\operatorname{Ren}\!\lim_{\varepsilon\to 0}\Big\langle \Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d - \hbar\Delta_d S_{\mathrm{tot}}\Big)\Big\rangle = 0, \tag{2.9}
$$

where $\operatorname{Ren}\lim_{\varepsilon\to 0}$ is the limit of correlators computed with $S_{\mathrm{tot}}(\varepsilon)$.

> **By (2.8) with $s=\{S_{\mathrm{tot}},-\}_d-\hbar\Delta_d$ this gives the Slavnov–Taylor identity $\operatorname{Ren}\lim_{\varepsilon\to 0}\langle s(\Phi_1\cdots\Phi_m)\rangle = 0$.**

$$
\big\langle s\mathcal{O}_{\mathrm{tot}}\big\rangle - \frac{(-1)^{|\mathcal{O}_{\mathrm{tot}}|}}{\hbar}\Big\langle\mathcal{O}_{\mathrm{tot}}\big(\tfrac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S\big)\Big\rangle = 0, \tag{2.8}
$$

For the $d$-dimensional action $S_0$, vectorlike gauge invariance gives $\{S_0, S_0\}_d = 0$. The local Laplacian vanishes since $\delta^{(d)}(0) = \int\frac{\mathrm{d}^dk}{(2\pi)^d}1 = 0$.

In BMHV, four-dimensional $\gamma_5$ acts differently on the physical and evanescent metric components [7,5,6].

$$
g^{MN} = \bar{g}^{\mu\nu} \oplus \hat{g}^{mn},\qquad \bar{g}^\mu{}_\mu = 4,\quad \hat{g}^m{}_m = d - 4,\qquad
  \{\gamma_5, \bar{\gamma}^\mu\} = 0,\quad [\gamma_5, \hat{\gamma}^m] = 0. \tag{2.10}
$$

At $d \neq 4$, $\{S_0, S_0\}_d \neq 0$. Finite counterterms restore the symmetry [26, 20].

Consistent all-loop regulators for simultaneous gauge symmetry and supersymmetry retain a defect, including dimensional reduction [23], superspace and higher derivatives.

Defect $\frac{1}{2}\{S_0, S_0\}_d$ vanishes at $d = 4$, but a $1/\varepsilon$-divergent loop can give a finite matrix element.

## 2.4 The quantum differential on composite operators

$[\mathcal{O}](x) := \mathcal{O}(x) + \hbar\,\mathcal{O}_1^{\mathrm{CT}}(x) + \hbar^2\mathcal{O}_2^{\mathrm{CT}}(x) + \cdots$ renormalizes separated insertions. Retain all fields and antifields with action counterterms satisfying (2.9).

> **Apply (2.8) to $\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\mathcal{O}](x)$ with $x_i \neq x$.**

$$
\big\langle s\mathcal{O}_{\mathrm{tot}}\big\rangle - \frac{(-1)^{|\mathcal{O}_{\mathrm{tot}}|}}{\hbar}\Big\langle\mathcal{O}_{\mathrm{tot}}\big(\tfrac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S\big)\Big\rangle = 0, \tag{2.8}
$$

Distinct-point brackets vanish. Thus $s$ acts on each factor. Terms at $x$ define the variation of $\mathcal{O}$.

$$
\begin{aligned}
&\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}](x)\Big\rangle_{\mathrm{ren}}\\
&\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \hbar\Delta_d[\mathcal{O}](x) - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d - \hbar\Delta_d S_{\mathrm{tot}}\big)[\mathcal{O}](x)\Big)\Big\rangle.
\end{aligned} \tag{2.11}
$$

In dimensional regularization \(\Delta_d\) annihilates local functionals, leaving \(\{S_{\mathrm{tot}}, [\mathcal{O}](x)\}_d - \frac{1}{\hbar}(\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d)[\mathcal{O}](x)\).

The master equation cancels the defect away from $x$. Locality fixes finite remainder $[\hat{s}\mathcal{O}](x)$ [7,9].

At pairwise distinct points the Ward identity is[2.2]

$$
\begin{gathered}
\sum_{\substack{r\in\{1,\dots,m\}\\\mathrm{insertions}}}(-1)^{|\mathcal{O}_1|+\cdots+|\mathcal{O}_{r-1}|}\Big\langle[\mathcal{O}_1](x_1)\cdots[\hat{s}\mathcal{O}_r](x_r)\cdots[\mathcal{O}_m](x_m)\Big\rangle = 0\qquad(x_i \neq x_j),\\
\hat{s} = s_0 + \hbar s_1 + \hbar^2 s_2 + \cdots.
\end{gathered} \tag{2.12}
$$

> **[2.2] Fix $\hat s\Phi$ on every elementary field and choose one composite insertion $[\mathcal O]$ in (2.12).**

$$
\begin{aligned}
\langle[\hat s\mathcal O](x)\Phi_1\cdots\Phi_m\rangle_{\rm ren}
={}&-\sum_{\substack{r\in\{1,\ldots,m\}\\\mathrm{elementary\ insertions}}}
(-1)^{|\mathcal O|+|\Phi_1|+\cdots+|\Phi_{r-1}|}
\langle[\mathcal O](x)\Phi_1\cdots(\hat s\Phi_r)\cdots\Phi_m\rangle_{\rm ren}.
\end{aligned}
$$

Separated probes determine the variation modulo insertions annihilated by all such probes.

In (2.12), $s_0\mathcal{O} = \{S, \mathcal{O}\}$ is classical and $s_n$ has loop order $n$.

Equation (2.11) fixes $s_1, s_2, \dots$ in the chosen scheme.

The graded Jacobi identity for the antibracket and the BV product rule give

$$
s^2\mathcal O=\left\{\tfrac12\{S,S\}-\hbar\Delta_{\mathrm{BV}}S,\mathcal O\right\},\qquad
\hat s^2=0\ \Longrightarrow\ s_0s_1+s_1s_0=0.
$$

For even $T_A$ and odd $\mathfrak c^A$, the $\mathfrak c^A\mathfrak c^B$ coefficient of $s^2\mathcal O$ gives the commutator on $\mathcal O$. $s^2\mathfrak c$ gives Jacobi.

$$
[T_A,T_B]=C^E{}_{AB}T_E,\qquad
C^E{}_{[AB}C^F{}_{C]E}=0,\qquad
[T_A,T_B]_{\rm gr}=T_AT_B-(-1)^{|T_A||T_B|}T_BT_A.
$$

Odd generators anticommute and their ghosts commute, as in $Q_\xi^2$.

## 2.5 Familiar example: scale invariance and scale-invariance breaking in dimensional regularization

Take pure \(\mathcal{N}=1\) SYM on compact \(\mathfrak{g}\) with \(\kappa_{AB} = \delta_{AB}\), \([t_B, t_C] = \mathrm{i} C^A{}_{BC}t_A\) and \(C_{ACE}C_{BCE} = C_2(\mathfrak{g})\delta_{AB}\).

The dilatation Ward identity fixes the trace anomaly and the elementary and composite anomalous dimensions.

> **Action and classical transformations**

$$
S_{\rm phys}=\int\mathrm d^4x\,\kappa_{AB}\!
\left(\tfrac14 f_{\mu\nu}{}^A f^{\mu\nu B}
 +\tfrac12\bar\lambda^A\gamma^\mu(\nabla_\mu\lambda)^B-\tfrac12 D^AD^B\right).
$$

$$
\begin{aligned}
Q_\xi V_\mu{}^A&=-\mathrm i\bar\xi\gamma_\mu\lambda^A,&
 Q_\xi\lambda^A&=-S^{\mu\nu}\xi f_{\mu\nu}{}^A+\gamma_5\xi D^A,&
 Q_\xi D^A&=\bar\xi\gamma_5\gamma^\mu(\nabla_\mu\lambda)^A,\\
S_{\rm gf+gh}&=\int\mathrm d^4x\,\big[\tfrac12\kappa_{AB}
(\partial^\mu V_\mu{}^A)(\partial^\nu V_\nu{}^B)
+(\partial^\mu\mathfrak c'_A)(\nabla_\mu\mathfrak c)^A\big].
\end{aligned}
$$

The gauge-fixing action follows by eliminating $B'_A=-\kappa_{AB}\partial^\mu V_\mu{}^B$ with the supersymmetry ghost set to zero.

At $d = 4 - 2\varepsilon$ couple odd constant $\vartheta$ to $\delta_{\mathrm{dil}}\Phi^\Lambda := -(x^N\partial_N + \Delta_d(\Phi^\Lambda))\Phi^\Lambda$. Engineering dimensions $\Delta_d(V_M, \lambda_{\mathcal{A}}, \mathfrak{c}, \mathfrak{c}') := (1 - \varepsilon, \frac{3}{2} - \varepsilon, -\varepsilon, 2 - \varepsilon)$ have free values $(1, \frac{3}{2}, 0, 2) + \frac{d-4}{2}$ and four-dimensional limits $\Delta_{\mathrm{can}} := \Delta_d|_{d=4}$.

Eliminate $D$ and the gauge-fixing multiplier. The regulated scale BV action becomes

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

Since $\nabla_M=\partial_M+g[V_M,\,\cdot\,]$ has dimension one, $[g]=1-[V_M]=(4-d)/2=\varepsilon$.

Integrating \(-x^N\partial_N\) by parts gives \(+d\). Free, \(g\) and \(g^2\) terms have dimensions \(d\),\(d - \varepsilon\),\(d - 2\varepsilon\).

In \(\mathrm{MS}\) take \(S_{\mathrm{tot}}(\vartheta) = S_0(\vartheta) + \hbar S_{\mathrm{ct}}^{\mathrm{MS}} + \hbar\mathcal{D}_{\mathrm{dil},1} + \mathcal{O}(\hbar^2)\), with antifield counterterm \(\hbar\mathcal{D}_{\mathrm{dil},1}\) fixed below. Separated correlators then obey (2.8).

Vary the fields at fixed $g$. In dimensional regularization $\Delta_d S_{\rm tot}=0$.

$$
\begin{aligned}
\Delta_{\rm dil}&:=\tfrac12\{S_{\rm tot}(\vartheta),S_{\rm tot}(\vartheta)\}_d-\hbar\Delta_d S_{\rm tot}(\vartheta)\\
&=\underbrace{\varepsilon\vartheta\, g\,\partial_g S_0}_{\Delta_{\rm dil,0}}
+\hbar\{S_0(\vartheta),S_{\rm ct}^{\mathrm{MS}}\}_d
+\hbar\{S_0,\mathcal D_{\rm dil,1}\}_d+\mathcal O(\hbar^2),\\
g\,\partial_g S_0&=S_{\rm int}^{(3)}+2S_{\rm int}^{(4)}+S_{\rm BRST}^{\rm int}.
\end{aligned}\tag{2.13}
$$

Superscripts on $S_{\rm int}^{(3)}$ and $S_{\rm int}^{(4)}$ count legs; $S_{\rm BRST}^{\rm int}$ contains cubic antifield vertices.

$$
\lim_{\varepsilon\to0}\big\langle\Phi_1\cdots\Phi_m\,\Delta_{\rm dil}\big\rangle_{\rm tree}
=\lim_{\varepsilon\to0}\varepsilon\vartheta\,\big\langle\Phi_1\cdots\Phi_m\,g\partial_g S_0\big\rangle_{\rm tree}=0
$$

Nonexceptional Euclidean momenta keep the tree insertion UV-finite.

> **The tuned three-dimensional Ising liquid–gas critical point has emergent $\phi\mapsto-\phi$ symmetry.**

Equation (2.9) tests the defect at $d\ne4$ before physical projection.

> **One-loop ultraviolet poles in Feynman gauge**

![Two-point poles (a1). Two cubic gluon vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-a1-physical.png)

The $V^{\mu A}(-p)$–$V^{\nu B}(p)$ bubble carries $1/2$. Write $\alpha_{\mathfrak g}=g^2 C_2(\mathfrak g)/(16\pi^2)$ with adjoint Casimir $C_2(\mathfrak g)$.

$$
\begin{aligned}V_{\mu\rho\sigma}(p,\ell,-p-\ell)&=g_{\mu\rho}(p-\ell)_\sigma+g_{\rho\sigma}(2\ell+p)_\mu-g_{\sigma\mu}(\ell+2p)_\rho,\\\left.\Pi_{VV}\right|_{\rm drawn}\!\big[V(-p),V(p)\big]&=\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[\tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma}\big].\end{aligned}
$$

$$
\begin{aligned}V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma}&=g_{\mu\nu}[(p-\ell)^2+(\ell+2p)^2]+(d-1)(2\ell+p)_\mu(2\ell+p)_\nu\\&\quad-(p-\ell)_\mu(p-\ell)_\nu-(\ell+2p)_\mu(\ell+2p)_\nu,\\\text{coefficients of }(p^2g_{\mu\nu},p_\mu p_\nu)&=\tfrac12\big(4-1+\tfrac16,1-\tfrac{14}3\big)=(\tfrac{19}{12},-\tfrac{11}{6}).\end{aligned}
$$

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm drawn,\,pole}\!\big[V(-p),V(p)\big]&=\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{19}{12}p^2g_{\mu\nu}-\frac{11}{6}p_\mu p_\nu\right].\end{aligned}
$$

![Two-point poles (a2). Closed Faddeev–Popov loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-a2-physical.png)

The $\mathfrak c,\mathfrak c'$ loop joins $V^{\mu A}(-p)$ and $V^{\nu B}(p)$. Its Grassmann sign is $-1$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm drawn}\!\big[V(-p),V(p)\big]&=\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\ell_\mu(\ell+p)_\nu\big].\\-\ell_\mu(\ell+p)_\nu&=-\ell_\mu\ell_\nu-\ell_\mu p_\nu,\\\text{pole numerator}&=\tfrac1{12}p^2 g_{\mu\nu}+(\tfrac12-\tfrac13)p_\mu p_\nu.\end{aligned}
$$

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm drawn,\,pole}\!\big[V(-p),V(p)\big]&=\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{1}{12}p^2g_{\mu\nu}+\frac{1}{6}p_\mu p_\nu\right].\end{aligned}
$$

![Two-point poles (a3). Closed adjoint Majorana loop.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-a3-physical.png)

The $g C_{ABC}\gamma_\mu$ vertices join $V^{\mu A}(-p),V^{\nu B}(p)$. The Majorana Pfaffian gives $-1/2$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm drawn}\!\big[V(-p),V(p)\big]&=\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\tfrac12\operatorname{tr}[\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)]\big].\\-\tfrac12\operatorname{tr}[\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)]&=-2[\ell_\mu(\ell+p)_\nu+\ell_\nu(\ell+p)_\mu-g_{\mu\nu}\ell\cdot(\ell+p)],\\\text{pole numerator}&=-2[(\tfrac12-\tfrac16)p^2g_{\mu\nu}+(\tfrac23-1)p_\mu p_\nu].\end{aligned}
$$

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm drawn,\,pole}\!\big[V(-p),V(p)\big]&=\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[-\frac{2}{3}p^2g_{\mu\nu}+\frac{2}{3}p_\mu p_\nu\right].\end{aligned}
$$

![Two-point poles (a4). Massless gluon tadpole at the quartic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-a4-physical.png)

Insert $V^{\mu A}(-p),V^{\nu B}(p)$ on the quartic term of $\tfrac14\int F^2$. The tadpole momenta are $\ell,-\ell$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm tadpole}\!\big[V(-p),V(p)\big]&=\frac{\hbar}{2}V^{\mu A}(-p)V^{\nu B}(p)\frac{\delta^4S}{\delta V^{\mu A}\delta V^{\nu B}\delta V^{\rho C}\delta V^{\sigma D}}\bigg|_{V=0}\kappa^{CD}g^{\rho\sigma}\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2},\\\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2}&=0\quad(\mathrm{dimensional\ regularization}),\qquad \left.\Pi_{VV}\right|_{\rm tadpole,\,pole}=0.\end{aligned}
$$

![Two-point poles (b1). Gaugino inverse propagator.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-b1-physical.png)

The gaugino–gluon vertices join $\bar\lambda^A(-p)$ to $\lambda^B(p)$ with internal momenta $\ell+p$ and $\ell$.

$$
\begin{aligned}\mathcal L^{(1)}\big|_{\bar\lambda\lambda,\,\rm drawn}&=\hbar g^2 C_2(\mathfrak g)\frac{\kappa_{AB}}2\bar\lambda^A(-p)\,\mathrm i\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}[-\gamma^M(\not\ell+\not p)\gamma_M]\lambda^B(p),\\-\gamma^M(\not\ell+\not p)\gamma_M&=(d-2)(\not\ell+\not p)\quad\Longrightarrow\quad 2(-\tfrac12+1)\not p=\not p,\\\mathcal L^{(1)}_{\rm pole}\big|_{\bar\lambda\lambda,\,\rm drawn}&=\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\tfrac12\kappa_{AB}\bar\lambda^A(-p)\,\mathrm i\not p\,\lambda^B(p).\end{aligned}
$$

![Two-point poles (b2). Ghost inverse propagator.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-two-b2-physical.png)

On $\mathfrak c'_A(-p),\mathfrak c^A(p)$ the internal ghost carries $\ell+p$ and the gluon $\ell$.

$$
\begin{aligned}\mathcal L^{(1)}\big|_{\mathfrak c'\mathfrak c,\,\rm drawn}&=\hbar g^2 C_2(\mathfrak g)\,\mathfrak c'_A(-p)\mathfrak c^A(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}[-p\cdot(\ell+p)],\\-p\cdot(\ell+p)&\quad\Longrightarrow\quad -p\cdot(-\tfrac12p+p)=-\tfrac12p^2,\\\mathcal L^{(1)}_{\rm pole}\big|_{\mathfrak c'\mathfrak c,\,\rm drawn}&=-\tfrac12\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}p^2\mathfrak c'_A(-p)\mathfrak c^A(p).\end{aligned}
$$

In the $V_\mu{}^A(-p)$–$V_\nu{}^B(p)$ kernels use bubble momenta $\ell$,$\ell+p$ and tadpole momentum $\ell$.

$$
\begin{aligned}
\left.\begin{pmatrix}V\\\mathfrak c\\\lambda\end{pmatrix}\right|_{VV}^{\rm insertion}={}&\hbar g^2 C_2(\mathfrak g)\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\\&\times\int\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\begin{pmatrix}\tfrac12 V_{\mu\rho\sigma}(p,\ell,-p-\ell)V_\nu{}^{\rho\sigma}(p,\ell,-p-\ell)\\-\ell_\mu(\ell+p)_\nu\\-\tfrac12\operatorname{tr}[\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)]\end{pmatrix}.
\end{aligned}
$$

Write $\alpha_{\mathfrak g}=g^2 C_2(\mathfrak g)/(16\pi^2)$ with adjoint Casimir $C_2(\mathfrak g)$. The pole is $\alpha_{\mathfrak g}/\varepsilon$.

Strip $\hbar \frac{\alpha_{\mathfrak g}}{\varepsilon}$ and the colour metric. Propagator insertion $\Pi_{VV}$ of Figure 3.1 reverses the inverse-kernel sign.

$$
\begin{aligned}
\left.\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\,
\frac{(1,\ell_\mu,\ell_\mu\ell_\nu)}{\ell^2(\ell+p)^2}\right|_{\rm pole}
=\frac{1}{16\pi^2\varepsilon}\!
\left(1,-\tfrac12p_\mu,\tfrac13p_\mu p_\nu-\tfrac1{12}p^2g_{\mu\nu}\right).
\end{aligned}
$$

Combine denominators with $x\in[0,1]$ and shift $\ell$ to $\ell+xp$ before tensor projection.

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
\left.\begin{pmatrix}\text{gluon}\\\text{ghost}\\\text{Majorana}\\\text{tadpole}\end{pmatrix}\right|_{VV,\,\rm pole}^{\rm insertion}&=\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}\,\kappa_{AB}V_\mu{}^A(-p)\\&\quad\times\left[\begin{pmatrix}19/12\\1/12\\-2/3\\0\end{pmatrix}p^2g^{\mu\nu}+\begin{pmatrix}-11/6\\1/6\\2/3\\0\end{pmatrix}p^\mu p^\nu\right]V_\nu{}^B(p),\\\text{sum}&=\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}V_\mu{}^A(-p)(p^2g^{\mu\nu}-p^\mu p^\nu)V_\nu{}^B(p).
\end{aligned}
$$

Resolve each pole on the metric and longitudinal momentum tensors.

$$
\begin{array}{c|rr}
\Pi_{VV}\ \text{in Figure 3.1}&p^2 g^{\mu\nu}&p^\mu p^\nu\\ \hline
\text{(a1) two three-gluon vertices}&19/12&-11/6\\
\text{(a2) closed ghost}&1/12&1/6\\
\text{(a3) closed adjoint Majorana}&-2/3&2/3\\
\text{(a4) massless tadpole}&0&0\\ \hline
\text{sum}&1&-1
\end{array}
$$

Passing to the 1PI action reverses the gluon sign. Relative to kinetic vertices $\tfrac12\kappa_{AB}\bar\lambda^A(-p)\mathrm i\not p\lambda^B(p)$,$p^2\mathfrak c^{\prime}_A(-p)\mathfrak c^A(p)$ the poles are $+\hbar \frac{\alpha_{\mathfrak g}}{\varepsilon}$,$-\hbar g^2 C_2/(32\pi^2\varepsilon)$.

$V_{\mu\rho\sigma}$ is the all-incoming three-gluon tensor.

![Mixed vertices (1). Two gaugino lines at the gauge vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-1-physical.png)

With $V_\mu^B(p_2)$, $\bar\lambda^A(p_1)$ and $\lambda^C(p_3)$ external, set $n=\ell/|\ell|$ and average by $\langle n_\rho n_\sigma\rangle=g_{\rho\sigma}/4$.

Strip the pole $1/(16\pi^2\varepsilon)$ and adjoint factor $C_2(\mathfrak g)$ at $p_1+p_2+p_3=0$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_1)^2(\ell-p_2)^2}\\ &\quad\times \,\frac g2 C_{ABC}\bar\lambda^A(p_1)\gamma^\rho\not\ell\gamma^\mu(\not\ell-\not p_2)\gamma_\rho V_\mu^B(p_2)\lambda^C(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle\gamma^\rho\not n\gamma^\mu\not n\gamma_\rho\rangle&=\tfrac14\gamma^\rho\gamma^\sigma\gamma^\mu\gamma_\sigma\gamma_\rho=\gamma^\mu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{1}{2}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac g2 C_{ABC}\bar\lambda^A(p_1)\gamma^\mu V_\mu^B(p_2)\lambda^C(p_3).\end{aligned}
$$

![Mixed vertices (2). Two gluon lines at the gauge vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-2-physical.png)

Use $V_\mu^B(p_2)$ at the cubic gauge vertex and $\bar\lambda^A(p_1)$,$\lambda^C(p_3)$ at the fermion vertices. Commutator reversal gives $-C_2(\mathfrak g)/2$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=-\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_1)^2(\ell-p_2)^2}\\ &\quad\times \,\frac g2 C_{ABC}\bar\lambda^A(p_1)\gamma^\alpha(\not\ell+\not p_1)\gamma^\beta\big[g_{\alpha\beta}(\ell+\ell-p_2)^\mu-\delta^\mu_\alpha(p_2+\ell)_\beta-\delta^\mu_\beta(\ell-p_2-p_2)_\alpha\big] V_\mu^B(p_2)\lambda^C(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle\gamma^\alpha\not n\gamma^\beta(2n^\mu g_{\alpha\beta}-n_\alpha\delta^\mu_\beta-n_\beta\delta^\mu_\alpha)\rangle&=-\gamma^\mu-\gamma^\mu-\gamma^\mu=-3\gamma^\mu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{3}{2}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac g2 C_{ABC}\bar\lambda^A(p_1)\gamma^\mu V_\mu^B(p_2)\lambda^C(p_3).\end{aligned}
$$

![Mixed vertices (3). Gluon antifield and external ghost.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-3-physical.png)

Insert $V^{\mu\ddagger}_A(-p)$ at $-g C^A{}_{BC}V_\mu^B\mathfrak c^C V^{\mu\ddagger}_A$ and $\mathfrak c^A(p)$ at the ghost vertex. Colour contraction gives $C_2(\mathfrak g)$.

$$
\begin{aligned}\mathcal L^{(1)}\big|_{\rm drawn}&=\hbar g^2 C_2(\mathfrak g)\,\mathfrak c^A(p) V_A^{\mu\ddagger}(-p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\mathrm i(\ell+p)_\mu,\\\left.\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}(\ell+p)_\mu\right|_{\rm pole}&=\frac{(-1/2+1)p_\mu}{16\pi^2\varepsilon},\\\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=-\tfrac12\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}[-\mathrm i p_\mu\mathfrak c^A(p)V^{\mu\ddagger}_A(-p)].\end{aligned}
$$

![Mixed vertices (4). Two ghost lines at the antighost vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-4-physical.png)

The directed vertices carry $\mathfrak c'_A(p_1)$, $V_\mu^B(p_2)$ and $\mathfrak c^C(p_3)$. The external antighost differentiates to $\mathrm i p_1^\mu$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_3)^2(\ell-p_1)^2}\\ &\quad\times \,g\,\mathrm i [p_1\!\cdot(\ell+p_3)](\ell-p_1)^\mu\mathfrak c'_A(p_1) C^A{}_{BC}V_\mu^B(p_2)\mathfrak c^C(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle(p_1\cdot n)n^\mu\rangle&=p_{1\nu}\frac{g^{\nu\mu}}4=\tfrac14 p_1^\mu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{1}{8}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,g\,\mathrm i p_1^\mu\mathfrak c'_A(p_1) C^A{}_{BC}V_\mu^B(p_2)\mathfrak c^C(p_3).\end{aligned}
$$

![Mixed vertices (5). Two gluon lines at the antighost vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-5-physical.png)

Insert $V_\mu^B(p_2)$ at the cubic gluon vertex and $\mathfrak c'_A(p_1)$,$\mathfrak c^C(p_3)$ at the ghost vertices. Reverse the colour commutator.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=-\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_3)^2(\ell-p_1)^2}\\ &\quad\times \,g\,\mathrm i p_1^\alpha\ell^\beta\big[g_{\alpha\beta}(\ell-p_1+\ell+p_3)^\mu-\delta^\mu_\alpha(p_2+\ell-p_1)_\beta-\delta^\mu_\beta(\ell+p_3-p_2)_\alpha\big]\mathfrak c'_A(p_1) C^A{}_{BC}V_\mu^B(p_2)\mathfrak c^C(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle p_1^\alpha n^\beta(2n^\mu g_{\alpha\beta}-n_\alpha\delta^\mu_\beta-n_\beta\delta^\mu_\alpha)\rangle&=(\tfrac24-\tfrac14-1)p_1^\mu=-\tfrac34p_1^\mu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{3}{8}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,g\,\mathrm i p_1^\mu\mathfrak c'_A(p_1) C^A{}_{BC}V_\mu^B(p_2)\mathfrak c^C(p_3).\end{aligned}
$$

![Mixed vertices (6). Gaugino antifield with one ghost and one gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-6-physical.png)

Source $\lambda^\ddagger\mathfrak c\lambda$, gaugino–gluon vertex and differentiated ghost vertex close the triangle on ordered probes $\mathfrak c^B(p_1)$,$\lambda_\alpha^C(p_2)$,$\lambda^{\ddagger\alpha}_A(p_3)$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_2)^2(\ell-p_3)^2}\\ &\quad\times \,g C^A{}_{BC}\mathfrak c^B(p_1)\big[\not\ell\,\gamma^\rho(\ell-p_3)_\rho\lambda^C(p_2)\big]_\alpha\lambda^{\ddagger\alpha}_A(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle \not n\gamma^\rho n_\rho\rangle&=\langle n^2\mathbf1\rangle=\mathbf1.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{1}{2}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,g C^A{}_{BC}\mathfrak c^B(p_1)\lambda_\alpha^C(p_2)\lambda^{\ddagger\alpha}_A(p_3).\end{aligned}
$$

![Mixed vertices (7). Gluon antifield with two ghost lines.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-7-physical.png)

Source $-g C^A{}_{BC}V_\mu^B\mathfrak c^C V^{\mu\ddagger}_A$ takes the antifield at $p_3$. Use $V_\mu^B(p_1)$ and $\mathfrak c^C(p_2)$ at the two ghost–gluon vertices.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_2)^2(\ell-p_3)^2}\\ &\quad\times \,[-g (\ell-p_3)^\mu(\ell+p_2)_\nu C^A{}_{BC}V_\mu^B(p_1)\mathfrak c^C(p_2)V^{\nu\ddagger}_A(p_3)].\end{aligned}
$$

$$
\begin{aligned}\langle n^\mu n_\nu\rangle&=\tfrac14\delta^\mu_\nu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{1}{8}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,[-g C^A{}_{BC}V_\mu^B(p_1)\mathfrak c^C(p_2)V^{\mu\ddagger}_A(p_3)].\end{aligned}
$$

![Mixed vertices (8). Gluon antifield with two gluon lines.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-8-physical.png)

Use $V_A^{\mu\ddagger}(p_3)$ at $V^\ddagger V\mathfrak c$, $\mathfrak c^C(p_2)$ at the ghost vertex and $V_\mu^B(p_1)$ at the three-gluon vertex.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=-\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_2)^2(\ell-p_3)^2}\\ &\quad\times \,[-g \ell^\beta\big[g_{\nu\beta}(\ell-p_3+\ell+p_2)^\mu-\delta^\mu_\nu(p_1+\ell-p_3)_\beta-\delta^\mu_\beta(\ell+p_2-p_1)_\nu\big] C^A{}_{BC}V_\mu^B(p_1)\mathfrak c^C(p_2)V^{\nu\ddagger}_A(p_3)].\end{aligned}
$$

$$
\begin{aligned}\langle n^\beta(2n^\mu g_{\nu\beta}-n_\nu\delta^\mu_\beta-n_\beta\delta^\mu_\nu)\rangle&=(\tfrac24-\tfrac14-1)\delta^\mu_\nu=-\tfrac34\delta^\mu_\nu.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{3}{8}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,[-g C^A{}_{BC}V_\mu^B(p_1)\mathfrak c^C(p_2)V^{\mu\ddagger}_A(p_3)].\end{aligned}
$$

![Mixed vertices (9). Ghost antifield with two distinct ghost probes.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-mixed-9-physical.png)

$\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C\mathfrak c_A^\ddagger$ joins the ghost lines ending at $\mathfrak c^B(p_1)$,$\mathfrak c^C(p_2)$. Differentiating the odd probes antisymmetrizes their labels.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm drawn}&=\tfrac12\hbar g^2 C_2(\mathfrak g)\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\,\ell^2(\ell+p_1)^2(\ell-p_3)^2}\\ &\quad\times \,\ell\!\cdot(\ell-p_3)\,\frac g2 C^A{}_{BC}\mathfrak c^B(p_1)\mathfrak c^C(p_2)\mathfrak c^\ddagger_A(p_3).\end{aligned}
$$

$$
\begin{aligned}\langle n^\mu n_\mu\rangle&=\langle n^2\rangle=1.\end{aligned}
$$

$$
\begin{aligned}\mathcal L^{(1)}_{\rm pole}\big|_{\rm drawn}&=\frac{1}{2}\,\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac g2 C^A{}_{BC}\mathfrak c^B(p_1)\mathfrak c^C(p_2)\mathfrak c^\ddagger_A(p_3).\end{aligned}
$$

Antighost momentum $p$ gives derivative $\mathrm i p^\mu$. Keep the loop Grassmann order.

Gaugino and ghost vertices give $g C_{ABC}\gamma^\mu$ and $\mathrm i g C^A{}_{BC}p^\mu$ at $p$, respectively. Removing the derivative gives source $V^\ddagger$ of (3.2).

The same bubble moments give gaugino numerator $-\gamma^M(\not\ell+\not p)\gamma_M\mapsto+\not p$ and ghost numerator $-p\cdot(\ell+p)\mapsto-p^2/2$.

Set $n=\ell/|\ell|$. Applying $\langle n_\mu n_\nu\rangle=g_{\mu\nu}/4$ gives poles of magnitude $C_2(\mathfrak g)/2$ in both adjoint orders.

$$
\begin{aligned}
\langle\gamma^\rho\not n\gamma_\mu\not n\gamma_\rho\rangle&=\gamma_\mu,&
\langle\gamma^\alpha\not n\gamma^\beta(2n_\mu g_{\alpha\beta}-n_\alpha g_{\mu\beta}-n_\beta g_{\mu\alpha})\rangle&=-3\gamma_\mu,\\
\langle(p\cdot n)n_\mu\rangle&=p_\mu/4,&
\langle p^\alpha n^\beta(2n_\mu g_{\alpha\beta}-n_\alpha g_{\mu\beta}-n_\beta g_{\mu\alpha})\rangle&=-3p_\mu/4 .
\end{aligned}
$$

Commutator reversal changes sign. Antighost $p$ comes from $\partial^\mu\mathfrak c'_A$. Removing the derivative gives poles $V^\ddagger$.

Contract $\not n\not n=1$ or $n_\mu n^\mu=1$ with the half-Casimir. Identical-ghost exchange gives the antisymmetrized tree rule $\mathfrak c^\ddagger\mathfrak c\mathfrak c$.

$$
\begin{array}{c|c|c}
\text{external fields}&\text{internal loop lines}&
\text{1PI pole divided by its tree vertex}\\ \hline
\lambda,\lambda&\lambda,V&+1\\
\mathfrak c',\mathfrak c&\mathfrak c,V&-1/2\\
V,\lambda,\lambda&\lambda,\lambda,V\ ;\ V,V,\lambda&+1/2,\ +3/2\\
V,\mathfrak c',\mathfrak c&\mathfrak c,\mathfrak c,V\ ;\ V,V,\mathfrak c&+1/8,\ +3/8\\
V^\ddagger,\mathfrak c&V,\mathfrak c&-1/2\\
V^\ddagger,V,\mathfrak c&\mathfrak c,\mathfrak c,V\ ;\ V,V,\mathfrak c&+1/8,\ +3/8\\
\lambda^\ddagger,\lambda,\mathfrak c&\lambda,V,\mathfrak c&+1/2\\
\mathfrak c^\ddagger,\mathfrak c,\mathfrak c&\mathfrak c,V,\mathfrak c&+1/2
\end{array}
$$

$$
\begin{aligned}
\frac{16\pi^2\varepsilon}{\hbar g^2 C_2(\mathfrak g)}\,\mathcal L^{(1)}_{\rm pole}\big|_{\text{panels 1,2}}&=(\tfrac12+\tfrac32)\big(\tfrac g2 C_{ABC}\bar\lambda^A\gamma^\mu V_\mu{}^B\lambda^C\big),\\\text{panel 3:}\quad&-\tfrac12\big(-(\partial_\mu\mathfrak c^A)V^{\mu\ddagger}{}_A\big),\\\text{panels 4,5:}\quad&(\tfrac18+\tfrac38)\big(g(\partial^\mu\mathfrak c^{\prime}_A) C^A{}_{BC}V_\mu{}^B\mathfrak c^C\big),\\\text{panel 6:}\quad&+\tfrac12\big(g C^A{}_{BC}\mathfrak c^B\lambda_\alpha{}^C\lambda^{\ddagger\alpha}{}_A\big),\\\text{panels 7,8:}\quad&(\tfrac18+\tfrac38)\big(-g C^A{}_{BC}V_\mu{}^B\mathfrak c^C V^{\mu\ddagger}{}_A\big),\\\text{panel 9:}\quad&+\tfrac12\big(\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C\mathfrak c^\ddagger_A\big).
\end{aligned}
$$

Use adjoint matrices $g\operatorname{ad}(V_\mu)$ with $\operatorname{ad}(V_\mu)X=[V_\mu,X]$. The Feynman-gauge vector Hessian is $-\nabla^2g_{\mu\nu}+\nabla_\mu\nabla_\nu-\partial_\mu\partial_\nu-2g\operatorname{ad}(F_{\mu\nu})$.

![Pure-gluon vertices (3v). Three-gluon-vertex triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3v-physical.png)

For $V_{\mu_j}^{A_j}(p_j)$ with $u_j$, $p_1+p_2+p_3=0$, let $T_A=-\mathrm i t_A$ act by $\operatorname{ad}T_A(X)=[T_A,X]$. On $w$ this is $(u\otimes v)w=u(v\!\cdot w)$. Each vertex $1,2,3$ carries $(k_1,k_2,k_3)=(\ell+p_3+p_2,\ell+p_3,\ell)$ in colour order.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=\tfrac12\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\&\qquad\times \operatorname{tr}_{\rm Lor}\!\left[\prod_{j=1}^3\frac{\mathrm i\big[-(2k_j+p_j)\!\cdot u_j\,\mathbf1+(k_j-p_j)\otimes u_j+u_j\otimes(k_j+2p_j)\big]}{(k_j+p_j)^2}\right].\end{aligned}
$$

The logarithm has degree $-4$ in $\ell$. Set $n=\ell/|\ell|$ and take angular averages.

$$
\begin{aligned}\langle n_\mu n_\nu\rangle&=\frac{g_{\mu\nu}}4,\qquad \langle n_\mu n_\nu n_\rho n_\sigma\rangle=\frac{g_{\mu\nu}g_{\rho\sigma}+g_{\mu\rho}g_{\nu\sigma}+g_{\mu\sigma}g_{\nu\rho}}{24}.\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=\frac{13}{8}\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac g2 C_{ABC}(\partial_\mu V_\nu^A-\partial_\nu V_\mu^A)V^{\mu B}V^{\nu C}.
\end{aligned}
$$

![Pure-gluon vertices (3c). Directed ghost triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3c-physical.png)

Contract $V_{\mu_j}^{A_j}(p_j)$,$u_j$ in order $(k_1,k_2,k_3)=(\ell+p_3+p_2,\ell+p_3,\ell)$. Ghost derivatives give $-\mathrm i(k_j+p_j)\cdot u_j$ and loop closure $-1$.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=-\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\&\qquad\times \prod_{j=1}^3\frac{-\mathrm i(k_j+p_j)\!\cdot u_j}{(k_j+p_j)^2}.\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=-\frac{1}{24}\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac g2 C_{ABC}(\partial_\mu V_\nu^A-\partial_\nu V_\mu^A)V^{\mu B}V^{\nu C}.
\end{aligned}
$$

![Pure-gluon vertices (3f). Adjoint Majorana triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3f-physical.png)

On $V_{\mu_j}^{A_j}(p_j)$ contract $u_j$ in order $(k_1,k_2,k_3)=(\ell+p_3+p_2,\ell+p_3,\ell)$. Each internal $\not k_j+\not p_j$ meets $\not u_j$, with Pfaffian $-1/2$.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=-\tfrac12\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\\&\qquad\times \operatorname{tr}_{\mathbb C^4}\!\left[\prod_{j=1}^3\frac{-\mathrm i(\not k_j+\not p_j)\not u_j}{(k_j+p_j)^2}\right].\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=\frac{2}{3}\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac g2 C_{ABC}(\partial_\mu V_\nu^A-\partial_\nu V_\mu^A)V^{\mu B}V^{\nu C}.
\end{aligned}
$$

![Pure-gluon vertices (3s1). Cubic–quartic gluon bubble with cubic leg 1.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3s1-physical.png)

Insert cubic $V_{\mu_1}^{A_1}(p_1)$ and quartic $(2,3)$. Incoming $\ell$ fixes $\ell^2(\ell+p_1)^2$. The quadratic rule of $\tfrac12\operatorname{Tr}\log$ is $-1/2$.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=-\tfrac12\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int \frac{\mathrm d^d\ell}{(2\pi)^d}\\\&\quad\times\operatorname{tr}_{\rm Lor}\!\left[\frac{\big[-(u_2\!\cdot u_3)\mathbf1-u_2\otimes u_3+2u_3\otimes u_2\big]}{\ell^2}\;\frac{\mathrm i\big[-(2\ell+p_1)\!\cdot u_1\,\mathbf1+(\ell-p_1)\otimes u_1+u_1\otimes(\ell+2p_1)\big]}{(\ell+p_1)^2}\right].\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=-\frac94\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\mathrm i g C_{A_1A_2A_3}\prod_{j=1}^{3}V^{\mu_j A_j}(p_j)\big(p_{1\mu_2}g_{\mu_1\mu_3}-p_{1\mu_3}g_{\mu_1\mu_2}\big).
\end{aligned}
$$

![Pure-gluon vertices (3s2). Cubic–quartic gluon bubble with cubic leg 2.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3s2-physical.png)

Insert cubic $V_{\mu_2}^{A_2}(p_2)$ and quartic $(3,1)$. Incoming $\ell$ fixes $\ell^2(\ell+p_2)^2$. The quadratic rule of $\tfrac12\operatorname{Tr}\log$ is $-1/2$.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=-\tfrac12\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int \frac{\mathrm d^d\ell}{(2\pi)^d}\\\&\quad\times\operatorname{tr}_{\rm Lor}\!\left[\frac{\big[-(u_3\!\cdot u_1)\mathbf1-u_3\otimes u_1+2u_1\otimes u_3\big]}{\ell^2}\;\frac{\mathrm i\big[-(2\ell+p_2)\!\cdot u_2\,\mathbf1+(\ell-p_2)\otimes u_2+u_2\otimes(\ell+2p_2)\big]}{(\ell+p_2)^2}\right].\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=-\frac94\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\mathrm i g C_{A_2A_3A_1}\prod_{j=1}^{3}V^{\mu_j A_j}(p_j)\big(p_{2\mu_3}g_{\mu_2\mu_1}-p_{2\mu_1}g_{\mu_2\mu_3}\big).
\end{aligned}
$$

![Pure-gluon vertices (3s3). Cubic–quartic gluon bubble with cubic leg 3.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-3s3-physical.png)

Insert cubic $V_{\mu_3}^{A_3}(p_3)$ and quartic $(1,2)$. Incoming $\ell$ fixes $\ell^2(\ell+p_3)^2$. The quadratic rule of $\tfrac12\operatorname{Tr}\log$ is $-1/2$.

$$
\begin{aligned}\left.\mathcal L^{(1)}(u_1,u_2,u_3)\right|_{123,\,\rm drawn}&=-\tfrac12\hbar g^3 \operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\right)\int \frac{\mathrm d^d\ell}{(2\pi)^d}\\\&\quad\times\operatorname{tr}_{\rm Lor}\!\left[\frac{\big[-(u_1\!\cdot u_2)\mathbf1-u_1\otimes u_2+2u_2\otimes u_1\big]}{\ell^2}\;\frac{\mathrm i\big[-(2\ell+p_3)\!\cdot u_3\,\mathbf1+(\ell-p_3)\otimes u_3+u_3\otimes(\ell+2p_3)\big]}{(\ell+p_3)^2}\right].\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{V^3,\,\rm drawn}&=-\frac94\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\mathrm i g C_{A_3A_1A_2}\prod_{j=1}^{3}V^{\mu_j A_j}(p_j)\big(p_{3\mu_1}g_{\mu_3\mu_2}-p_{3\mu_2}g_{\mu_3\mu_1}\big).
\end{aligned}
$$

![Pure-gluon vertices (4v). Gluon box with legs (1)(2)(3)(4).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4v-physical.png)

Use trace $(1,2,3,4)$ on $V_{\mu_j}^{A_j}(p_j)$ with $p_1+p_2+p_3+p_4=0$. Group legs by $(1)(2)(3)(4)$. Extract degree $-4$ before setting external momenta to zero.

$$
\begin{aligned}
(k_1,\ldots,k_4)&=(\ell-p_1,\ell+p_3+p_4,\ell+p_4,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=-\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_4^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\prod_{j=1}^4\mathrm i[-(2k_j+p_j)\cdot u_j\,\mathbf1+(k_j-p_j)\otimes u_j+u_j\otimes(k_j+2p_j)]\big].
\end{aligned}
$$

The three independent contractions are $g_{\mu_1\mu_2}g_{\mu_3\mu_4}$, $g_{\mu_1\mu_3}g_{\mu_2\mu_4}$ and $g_{\mu_1\mu_4}g_{\mu_2\mu_3}$.

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[-\frac{47}{24}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-\frac{17}{24}g_{\mu_1\mu_3}g_{\mu_2\mu_4}-\frac{47}{24}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4t12). Gluon triangle with legs (1,2)(3)(4).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4t12-physical.png)

Extract degree $-4$ on vertex groups $(1,2)(3)(4)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell-p_1-p_2,\ell+p_4,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_3^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_1\!\cdot u_2)\mathbf1-u_1\otimes u_2+2u_2\otimes u_1\big] \mathrm i\big[-(2k_2+p_3)\cdot u_3\,\mathbf1+(k_2-p_3)\otimes u_3+u_3\otimes(k_2+2p_3)\big] \mathrm i\big[-(2k_3+p_4)\cdot u_4\,\mathbf1+(k_3-p_4)\otimes u_4+u_4\otimes(k_3+2p_4)\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{13}{8}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{5}{4}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4t23). Gluon triangle with legs (2,3)(4)(1).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4t23-physical.png)

Extract degree $-4$ on vertex groups $(2,3)(4)(1)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell-p_2-p_3,\ell+p_1,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_3^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_2\!\cdot u_3)\mathbf1-u_2\otimes u_3+2u_3\otimes u_2\big] \mathrm i\big[-(2k_2+p_4)\cdot u_4\,\mathbf1+(k_2-p_4)\otimes u_4+u_4\otimes(k_2+2p_4)\big] \mathrm i\big[-(2k_3+p_1)\cdot u_1\,\mathbf1+(k_3-p_1)\otimes u_1+u_1\otimes(k_3+2p_1)\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{5}{4}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{13}{8}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4t34). Gluon triangle with legs (3,4)(1)(2).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4t34-physical.png)

Extract degree $-4$ on vertex groups $(3,4)(1)(2)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell-p_3-p_4,\ell+p_2,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_3^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_3\!\cdot u_4)\mathbf1-u_3\otimes u_4+2u_4\otimes u_3\big] \mathrm i\big[-(2k_2+p_1)\cdot u_1\,\mathbf1+(k_2-p_1)\otimes u_1+u_1\otimes(k_2+2p_1)\big] \mathrm i\big[-(2k_3+p_2)\cdot u_2\,\mathbf1+(k_3-p_2)\otimes u_2+u_2\otimes(k_3+2p_2)\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{13}{8}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{5}{4}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4t41). Gluon triangle with legs (4,1)(2)(3).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4t41-physical.png)

Extract degree $-4$ on vertex groups $(4,1)(2)(3)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell-p_4-p_1,\ell+p_3,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_3^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_4\!\cdot u_1)\mathbf1-u_4\otimes u_1+2u_1\otimes u_4\big] \mathrm i\big[-(2k_2+p_2)\cdot u_2\,\mathbf1+(k_2-p_2)\otimes u_2+u_2\otimes(k_2+2p_2)\big] \mathrm i\big[-(2k_3+p_3)\cdot u_3\,\mathbf1+(k_3-p_3)\otimes u_3+u_3\otimes(k_3+2p_3)\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{5}{4}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{13}{8}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4b12). Gluon bubble with legs (1,2)(3,4).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4b12-physical.png)

Extract degree $-4$ on vertex groups $(1,2)(3,4)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell-p_1-p_2,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=-\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_2^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_1\!\cdot u_2)\mathbf1-u_1\otimes u_2+2u_2\otimes u_1\big] \big[-(u_3\!\cdot u_4)\mathbf1-u_3\otimes u_4+2u_4\otimes u_3\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[-g_{\mu_1\mu_2}g_{\mu_3\mu_4}+2g_{\mu_1\mu_3}g_{\mu_2\mu_4}-\frac{5}{2}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4b23). Gluon bubble with legs (2,3)(4,1).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4b23-physical.png)

Extract degree $-4$ on vertex groups $(2,3)(4,1)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell-p_2-p_3,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=-\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_2^2}\\
&\quad\times \operatorname{tr}_{\rm Lor}\!\big[\big[-(u_2\!\cdot u_3)\mathbf1-u_2\otimes u_3+2u_3\otimes u_2\big] \big[-(u_4\!\cdot u_1)\mathbf1-u_4\otimes u_1+2u_1\otimes u_4\big]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[-\frac{5}{2}g_{\mu_1\mu_2}g_{\mu_3\mu_4}+2g_{\mu_1\mu_3}g_{\mu_2\mu_4}-g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4c). Ghost box with legs (1)(2)(3)(4).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4c-physical.png)

Extract degree $-4$ on vertex groups $(1)(2)(3)(4)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_4)&=(\ell-p_1,\ell+p_3+p_4,\ell+p_4,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_4^2}\\
&\quad\times \prod_{j=1}^4[-\mathrm i(k_j+p_j)\cdot u_j].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{1}{24}g_{\mu_1\mu_2}g_{\mu_3\mu_4}+\frac{1}{24}g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{1}{24}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

![Pure-gluon vertices (4f). Majorana box with legs (1)(2)(3)(4).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-gluon-4f-physical.png)

Extract degree $-4$ on vertex groups $(1)(2)(3)(4)$ in trace order $(1,2,3,4)$.

$$
\begin{aligned}
(k_1,\ldots,k_4)&=(\ell-p_1,\ell+p_3+p_4,\ell+p_4,\ell),\\
\left.\mathcal L^{(1)}(u_1,u_2,u_3,u_4)\right|_{1234,\,\rm drawn}&=\frac{1}{2}\hbar g^4\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d k_1^2\cdots k_4^2}\\
&\quad\times \operatorname{tr}_{\mathbb C^4}\!\big[\prod_{j=1}^4[-\mathrm i(\not k_j+\not p_j)\not u_j]\big].
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathcal L_{\rm pole}^{(1)}\right|_{1234,\,\rm drawn}&=\frac{\hbar g^4}{16\pi^2\varepsilon}\,\operatorname{tr}_{\rm ad}\!\left(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4}\right)\,\prod_{j=1}^{4}V^{\mu_j A_j}(p_j)\\
&\quad\times\left[\frac{2}{3}g_{\mu_1\mu_2}g_{\mu_3\mu_4}-\frac{4}{3}g_{\mu_1\mu_3}g_{\mu_2\mu_4}+\frac{2}{3}g_{\mu_1\mu_4}g_{\mu_2\mu_3}\right].
\end{aligned}
$$

Permute the complete label $(A_j,\mu_j,p_j)$ and count each cyclic word once.

For $V_{\mu_j}^{A_j}(p_j)$ with $p_1+\cdots+p_n=0$, $u_j$ contracts leg $j$. A quartic corner adds $i,j$ and shifts loop momentum by $p_i+p_j$.

For incoming $p$ with polarization $u$ on line $k$, the gluon vertex and contact with $u,v$ are

$$
\begin{aligned}
&\mathrm i[-(2k+p)\cdot u\,g_{\mu\nu}+(k-p)_\mu u_\nu+(k+2p)_\nu u_\mu],\\
&-(u\cdot v)g_{\mu\nu}-u_\mu v_\nu+2v_\mu u_\nu .
\end{aligned}
$$

Extract radial degree $-4$ at large $|\ell|$. Vector, ghost and Majorana loops contribute $\tfrac12\operatorname{Tr}\log$,$-\operatorname{Tr}\log(-\partial\!\cdot\!\nabla)$,$-\tfrac12\operatorname{Tr}\log(\not\!\nabla)$.

$$
\big\langle n_\mu n_\nu n_\rho n_\sigma\big\rangle
=\frac{g_{\mu\nu}g_{\rho\sigma}+g_{\mu\rho}g_{\nu\sigma}+g_{\mu\sigma}g_{\nu\rho}}{24},\qquad
\log(1+x)=x-\tfrac12x^2+\tfrac13x^3-\tfrac14x^4+\cdots .
$$

$$
\begin{aligned}
\left.\begin{pmatrix}V\text{ triangle}\\\mathfrak c\text{ triangle}\\\lambda\text{ triangle}\\V\text{ bubbles}\end{pmatrix}\right|_{V^3,\,\rm pole} &=\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}\begin{pmatrix}13/8\\-1/24\\2/3\\-9/4\end{pmatrix}\frac{g}{2}C_{ABC}(\partial_\mu V_\nu{}^A-\partial_\nu V_\mu{}^A)V^{\mu B}V^{\nu C},\\\tfrac{13}{8}-\tfrac1{24}+\tfrac23-\tfrac94&=\tfrac{39-1+16-54}{24}=0.
\end{aligned}
$$

$$
\begin{array}{c|rrrr|r}
\text{three external gluons}&\text{gluon triangle}&\text{ghost triangle}&\text{Majorana triangle}
 &\text{three cubic–quartic bubbles}&\text{sum}\\ \hline
\Gamma^{(1)}_{VVV}/\text{tree}&13/8&-1/24&2/3&-9/4&0
\end{array}
$$

In cyclic order $(i,j,k)$ the leg-$i$ bubble gives $-9/4$ times tree tensor $g_{\mu_i\mu_j}p_{i\mu_k}-g_{\mu_i\mu_k}p_{i\mu_j}$.

With $(e_1,e_1,e_0)$,$(e_0,-e_0,0)$ the three UV residues relative to the tree are $-9/8,-9/8,0$.

The four-gluon pole is momentum-independent. Strip $\hbar g^4/(16\pi^2\varepsilon)$ from the $\operatorname{tr}_{\rm ad}(\operatorname{ad}V_\mu\operatorname{ad}V^\mu\operatorname{ad}V_\nu\operatorname{ad}V^\nu)$,$\operatorname{tr}_{\rm ad}(\operatorname{ad}V_\mu\operatorname{ad}V_\nu\operatorname{ad}V^\mu\operatorname{ad}V^\nu)$ coefficients.

$$
\begin{array}{c|rr}
\text{four-gluon loop}&\mu\mu\nu\nu&\mu\nu\mu\nu\\ \hline
\text{gluon box, four cubic vertices}&-47/48&-17/96\\
\text{gluon triangle, one quartic vertex}&23/8&-1\\
\text{gluon bubble, two quartic vertices}&-7/4&1\\
\text{ghost box}&1/48&1/96\\
\text{Majorana box}&1/3&-1/3\\ \hline
\text{sum}&1/2&-1/2
\end{array}
$$

Sum cyclic attachments in each row, retaining adjacent gluons at each quartic vertex.

Contract the the attachment table colour trace with $V_{\mu_1}^{A_1}(p_1)V_{\mu_2}^{A_2}(p_2)V_{\mu_3}^{A_3}(p_3)V_{\mu_4}^{A_4}(p_4)$ and project onto $g^{\mu_1\mu_2}g^{\mu_3\mu_4}$,$g^{\mu_1\mu_3}g^{\mu_2\mu_4}$,$g^{\mu_1\mu_4}g^{\mu_2\mu_3}$.

In cyclic order $u_1,u_2,u_3,u_4$ the coefficients multiply $(u_1\!\cdot u_2)(u_3\!\cdot u_4)$,$(u_1\!\cdot u_3)(u_2\!\cdot u_4)$,$(u_1\!\cdot u_4)(u_2\!\cdot u_3)$. Parentheses group legs at one vertex.

$$
\begin{array}{c|c|rrr}
\text{loop}&\text{ordered attachments}&12|34&13|24&14|23\\ \hline
V&(1)(2)(3)(4)&-47/24&-17/24&-47/24\\
V&(12)(3)(4)&13/8&-1&5/4\\
V&(12)(34)&-1&2&-5/2\\
\mathfrak c&(1)(2)(3)(4)&1/24&1/24&1/24\\
\lambda&(1)(2)(3)(4)&2/3&-4/3&2/3
\end{array}
$$

Multiply by $\hbar g^4\operatorname{tr}_{\rm ad}(\operatorname{ad}T_{A_1}\operatorname{ad}T_{A_2}\operatorname{ad}T_{A_3}\operatorname{ad}T_{A_4})/(16\pi^2\varepsilon)$ and permute colours with polarizations once per cyclic order.

The ghost box starts at $+\tfrac14\operatorname{tr}_{\rm ad}[(n^\mu\operatorname{ad}V_\mu)^4]$. Angular averaging gives $2/(4\cdot24)$ and $1/(4\cdot24)$.

The sum $-\tfrac14\operatorname{tr}_{\rm ad}[\operatorname{ad}V_\mu,\operatorname{ad}V_\nu][\operatorname{ad}V^\mu,\operatorname{ad}V^\nu]$ with $\operatorname{tr}_{\rm ad}(\operatorname{ad}T_A\operatorname{ad}T_B)=-C_2(\mathfrak g)\kappa_{AB}$ for $T_A=-\mathrm i t_A$ gives minus the local quartic counterterm.

The pole counterterm uses the counting functionals $\widehat{\mathcal{N}}_V := \int\mathrm{d}^4x\,V_\mu{}^A\widehat{V}^{\mu\ddagger}{}_A$ ($\widehat{V}^{\mu\ddagger}{}_A := V^{\mu\ddagger}{}_A + \partial^\mu\mathfrak{c}'_A$), $\mathcal{N}_\lambda := \int\mathrm{d}^4x\,\lambda_\alpha{}^A\lambda^{\ddagger\alpha}{}_A$ and $\mathcal{N}_{\mathfrak{c}} := \int\mathrm{d}^4x\,\mathfrak{c}^A\mathfrak{c}^\ddagger_A$:

$$
\left.S_{\mathrm{ct}}^{\mathrm{MS}}\right|_{\rm pole}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}\!
\left[-\tfrac32 g\frac{\partial S_0}{\partial g}
+\left\{S_0,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda-\mathcal N_{\mathfrak c}\right\}_d\right].\tag{2.14}
$$

> **At order $\mathcal N_\Phi=\int\Phi\Phi^\ddagger$ one obtains $\{\mathcal N_\Phi,\Phi\}_d=\Phi$,$\{\mathcal N_\Phi,\Phi^\ddagger\}_d=-\Phi^\ddagger$. Field and antifield rescalings are inverse.**

Thus $V_{\rm B}=Z_3^{1/2}V$ and $\lambda_{\rm B}=Z_2^{1/2}\lambda$.

The first term renormalizes the coupling. The antibracket rescales $V$,$\lambda$,$\mathfrak{c}$ and their antifields.

At zero antifields and constant ghosts the MS field part of (2.14) is

$$
\begin{aligned}
S_{\mathrm{ct}}^{\mathrm{MS}} = \frac{\alpha_{\mathfrak g}}{\varepsilon}\int\mathrm{d}^4x\,\Big[
  &\tfrac{1}{4}(\partial_\mu V_\nu{}^A - \partial_\nu V_\mu{}^A)^2 - \tfrac{g^2}{4}C^A{}_{BC}C^A{}_{EG}V_\mu{}^B V_\nu{}^C V^{\mu E}V^{\nu G}\\
  &- \tfrac{1}{2}\bar{\lambda}^{\alpha A}(\bar{\gamma}^\mu)_\alpha{}^\beta\big(\partial_\mu\lambda_\beta{}^A + 2g C^A{}_{BC}V_\mu{}^B\lambda_\beta{}^C\big) + \tfrac{1}{2}(\partial^\mu\mathfrak{c}'_A)\big(\partial_\mu\mathfrak{c}^A - g C^A{}_{BC}V_\mu{}^B\mathfrak{c}^C\big)\Big].
\end{aligned} \tag{2.14a}
$$

Inserting $\varepsilon\vartheta g\partial_g S_0$ differentiates every interaction vertex of one-loop effective-action pole $-\hbar S_{\rm ct}^{\mathrm{MS}}$ (Figure 2.3).

At fixed coupling the bracket varies the fields. Two loop powers of $g$ carry dimension $2\varepsilon$ beyond the classical vertex.

> **Figure 2.3**

![Figure 2.3 (a1L). Two cubic gluon vertices with marked left vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a1L-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[\tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma}\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{19}{12}p^2g_{\mu\nu}-\frac{11}{6}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3**

![Figure 2.3 (a1R). Two cubic gluon vertices with marked right vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a1R-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[\tfrac12 V_{\mu\rho\sigma}V_\nu{}^{\rho\sigma}\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{19}{12}p^2g_{\mu\nu}-\frac{11}{6}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3**

![Figure 2.3 (a2L). Closed Faddeev–Popov loop with marked left vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a2L-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\ell_\mu(\ell+p)_\nu\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{1}{12}p^2g_{\mu\nu}+\frac{1}{6}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3**

![Figure 2.3 (a2R). Closed Faddeev–Popov loop with marked right vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a2R-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\ell_\mu(\ell+p)_\nu\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[\frac{1}{12}p^2g_{\mu\nu}+\frac{1}{6}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3**

![Figure 2.3 (a3L). Closed adjoint Majorana loop with marked left vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a3L-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\tfrac12\operatorname{tr}[\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)]\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[-\frac{2}{3}p^2g_{\mu\nu}+\frac{2}{3}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3**

![Figure 2.3 (a3R). Closed adjoint Majorana loop with marked right vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a3R-physical.png)

The mark inserts $\varepsilon\vartheta g\partial_g$. Probes $V^{\mu A}(-p),V^{\nu B}(p)$ fix lines $\ell$,$\ell+p$.

$$
\begin{aligned}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\int\!\frac{\mathrm d^d\ell}{(2\pi)^d\ell^2(\ell+p)^2}\big[-\tfrac12\operatorname{tr}[\gamma_\mu\not\ell\gamma_\nu(\not\ell+\not p)]\big],\\(\varepsilon\vartheta g\partial_g g)g&=\varepsilon\vartheta g^2,\qquad \varepsilon\cdot\frac1{\varepsilon}=1,\\\lim_{\varepsilon\to0}\left.\Pi_{VV}\right|_{\rm marked}[V(-p),V(p)]&=\hbar\vartheta\alpha_{\mathfrak g}\,\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)\left[-\frac{2}{3}p^2g_{\mu\nu}+\frac{2}{3}p_\mu p_\nu\right].\end{aligned}
$$

> **Figure 2.3 (a4)**

![Figure 2.3 (a4). Local trace-anomaly insertion after restoration.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-scale-a4-physical.png)

The crossed vertex inserts $\hbar\vartheta\beta_1(g)\int F^2/(2g)$ on $V^{\mu A}(-p),V^{\nu B}(p)$. The bubbles double the transverse insertion. Equation (2.17) cancels the (2.16) field equations.

$$
\begin{aligned}\left.\int\mathrm d^4x\,F_{\rho\sigma}^A F_A^{\rho\sigma}\right|_{V^2}&=2\!\int\frac{\mathrm d^4p}{(2\pi)^4}\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)(p^2g_{\mu\nu}-p_\mu p_\nu),\\\frac{\beta_1(g)}{2g}&=\frac1{2g}\frac{-3g^3C_2(\mathfrak g)}{16\pi^2}=-\frac32\alpha_{\mathfrak g},\\\left.\mathcal A_{\rm dil}^{(1)}\right|_{V^2}&=-3\hbar\vartheta\alpha_{\mathfrak g}\!\int\frac{\mathrm d^4p}{(2\pi)^4}\kappa_{AB}V^{\mu A}(-p)V^{\nu B}(p)(p^2g_{\mu\nu}-p_\mu p_\nu).\end{aligned}
$$

$$
\begin{aligned}
\text{(a1,a2,a3)}\big|_{VV}&=\frac{\hbar\vartheta g^2 C_2(\mathfrak g)}{16\pi^2}\kappa_{AB}V_\mu{}^A(-p)\\&\quad\times\left[2\begin{pmatrix}19/12\\1/12\\-2/3\end{pmatrix}p^2g^{\mu\nu}+2\begin{pmatrix}-11/6\\1/6\\2/3\end{pmatrix}p^\mu p^\nu\right]V_\nu{}^B(p),\\\text{pole weights:}\quad&2(\tfrac{19}{12}+\tfrac{1}{12}-\tfrac23)=2,\qquad 2(-\tfrac{11}6+\tfrac16+\tfrac23)=-2.
\end{aligned}
$$

Cubic vertices obey $g\partial_g(g^2)=2g^2$. The massless tadpole vanishes. Contact (a4) differentiates $\hbar\vartheta\beta_1(g)\int F^A_{\mu\nu}F_A^{\mu\nu}/(2g)$ twice.

$$
\begin{aligned}
\text{one-loop insertion}&=-\hbar\varepsilon\vartheta\,g\partial_g S_{\rm ct}^{\mathrm{MS}},\\
\text{tree counterterm bracket}&=+\hbar\varepsilon\vartheta\,g^2(g\partial_g)
\!\left(g^{-2}S_{\rm ct}^{\mathrm{MS}}\right),\\
g^2(g\partial_g)(g^{-2} S_{\rm ct}^{\mathrm{MS}})&=g\partial_g S_{\rm ct}^{\mathrm{MS}}-2S_{\rm ct}^{\mathrm{MS}} .
\end{aligned}
$$

$$
\begin{aligned}
\lim_{\varepsilon\to0}\left\langle\Phi_1\cdots\Phi_m
\left(\Delta_{\rm dil}-\hbar\{S_0,\mathcal D_{\rm dil,1}\}_d\right)\right\rangle_{\rm ren}
&=\left\langle\Phi_1\cdots\Phi_m\!
\left[\lim_{\varepsilon\to0}(-2\varepsilon\vartheta\hbar S_{\rm ct}^{\mathrm{MS}})\right]\right\rangle_{\rm ren}
+\mathcal O(\hbar^2).
\end{aligned}\tag{2.15}
$$

> **Substituting (2.14) yields the exact one-loop bulk split**

$$
\left.S_{\mathrm{ct}}^{\mathrm{MS}}\right|_{\rm pole}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}\!
\left[-\tfrac32 g\frac{\partial S_0}{\partial g}
+\left\{S_0,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda-\mathcal N_{\mathfrak c}\right\}_d\right].\tag{2.14}
$$

$$
\begin{aligned}
\lim_{\varepsilon\to 0}\big(-2\varepsilon\,\vartheta\,\hbar\,S_{\mathrm{ct}}^{\mathrm{MS}}\big)
&= -\vartheta\,\hbar\,\beta_1(g)\frac{\partial S}{\partial g}
  - \hbar\Big\{S,\; -\vartheta\big(\gamma_V^{(1)}\widehat{\mathcal{N}}_V + \gamma_\lambda^{(1)}\mathcal{N}_\lambda + \gamma_{\mathfrak{c}}^{(1)}\mathcal{N}_{\mathfrak{c}}\big)\Big\}\\
&\stackrel{\Phi^\ddagger=\mathfrak{c}=\mathfrak{c}'=0}{=}
  -\vartheta\,\hbar\,\beta_1(g)\frac{\partial S}{\partial g}
  + \vartheta\,\hbar\sum_{\substack{\Lambda\in\{V,\lambda\}\\\mathrm{fields}}}\gamma_\Lambda^{(1)}\!\int\!\mathrm{d}^4x\,\Phi^\Lambda\frac{\delta_l S}{\delta\Phi^\Lambda},
\end{aligned} \tag{2.16}
$$

with $\beta_1(g) := -\frac{3 g^3 C_2(\mathfrak{g})}{16\pi^2}$, $\gamma_V^{(1)} := -\alpha_{\mathfrak g}$, $\gamma_\lambda^{(1)} := +\alpha_{\mathfrak g}$, and $\gamma_{\mathfrak{c}}^{(1)} := -\frac{g^2 C_2(\mathfrak{g})}{8\pi^2}$.

The $\{S, -\}$-exact counting functionals give field equations $\Phi^\Lambda\delta_lS/\delta\Phi^\Lambda$ on fields and the dilatation antifield counterterm

$$
\hbar\mathcal{D}_{\mathrm{dil},1} := -\hbar\,\vartheta\Big(\gamma_V^{(1)}\widehat{\mathcal{N}}_V + \gamma_\lambda^{(1)}\mathcal{N}_\lambda + \gamma_{\mathfrak{c}}^{(1)}\mathcal{N}_{\mathfrak{c}}\Big) \tag{2.17}
$$

cancels them identically.

An anomalous dimension changes the scale variation to $\Delta_{\mathrm{can}} \mapsto \Delta_{\mathrm{can}} + \gamma_\Phi(\hbar)$. A nonzero $\beta$-function breaks scale symmetry.

Since $g\frac{\partial S}{\partial g} = -\frac{1}{2}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu} - \{S, \widehat{\mathcal{N}}_V + \mathcal{N}_{\mathfrak{c}}\}$, the remainder represents the non-exact integrated trace anomaly in local cohomology $H^1(\mathscr{O}_{\mathrm{loc}}, s_0)$ [2] of functionals $\mathscr{O}_{\mathrm{loc}}$.

$$
\mathcal{A}_{\mathrm{dil}}^{(1)}
= +\vartheta\,\hbar\,\frac{\beta_1(g)}{2g}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu}
= -\vartheta\,\hbar\,\frac{3 g^2 C_2(\mathfrak{g})}{32\pi^2}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu} \neq 0\quad\text{in }H^1(\mathscr{O}_{\mathrm{loc}}, s_0). \tag{2.18}
$$

For a single letter only the antifield counterterm supplies $s_{\mathrm{dil},1}$. Here $S_{\mathrm{ct}}^{\mathrm{MS}}$ is $\vartheta$-free, and $+\varepsilon\vartheta\Phi^\Lambda$ in $\{S_0(\vartheta), \Phi^\Lambda\}_d$ multiplies a finite correlator.

Hence $s_{\mathrm{dil},1}\Phi^\Lambda = \{\mathcal{D}_{\mathrm{dil},1}, \Phi^\Lambda\} = -\vartheta\gamma_\Lambda^{(1)}\Phi^\Lambda$, which shifts $\Delta_{\mathrm{can}}(\Phi^\Lambda) \mapsto \Delta_{\mathrm{can}}(\Phi^\Lambda) + \gamma_\Lambda(\hbar)$ with the values below (2.16).

On composites this gives their anomalous dimension.

Insert $\mathcal O_\lambda=\tfrac12\kappa_{AB}\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B$ between separated gauginos and subtract their self-energies.

> **Renormalization of the gaugino bilinear**

![Gaugino bilinear (c1L). Scale variation at the upper gauge vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c1L-physical.png)

Insert $\mathcal O_\lambda=\tfrac12\kappa_{AB}\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B$ at $-p_1-p_2$ between the gauge vertices with probes $\bar\lambda^A(p_1),\lambda^B(p_2)$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm marked}&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\frac{\kappa_{AB}}2\bar\lambda^A(p_1)\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\gamma^M\not\ell\,\mathbf1\,(\not\ell+\not p_1+\not p_2)\gamma_M}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\lambda^B(p_2),\\\gamma^M\not\ell\,\mathbf1\,\not\ell\gamma_M&=d\ell^2\mathbf1,\qquad \left.\mathcal L^{(1)}\right|_{\rm unmarked,\,pole}=4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2),\\\lim_{\varepsilon\to0}\left.\mathcal L^{(1)}\right|_{\rm marked}&=\varepsilon\vartheta\cdot4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2)=4\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

![Gaugino bilinear (c1R). Scale variation at the lower gauge vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c1R-physical.png)

Insert $\mathcal O_\lambda=\tfrac12\kappa_{AB}\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B$ at $-p_1-p_2$ between the gauge vertices with probes $\bar\lambda^A(p_1),\lambda^B(p_2)$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm marked}&=\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\frac{\kappa_{AB}}2\bar\lambda^A(p_1)\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\gamma^M\not\ell\,\mathbf1\,(\not\ell+\not p_1+\not p_2)\gamma_M}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\lambda^B(p_2),\\\gamma^M\not\ell\,\mathbf1\,\not\ell\gamma_M&=d\ell^2\mathbf1,\qquad \left.\mathcal L^{(1)}\right|_{\rm unmarked,\,pole}=4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2),\\\lim_{\varepsilon\to0}\left.\mathcal L^{(1)}\right|_{\rm marked}&=\varepsilon\vartheta\cdot4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2)=4\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

![Gaugino bilinear (c2). Scale variation at the bilinear vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c2-physical.png)

Insert $\mathcal O_\lambda=\tfrac12\kappa_{AB}\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B$ at $-p_1-p_2$ between the gauge vertices with probes $\bar\lambda^A(p_1),\lambda^B(p_2)$.

$$
\begin{aligned}\left.\mathcal L^{(1)}\right|_{\rm marked}&=2\varepsilon\vartheta\,\hbar g^2 C_2(\mathfrak g)\frac{\kappa_{AB}}2\bar\lambda^A(p_1)\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\frac{\gamma^M\not\ell\,\mathbf1\,(\not\ell+\not p_1+\not p_2)\gamma_M}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}\lambda^B(p_2),\\\gamma^M\not\ell\,\mathbf1\,\not\ell\gamma_M&=d\ell^2\mathbf1,\qquad \left.\mathcal L^{(1)}\right|_{\rm unmarked,\,pole}=4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\,\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2),\\\lim_{\varepsilon\to0}\left.\mathcal L^{(1)}\right|_{\rm marked}&=2\varepsilon\vartheta\cdot4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2)=8\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

![Gaugino bilinear (c3). Scale variation of the local bilinear counterterm.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c3-physical.png)

The operator counterterm takes $\bar\lambda^A(p_1),\lambda^B(p_2)$ at $-p_1-p_2$. The scale ghost carries zero momentum.

$$
\begin{aligned}\hbar\delta\mathcal O_\lambda^{(1)}\big|_{p_1,p_2}&=-4\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2),\\2\varepsilon\vartheta\hbar\delta\mathcal O_\lambda^{(1)}\big|_{p_1,p_2}&=2\varepsilon\vartheta(-4)\frac{\hbar\alpha_{\mathfrak g}}{\varepsilon}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2)=-8\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

![Gaugino bilinear (c4L). Field renormalization on the barred gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c4L-physical.png)

Bracket $\{\mathcal D_{\rm dil,1},\mathcal O_\lambda\}$ acts on the barred external field with incoming momenta $p_1,p_2$,$\gamma_\lambda^{(1)}=\alpha_{\mathfrak g}$.

$$
\begin{aligned}\left.\hbar\{\mathcal D_{\rm dil,1},\mathcal O_\lambda\}\right|_{\rm marked}&=\frac{\kappa_{AB}}2\big[-\hbar\vartheta\gamma_\lambda^{(1)}\bar\lambda^{\mathcal A A}(p_1)\big]\lambda_{\mathcal A}{}^B(p_2),\\&=-\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

![Gaugino bilinear (c4R). Field renormalization on the unbarred gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-bil-c4R-physical.png)

Bracket $\{\mathcal D_{\rm dil,1},\mathcal O_\lambda\}$ acts on the unbarred external field with incoming momenta $p_1,p_2$,$\gamma_\lambda^{(1)}=\alpha_{\mathfrak g}$.

$$
\begin{aligned}\left.\hbar\{\mathcal D_{\rm dil,1},\mathcal O_\lambda\}\right|_{\rm marked}&=\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\big[-\hbar\vartheta\gamma_\lambda^{(1)}\lambda_{\mathcal A}{}^B(p_2)\big],\\&=-\hbar\vartheta\alpha_{\mathfrak g}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}(p_1)\lambda_{\mathcal A}{}^B(p_2).\end{aligned}
$$

Contract $\mathcal O_\lambda=\tfrac12\kappa_{AB}\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B$ with incoming $p_1,p_2$. The operator carries $-p_1-p_2$, the scale ghost zero. Both counterterms are local.

The bilinear inserts the identity between gauge vertices. At logarithmic degree $\gamma^M\not\ell\,\mathbf1\,\not\ell\gamma_M=d\ell^2\mathbf1$ gives residue $4\mathcal O_\lambda$.

$$
\begin{aligned}
\gamma^M\not\ell\,\mathbf1\,\not\ell\gamma_M&=d\ell^2\mathbf1,\qquad
\left.\Gamma^{(1)}_{\mathcal O_\lambda}\right|_{\rm pole}
=+\frac{4\alpha_{\mathfrak g}}{\varepsilon}\mathcal O_\lambda,\\
\delta\mathcal O_\lambda^{(1)}
&=-\frac{4\alpha_{\mathfrak g}}{\varepsilon}\mathcal O_\lambda,\qquad
[\mathcal O_\lambda]=\mathcal O_\lambda+\hbar\delta\mathcal O_\lambda^{(1)}+\mathcal O(\hbar^2).
\end{aligned}
$$

$$
\begin{aligned}
\begin{pmatrix}\mathrm{c1}\\\mathrm{c2}\\\mathrm{c3}\\\mathrm{c4}\end{pmatrix}_{\!\rm local}&=\frac{\hbar\vartheta g^2 C_2(\mathfrak g)}{16\pi^2}\begin{pmatrix}2\varepsilon(4/\varepsilon)\\2\varepsilon(4/\varepsilon)\\2\varepsilon(-4/\varepsilon)\\-1-1\end{pmatrix}\frac{\kappa_{AB}}2\bar\lambda^{\mathcal A A}\lambda_{\mathcal A}{}^B,\\8+8-8-2&=6.
\end{aligned}
$$

$$
\begin{array}{l|c}
\text{local term at the insertion}&
\text{coefficient of }\hbar\vartheta\,g^2 C_2(\mathfrak g)\mathcal O_\lambda/(16\pi^2)\\ \hline
\text{(c1) bulk insertion on the two cubic vertices}&\varepsilon g\partial_g(g^2)\,4/(g^2\varepsilon)=+8\\
\text{(c2) }\Delta_d(\mathcal O_\lambda)=3-2\varepsilon\text{ on the triangle}&(2\varepsilon)(4/\varepsilon)=+8\\
\text{(c3) the same variation on }\delta\mathcal O_\lambda^{(1)}&(2\varepsilon)(-4/\varepsilon)=-8\\
\text{(c4) }\{\mathcal D_{\rm dil,1},\mathcal O_\lambda\}_d&-1-1=-2\\ \hline
\text{sum}&+6
\end{array}
$$

Multiplicative renormalization identifies the classical variation's counterterm with the four-dimensional counterterm variation. Its evanescent remainder cancels (c2).

The bulk bracket has no local triangle pole here. $S_{\rm ct}^{\mathrm{MS}}$ has no scale ghost.

$$
\gamma_{\bar\lambda\lambda}^{(1)}
=-6\alpha_{\mathfrak g}=\frac{2\beta_1(g)}{g},\qquad
\mu\frac{\mathrm d}{\mathrm d\mu}\big(g^2[\mathcal O_\lambda]\big)=\mathcal O(\hbar^2).
$$

$$
\hat{s}_{\mathrm{dil}}\mathcal{O}_\lambda(x) = \big(s_{\mathrm{dil},0} + \hbar s_{\mathrm{dil},1} + \cdots\big)\mathcal{O}_\lambda(x)
= -\vartheta\Big(x^\nu\partial_\nu + \underbrace{3 - \frac{3\hbar g^2 C_2(\mathfrak{g})}{8\pi^2} + \mathcal{O}(\hbar^2)}_{\Delta_{\mathrm{quant}}(\mathcal{O}_\lambda)\;=\;\Delta_{\mathrm{can}}\,+\,\gamma_{\bar{\lambda}\lambda}(\hbar)}\Big)\mathcal{O}_\lambda(x). \tag{2.19}
$$

> **Inserting (2.18),(2.19) in the separated Ward identity gives the Callan–Symanzik equation,**

$$
\mathcal{A}_{\mathrm{dil}}^{(1)}
= +\vartheta\,\hbar\,\frac{\beta_1(g)}{2g}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu}
= -\vartheta\,\hbar\,\frac{3 g^2 C_2(\mathfrak{g})}{32\pi^2}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu} \neq 0\quad\text{in }H^1(\mathscr{O}_{\mathrm{loc}}, s_0). \tag{2.18}
$$

$$
\begin{aligned}
&\sum_{\substack{r\in\{1,\dots,m\}\\\mathrm{insertions}}}\Big\langle[\mathcal{O}_1(x_1)]\cdots\big[\big(x_r^\nu\partial_{x_r^\nu} + \Delta_{\mathrm{can}}(\mathcal{O}_r) + \gamma_{\mathcal{O}_r}(\hbar)\big)\mathcal{O}_r(x_r)\big]\cdots[\mathcal{O}_m(x_m)]\Big\rangle\\
&\qquad = -\frac{1}{\hbar}\frac{\beta(g)}{2g}\!\int\!\mathrm{d}^4y\,\Big\langle\big[F^A_{\mu\nu}F^{A\mu\nu}(y)\big][\mathcal{O}_1(x_1)]\cdots[\mathcal{O}_m(x_m)]\Big\rangle\qquad (x_i \neq x_j).
\end{aligned} \tag{2.20}
$$

Unlike (2.12), the scale Ward identity retains the non-exact bulk anomaly.

> **Differentiation at fixed bare parameters**

The one-loop pole factors give the same running directly.

Insert scale \(\mu^\varepsilon\) through \(g_B = \mu^\varepsilon Z_gg\). Differentiation at fixed bare parameters gives the same \(\beta\)-function and anomalous dimensions.

$$
\begin{aligned}
g_{\rm B}&=\mu^\varepsilon g\!\left(1-\frac{3\hbar g^2 C_2(\mathfrak g)}{32\pi^2\varepsilon}\right)+\mathcal O(\hbar^2),\\
0&=\varepsilon g Z_g+(Z_g+g\partial_gZ_g)\left.\mu\frac{\mathrm dg}{\mathrm d\mu}\right|_{g_{\rm B}},\\
\left.\mu\frac{\mathrm dg}{\mathrm d\mu}\right|_{g_{\rm B}}&=-\varepsilon g-\frac{3\hbar g^3 C_2(\mathfrak g)}{16\pi^2}+\mathcal O(\hbar^2).
\end{aligned}
$$

$$
\begin{aligned}
Z_3&=1+\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},&
Z_2&=1-\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon},&
\mathfrak c_{\rm B}&=\left(1+\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}\right)\mathfrak c,\\
\tfrac12\mu\partial_\mu\log Z_3&=-\hbar \alpha_{\mathfrak g},&
\tfrac12\mu\partial_\mu\log Z_2&=+\hbar \alpha_{\mathfrak g},&
\mu\partial_\mu\log Z_{\mathfrak c}&=-2\hbar \alpha_{\mathfrak g}.
\end{aligned}
$$

Use $C_2=C_2(\mathfrak g)$ through one loop for field factors and logarithmic derivatives, with the canonical ghost factor of (2.14).

Give external BV coordinate $g$, with antifield $g^\ddagger$, scale variation $\{\hbar\vartheta\beta_1(g)g^\ddagger,g\}=\hbar\vartheta\beta_1(g)$.

$$
\{\hbar\vartheta\beta_1(g)g^\ddagger,S\}_{g,g^\ddagger}
=+\hbar\vartheta\beta_1(g)\partial_gS,\qquad
-\hbar\vartheta\beta_1(g)\partial_g S+\hbar\vartheta\beta_1(g)\partial_g S=0 .
$$

This cancels the (2.16) bulk term in coupling space. Fixing $g$ gives (2.18).

## 2.6 Chiral $\mathrm{U}(1)_R$ anomaly in BMHV dimensional regularization

Pure $\mathcal{N}=1$ super Yang–Mills provides the axial anomaly.

Opposite gaugino phase rotations $\delta_R\lambda_\alpha{}^A = +\mathrm{i}\alpha_R(\gamma_5)_\alpha{}^\beta\lambda_\beta{}^A$, namely $\delta_R\lambda_a{}^A = +\mathrm{i}\alpha_R\lambda_a{}^A$ and $\delta_R\bar{\lambda}^{\dot{a}A} = -\mathrm{i}\alpha_R\bar{\lambda}^{\dot{a}A}$, preserve the classical action.

Measure tadpoles vanish, $\Delta_dS_{\mathrm{tot}} = 0$. The Adler–Bell–Jackiw anomaly [1,3] comes from the BMHV evanescent bracket $\{S_0, S_0\}_d \neq 0$ [7,4,6].

> **Background Card: BMHV continuation of $\gamma_5$ [ZK:bmhv-chiral-r-anomaly-qme]**

Continue the gaugino to $d = 4 - 2\varepsilon$ on $\mathbb{C}^4\otimes\widehat{\mathcal{S}}$ with evanescent spinor module $\widehat{\mathcal{S}}$. Use combined $\mathcal{A} = (\alpha, \hat{\alpha})$, physical $\mu, \nu$ and $d - 4$-dimensional evanescent indices $m, n$.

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

so that $\{\gamma^M, \gamma^N\} = 2g^{MN}\mathbf{1}$, $\bar{\gamma}^\mu = \gamma^\mu$ of Appendix A, and $\hat{\gamma}^m := \gamma_5\otimes\Gamma^m$; the Majorana conjugate is $\bar{\lambda}^{\mathcal{A}A} := \lambda_{\mathcal{B}}{}^AC_d^{\mathcal{B}\mathcal{A}}$.

Couple the gaugino variation to nondynamical odd axial source $\vartheta_R(\bar x)$ of ghost number one.

$$
S_0[\vartheta_R]=S_0+\int\mathrm d^dx\,
\mathrm i\vartheta_R(\bar x)(\gamma_5)_{\mathcal A}{}^{\mathcal B}
\lambda_{\mathcal B}{}^A\lambda^{\ddagger\mathcal A}{}_A .\tag{2.22}
$$

A smooth compactly supported source transfers $q=-p_1-p_2$, a constant source $q=0$, where $\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}(-p_1)_\sigma=0$.

Axial and gauge rotations commute. By $\vartheta_R(\bar x)^2=0$ the axial self-bracket vanishes pointwise.

> **Local variation of the regulated action**

$$
\begin{aligned}
\delta_R\!\left(\tfrac12\bar\lambda\gamma^M\nabla_M\lambda\right)
={}&\tfrac{\mathrm i}{2}(\partial_M\vartheta_R)\bar\lambda\gamma^M\gamma_5\lambda
+\tfrac{\mathrm i}{2}\vartheta_R\bar\lambda\{\gamma_5,\gamma^M\}\nabla_M\lambda,\\
\{\gamma_5,\bar\gamma^\mu\}&=0,\qquad
\{\gamma_5,\hat\gamma^m\}=2\hat\gamma^m\gamma_5,\qquad\hat\partial_m\vartheta_R=0 .
\end{aligned}
$$

The counterterm rescales the barred kinetic term by $-\hbar \frac{\alpha_{\mathfrak g}}{\varepsilon}$. Local axial rotations preserve the barred gauge vertex.

$$
\begin{aligned}
\Delta_{\rm chiral}[\vartheta_R]&:=\tfrac12\{S_{\rm tot}[\vartheta_R],S_{\rm tot}[\vartheta_R]\}_d
-\hbar\Delta_d S_{\rm tot}[\vartheta_R]\\
&=-\frac{\mathrm i}{2}\int\mathrm d^dx\,\vartheta_R
\bar\partial_\mu\!\left[\left(1-\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}\right)
\kappa_{AB}\bar\lambda^A\bar\gamma^\mu\gamma_5\lambda^B\right]\\
&\quad+\mathrm i\int\mathrm d^dx\,\vartheta_R\kappa_{AB}\bar\lambda^A\hat\gamma^m\gamma_5(\hat\nabla_m\lambda)^B
+\mathcal O(\hbar^2).
\end{aligned}\tag{2.23}
$$

In four dimensions $J_R^\mu=\tfrac{\mathrm i}{2}\kappa_{AB}\bar\lambda^A\bar\gamma^\mu\gamma_5\lambda^B$ obeys the classical equations-of-motion identity

$$
\partial_\mu J_R^\mu=\tfrac{\mathrm i}{2}\kappa_{AB}
\left[(\nabla_\mu\bar\lambda)^A\bar\gamma^\mu\gamma_5\lambda^B
-\bar\lambda^A\gamma_5\bar\gamma^\mu(\nabla_\mu\lambda)^B\right]=0
\quad\text{on classical solutions}.
$$

> **Axial-source graphs at nonzero momentum transfer**

![Figure 2.4 (a1). Closed Majorana triangle with gluon order 1, 2.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-axial-a1-physical.png)

Source $\mathrm i\vartheta_R\kappa_{AB}\bar\lambda^A\hat\gamma^m\gamma_5(\hat\nabla_m\lambda)^B$ carries $-p_1-p_2$. Gauge vertices carry $V_{\mu_1}^{A_1}(p_1)$,$V_{\mu_2}^{A_2}(p_2)$. All lines share $\hat\ell$ because the probes are barred.

The last denominators have parameters $u,v$ with $\Delta=u(1-u)p_1^2+v(1-v)(p_1+p_2)^2-2uv\,p_1\cdot(p_1+p_2)$. The shift sends $\hat\ell^2$ to $(d-4)\ell^2/d$.

$$
\begin{aligned}\left.\mathcal A^{(1)}\right|_{\vartheta_R V^2,\,\rm drawn}&=\mathrm i\hbar\alpha_{\mathfrak g}\int\frac{\mathrm d^4p_1\,\mathrm d^4p_2}{(2\pi)^8}\,\vartheta_R(-p_1-p_2)\,\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\kappa_{AB}V_\mu^A(p_1)V_\nu^B(p_2).\end{aligned}
$$

![Figure 2.4 (a2). Closed Majorana triangle with gluon order 2, 1.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-axial-a2-physical.png)

Source $\mathrm i\vartheta_R\kappa_{AB}\bar\lambda^A\hat\gamma^m\gamma_5(\hat\nabla_m\lambda)^B$ carries $-p_1-p_2$. Gauge vertices carry $V_{\mu_2}^{A_2}(p_2)$,$V_{\mu_1}^{A_1}(p_1)$. All lines share $\hat\ell$ because the probes are barred.

Exchanging both vector probes sends $\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}$ to $\varepsilon^{\nu\sigma\mu\rho}p_{2\sigma}p_{1\rho}$ with sign $+1$.

The last denominators have parameters $u,v$ with $\Delta=u(1-u)p_2^2+v(1-v)(p_1+p_2)^2-2uv\,p_2\cdot(p_1+p_2)$. The shift sends $\hat\ell^2$ to $(d-4)\ell^2/d$.

$$
\begin{aligned}\left.\mathcal A^{(1)}\right|_{\vartheta_R V^2,\,\rm drawn}&=\mathrm i\hbar\alpha_{\mathfrak g}\int\frac{\mathrm d^4p_1\,\mathrm d^4p_2}{(2\pi)^8}\,\vartheta_R(-p_1-p_2)\,\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\kappa_{AB}V_\mu^A(p_1)V_\nu^B(p_2).\end{aligned}
$$

![Figure 2.4 (b). Open axial derivative triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-axial-b-physical.png)

Insert $\vartheta_R(q)$ between $\bar\lambda^A(p_1),\lambda^B(p_2)$ with $q=-p_1-p_2$,$\ell_\pm=\ell\pm q/2$. The divergence of $J_R^\mu=\tfrac{\mathrm i}2\kappa_{AB}\bar\lambda^A\bar\gamma^\mu\gamma_5\lambda^B$ selects $\not q\gamma_5$.

$$
\begin{aligned}\not q\gamma_5&=\not\ell_+\gamma_5+\gamma_5\not\ell_- -2\hat{\not\ell}\gamma_5,\\\langle\hat\ell^2\rangle&=\tfrac{d-4}{d}\ell^2,\qquad \gamma^M\bar\gamma^\mu\gamma_5\gamma_M=(6-d)\bar\gamma^\mu\gamma_5,\\\left.\mathcal A^{(1)}\right|_{\rm derivative,\,\bar\lambda\lambda}&=\lim_{\varepsilon\to0}\frac{-2(d-4)(6-d)}{d\varepsilon}\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu=2\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu.\end{aligned}
$$

![Figure 2.4 (cL). Axial contact on the left gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-axial-cL-physical.png)

With axial momentum $q=-p_1-p_2$ cancel the upper fermion against the inverse Dirac factor at $\bar\lambda^A(p_1)$.

$$
\begin{aligned}\frac{\not\ell_+}{\ell_+^2}(\not\ell_+\gamma_5)\frac{\not\ell_-}{\ell_-^2}&=\gamma_5\frac{\not\ell_-}{\ell_-^2},\\\left.\left\langle\frac{\not\ell_-}{\ell_-^2}\right\rangle\right|_{q^1}&=-\left(\tfrac12-\tfrac1d\right)\frac{\not q}{\ell^2},\\\left.\mathcal A^{(1)}\right|_{\rm contact,\,\bar\lambda\lambda}&=\lim_{\varepsilon\to0}\frac{-2(d-4)(1/2-1/d)}{\varepsilon}\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu=\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu.\end{aligned}
$$

![Figure 2.4 (cR). Axial contact on the right gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-ch2-axial-cR-physical.png)

With axial momentum $q=-p_1-p_2$ cancel the lower fermion against the inverse Dirac factor at $\lambda^B(p_2)$.

$$
\begin{aligned}\frac{\not\ell_+}{\ell_+^2}(\gamma_5\not\ell_-)\frac{\not\ell_-}{\ell_-^2}&=\frac{\not\ell_+}{\ell_+^2}\gamma_5,\\\left.\left\langle\frac{\not\ell_+}{\ell_+^2}\right\rangle\right|_{q^1}&=+\left(\tfrac12-\tfrac1d\right)\frac{\not q}{\ell^2},\\\left.\mathcal A^{(1)}\right|_{\rm contact,\,\bar\lambda\lambda}&=\lim_{\varepsilon\to0}\frac{-2(d-4)(1/2-1/d)}{\varepsilon}\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu=\hbar\alpha_{\mathfrak g}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu.\end{aligned}
$$

Exchange the gluon slots and momenta $p_1,p_2$ together at axial momentum $-p_1-p_2$. The open current carries $q=\ell_+-\ell_-$ with UV numerator $\ell_\pm=\ell\pm q/2$.

Multiply source vertex $\mathrm i\,\vartheta_R\kappa_{AB}\bar\lambda^A\hat\gamma^m\gamma_5(\hat\nabla_m\lambda)^B$, closed Majorana factor $1/2$, spin trace $4\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}$ and hat triangle $-1/(32\pi^2)$ in each orientation.

Barred external momenta leave the same hat momentum on every line.

$$
\begin{aligned}
\operatorname{tr}_{\mathbb C^4}(\gamma_5\bar\gamma^\mu\bar\gamma^\rho\bar\gamma^\nu\bar\gamma^\sigma)
p_{1\rho}p_{2\sigma}&=4\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma},\qquad
C_{ACD}C_B{}^{CD}=C_2(\mathfrak g)\kappa_{AB},\\
\frac12\big(1+1\big)&=1\qquad\text{(Majorana loop and two external orderings)} .
\end{aligned}
$$

With $u,v\ge0$, $u+v\le1$, shift $\ell\mapsto\ell'=\ell+(u+v)p_1+vp_2$; the shifted denominator is $(\ell'^2+\Delta)^3$, where $\Delta=(u+v)(1-u-v)p_1^2+v(1-v)p_2^2+2v(1-u-v)p_1\!\cdot p_2$.

$$
\begin{aligned}
\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}
\frac{\hat\ell^2}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}
&=2\!\int_0^1\!\mathrm du\!\int_0^{1-u}\!\mathrm dv\,
\frac{d-4}{d}\frac{d}{4}\frac{\Gamma(\varepsilon)}{(4\pi)^{d/2}}\Delta^{-\varepsilon},\\
\lim_{\varepsilon\to0}(\cdots)&=2\cdot\tfrac12\cdot\frac{-2}{4(4\pi)^2}=-\frac1{32\pi^2},\\
(-\mathrm i)\,4\!\left(-\frac{1}{32\pi^2}\right)&=+\frac{\mathrm i}{8\pi^2}.
\end{aligned}
$$

$$
\begin{aligned}
\left.\mathrm i\int\mathrm d^dx\,\vartheta_R\kappa_{AB}\bar\lambda^A\hat\gamma^m\gamma_5
(\hat\nabla_m\lambda)^B\right|_{\rm one\ loop,\,V^2}^{d\to4}
={}&\frac{\mathrm i\hbar g^2 C_2(\mathfrak g)}{8\pi^2}
\int\!\frac{\mathrm d^4p_1\,\mathrm d^4p_2}{(2\pi)^8}\,\vartheta_R(-p_1-p_2)\\
&\times\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\kappa_{AB}V_\mu{}^A(p_1)V_\nu{}^B(p_2).
\end{aligned}\tag{2.24}
$$

For current momentum $q$ and gaugino momenta $\ell_\pm=\ell\pm q/2$, extract the UV coefficient of $\not q\gamma_5$.

$$
\begin{aligned}
\not q\gamma_5 &=\not\ell_+\gamma_5+\gamma_5\not\ell_- -2\hat{\not\ell}\gamma_5,\\
\left.\left\langle\frac{\not\ell_\pm}{\ell_\pm^2}\right\rangle_{\rm angular}\right|_{\text{linear in }q}
&=\pm\left(\tfrac12-\tfrac1d\right)\frac{\not q}{\ell^2},\qquad
\gamma^M\bar\gamma^\mu\gamma_5\gamma_M=(6-d)\bar\gamma^\mu\gamma_5 .
\end{aligned}
$$

The last term gives the derivative triangle. Commuting $\gamma_5$ through each endpoint gives its contact bubble.

$$
\begin{aligned}
\text{triangle:}\quad&
\lim_{\varepsilon\to0}\frac{-2(d-4)(6-d)}{d\varepsilon}=2,\\
\text{left and right bubbles:}\quad&
\lim_{\varepsilon\to0}\frac{-2(d-4)(1/2-1/d)}{\varepsilon}=1\quad\text{each},\\
2+1+1&=4=\lim_{\varepsilon\to0}\frac{(6-d)^2-(2-d)^2}{d\varepsilon}.
\end{aligned}
$$

The open line gives $+4\hbar \alpha_{\mathfrak g}$ times the current divergence. By $\partial_\mu\mapsto\mathrm i p_\mu$ the quadratic $\varepsilon^{\mu\nu\rho\sigma}\kappa_{AB}F^A_{\mu\nu}F^B_{\rho\sigma}$ kernel is $-4\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\kappa_{AB}V_\mu{}^A V_\nu{}^B$.

$$
\begin{aligned}
\text{upper left}=\text{upper right}&=\mathrm i\hbar \alpha_{\mathfrak g}\int\frac{\mathrm d^4p_1\,\mathrm d^4p_2}{(2\pi)^8}\,\vartheta_R(-p_1-p_2)\\&\quad\times\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\kappa_{AB}V_\mu{}^A(p_1)V_\nu{}^B(p_2),\\\begin{pmatrix}\text{open triangle}\\\text{left contact}\\\text{right contact}\end{pmatrix}&=\hbar \alpha_{\mathfrak g}\begin{pmatrix}2\\1\\1\end{pmatrix}\int\mathrm d^4x\,\vartheta_R\partial_\mu J_R^\mu.
\end{aligned}
$$

$$
\begin{aligned}
\Delta_{\rm chiral}[\vartheta_R]\big|_{\rm ren}
={}&-\int\mathrm d^4x\,\vartheta_R\partial_\mu[J_R^\mu]_{\rm ren}\\
&-\frac{\mathrm i\hbar g^2C_2(\mathfrak g)}{32\pi^2}
\int\mathrm d^4x\,\vartheta_R\varepsilon^{\mu\nu\rho\sigma}\kappa_{AB}F^A_{\mu\nu}F^B_{\rho\sigma}
+\mathcal O(\hbar^2).
\end{aligned}\tag{2.25}
$$

The bare bilinear's wavefunction pole in $Z_2 J_R^\mu$ cancels the one-loop vertex pole.

$$
\begin{aligned}
\lambda_{\rm B}&=Z_2^{1/2}\lambda,\qquad
J_{R,\rm B}^\mu=Z_2 J_R^\mu,\qquad
Z_2=1-\frac{\hbar \alpha_{\mathfrak g}}{\varepsilon}+\mathcal O(\hbar^2),\\
[J_R^\mu]_{\rm ren}
&=\left(1-4\hbar \alpha_{\mathfrak g}\right)J_{R,\rm B}^\mu+\mathcal O(\hbar^2).
\end{aligned}
$$

Finite axial renormalization restores the physical open-line normalization. With $y\notin\{x_1,\ldots,x_m\}$, (2.8) and (2.25) give the one-loop divergence.

$$
\begin{gathered}
\mathcal{A}_{\mathrm{chiral}}^{(1)}[\vartheta_R]
:= -\mathrm{i}\,\hbar\,\frac{g^2 C_2(\mathfrak{g})}{32\pi^2}\int\mathrm{d}^4x\,\vartheta_R(x)\,\varepsilon^{\mu\nu\rho\sigma}F^A_{\mu\nu}F^A_{\rho\sigma} \neq 0\quad\text{in }H^1(\mathscr{O}_{\mathrm{loc}}, s_0),\\[3pt]
\Big\langle\partial_\mu[J_R^\mu]_{\mathrm{ren}}(y)\,\Phi_1(x_1)\cdots\Phi_m(x_m)\Big\rangle
= -\mathrm{i}\,\hbar\,\frac{g^2 C_2(\mathfrak{g})}{32\pi^2}\,\Big\langle\big[\varepsilon^{\mu\nu\rho\sigma}F^A_{\mu\nu}F^A_{\rho\sigma}\big](y)\,\Phi_1(x_1)\cdots\Phi_m(x_m)\Big\rangle.
\end{gathered} \tag{2.26}
$$

At constant $\vartheta_R$ the integrated divergence vanishes for decaying fields and $\int\varepsilon^{\mu\nu\rho\sigma}\kappa_{AB}F^A_{\mu\nu}F^B_{\rho\sigma}=0$ in the topologically trivial perturbative sector.

Gauge variance of the Chern–Simons current prevents a gauge-invariant local counterterm for $\mathcal{A}_{\mathrm{chiral}}^{(1)}$ [2].

Instanton charge \(k\) gives the phase \(-2\mathrm{i}\vartheta_R\hbar C_2(\mathfrak{g})k\) of \(2C_2(\mathfrak{g})k\) gaugino zero modes, Fujikawa's Jacobian [16] from \(\{S_0, S_0\}_d\).

> **The Yang–Mills spurion $\theta$ absorbs the anomaly through local $\theta(x)$ and a constant integrated angle.**

$$
\begin{aligned}
S_\theta&=\frac{\mathrm i g^2}{64\pi^2}\int\mathrm d^4x\,\theta\,
\varepsilon^{\mu\nu\rho\sigma}\kappa_{AB}F^A_{\mu\nu}F^B_{\rho\sigma},\\
s\theta(x)&=2\hbar C_2(\mathfrak g)\vartheta_R(x),\qquad
\left\{\int\mathrm d^4x\,(s\theta)\theta^\ddagger,S_\theta\right\}_{\theta,\theta^\ddagger}
=-\mathcal A_{\rm chiral}^{(1)}[\vartheta_R].
\end{aligned}
$$

The angle, $\theta^\ddagger$, odd axial ghost $\vartheta_R$ and its antifield have ghost numbers zero, $-1$, $+1$ and $-2$, respectively.

## 2.7 Three fates of an evanescent master-equation defect

With supersymmetry (§3), these examples give the three possible evanescent defects $\frac{1}{2}\{S_0, S_0\}_d \neq 0$.

> **(1) Scale symmetry has $\{S, -\}$-exact anomalous dimensions, restored at fixed coupling by $\hbar\mathcal{D}_{\mathrm{dil},1}$, and the non-exact parity-even trace anomaly (2.18).**

$$
\mathcal{A}_{\mathrm{dil}}^{(1)}
= +\vartheta\,\hbar\,\frac{\beta_1(g)}{2g}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu}
= -\vartheta\,\hbar\,\frac{3 g^2 C_2(\mathfrak{g})}{32\pi^2}\int\mathrm{d}^4x\,F^A_{\mu\nu}F^{A\mu\nu} \neq 0\quad\text{in }H^1(\mathscr{O}_{\mathrm{loc}}, s_0). \tag{2.18}
$$

> **(2) Chiral $\mathrm{U}(1)_R$ symmetry requires finite axial-current renormalization and has the non-exact parity-odd anomaly (2.26) from $\frac{1}{2}\{S_0, S_0\}_d$.**

$$
\begin{gathered}
\mathcal{A}_{\mathrm{chiral}}^{(1)}[\vartheta_R]
:= -\mathrm{i}\,\hbar\,\frac{g^2 C_2(\mathfrak{g})}{32\pi^2}\int\mathrm{d}^4x\,\vartheta_R(x)\,\varepsilon^{\mu\nu\rho\sigma}F^A_{\mu\nu}F^A_{\rho\sigma} \neq 0\quad\text{in }H^1(\mathscr{O}_{\mathrm{loc}}, s_0),\\[3pt]
\Big\langle\partial_\mu[J_R^\mu]_{\mathrm{ren}}(y)\,\Phi_1(x_1)\cdots\Phi_m(x_m)\Big\rangle
= -\mathrm{i}\,\hbar\,\frac{g^2 C_2(\mathfrak{g})}{32\pi^2}\,\Big\langle\big[\varepsilon^{\mu\nu\rho\sigma}F^A_{\mu\nu}F^A_{\rho\sigma}\big](y)\,\Phi_1(x_1)\cdots\Phi_m(x_m)\Big\rangle.
\end{gathered} \tag{2.26}
$$

> **(3) For $\mathcal{N}=1$ supersymmetry a finite local counterterm absorbs the $s_0$-exact defect, giving $\hat{s}^2 = 0$ and zero in (2.12).**

$$
\begin{gathered}
\sum_{\substack{r\in\{1,\dots,m\}\\\mathrm{insertions}}}(-1)^{|\mathcal{O}_1|+\cdots+|\mathcal{O}_{r-1}|}\Big\langle[\mathcal{O}_1](x_1)\cdots[\hat{s}\mathcal{O}_r](x_r)\cdots[\mathcal{O}_m](x_m)\Big\rangle = 0\qquad(x_i \neq x_j),\\
\hat{s} = s_0 + \hbar s_1 + \hbar^2 s_2 + \cdots.
\end{gathered} \tag{2.12}
$$

On composites $s_1, s_2, \dots$ plays the role of the scale anomalous dimensions.
