# 9 The full one-loop BV symmetry structure of $\mathcal{N}=4$ super Yang–Mills theory

> In $\mathcal{N}=1$ notation $\mathcal{N}=4$ SYM has $\mathfrak{g} = \mathfrak{su}(N)$, three adjoints $\Phi^i$ and superpotential $W = g\,\varepsilon_{ijk}\operatorname{tr}\Phi^i[\Phi^j,\Phi^k]$ up to normalization. Use §4 with $\mathcal{R} = 3\cdot\mathrm{adj}$. For $\gamma_\Phi = 0$, (7.7) gives $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$.

$$
\begin{gathered}\gamma(J_I) = (\overline{W} W)^I{}_I\,J_I + 2\sum_{\substack{K,L\\\mathrm{flavours}}}\overline{W}^{IKL}W_{IKL}\,J_K,\qquad
\gamma\big(\mathcal{O}_{\mathrm{Kon}}\big) = 6\sum_{\substack{I\\\mathrm{flavours}}}\gamma_I\,J_I,\\
\gamma(\bar{\phi}_I\bar{\phi}_J) = \gamma(\hat{\psi}_+{}^I\hat{\psi}_+{}^J) = \gamma_I + \gamma_J,\end{gathered} \tag{7.7}
$$

> On the descendant $\bar{\phi}_I\hat{\psi}_+{}^I$, $Q_1$ produces $\operatorname{tr}_\mathcal{R}(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$ by Proposition 5.2, the first component of the Konishi anomaly (7.9).

$$
\langle\bar{\phi}_I, \hat{\psi}_+{}^I\rangle_1 = \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\,T(\mathcal{R})\,\kappa_{CD}\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}D},\qquad \operatorname{tr}_\mathcal{R}(t_At_B) = T(\mathcal{R})\kappa_{AB}, \tag{7.9}
$$

In general $\mathcal{N}=1$ this coefficient is independent of the anomalous dimension.

The superconformal algebra relates $Q$, $S$ and $D$ by

$$
\{Q, S\} = D + M + R,
$$

Here $M$ generates a rotation and $R$ an $R$ transformation. The bracket relates lifting by $Q_1$ to $\gamma$.

The one-loop $\mathcal{N}=4$ spectrum is known [22, 20].

## 9.1 Superconformal symmetry ties lifting to anomalous dimensions

We use the complexified superconformal algebra $\mathfrak{psl}(4|4)$, with Lorentzian real form $\mathfrak{psu}(2,2|4)$.

Even generators are $P_b$, $K_b$ ($b\in\mathbb{C}^4$), $M_\omega$, $\Delta$ acting by $2x^\mu\partial_\mu$, and $R_r$ in $\mathfrak{sl}(4)_R$.

Its odd part is $\Sigma\oplus\Sigma^*$,

$$
\Sigma = \mathbb{S}_+\otimes\mathbf{4}\;\oplus\;\mathbb{S}_-\otimes\bar{\mathbf{4}},\qquad \Sigma^* = \mathbb{S}_+\otimes\bar{\mathbf{4}}\;\oplus\;\mathbb{S}_-\otimes\mathbf{4}, \tag{9.1}
$$

$\mathbb{S}_\pm$ are chiral and antichiral spinors ($a$, $\dot{a}$ in Appendix A). $\mathbf{4}\cong\mathbb{C}^4$ is the fundamental of $\mathfrak{sl}(4)_R$.

$\xi\in\Sigma$ labels $Q(\xi)$ ($Q$ on $\mathbb{S}_+\otimes\mathbf{4}$, $\bar{Q}$ on $\mathbb{S}_-\otimes\bar{\mathbf{4}}$), and $\eta\in\Sigma^*$ labels $S(\eta)$ ($S$ on $\mathbb{S}_+\otimes\bar{\mathbf{4}}$, $\bar{S}$ on $\mathbb{S}_-\otimes\mathbf{4}$).

The brackets used below are

$$
\begin{gathered}
[\Delta,\xi] = -\xi,\qquad [\Delta,\eta] = +\eta,\qquad [\xi_1,\xi_2] = P_{\Gamma(\xi_1,\xi_2)},\qquad [\eta_1,\eta_2] = K_{\Gamma(\eta_1,\eta_2)},\\
[\xi,\eta] = \tfrac{1}{2}(\xi,\eta)\,\Delta + M_{\xi\eta} + R_{\xi\eta},\qquad [K_b,P_{b'}] = (b,b')\,\Delta - 2M_{b\wedge b'},
\end{gathered} \tag{9.2}
$$

$(\xi,\eta)$ pairs $\Sigma$ with $\Sigma^*$. $\Gamma(\cdot,\cdot)\in\mathbb{C}^4$ is the Clifford vector bilinear. $\xi,\eta$ determines rotation $M_{\xi\eta}$ and $R$-generator $R_{\xi\eta}$. The fifth bracket is $\{Q,S\} = D+M+R$.

In radial quantization $Q(\xi)^\dagger = -S(\bar{\xi})$, with $\bar{\xi}\in\Sigma^*$ the conjugate parameter and $(\xi,\bar{\xi}) > 0$ [5].

For a superconformal primary $\mathcal{O}$ ($S\mathcal{O} = 0$) of dimension $\Delta_{\mathcal{O}}$, the fifth bracket gives

$$
\big\|Q(\xi)\mathcal{O}\big\|^2 = (\xi,\bar{\xi})\,\big(\Delta_{\mathcal{O}} - \Delta_{\mathrm{BPS}}(\xi,\mathcal{O})\big)\,\|\mathcal{O}\|^2, \tag{9.3}
$$

Spin and $R$-charge determine the $M_{\xi\bar{\xi}} + R_{\xi\bar{\xi}}$-eigenvalue $\Delta_{\mathrm{BPS}}(\xi,\mathcal{O})$.

If the free-field operator saturates the bound, then at one loop $\|Q(\xi)\mathcal{O}\|^2 = \hbar(\xi,\bar{\xi})\gamma\|\mathcal{O}\|^2 + \mathcal{O}(\hbar^2)$.

Cubic vertices produce $Q(\xi)\mathcal{O}$ classically, and $Q_1$ supplies its one-loop correction.

Unitarity requires $\gamma\ge 0$. The class lifts iff $\gamma\neq 0$.

Proposition 9.3(3) gives the corresponding local Ward identity.

## 9.2 The one-loop BV structure with all superconformal generators

For $\mathfrak{g} = \mathfrak{su}(N)$ the adjoints are gauge field $V_\mu{}^A$, six real scalars $\phi_m{}^A$ in the $\mathfrak{so}(6)\cong\mathfrak{sl}(4)_R$ vector, Weyl gauginos $\lambda_a{}^{iA}$ in $\mathbf{4}$, conjugates $\bar{\lambda}^{\dot{a}}{}_i{}^A$ and ghost $\mathfrak{c}^A$. Flavour label $i\in\{1,\dots,4\}$ extends Paper III [27].

Reduce ten-dimensional SYM [8] with weight $\mathrm{e}^{-S/\hbar}$ and couple the antifields as in §2 to obtain $S$.

Values are quoted in the ’t Hooft coupling $g^2C_2(\mathfrak{g}) = g^2N$.

Each $\mathfrak{psl}(4|4)$ generator $x$ has an opposite-statistics constant ghost $c^x$. For odd generators $\xi$, $\eta$ commute.

They generate the Chevalley–Eilenberg algebra $\mathbb{A}_{\mathfrak{psl}}$ with differential $\mathrm{d}_{\mathbb{A}}$, and the extended action $S_{\mathrm{ext}} = S_{\mathrm{free}} + S_{\mathrm{int,ext}}$ obeys

$$
S_{\mathrm{ext}} = S + S^{(1)} + S^{(2)},\qquad (Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}})S_{\mathrm{int,ext}} + \tfrac{1}{2}\{S_{\mathrm{int,ext}}, S_{\mathrm{int,ext}}\} = 0, \tag{9.4}
$$

with $S^{(k)}$ of degree $k$ in the constant ghosts.

Term $S^{(1)}$ couples antifields linearly to the classical conformal Killing vector and spinor transformations, with $\epsilon(x) = \xi + x^\mu\Gamma_\mu\eta$.

On-shell gaugino closure requires the antifield bilinear in $S^{(2)}$. The ghost antifield generates the field-dependent gauge transformation ($\mathfrak{c}^\ddagger$ for $\mathcal{N}=1$ in Paper III).

We write $s_{\mathrm{ext}} := Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}} + \{S_{\mathrm{int,ext}},-\}$.

Gauge fixing needs $Q^{\mathrm{GF}}$ obeying (3.2) with $H = -\nabla^2$.

On the minimal fields every covariant, scale-free first-order operator with $[Q_{\mathrm{BV}},Q^{\mathrm{GF}}] = -\nabla^2$ has $(Q^{\mathrm{GF}})^2\neq 0$.

Add antighost $\mathfrak{c}'_A$ and its antifield, integrate out the Nakanishi–Lautrup field and choose

$$
\Psi = \int\mathrm{d}^4x\;\mathfrak{c}'_A\,\partial^\mu V_\mu{}^A. \tag{9.5}
$$

Each linear covariant gauge built on (9.5) fixes $Q^{\mathrm{GF}}$ uniquely. Only Feynman gauge has vanishing $(Q^{\mathrm{GF}})^2$. Then $P(\varepsilon,L)$ in (3.7) multiplies each Feynman propagator by $\mathrm{e}^{-\varepsilon k^2} - \mathrm{e}^{-Lk^2}$.

Varying $\partial^\mu V_\mu$ by $Q$, $S$, $K$ gives $S^{(1)}$ gaugino–antighost vertices along $Q(\xi)$ and $S(\eta)$, and gauge–antighost coupling along $K_b$ in the equivariant master equation (§1).

Apply §3 over the ghost algebra $\mathbb{A}_{\mathfrak{psl}}$ through one loop.

> **Definition 9.1** (One-loop equivariant quantization).

A *one-loop equivariant quantization* is a family of effective interactions with coefficients in $\mathbb{A}_{\mathfrak{psl}}$,

$$
S_{\mathrm{int}}[L] := \lim_{\varepsilon\to 0^+}\Big(-\hbar\log\Big(\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\,\mathrm{e}^{-(S_{\mathrm{int,ext}} + S^{\mathrm{CT}}_{\mathrm{int}}(\varepsilon) + \hbar F_1)/\hbar}\Big)\Big),\qquad L > 0, \tag{9.6}
$$

with local singular $S^{\mathrm{CT}}_{\mathrm{int}}(\varepsilon)$ (Input 3.3(1)) and finite local $\hbar F_1$ of degree zero and dimension four. At each Wilsonian scale $L > 0$,

$$
(Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}})S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = \mathcal{O}(\hbar^2). \tag{9.7}
$$

By Input 3.3(3) the defect at $F_1 = 0$ is an $s_{\mathrm{ext}}$-closed local obstruction $O_1$, and (9.7) requires $O_1 = s_{\mathrm{ext}}F_1$.

Paper III [27] treats Poincaré supersymmetry to all orders. Here $s_{\mathrm{ext}}F_1 = O_1$ is solved on two-field functionals for the stated generators and pairs.

Over $\mathbb{A}_{\mathfrak{psl}}$, Proposition 3.5(1) gives renormalized $\mathcal{O}_R[L]$ and the unique local differential $\hat{s} = s_{\mathrm{ext}} + \hbar s_1 + \mathcal{O}(\hbar^2)$ satisfying

$$
\hat{s}_L\big(\mathcal{O}_R[L]\big) = \big(\hat{s}\,\mathcal{O}\big)_R[L], \tag{9.8}
$$

where $\hat{s}_L$ is the differential of Proposition 3.5 with $Q_{\mathrm{BV}}$ replaced by $Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}}$.

Expanding $\hat{s}$ in constant ghosts gives the generator components.

> **Definition 9.2** (One-loop superconformal components).

For a local operator $\mathcal{O}$, expand

$$
\hat{s}\,\mathcal{O} = \hat{s}^{(0)}\mathcal{O} + \sum_{\substack{x\\\mathrm{basis\ of\ }\mathfrak{psl}(4|4)}} c^x\,X_\hbar(x)\,\mathcal{O} + \mathcal{O}\big(c^2\big),\qquad X_\hbar(x) = X_0(x) + \hbar X_1(x) + \mathcal{O}(\hbar^2), \tag{9.9}
$$

with $\hat{s}^{(0)}$ the renormalized BRST differential and $X_0(x)$ the classical action of $x$.

Write $Q_\hbar(\xi) := X_\hbar(\xi)$ and $S_\hbar(\eta) := X_\hbar(\eta)$.

On the four summands of (9.1), the order-$\hbar$ components of $Q_\hbar$, $S_\hbar$ are $Q_1$, $\bar{Q}_1$, $S_1$, $\bar{S}_1$. Also,

$$
D_1 := X_1(\Delta),\qquad K_1(b) := X_1(K_b). \tag{9.10}
$$

At the origin $X_0(\Delta)\mathcal{O} = 2\Delta_{\mathrm{can}}(\mathcal{O})\mathcal{O}$, so $D_1 = 2\gamma$ with $\gamma$ the $\hbar$ coefficient of $\gamma_{\mathcal{O}}(\hbar)$.

Under the twist the $Q_\hbar(\xi)$ give the physical $Q_\hbar$ of Paper III [27].

The cutoff preserves $P$, $M$ and $R$. Arity two in (9.7) fixes $\Delta$, $M$ and $R$; normalization $X_1(P_b) = 0$ fixes $P$.

Hence

$$
X_1(P_b) = X_1(M_\omega) = X_1(R_r) = 0 .
$$

In dimensional reduction with restored master equation these components vanish on covariantly continued operators. Then $D_1$ equals $-2$ times the composite pole residue.

Finite counterterms change the other components. Replacing $\mathrm{e}^{-v}$ by $\mathrm{e}^{-v^k}$ with $k \ge 1$ preserves the regulator class.

## 9.3 What the one-loop components determine

Grade the classical BRST cohomology $\mathbb{V} = \bigoplus_w\mathbb{V}_w$ of local operators at the origin by $w$, with $\dim\mathbb{V}_w

At order $\hbar$, $\hat{s}^2 = 0$ makes $s^{(0)}_1$ closed at ghost number one on closed inputs. Semisimple $\mathfrak{g}$ gives exactness [1], so a finite counterterm removes $s^{(0)}_1$.

There $X_\hbar(x)$ induces operators on $\mathbb{V}\otimes\mathbb{C}[\hbar]/(\hbar^2)$, and we set

$$
\rho_\hbar(x) := -X_\hbar(x) = \rho_0(x) + \hbar\rho_1(x). \tag{9.11}
$$

Locality, $L$-independence and absence of other scales force the shifts $1$, $\frac{1}{2}$, $0$, $-\frac{1}{2}$ and $-1$ for $P$, $Q$, $(M,\Delta,R)$, $S$ and $K$.

Coupling rigidity requires dimension-four, degree-zero local $s_{\mathrm{ext}}$-cohomology to be spanned by $S - S^{(2)}$ (vanishing ghost arity one) and $G_B$. Hypercharge $B$ acts on $\mathfrak{psl}(4|4)$ by $+1$ on $\mathbb{S}_+\otimes\mathbf{4}$, $\mathbb{S}_-\otimes\mathbf{4}$, by $-1$ on $\mathbb{S}_-\otimes\bar{\mathbf{4}}$, $\mathbb{S}_+\otimes\bar{\mathbf{4}}$ and by $0$ on even generators.

> **Background Card: First-order deformations of a representation [ZK:11-lie-reps-gram]**

Representation $\rho_0 + \hbar\rho_1$ modulo $\hbar^2$ requires $\rho_1([x,y]) = [\rho_1(x),\rho_0(y)\} + [\rho_0(x),\rho_1(y)\}$. Conjugation by $1 + \hbar e$ adds $[\rho_0(x), e]$. Whitehead’s lemma annihilates the deformation space $H^1(\mathfrak{a};\operatorname{End}\mathbb{U})$ for semisimple algebras and finite-dimensional modules.

> **Proposition 9.3** (What the one-loop components determine).

Let $S_{\mathrm{int}}[L]$ be a one-loop equivariant quantization with $X_1(P_b) = X_1(M_\omega) = X_1(R_r) = 0$, and $\rho_\hbar$ as in (9.11).

(1) *Algebra.*

$\rho_\hbar$ is a representation of $\mathfrak{psl}(4|4)$ on $\mathbb{V}\otimes\mathbb{C}[\hbar]/(\hbar^2)$.

For $\xi,\xi'\in\Sigma$, $\eta\in\Sigma^*$, $b,b'\in\mathbb{C}^4$,

$$
\begin{gathered}
  \{Q_1(\xi), S_0(\eta)\} + \{Q_0(\xi), S_1(\eta)\} = -\tfrac{1}{2}(\xi,\eta)\,D_1,\qquad
  \{Q_1(\xi), Q_0(\xi')\} + \{Q_0(\xi), Q_1(\xi')\} = 0,\\
  [K_1(b), P_0(b')] = -(b,b')\,D_1,\qquad [D_1, Q_0(\xi)] = [D_1, S_0(\eta)] = 0.
  \end{gathered} \tag{9.12}
$$

(2) *Scheme independence.*

Under coupling rigidity, changing cutoff or finite counterterms in a restored prescription sends $\rho_1$ to $\rho_1 + [\rho_0, e] - a\,\rho_0\circ B$ with weight-preserving $e\in\operatorname{End}(\mathbb{V})$ and scalar $a\in\mathbb{C}$.

Thus $D_1$, its eigenvectors and eigenvalues on every $\mathbb{V}_w$ are invariant.

(3) *Lifting identity.*

If $c_0\in\mathbb{V}_{w_0}$ obeys $D_1c_0 = 2\gamma\,c_0$ and $S_0(\eta)c_0 = S_1(\eta)c_0 = 0$, then

$$
S_0(\eta)\,Q_1(\xi)\,c_0 + S_1(\eta)\,Q_0(\xi)\,c_0 = -\gamma\,(\xi,\eta)\,c_0 ; \tag{9.13}
$$

if moreover $Q_0(\xi)c_0 = 0$ and $\gamma(\xi,\eta)\neq 0$, then $Q_1(\xi)c_0\neq 0$.

(4) *Protection.*

Let $\mathbb{M}\subset\mathbb{V}$ be a simple $\rho_0$-direct summand generated by its lowest-weight space $\mathbb{M}_{\mathrm{top}}$. Denote the $\mathbb{M}\to\mathbb{M}$ block of $\rho_1$ by $\rho_1^{\mathbb{M}}$.

If $D_1|_{\mathbb{M}} = 0$, one weight-preserving $e_{\mathbb{M}}$ gives $\rho_1^{\mathbb{M}} = [\rho_0, e_{\mathbb{M}}]$. A single finite counterterm removes all one-loop components on $\mathbb{M}$.

> *Proof.*

*(1).*

Ghost arity two in $\hat{s}^2 = 0$, (9.7) over $\mathbb{A}_{\mathfrak{psl}}$, makes $\rho_\hbar$ a representation modulo $\hbar^2$. On $(\xi,\eta)$, $(\xi,\xi')$, $(K_b,P_{b'})$, $(\Delta,\xi)$, $(\Delta,\eta)$ with $X_1(P_b) = X_1(M_\omega) = X_1(R_r) = 0$ it gives (9.12).

$$
(Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}})S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = \mathcal{O}(\hbar^2). \tag{9.7}
$$

$$
\begin{gathered}
  \{Q_1(\xi), S_0(\eta)\} + \{Q_0(\xi), S_1(\eta)\} = -\tfrac{1}{2}(\xi,\eta)\,D_1,\qquad
  \{Q_1(\xi), Q_0(\xi')\} + \{Q_0(\xi), Q_1(\xi')\} = 0,\\
  [K_1(b), P_0(b')] = -(b,b')\,D_1,\qquad [D_1, Q_0(\xi)] = [D_1, S_0(\eta)] = 0.
  \end{gathered} \tag{9.12}
$$

*(2).*

Finite changes add $[\rho_0, e]$ to $\rho_1$. Under rigidity, closed $F_1$ derivations act by multiples of $\rho_0\circ B$. Renormalization includes regulator changes [16, 2].

*(3).*

Apply the first relation of (9.12) to $c_0$.

$$
\begin{gathered}
  \{Q_1(\xi), S_0(\eta)\} + \{Q_0(\xi), S_1(\eta)\} = -\tfrac{1}{2}(\xi,\eta)\,D_1,\qquad
  \{Q_1(\xi), Q_0(\xi')\} + \{Q_0(\xi), Q_1(\xi')\} = 0,\\
  [K_1(b), P_0(b')] = -(b,b')\,D_1,\qquad [D_1, Q_0(\xi)] = [D_1, S_0(\eta)] = 0.
  \end{gathered} \tag{9.12}
$$

*(4).*

On a simple module the cocycle $\rho_1^{\mathbb{M}}$ with $D_1 = 0$ is a coboundary by Whitehead’s lemma for the even part and the Poincaré–Birkhoff–Witt decomposition.

The written derivation is in the definitions file and the freedom analysis.

## 9.4 The inner product and $Q^\dagger = S$

The norm identity (9.3) needs an inner product with $Q^\dagger = S$.

Couple disjoint local operators $\mathcal{O}_1$, $\mathcal{O}_2$ to square-zero sources $J_1$, $J_2$. The flow of §3 gives

$$
S_{\mathrm{int}}[L;J] = S_{\mathrm{int}}[L] + J_1\mathcal{O}_{1,R}[L] + J_2\mathcal{O}_{2,R}[L] + J_1J_2\,\mathcal{C}_L(\mathcal{O}_1,\mathcal{O}_2),\qquad
\langle\mathcal{O}_1,\mathcal{O}_2\rangle := \lim_{L\to\infty}\mathcal{C}_L(\mathcal{O}_1,\mathcal{O}_2)\big|_{\Phi=0}, \tag{9.14}
$$

Coefficient $\mathcal{C}_L(\mathcal{O}_1,\mathcal{O}_2)$ equals $-\hbar^{-1}$ times the connected separated correlator with its source-order Koszul sign.

Reflection $\Theta_n$ along unit $n$ followed by conjugation preserves lines and cutoff. In a $\Theta_n$-compatible scheme it preserves counterterms, giving $\langle a,b\rangle_n := \langle a^{\Theta_n},b\rangle$.

Conjugating reflection by $\exp\big(\frac{\pi}{4}(\rho_\hbar(P_n) - \rho_\hbar(K_n))\big)$ maps its hyperplane to the quantization sphere.

In the radial pairing, $Q(\xi)^\dagger = -S(\bar{\xi})$, $P_b^\dagger = -K_{\bar{b}}$, $\Delta^\dagger = \Delta$.

On a family closed under the generators considered, with $\langle a,b\rangle_{\mathrm{rad}} = \bar{a}_j(\mathrm{Gram}_0 + \hbar\,\mathrm{Gram}_1)_{jk}b_k$ and $(Y^{\mathrm{adj}})_{jk} := (\mathrm{Gram}_0^{-1})_{jl}\,\overline{Y_{ml}}\,(\mathrm{Gram}_0)_{mk}$, $Q^\dagger = S$ at one loop reads

$$
S_1 = -Q_1^{\mathrm{adj}} + \big[S_0,\,\mathrm{Gram}_0^{-1}\mathrm{Gram}_1\big],\qquad
D_1 = D_1^{\mathrm{adj}} + \big[D_0,\,\mathrm{Gram}_0^{-1}\mathrm{Gram}_1\big], \tag{9.15}
$$

and $(\bar{Q},\bar{S})$ obey the first identity with the opposite sign of the adjoint.

Vary the two-source master equation in ghost $Y$. Disjoint supports and arity-one convergence at $L \to \infty$ give $\langle X_\hbar(Y)\mathcal{O}_1, \mathcal{O}_2\rangle + (-1)^{|Y||\mathcal{O}_1|}\langle\mathcal{O}_1, X_\hbar(Y)\mathcal{O}_2\rangle = \mathcal{O}(\hbar^2)$ [in the repository].

Convergence holds on $P_b$, $M_\omega$, $R_r$, $\Delta$, $Q(\xi)$ and $S(\eta)$. The $K_b$ terms grow as $\log L$; retain both $K_L$ terms.

For generators other than $K_b$, reflection gives $\langle X_\hbar(Y)a,b\rangle_n = \pm\langle a,X_\hbar(Y^{\dagger_n})b\rangle_n$ with reflected generator $Y^{\dagger_n}$ in a $\Theta_n$-compatible scheme.

For the radial test (9.15), take spin $j$, $\mathrm{Tw}^{ZZ}_j := \mathrm{span}\{\kappa_{AB}(n\cdot\partial)^kZ^A(n\cdot\partial)^{j-k}Z^B\}$, $Z = \phi_5 + \mathrm{i}\phi_6$ with null $n$, and $\mathrm{Tw}^{Z\psi}_j$ with one gaugino replacing $Z$.

Tree identity $-\langle Q_0a,b\rangle_{\mathrm{rad}} = \langle a,S_0b\rangle_{\mathrm{rad}}$ holds on letters and two-letter traces through seven derivatives.

At one loop $\mathrm{Gram}_0D_1$ is Hermitian on $\mathrm{Tw}^{ZZ}_{j\le 3}$ and $\mathrm{Tw}^{Z\psi}_{j\le 2}$, giving the second identity.

At $j = 0$ the Ward identity fixes the norm difference for $\kappa_{AB}Z^AZ^B$, $\kappa_{AB}Z^A\psi^B$. Two-point diagrams reproduce it [record].

## 9.5 Computed one-loop data

Invariants include the Konishi and $\mathbf{20}'$ classes of $Q_1$, the $D_1$ spectrum and (9.12).

The simplest test is the scalar bilinears

$$
\mathcal{K} := \kappa_{AB}\,\phi_m{}^A\phi_m{}^B,\qquad \mathcal{O}_Y := Y^{mn}\kappa_{AB}\,\phi_m{}^A\phi_n{}^B\quad(Y\ \text{symmetric traceless}), \tag{9.16}
$$

the Konishi operator and the half-BPS $\mathbf{20}'$, with $D_1\mathcal{O}_Y = 0$ and $D_1\mathcal{K} = \frac{3g^2N}{2\pi^2}\mathcal{K}$, i.e. $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$ [19, 20].

Take $\xi = u_+\otimes w$ and $\xi' = u_-\otimes w$ of equal chirality and $R$-weight, with $(u_+,u_-)$ a basis of $\mathbb{S}_+$ and $w$ a weight vector of $\mathbf{4}$.

$Q(\xi)$ and $Q(\xi')$ anticommute. The two-letter part of $Q_0(\xi)Q_0(\xi')\mathcal{K}$ vanishes by free-field shortening.

With the gauge-field bilinear $X_V = \kappa_{AB}V_\mu{}^A\,Q_0(\xi')V^{\mu B}$, the one-loop graphs give

$$
\big[Q_1(\xi)\,Q_0(\xi')\mathcal{K}\big] = \frac{\gamma_{\mathcal{K}}}{2}\,\big[B_V\big],\qquad B_V := \kappa_{AB}\,Q_0(\xi)V_\mu{}^A\,Q_0(\xi')V^{\mu B},\qquad \big[Q_1(\xi)\,Q_0(\xi')\mathcal{O}_Y\big] = 0, \tag{9.17}
$$

Here $[\cdot]$ is the class modulo $s^{(0)}_{\mathrm{ext}} + Q_0(\xi)$-exact terms. $B_V$ denotes the two-gaugino part of $Q_0(\xi)X_V$.

The ghost term multiplies the BRST variation of $X_V$. Since the full variation of $X_V$ adds $Q_0(\xi)X_V$, the class contains the opposite multiple of $Q_0(\xi)X_V$. Its $B_V$ coefficient is $\gamma_{\mathcal{K}}/2$.

The $\log\frac{3}{2}$ of the individual triangles cancel.

The classical differential never lowers letter number, so the unique two-letter coefficient survives projection.

![**Figure 9.1.** Black arrows are classical, violet one-loop. For Konishi, $\hbar Q_1(\xi)$ gives $\frac{\gamma_{\mathcal{K}}}{2}B_V$ and $\hbar D_1$ gives eigenvalue $2\gamma_{\mathcal{K}}$ by (9.13). On protected $\mathbf{20}'$, $D_1 = 0$ (Proposition 9.3(4)).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-n4-konishi.png)

In $\mathcal{N}=4$, (5.15) identifies the traced ghost–gaugino term of Proposition 5.2 with the Konishi anomaly $\operatorname{tr}_\mathcal{R}(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$.

On the $\mathbf{20}'$ the class vanishes, as Proposition 9.3(4) predicts for a simple multiplet with $D_1 = 0$.

The coefficient of $B_V$ is fixed up to the freedom of Proposition 9.3(2).

A coboundary $[\rho_0, e]$ shifts the coefficient by the $B_V$-component of $e\,Q_0(\xi)Q_0(\xi')\mathcal{K}$, modulo weight-preserving $e$ mapping $Q_0(\xi)Q_0(\xi')\mathcal{K}$ to $B_V$.

It equals $\gamma_{\mathcal{K}}/2$ in heat-kernel subtraction and in dimensional reduction with four-dimensional $\mathcal{K}$ or with evanescent operators renormalized to zero [25].

Including $\varepsilon$-scalars in $\mathcal{K}$ gives $\frac{5}{12}\gamma_{\mathcal{K}}$ through a finite evanescent descendant matrix element of type $e$.

The invariant lifting identity (9.13) at $c_0 = \mathcal{K}$ reduces, if $Q_1(\xi)\mathcal{K} = 0$ as in dimensional reduction, to the following in conventions (9.12),

$$
S_1(\eta)\,Q_0(\xi)\,\mathcal{K} = -\tfrac{1}{2}(\xi,\eta)\,D_1\mathcal{K},
$$

which ties the supercharge components of the multiplet to its anomalous dimension.

The spectra test $D_1$ on families.

For $j\le 4$ the $D_1$ spectrum on $\mathrm{Tw}^{ZZ}_j$ equals the $\mathrm{Tw}^{ZZ}_{j-1}$ spectrum plus one new eigenvalue $\frac{g^2N}{\pi^2}h(j)$ for even $j$, with $h(j) = \sum_{\substack{k\in\{1,\dots,j\}\\\mathrm{harmonic\ sum}}}k^{-1}$. Two-gaugino and two-curvature families use even superconformal spin $j$.

This is the universal twist-two anomalous dimension $\gamma(j) = \frac{g^2N}{2\pi^2}h(j)$ [21, 20], and $j = 2$ returns $\gamma_{\mathcal{K}}$.

On single-trace scalar words,

$$
D_1 = \frac{g^2N}{4\pi^2}\sum_{\substack{\ell\\\mathrm{adjacent\ sites}}}\Big(1 - P_{\ell,\ell+1} + \tfrac{1}{2}K_{\ell,\ell+1}\Big), \tag{9.18}
$$

with $P$ the permutation and $K$ the trace of adjacent $\mathfrak{so}(6)$ indices, the Hamiltonian of Minahan and Zarembo [22].

On $Z$, $\phi_3 + \mathrm{i}\phi_4$ words the vanishing trace term gives the cyclic Heisenberg spectrum. For $Z$, $\psi$ in $\mathfrak{su}(1|1)$ use $\frac{g^2N}{4\pi^2}\sum_{\substack{\ell\\\mathrm{adjacent\ sites}}}(1-\Pi_{\ell,\ell+1})$ with graded permutation $\Pi$ [20].

Each one-loop graph meets at most two letters, so these spectra test individual two-site channels.

Both sides of (9.12) include arity-two closure, gauge-fixing vertices and operator insertions. For $\{Q,S\}$ and $\{Q,\bar{Q}\}$ the finite $F_1$ terms combine by (9.7).

On scalar bilinears at $x_O$, $K_1 = -(b,x_O)D_1$ is the scaling part of the $K_b$ conformal Killing vector at $x_O$.

Table 9.1 collects the results.

The twist-two, scalar and $\mathfrak{su}(1|1)$ spectra reproduce the known one-loop spectra [22, 20, 21, 19].

Dimensional reduction [26, Section 7] reproduces $D_1$ on $\mathbf{20}'$, Konishi, twist-two and scalar words, both Konishi and $\mathbf{20}'$ classes of $Q_1$, and relations $\{Q,S\} = D+M+R$, $\{Q,\bar{Q}\} = P$.

**Table 9.1.**

One-loop superconformal data of $\mathcal{N}=4$ super Yang–Mills theory with $\mathfrak{g} = \mathfrak{su}(N)$: operators (9.16), class (9.17), density (9.18), relations (9.12).

In the table, 2E means two independent evaluations agree. E2-gates records one evaluation, its target and negative controls. Re-run denotes repository recomputation and DR dimensional reduction.

<table><tr><th>Quantity</th><th>One-loop value</th><th>evidence</th></tr><tr><td>$D_1$ on the $\mathbf{20}'$, $\mathcal{O}_Y$</td><td>$0$</td><td>2E, DR; re-run</td></tr><tr><td>$D_1$ on Konishi $\mathcal{K}$</td><td>$\frac{3g^2N}{2\pi^2} = 2\gamma_{\mathcal{K}}$</td><td>2E, DR; re-run</td></tr><tr><td>$D_1$ on twist two: $\mathrm{Tw}^{ZZ}_j$ ($j\le 4$), two gauginos ($\le 3$ derivatives), two field strengths ($\le 1$)</td><td>$\frac{g^2N}{\pi^2}h(j)$, $j$ the even superconformal spin</td><td>E2-gates; re-run</td></tr><tr><td>$D_1$ on scalar words</td><td>(9.18); $\mathfrak{su}(2)$ spectra to length $8$: Heisenberg</td><td>E2-gates; re-run</td></tr><tr><td>$D_1$ on $\mathfrak{su}(1|1)$ words</td><td>graded spectra to length $6$: $\frac{g^2N}{4\pi^2}\sum_{\substack{\ell\\\mathrm{adjacent\ sites}}}(1 - \Pi_{\ell,\ell+1})$</td><td>E2-gates; re-run</td></tr><tr><td>Konishi class of $Q_1$</td><td>$\frac{\gamma_{\mathcal{K}}}{2}[B_V]$, rational; fixed modulo finite parts mapping $Q_0Q_0\mathcal{K}$ into $B_V$</td><td>2E, DR</td></tr><tr><td>$\mathbf{20}'$ class of $Q_1$</td><td>$0$ (coboundary)</td><td>2E, DR</td></tr><tr><td>$K_1$ on scalar bilinears at $x_O$</td><td>$-(b,x_O)\,D_1$</td><td>E2-gates</td></tr><tr><td>$[K,P] = D$ on first descendants</td><td>$K_1(\partial_{b'}\mathcal{O})(0) = -(b,b')D_1\mathcal{O}$, $\mathcal{O}\in\{\mathcal{K},\mathcal{O}_Y\}$</td><td>2E</td></tr><tr><td>$\{Q,S\} = D + M + R$ at order $\hbar$</td><td>on $\mathrm{Tw}^{ZZ}_j$, $j\le 3$; all $\mathfrak{su}(1|1)$ states to length $6$</td><td>E2-gates</td></tr><tr><td>$\{Q,\bar{Q}\} = P$ at order $\hbar$, $X_1(P_b) = 0$</td><td>on $\mathrm{Tw}^{ZZ}_j$, $j\le 2$</td><td>E2-gates</td></tr><tr><td>$[D_1,Q_0] = [D_1,S_0] = 0$</td><td>on $\mathrm{Tw}^{Z\psi}_j$, $j\le 2$ (eigenvalues $0$, $2\gamma_{\mathcal{K}}$); $\mathfrak{su}(1|1)$ to length $5$</td><td>E2-gates</td></tr><tr><td>Tree-level closure with gauge fixing</td><td>(9.4) along $(\xi,\eta)$: $\Delta + M + R$; along $(\eta,\eta')$: $K$</td><td>E2-gates</td></tr></table>

## 9.6 Scope, records and open computations

For $\mathcal{N}=4$ SYM with $\mathfrak{g} = \mathfrak{su}(N)$ on flat $\mathbb{R}^4$ at one loop, constant ghosts close the algebra on shell through $S^{(2)}$. Use the heat cutoff and square-zero gauge (its construction and checks).

> Table 9.1 obeys Proposition 9.3(2) with the finite Konishi freedom after (9.17). See the repository summary for computations.

$$
\big[Q_1(\xi)\,Q_0(\xi')\mathcal{K}\big] = \frac{\gamma_{\mathcal{K}}}{2}\,\big[B_V\big],\qquad B_V := \kappa_{AB}\,Q_0(\xi)V_\mu{}^A\,Q_0(\xi')V^{\mu B},\qquad \big[Q_1(\xi)\,Q_0(\xi')\mathcal{O}_Y\big] = 0, \tag{9.17}
$$

Open calculations include the finite-scale $K_b$, $K_1$ Ward identity, Gram matrices beyond $j = 0$, a second cutoff for (9.15) and two-loop terms.

The fermion $\mathfrak{sl}(2)$ test uses $P_1 = -\frac{1}{3}$ in the earlier gauge. Its square-zero-gauge counterpart $P_1 = 0$ remains open.

Restricting constant ghosts to a square-zero $\xi \in \mathbb{S}_+\otimes\mathbf{4}$ gives the holomorphic twist differential $\hat{s}$. Paper III [27] compares the differentials to all orders.
