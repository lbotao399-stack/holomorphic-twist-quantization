# Definitions: one-loop BV structure of N=4 SYM with all superconformal ghosts

Distilled from the earlier manuscript, `~/Desktop/N4_Costello_BV_2026-10-27/manuscript/ch08_definitions.tex` (cited below as [ch08]), kept only where the statement was re-read and found self-contained. Notation index-free ($\Sigma$, $\Gamma$, $\rho$) with the two-component dictionary of §1.

## 1. Data

- Euclidean $\mathbb R^4$, gauge algebra $\mathfrak g_c=\mathfrak{su}(N)$, all fields adjoint.
- Global algebra $\mathfrak g=\mathfrak{psl}(4|4)$, 62 constant ghosts entering through the Chevalley–Eilenberg complex $C^\bullet(\mathfrak g)$. No auxiliary fields: closure on shell, antifield-quadratic $S^{(2)}$.
- Equivariant classical interaction $I_{\mathfrak g}=I+S^{(1)}+S^{(2)}$, with $s=d_{CE}+Q+\{I_{\mathfrak g},-\}$ and $s^2=0$.
- Heat-kernel cutoff on every edge: $P(\varepsilon,T)=\int_\varepsilon^T(Q^{GF}\otimes1)K_t\,dt$, with $(Q^{GF})^2=0$ and $[Q,Q^{GF}]=$ Laplacian. $T$ is the transfer endpoint.

**Two-component realisation** [ch08 `def:c8-twocomp`]. Wick map $v^0=-iv^4$.
$$
\sigma^m=(\vec\sigma,i),\qquad\bar\sigma^m=(-\vec\sigma,i),\qquad \varepsilon^{12}=\varepsilon^{\dot1\dot2}=1 .
$$
$$
\Sigma\ni(\xi_\alpha{}^i,\bar\xi_{\dot\alpha i}),\qquad \Sigma^*\ni(\eta^\alpha{}_i,\bar\eta^{\dot\alpha i}),\qquad (\xi,\eta)=\xi_\alpha{}^i\eta^\alpha{}_i-\bar\xi_{\dot\alpha i}\bar\eta^{\dot\alpha i}.
$$
Conformal Killing spinor:
$$
\epsilon_\alpha{}^i(x)=\xi_\alpha{}^i-i\,x_m\sigma^m_{\alpha\dot\alpha}\bar\eta^{\dot\alpha i},\qquad
\bar\epsilon_{\dot\alpha i}(x)=\bar\xi_{\dot\alpha i}+i\,x_m\eta^\alpha{}_i\sigma^m_{\alpha\dot\alpha}.
$$
Generators: $Q^i_\alpha\leftrightarrow\xi_\alpha{}^i$, $\bar Q_{\dot\alpha i}\leftrightarrow\bar\xi_{\dot\alpha i}$, $S^\alpha{}_i\leftrightarrow\eta^\alpha{}_i$, $\bar S^{\dot\alpha i}\leftrightarrow\bar\eta^{\dot\alpha i}$, $\Delta=2x\cdot\partial$, $K_b:\ v^m=x^2b^m-2(b\cdot x)x^m$.

## 2. Quantisation and quantum differential

**Equivariant quantisation** [ch08 `def:c8-quant`]:
$$
I_{\mathfrak g}[T]=\lim_{\varepsilon\to0}W\big(P(\varepsilon,T),\,I_{\mathfrak g}-I^{CT}_{\mathfrak g}[\varepsilon]-F_{\mathfrak g}\big),
$$
$$
(d_{CE}+Q)I_{\mathfrak g}[T]+\tfrac12\{I_{\mathfrak g}[T],I_{\mathfrak g}[T]\}_T+\hbar\Delta_TI_{\mathfrak g}[T]=0 .
$$
One loop: modulo $\hbar^2$, $F_{\mathfrak g}=\hbar F_1$, $sF_1=\mathrm{Ob}$ [ch08 `thm:c8-obstruction`].

**Renormalised cochain** [ch08 `def:c8-renorm`], $\psi$ the scheme for operators ($\psi=0$ minimal):
$$
M(\varepsilon)=M-\partial_\delta I^{CT}_{\mathfrak g}[\varepsilon](M)+\hbar\psi(M),\qquad
M[T]=\lim_{\varepsilon\to0}\partial_\delta W\big(P(\varepsilon,T),\,J+\delta M(\varepsilon)\big).
$$

**Quantum differential and local representative** [ch08 `def:c8-dT`, `def:c8-rep`]:
$$
d_T=d_{CE}+Q+\{I_{\mathfrak g}[T],-\}_T+\hbar\Delta_T,\qquad d_TM[T]=\big(L(M)\big)[T].
$$
$L$ is unique when it exists, independent of $T$, and $L\circ L=0$; $L=d_{CE}+\Lambda$ [ch08 `thm:c8-L`].

**Components** [ch08 `def:c8-components`]. $L=s+\hbar L_1+\cdots$; arity one:
$$
Q_1(O)=\hbar L_1(O)^{(1)}(\xi),\quad S_1(O)=\hbar L_1(O)^{(1)}(\eta),\quad D_1(O)=\hbar L_1(O)^{(1)}(\Delta),\quad K_1(O)=\hbar L_1(O)^{(1)}(K_b),
$$
and $P_1,M_1,R_1$ likewise. In two-component form,
$$
Q_1(O)=\xi_\alpha{}^iQ_1(O)^\alpha{}_i+\bar\xi_{\dot\alpha i}\bar Q_1(O)^{\dot\alpha i},\qquad S_1(O)=\eta^\alpha{}_iS_1(O)_\alpha{}^i+\bar\eta^{\dot\alpha i}\bar S_1(O)_{\dot\alpha i}.
$$

## 3. Scheme freedom [ch08 `prop:c8-laws`, `thm:c8-invariants`]

| change | effect on $L_1$ |
|---|---|
| (a) $F\mapsto F+\hbar s\phi$ | $L_1\mapsto L_1-\mathrm{ad}_{s\phi}$ |
| (b) $\psi\mapsto\psi+\psi'$ | $L_1\mapsto L_1+[s,\psi']$ |
| (c) $F\mapsto F+\hbar aG$, $sG=0$ | $L_1\mapsto L_1-a\,\mathrm{ad}_G$ |

Invariant content:
- the $\Lambda^{(0)}$-cohomology with its $\mathfrak g$-action, up to isomorphism;
- the spectrum of $D_1$ on classes of fixed Weyl weight;
- the $D_1$ matrix on representatives with $\hbar L_1^{(0)}=0$.

The outer direction $G_B$ rescales the $Q^i_\alpha,\bar S^{\dot\alpha i}$ actions by $1-a\hbar$ and the $\bar Q_{\dot\alpha i},S^\alpha{}_i$ actions by $1+a\hbar$.

## 4. Conjugations

**Spinors** [ch08 `lem:c8-cc`]:
$$
\overline\xi=\big(\eta^\alpha{}_i=\overline{\xi_\alpha{}^i},\ \bar\eta^{\dot\alpha i}=-\overline{\bar\xi_{\dot\alpha i}}\big).
$$

**Radial conjugation of $\mathfrak g$** [ch08 Definition and Theorem "Radial conjugation"]:
$$
v^\dagger=-I_*\bar v,\qquad(\xi+\rho(x)\eta)^\dagger=-\overline\eta-\rho(x)\overline\xi,
$$
$$
(Q^i_\alpha)^\dagger=-S^\alpha{}_i,\qquad(\bar Q_{\dot\alpha i})^\dagger=\bar S^{\dot\alpha i},\qquad P_b^\dagger=-K_{\bar b},\qquad\Delta^\dagger=\Delta .
$$

**Reflection** [ch08 `def:c8-Theta`, `thm:c8-fields`]: $r_n(x)=x-2(n,x)n$,
$$
\Theta_nA=R_n\overline{A\circ r_n},\quad\Theta_nc=\overline{c\circ r_n},\quad\Theta_n\lambda=\rho(n)\overline{\lambda\circ r_n},\quad\Theta_n\Phi^*=-(\cdots)\ \text{(same with a sign)},
$$
$$
F^\Theta(e)=F(\Theta e)^{\rm c}.
$$
$S^{\Theta_n}=S$, $S^{(1)}(X)^{\Theta_n}=(-1)^{|X|}S^{(1)}(X^{\dagger_n})$, and $K_t$, $P(\varepsilon,T)$ and the counterterms are $\Theta_n$-invariant. The inversion $\Theta_I$ is **not** a symmetry of the regulator.

**Radial conjugation of renormalised observables** [ch08 `def:c8-radial`], with $\delta^\hbar=\Lambda^{(1)}(P_n)-\Lambda^{(1)}(K_n)$:
$$
O^{\Theta_I,\hbar}=\exp(-\tfrac\pi4\delta^\hbar)\big[(\exp(\tfrac\pi4\delta^\hbar)O)^{\Theta_n}\big].
$$

## 5. Two-point function and inner products

**Two-point function** [ch08 `def:c8-2pt`]: for disjoint supports,
$$
\langle O_1,O_2\rangle=\lim_{\varepsilon\to0}\partial_{t_1}\partial_{t_2}W\big(P(\varepsilon,\infty),\,I-F^{(0)}-I^{CT}[\varepsilon]+t_1O_1(\varepsilon)+t_2O_2(\varepsilon)\big)\big|_{e=0}.
$$

**Inner products** [ch08 `def:c8-inner`]:
$$
\langle a,b\rangle_n=\langle a^{\Theta_n},b\rangle,\qquad\langle a,b\rangle_{\rm rad}=\langle a^{\Theta_I,\hbar},b\rangle,
$$
$$
\langle a,b\rangle_{\rm rad}=\bar a^T(\mathrm{Gram}_{\rm tree}+\hbar\,\mathrm{Gram}_1)\,b,\qquad Y^{\rm adj}=\mathrm{Gram}_{\rm tree}^{-1}\bar Y^T\mathrm{Gram}_{\rm tree}.
$$

**Adjointness in Gram form** [ch08 `cor:c8-gram`]: on a family closed under the generators considered,
$$
S_1|_{S^\alpha{}_i}=-\big(Q_1|_{Q^i_\alpha}\big)^{\rm adj}+\hbar\big[\{S^{(1)}(S^\alpha{}_i),-\},\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1\big],
$$
$$
S_1|_{\bar S^{\dot\alpha i}}=\big(Q_1|_{\bar Q_{\dot\alpha i}}\big)^{\rm adj}+\hbar\big[\{S^{(1)}(\bar S^{\dot\alpha i}),-\},\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1\big],
$$
$$
D_1=D_1^{\rm adj}+\hbar\big[\{S^{(1)}(\Delta),-\},\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1\big].
$$
The relation is covariant under finite parts $\psi'$ ($X_1\mapsto X_1+[X_0,\psi']$, $\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1\mapsto\cdots+\psi'+\psi'^{\rm adj}$). Under the outer direction it holds only when $\bar a=-a$.

The hypothesis of [ch08 `thm:c8-adjoint`], a Ward identity for the two-point function along each generator, is proved in [`inner_product/ward_identity.md`](inner_product/ward_identity.md) for every generator except $K_b$.
