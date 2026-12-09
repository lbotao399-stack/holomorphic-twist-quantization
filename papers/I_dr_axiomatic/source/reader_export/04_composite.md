# 4 The quantum supercharge on composite operators

The renormalized Ward identity (2.12) defines $s_n$ (§2.4).

Section 4.1 identifies the prescription-independent anomaly.

## 4.1 Definition in a general scheme, freedoms, and the BPS pages

Couple operator basis $\mathcal{O}_I$ to opposite-ghost-number sources $J^I(x)$.

Action counterterms $S^{\mathrm{CT}}_n$ renormalize elementary correlators. Composite $\mathcal{O}^{\mathrm{CT}}_{I,n}$ subtract insertion collisions.

To first source order,

$$
\begin{gathered}
S_J := S_0 + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n S^{\mathrm{CT}}_n + \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^dx\,[\mathcal{O}_I](x)\,J^I(x) + \mathcal{O}(J^2),\\[3pt]
[\mathcal{O}_I](x) := \mathcal{O}_I(x) + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{O}_{I,n}^{\mathrm{CT}}(x),
\end{gathered} \tag{4.1}
$$

In dimensional regularization use $S_0$ of (3.2), in four dimensions $d=4$.

At $J^0$ the bulk equation (2.9) fixes $S^{\mathrm{CT}}_n$ modulo finite closed terms (§3).

The local defect at $J^1$ defines $\hat{s}$:

$$
\begin{aligned}
&\lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\Big(\tfrac{1}{2}\{S_J, S_J\}_d - \hbar\Delta_d S_J\Big)\Big\rangle_J\\
&\qquad = \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}_I](x)\Big\rangle\,J^I(x) + \mathcal{O}(J^2),
\end{aligned} \tag{4.2}
$$

At separated $\Phi_i$ this gives (2.12).

> **Definition 4.1 (Quantum BV differential and quantum supercharge on local operators).**

In prescription (4.1) restore the bulk master equation at $J^0$.

Equation (4.2) defines the local differential $\hat{s} = s_0 + \hbar s_1 + \hbar^2 s_2 + \cdots$ ($s_0 := s$, $\hat{s}^2 = 0$) and its $n$-loop coefficient $s_n$.

$$
\begin{aligned}
&\lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\Big(\tfrac{1}{2}\{S_J, S_J\}_d - \hbar\Delta_d S_J\Big)\Big\rangle_J\\
&\qquad = \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}_I](x)\Big\rangle\,J^I(x) + \mathcal{O}(J^2),
\end{aligned} \tag{4.2}
$$

Extract $\hat{s}|_{\xi^k}$ at degree $k$ in the constant ghost $\xi$ from $\hat{s}$.

The quantum supercharge

$$
Q_\hbar = Q_0 + \hbar Q_1 + \hbar^2 Q_2 + \cdots \tag{4.3}
$$

acts on ghost-number-zero $\hat{s}|_{\xi^0}$-cohomology, the gauge invariants modulo field equations. Its tree term $Q_0 = Q_\xi$ is (2.2), its $n$-loop term $Q_n$.

$$
Q_\xi V_\mu{}^A = -\mathrm{i}\bar{\xi}^\alpha(\gamma_\mu)_\alpha{}^\beta\lambda_\beta{}^A,\qquad
Q_\xi\lambda_\sigma{}^B = -(S^{\rho\tau})_\sigma{}^\delta\xi_\delta\,f_{\rho\tau}{}^B + (\gamma_5)_\sigma{}^\delta\xi_\delta\,D^B, \tag{2.2}
$$

At \(a^M=0\) the linear transformations and quadratic closure in \(\xi\) give \(s_0 = s_{\mathrm{KT}} + s_{\mathrm{BRST}} + Q_\xi + s_0|_{\xi^2}\). \(s_{\mathrm{KT}}\) imposes field equations. At \(\xi^0\),\(\xi^1\) equation \(\hat{s}^2 = 0\) gives differential \(\hat{s}|_{\xi^0}\) and the \(\hat{s}|_{\xi^1}\)-action on \(Q_\hbar\).

To extract $s_n\mathcal O$, set $n\ge1$ after renormalizing $s_0\mathcal O,\ldots,s_{n-1}\mathcal O$.

Extract the rightmost source $J^I(x)$ from (4.2) at $J=0$, with $S_{\rm tot}=S_J|_{J=0}$.

$$
\begin{aligned}
\left.\frac{\delta_r S_J}{\delta J^I(x)}\right|_{J=0}
 &=[\mathcal O_I](x),\\
\left.\frac{\delta_r}{\delta J^I(x)}
 \Big(\tfrac12\{S_J,S_J\}_d\Big)\right|_{J=0}
 &=\{S_{\rm tot},[\mathcal O_I](x)\}_d,\\
\left.\frac{\delta_r}{\delta J^I(x)}e^{-S_J/\hbar}\right|_{J=0}
 &=-\frac1\hbar[\mathcal O_I](x)e^{-S_{\rm tot}/\hbar}.
\end{aligned}
$$

$$
\begin{aligned}
\langle\Phi_1\cdots\Phi_m\,s_n\mathcal O(x)\rangle_{\rm tree}
={}&[\hbar^n]\lim_{\varepsilon\to0}
 \Big\langle\Phi_1\cdots\Phi_m\Big(
 \{S_{\rm tot},[\mathcal O](x)\}_d\\[-1pt]
&-\frac{1}{2\hbar}\{S_{\rm tot},S_{\rm tot}\}_d[\mathcal O](x)
-\sum_{\substack{0\le k<n\\\rm lower\ loop\ orders}}\hbar^k[s_k\mathcal O](x)\Big)\Big\rangle .
\end{aligned}
$$

In $[\hbar^n]$ subtract $[s_k\mathcal O]$ for $k\lt n$ before extracting $\hbar^n$. Match (4.15) on independent $\Phi_i(x_i)$ at distinct $x_i$ away from $x$ and on antifields.

For $X$ the Jacobi identity and product rule of (2.6) give

$$
\begin{aligned}
\{S_{\rm tot},\{S_{\rm tot},X\}_d\}_d
 &=\tfrac12\{\{S_{\rm tot},S_{\rm tot}\}_d,X\}_d,\\
\Delta_d\{S_{\rm tot},X\}_d+\{S_{\rm tot},\Delta_d X\}_d
 &=\{\Delta_d S_{\rm tot},X\}_d,\qquad \Delta_d^2 X=0,\\
(\{S_{\rm tot},-\}_d-\hbar\Delta_d)^2X
 &=\{\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d-\hbar\Delta_d S_{\rm tot},X\}_d .
\end{aligned}
$$

For interaction $\mathcal V$ and action $S_{\rm tot}$, renormalized insertion $D_{\rm loc}(\mathcal V)$ gives the finite master breaking on every external field ((2.9)).

$$
\begin{aligned}
 \big\langle\Phi_1\cdots\Phi_m[D_{\rm loc}(\mathcal V)]\big\rangle_{\mathcal V,\rm ren}
 &=\operatorname{Ren}\lim_{d\to4}
 \left\langle\Phi_1\cdots\Phi_m\,\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d\right\rangle_{\mathcal V},\\
 D_{\rm loc}(S_{\rm int})&=0 .
\end{aligned}
$$

At $S_{\rm int}$ the bulk identity and Jacobi give $\{S_{\rm tot},\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d\}_d=0$. Differentiate contact-subtracted Paper III, (8.6) in $X$ at $S_{\rm int}$.

$$
\begin{aligned}
 (dD_{\rm loc})_{\mathcal V}\big(D_{\rm loc}(\mathcal V)\big)&=0,\\
 \{\{X\}_{S_{\rm int}}\}_{S_{\rm int}}
       +\{D_{\rm loc}(S_{\rm int}),X\}_{S_{\rm int}}&=0,\\
 \hat s^2 X&=-\{0,X\}_{S_{\rm int}}=0 .
\end{aligned}
$$

Commuting with every BV generator forces zero variational derivatives, hence centrality modulo divergences.

Set its constant ghost-number-one part to zero. Centrality gives the master equation.

$$
s_0^2=0,\qquad s_0s_1+s_1s_0=0,\qquad
s_0s_2+s_1^2+s_2s_0=0 .
$$

At tree level $\tfrac12\{S,S\}$ is the defect for $S$. Joint counterterms enter higher orders of $D_{\rm loc}(\mathcal V)$.

For $X_i$ of parity $|X_i|$ use ordered graded Taylor derivatives on odd defect (Paper III, Definition 8.2).

$$
\begin{aligned}
 \{X_1,\ldots,X_k\}_{\mathcal V}
 &=(d^kD_{\rm loc})_{\mathcal V}(X_1,\ldots,X_k),\\
 \{\ldots,X,Y,\ldots\}_{\mathcal V}
 &=(-1)^{|X||Y|}\{\ldots,Y,X,\ldots\}_{\mathcal V},\\
 \{X\}_{S_{\rm int}}&=\hat sX,\qquad
 [\hbar^0]\{X,Y\}_{S_{\rm int}}=(-1)^{|X|}\{X,Y\}.
\end{aligned}
$$

The contact-subtracted quadratic coefficient obeys Paper III, (8.8).

Freedoms.

Allowed finite local shifts take the form

$$
\begin{aligned}
 &\text{action:} && S\longmapsto S+\delta S,\qquad
 \delta S=\sum_{\substack{n\ge1\\\rm loop\ orders}}\hbar^n\delta S_n,\\
 &\text{operator:} && [\mathcal O]\longmapsto
 \Big[\mathcal O+\sum_{\substack{n\ge1\\\rm loop\ orders}}\hbar^n(\mathcal O)_n\Big].
\end{aligned}\tag{4.4}
$$

Both interactions satisfy the bulk master equation.

Expand the defect at $S_{\rm int}$ in the even series $\delta S$ of (4.4).

$$
\begin{aligned}
 0&=D_{\rm loc}(S_{\rm int}+\delta S)-D_{\rm loc}(S_{\rm int})\\
  &=\hat s\,\delta S+
  \sum_{\substack{k\ge2\\\rm Taylor\ orders}}\frac1{k!}
  \{\underbrace{\delta S,\ldots,\delta S}_{k}\}_{S_{\rm int}} .
\end{aligned}
$$

At $\hbar$ use the unary bracket, at $\hbar^2$ the binary bracket as well.

$$
\begin{aligned}
 [\hbar]D_{\rm loc}(S_{\rm int}+\delta S)
 &=s_0\delta S_1=0,\\
 [\hbar^2]D_{\rm loc}(S_{\rm int}+\delta S)
 &=s_0\delta S_2+s_1\delta S_1+\tfrac12\{\delta S_1,\delta S_1\}=0 .
\end{aligned}
$$

In (4.4), $(A)_n$ acts on $A$ at order $n$.

Closed action shifts split into two types.

Ghost-number-$-1$ generator $F=\hbar F_1+\hbar^2F_2+\cdots$ acts canonically (Paper III, Theorem 8.5). Iterating $\{F\}_{S_{\rm int}}$ exponentiates $F$.

$$
\begin{aligned}
 \delta S &=
 \{F\}_{S_{\rm int}}
 +\tfrac12\{\{F\}_{S_{\rm int}},F\}_{S_{\rm int}}
 \pmod{\hbar^3},\\
 \delta S_1&=s_0F_1,\\
 \delta S_2&=s_0F_2+s_1F_1+\tfrac12\{s_0F_1,F_1\}.
\end{aligned}
$$

At initial order $\hbar^n F_n$, $F$ contributes $\delta S_n=s_0 F_n=\{S,F_n\}$ ((3.13)).

At first changed order $n$ the action shift is $s_0$-closed and defines a ghost-number-zero class in $H^0(\mathscr O_{\rm loc},s_0)$ modulo $s_0F_n$.

At this order the equivalence is \(\delta S_n\mapsto\delta S_n+s_0F_n\). Shifting \(\delta Z_g^{\rm fin}\,g\partial_gS\) in (3.13) or shifting \(W,\overline W\) changes the coupling unless absorbed in its normalization.

Denote full, pole and finite insertion counterterms by $\mathcal O_n^{\rm CT}$,$\mathcal O_{n,\rm sing}^{\rm CT}$,$(\mathcal O)_n$.

> **Insert $[\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n(\mathcal{O})_n]$ in (4.2) and expand in $\hbar$. Conjugation of $\hat{s}$ gives**

$$
\begin{aligned}
&\lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\Big(\tfrac{1}{2}\{S_J, S_J\}_d - \hbar\Delta_d S_J\Big)\Big\rangle_J\\
&\qquad = \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}_I](x)\Big\rangle\,J^I(x) + \mathcal{O}(J^2),
\end{aligned} \tag{4.2}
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

Eliminating primed coefficients from (4.5) gives

$$
\begin{aligned}
 (s'_2-s_2)\mathcal O
 ={}&s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1\mathcal O)_1\\
 &-\big(s_0(\mathcal O)_1\big)_1+\big((s_0\mathcal O)_1\big)_1 .
\end{aligned}
$$

Set $(\mathcal O)_0=\mathcal O$ and expand the inverse geometrically. At $q=0$ the outer map is identity.

$$
s'_n\mathcal O=
 \sum_{\substack{q,\ell,r\ge0,\ j_1,\ldots,j_q\ge1\\
 \ell+r+j_1+\cdots+j_q=n\\\rm ordered\ loop\ contributions}}
 (-1)^q\Big(\cdots\big(s_\ell(\mathcal O)_r\big)_{j_1}
 \cdots\Big)_{j_q}.
$$

At first changed order $\hbar^n$ the action shift acts by its antibracket,

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0(\mathcal{O})_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{4.6}
$$

where $(\mathcal{O})_n$ includes the accompanying change of the operator counterterms.

Jacobi gives the \(\{\{S, F_n\}, \mathcal{O}\} = s_0\{F_n, \mathcal{O}\} - \{F_n, s_0\mathcal{O}\}\) commutator with \(s_0\). A coupling shift varies \(s_n\).

The invariant content.

Chiral ghost $\xi_0{}^a = \delta^a{}_-$, or $\xi_\alpha = (-1, 0, 0, 0)_\alpha$ in four components, selects $Q_- := \xi_0{}^aQ_a$ (Appendix A). Set $\xi = \xi_0$ with BMHV factor $s_{0,\hat{\alpha}}$.

> **For $\xi_0$, $\bar\xi_0\gamma^\mu\xi_0=0$. Before gauge fixing at zero translation ghost, retaining the auxiliary field gives $s_0=s_{\rm KT}+s_{\rm BRST}+Q_-$. Gauge transformations $s_{\rm BRST}$ act in (A.3) and $Q_-$ induces the antifield action. Let $\mathcal F$ denote local polynomial jets of fields, ghosts and antifields.**

$$
\begin{gathered}
s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\mathfrak{c})^A = -\partial_\mu\mathfrak{c}^A - g C^A{}_{BC}V_\mu{}^B\mathfrak{c}^C,\qquad
s_{\mathrm{BRST}}\mathfrak{c}^A = +\tfrac{g}{2}C^A{}_{BC}\mathfrak{c}^B\mathfrak{c}^C,\\
\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i} g\mathfrak{c}^A(t_A)^I{}_J\phi^J,\qquad
\delta_{\mathrm{gauge}}\bar{\phi}_I = +\mathrm{i} g\mathfrak{c}^A\bar{\phi}_J(t_A)^J{}_I,\qquad
\delta_{\mathrm{gauge}}\lambda_a{}^A = +g C^A{}_{BC}\mathfrak{c}^B\lambda_a{}^C.
\end{gathered} \tag{A.3}
$$

$$
\mathrm{BPS}_1 := H^\bullet(\mathcal{F}, s_0) \tag{4.7}
$$

Take gauge ghost number zero in (4.7).

> **The antifield-number-lowering term of (2.6) is**

$$
\{F, G\} := \sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm{d}^4x\,\Big(\frac{\delta_r F}{\delta\Phi^\ddagger_\Lambda}\frac{\delta_l G}{\delta\Phi^\Lambda} - \frac{\delta_r F}{\delta\Phi^\Lambda}\frac{\delta_l G}{\delta\Phi^\ddagger_\Lambda}\Big),\qquad
\Delta_{\mathrm{BV}} := \sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\Phi^\Lambda|+1}\int\mathrm{d}^4x\,\frac{\delta_l}{\delta\Phi^\Lambda(x)}\frac{\delta_l}{\delta\Phi^\ddagger_\Lambda(x)}. \tag{2.6}
$$

$$
s_{\rm KT}\Phi^\Lambda=0,\qquad
 s_{\rm KT}\Phi^\ddagger_\Lambda=-\frac{\delta_r S_{\rm phys}}{\delta\Phi^\Lambda},
 \qquad [s_{\rm KT},\partial_\mu]=0 .
$$

Ghost antifields resolve Noether identities [2]. Use left derivatives in independent jet pairs $u,v=s_{\rm KT}u$.

$$
\begin{aligned}
 s_{\rm KT}u&=v,\qquad s_{\rm KT}v=0,\\
 (v\partial_u)(u\partial_v)+(u\partial_v)(v\partial_u)
   &=u\partial_u+v\partial_v,\\
 s_{\rm KT}\mathcal O=0,\quad
 (u\partial_u+v\partial_v)\mathcal O=n\mathcal O,\quad n>0
 &\ \Longrightarrow\quad
 \mathcal O=s_{\rm KT}\!\left(\frac{u\partial_v\mathcal O}{n}\right).
\end{aligned}
$$

Each pair contracts at positive antifield number, leaving on-shell field jets with differential $s_{\rm BRST}+Q_-$.

Remove antighost–multiplier doublets. On ghost-free on-shell $\mathcal O$, $s_{\rm BRST}\mathcal O=\delta_{\rm gauge}(\mathfrak c)\mathcal O$. Independent ghost jets test all gauge parameters. Negative ghost degree is absent.

$$
\begin{aligned}
 s_{\rm BRST}\mathcal O=0
 &\ \Longleftrightarrow\
 \delta_{\rm gauge}(\mathfrak c)\mathcal O=0
 \quad\text{for every local gauge parameter on shell},\\
 H^0\!\left(s_{\rm BRST},H_0(s_{\rm KT},\mathcal F)\right)
 &=\{\text{on-shell gauge-invariant local operators}\}.
\end{aligned}
$$

Off shell $Q_-^2=0$ retains $D$. Differential $Q_-$ preserves the equations and gauge covariance. Pair ghost derivatives with symmetric connection jets. Average the primitive over compact connected $G$, using $U$ and Haar measure $\mathrm dU$.

$$
U\cdot (Q_-X)=Q_-X\quad(U\in G)
 \quad\Longrightarrow\quad
 Q_-\!\left(\frac{\int_G U\cdot X\,\mathrm dU}{\int_G\mathrm dU}\right)
 =\frac{\int_G U\cdot(Q_-X)\,\mathrm dU}{\int_G\mathrm dU}
 =Q_-X .
$$

$$
\begin{aligned}
 \left.H^\bullet(\mathcal F,s_0)\right|_{\rm physical}
 &\cong H^\bullet\!\left(Q_-,\,H^0\!\left(s_{\rm BRST},H_0(s_{\rm KT},\mathcal F)\right)\right)\\
 &=\frac{\{\text{on-shell gauge-invariant }\mathcal O:Q_-\mathcal O=0\}}
         {\{Q_-X:X\ \text{on-shell and gauge-invariant}\}} .
\end{aligned}
$$

This quotient is the classical semi-chiral ring [13, 11].

The $\hbar$-adic filtration of $(\mathcal{F}[[\hbar]], \hat{s})$ induces successive quantum differentials [24, §5.4].

> **Definition 4.2 (BPS pages and their differentials).**

For $r \ge 1$, call $\mathcal{O} \in \mathcal{F}$ an $r$-cycle if there are $\mathcal{O}_1, \dots, \mathcal{O}_{r-1} \in \mathcal{F}$ with

The $\mathcal O_1,\ldots,\mathcal O_{r-1}$ are the lift coefficients in (4.8).

$$
\hat{s}\big(\mathcal{O} + \hbar\mathcal{O}_1 + \cdots + \hbar^{r-1}\mathcal{O}_{r-1}\big) \in \hbar^r\mathcal{F}[[\hbar]], \tag{4.8}
$$

and call $\mathcal{B} \in \mathcal{F}$ an $r$-boundary if $\hat{s}\mathcal{W} \in \hbar^k\mathcal{B} + \hbar^{k+1}\mathcal{F}[[\hbar]]$ for some $\mathcal{W} \in \mathcal{F}[[\hbar]]$ and some $k \in \{0, \dots, r-1\}$.

The $r$-th BPS page and differential $(\mathrm{BPS}_r, d_r)$ are

$$
\mathrm{BPS}_r := \frac{\{r\text{-cycles}\}}{\{r\text{-boundaries}\}},\qquad
d_r[\mathcal{O}] := \big[s_r\mathcal{O} + s_{r-1}\mathcal{O}_1 + \cdots + s_1\mathcal{O}_{r-1}\big] \in \mathrm{BPS}_r. \tag{4.9}
$$

> **Multiplication by $\hbar$ identifies filtration degrees at least $r-1$. Hence $\mathrm{BPS}_1$ equals (4.7) and**

$$
\mathrm{BPS}_1 := H^\bullet(\mathcal{F}, s_0) \tag{4.7}
$$

$$
d_1 = [s_1],\qquad d_r^2 = 0,\qquad \mathrm{BPS}_{r+1} = H(\mathrm{BPS}_r, d_r). \tag{4.10}
$$

On $\mathrm{BPS}_r$ a class has a closed lift through $\hbar^{r-1}$ modulo $\hat{s}$-boundaries. A nonzero $d_r[\mathcal{O}] = [\mathcal{B}]$ removes $([\mathcal{O}], [\mathcal{B}])$ at $r$ loops.

> **By (4.5) a finite operator change shifts $s_1\mathcal{O}$ by $s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1$, $s_0$-exact on $s_0$-closed inputs. Thus $d_1$ on $\mathrm{BPS}_1$ is invariant.**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

An operator redefinition intertwines $\hat{s}'$ and $\hat{s}$ on every page $(\mathrm{BPS}_r, d_r)$.

An order-$\hbar^n$ coupling shift preserves $d_r$ for $r

See Paper III, Proposition 2.6.

> **The product in dimensional regularization**

Match couplings, restore the bulk master equation and choose joint-insertion counterterms satisfying Paper III, Input 2.7.

Let $\mathcal S$ and $\widetilde{\mathcal S}$ be the renormalized and reference time-ordered exponentials. Local $Z$ obeys $\mathcal S(\mathcal V)=\widetilde{\mathcal S}(Z(\mathcal V))$ with diagonal Taylor kernels.

At matched couplings $Z(S_{\rm int})=S_{\rm int}$. The derivative $dZ_{S_{\rm int}}$ on $A$ extracts one $A$ insertion (Paper III, Proposition 2.6).

$$
\begin{aligned}
 Z(0)&=0,\qquad Z=\mathrm{id}+\mathcal O(\hbar),\\
 dZ_{S_{\rm int}}(A)&=
 \left.\frac{\mathrm d}{\mathrm dt}Z(S_{\rm int}+tA)\right|_{t=0}
 =A+\hbar(A)_1+\hbar^2(A)_2+\cdots\quad (|A|=0).
\end{aligned}
$$

Use the graded derivative on homogeneous $A$. Tildes on $\widetilde\star$,$\widetilde{\hat s}$ denote the reference prescription Paper III, Theorem 9.4,Theorem 9.7. Transport its product to $\star$.

$$
\begin{aligned}
 dZ_{S_{\rm int}}\,\hat s&=\widetilde{\hat s}\, dZ_{S_{\rm int}},\\
 A\star B&=(dZ_{S_{\rm int}})^{-1}
 \big((dZ_{S_{\rm int}}A)\mathbin{\widetilde\star}(dZ_{S_{\rm int}}B)\big),\\
 dZ_{S_{\rm int}}\hat s(A\star B)
 &= (\widetilde{\hat s}\,dZ_{S_{\rm int}}A)\mathbin{\widetilde\star}(dZ_{S_{\rm int}}B)
 +(-1)^{|A|}(dZ_{S_{\rm int}}A)\mathbin{\widetilde\star}(\widetilde{\hat s}\,dZ_{S_{\rm int}}B),\\
 \hat s(A\star B)&=(\hat s A)\star B+(-1)^{|A|}A\star(\hat s B).
\end{aligned}
$$

For $\hat s B=0$, the last line gives $(\hat s X)\star B=\hat s(X\star B)$ and the product descends to cohomology.

Injectivity transports zero associator and graded commutator by $dZ_{S_{\rm int}}$, and $(dZ_{S_{\rm int}})^{-1}[1]$ maps to unit $[1]$.

For $s_0$-closed $A,B$ take its $\hbar$ coefficient $\{A,B\}^{(1),\gamma}$. Marked reference line $\gamma$ joins the insertions.

$$
\begin{aligned}
A\star B&=AB+\hbar\{A,B\}^{(1),\gamma}
+\mathcal O(\hbar^2),\\
s_1(AB)-(s_1 A)B-(-1)^{|A|}A\,s_1 B
 &=-s_0\{A,B\}^{(1),\gamma},\\
d_1([A][B])&=(d_1[A])[B]+(-1)^{|A|}[A]\,d_1[B].
\end{aligned}
$$

For the $r$-cycles of (4.8), take lifts $\widetilde A,\widetilde B$ with leading terms $A,B$ and variations $\hbar^r X,\hbar^rY$ modulo $\hbar^{r+1}$.

$$
\hat s(\widetilde A\star\widetilde B)
=\hbar^r\big(XB+(-1)^{|A|}AY\big)\pmod{\hbar^{r+1}},
\qquad d_r([A][B])=(d_r[A])[B]+(-1)^{|A|}[A]\,d_r[B].
$$

## 4.2 The BPS letters of pure SYM

Take compact $\mathfrak{g}$ with invariant form $\kappa_{AB}$, structure constants $C_{ABC} := \kappa_{AE}C^E{}_{BC}$ and Casimir $C_2(\mathfrak{g})\kappa_{AB} = C_{ACE}\kappa^{CF}\kappa^{EG}C_{BFG}$.

In bispinor coordinates (A,A.7), \(\mathbb{R}^4 \cong \mathbb{C}^2\) has holomorphic coordinates \(z^{\dot{a}} = x^{+\dot{a}}\), derivatives \(\partial_{+\dot{a}} = (\sigma^\mu)_{+\dot{a}}\partial_\mu\), gauge fields \(V_{+\dot{a}}{}^A = (\sigma^\mu)_{+\dot{a}}V_\mu{}^A\) and covariant derivatives \(\nabla_{+\dot{a}} = \partial_{+\dot{a}} - \mathrm{i} g[V_{+\dot{a}}, -]\).

The self-dual curvature is

$$
f_{++}{}^A := +\mathrm{i}(S_L^{\mu\nu})_+{}^-f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C}. \tag{4.11}
$$

On the vector multiplet $Q_-\lambda_+{}^A = -D^A + \mathrm{i} f_{+-}{}^A$, $Q_-\lambda_-{}^A = +\mathrm{i} f_{--}{}^A$, $Q_-V_{-\dot{a}}{}^A = 0$, $Q_-\bar{\lambda}_{\dot{a}}{}^A = 0$ and $Q_-f_{++}{}^A = -2(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^A$.

On shell antiholomorphic $\nabla_{-\dot{a}} = \frac{\mathrm{i}}{2}\{Q_-, \bar{Q}_{\dot{a}}\}$ are $Q_-$-exact. Doublets $(\lambda_+{}^A, -D^A + \mathrm{i} f_{+-}{}^A)$,$(\lambda_-{}^A, \mathrm{i} f_{--}{}^A)$ contract.

Ghost-number-zero classes are invariant pure-$\mathcal{N}=1$ words in $\nabla_{+\dot{a}}$ acting on $\bar{\lambda}_{\dot{a}}{}^A$,$f_{++}{}^A$ modulo $\lambda_-$ equation $(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^A = 0$.

Off-shell $s_0$-cohomology includes the Faddeev–Popov ghost and antifield-completed curvature.

With $\lambda^{\ddagger a}{}_A$ the antifield of $\lambda_a{}^A$, the off-shell $s_0$-covariant letters are

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

With $\hat{f}_{++}{}_A := \kappa_{AB}\hat{f}_{++}{}^B$, the antifield cancels $Q_-f_{++}{}^A = -2(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^A$. The completed $\hat{f}_{++}{}^A$ rotates covariantly off shell.

Keep $(\mathfrak{c}^A, \hat{f}_{++}{}^B)$ and $\bar{\lambda}_{\dot{a}}{}^A$ as independent outputs. Section 5.3 proves their relation from (4.12).

## 4.3 Spinor projection, the uniform definition of $[\hat{s}\mathcal{O}]$, and singular-counterterm cancellation

In $d$ dimensions, $\bar{\lambda}_{\dot{a}}{}^A$ and $f_{++}{}^A$ project spinors in $\mathbb{C}^4\otimes\widehat{\mathcal{S}}$.

A unit vector $s_{0,\hat{\alpha}} \in \widehat{\mathcal{S}}$ fixes the continuation and the $d$-dimensional bracket.

> **Lemma 4.3 (Taking “$++$” spinor components in BMHV).**

Fix commuting unit vector $s_{0,\hat\alpha}$ with $s_{0,\hat\alpha}\hat C^{\hat\alpha\hat\beta}s_{0,\hat\beta}=1$.
Test spinor $\zeta_{\mathcal A}=\zeta_{4,\alpha}s_{0,\hat\alpha}$ and supersymmetry spinor $\xi_{\mathcal A}=\xi_\alpha s_{0,\hat\alpha}$ have independent physical factors and a common hat factor with $\bar\zeta^{\mathcal A}=\zeta_{\mathcal B}C_d^{\mathcal B\mathcal A}$.

Then $\bar\zeta^{\mathcal A}(\hat\gamma^m)_{\mathcal A}{}^{\mathcal B}\xi_{\mathcal B}=0$ and $\bar\zeta^{\mathcal A}(\hat\gamma^{[m}\hat\gamma^{n]})_{\mathcal A}{}^{\mathcal B}\xi_{\mathcal B}=0$.

(a) In $\bar\zeta^{\mathcal A}(S^{MN})_{\mathcal A}{}^{\mathcal B}\xi_{\mathcal B}F^A_{MN}$ retain the four-dimensional $M=\mu$, $N=\nu$. Write $f_{\bar{+}\bar{+}}{}^A$ for its $++$ component. Bars indicate the physical projection of (4.11).

(b) Projected $\bar{\zeta}_{\dot{a}}{}^{\mathcal{A}}\lambda_{\mathcal{A}}{}^A$,$\zeta_a{}^{\mathcal{A}}\lambda_{\mathcal{A}}{}^A$ obey $\{S_0, \bar{\lambda}_{\dot{a}}{}^A\}_d = s_0\bar{\lambda}_{\dot{a}}{}^A$,$\{S_0, \lambda_a{}^A\}_d = s_0\lambda_a{}^A$, likewise $\{S_0, \mathfrak{c}^A\}_d = s_0\mathfrak{c}^A$,$\{S_0,V_{-\dot a}{}^A\}_d=s_0V_{-\dot a}{}^A$. Equality of $D^A$ to $s_0D^A$ requires projection onto $s_0$.

(c) on $\hat{f}_{++}{}_A = \kappa_{AB}f_{\bar{+}\bar{+}}{}^B + 2\mathrm{i}\lambda^{\ddagger -}{}_A$, the bracket $\{S_0, \hat{f}_{++}{}_A\}_d$ equals $s_0\hat{f}_{++}{}_A$ plus the $(d-4)$ hat part of the $\lambda_-$ equation of motion,

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

> **Proof.**

Use $\hat C^{\mathsf T}=\hat C$ and $(\Gamma^m)^{\mathsf T}\hat C=-\hat C\Gamma^m$ from (3.1), with $\Gamma^{[m}\Gamma^{n]}=(\Gamma^m\Gamma^n-\Gamma^n\Gamma^m)/2$.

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
 (\hat C\Gamma^m)^{\mathsf T}&=-\hat C\Gamma^m,\\
 (\hat C\Gamma^m\Gamma^n)^{\mathsf T}
 &=(\Gamma^n)^{\mathsf T}(\Gamma^m)^{\mathsf T}\hat C
   =\hat C\Gamma^n\Gamma^m,\\
 (\hat C\Gamma^{[m}\Gamma^{n]})^{\mathsf T}
 &=-\hat C\Gamma^{[m}\Gamma^{n]} .
\end{aligned}
$$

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

The mixed $S^{\mu m}=-\tfrac{\mathrm i}{2}\bar\gamma^\mu\gamma_5\otimes\Gamma^m$ and evanescent $S^{mn}=-\tfrac{\mathrm i}{2}\mathbf1\otimes\Gamma^{[m}\Gamma^{n]}$ generators drop out of (a), (b).

The $D^\ddagger_A$ vertex of (3.2) contains one gaugino.
Its evanescent term is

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

Vary the Majorana kinetic term of (3.2) in $\lambda_-{}^A$. Integration by parts and $C_d\gamma^M$ symmetry cancel $1/2$.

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

Let $\Gamma^m(\hat\nabla_m\lambda_+)_A$ denote the last contraction in (4.13). Adding curvature and antifield variations gives

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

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

This fixes each local field–antifield jet in $d = 4 - 2\varepsilon$ dimensions.

Coincident field–antifield contractions of $\Delta_d$ differentiate delta functions.

$$
\begin{aligned}
 \left.\partial_{\mu_1}\cdots\partial_{\mu_r}\delta^{(d)}(x)\right|_{x=0}
 &=\int\frac{\mathrm d^d k}{(2\pi)^d}
       (\mathrm ik_{\mu_1})\cdots(\mathrm ik_{\mu_r})=0,\\
 \int_0^\mu\mathrm dk\,k^{d+r-1}+
 \int_\mu^\infty\mathrm dk\,k^{d+r-1}
 &=\frac{\mu^{d+r}}{d+r}-\frac{\mu^{d+r}}{d+r}=0 .
\end{aligned}
$$

At derivative order $r$ split at $\mu>0$ and continue each radial integral. Thus $\Delta_d$ vanishes locally in $d$ dimensions. The insertion $\tfrac12\{S_0,S_0\}_d$ can meet a $(d-4)/\varepsilon=-2$ pole. Match $\hat s\mathcal O$ on the fields and antifields of (4.1)–(4.2).

> **Definition 4.4 (All-loop composite renormalization and $\hat{s}\mathcal{O}$ in BMHV).**

Let $S_{\mathrm{tot}} = S_0 + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n(S_{n,\mathrm{sing}}^{\mathrm{CT}} + \delta S_n)$ satisfy the renormalized BMHV bulk master equation $\lim_{\varepsilon\to 0}\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\rangle = 0$ for elementary fields and nonzero external antifields.

In pure $\mathcal{N}=1$ SYM at $n = 1$, $S_{1,\mathrm{sing}}^{\mathrm{CT}} = S_{\mathrm{ct}}^{\mathrm{MS},\mathrm{full}}$ (3.12) and $\hbar\,\delta S_1$ is (3.13).

(a) Local counterterms renormalize each operator $\mathcal{O}$ at every loop order,

$$
[\mathcal{O}](x) := \mathcal{O}(x) + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\Big(\mathcal{O}_{n,\mathrm{sing}}^{\mathrm{CT}}(x) + (\mathcal{O})_n(x)\Big),
$$

The four-dimensional $\mathrm{MS}$ pole $\mathcal{O}_{n,\mathrm{sing}}^{\mathrm{CT}}$ renders $\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\mathcal{O}](x)\rangle$ finite at $\varepsilon \to 0$ ($x_i \neq x$,$\Phi^\ddagger \neq 0$). Finite local $(\mathcal{O})_n$ shares the quantum numbers of $\mathcal{O}$ (4.4).

(b) At order $J^1$ the Ward identity (4.2) defines $[\hat{s}\mathcal{O}](x) = \sum_{\substack{n\ge 0\\\mathrm{loop\ orders}}}\hbar^n[s_n\mathcal{O}](x)$ at separated points ($x_i \neq x$, $\Phi^\ddagger \neq 0$):

$$
\begin{aligned}
&\lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\Big(\tfrac{1}{2}\{S_J, S_J\}_d - \hbar\Delta_d S_J\Big)\Big\rangle_J\\
&\qquad = \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}_I](x)\Big\rangle\,J^I(x) + \mathcal{O}(J^2),
\end{aligned} \tag{4.2}
$$

$$
\begin{aligned}
  &\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}](x)\Big\rangle_{\mathrm{ren}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}},\, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x)\Big)\Big\rangle.
  \end{aligned} \tag{4.14}
$$

At order $\hbar^n$ in (4.14) cut $\{S_0, \mathcal{O}(x)\}_d - s_0\mathcal{O}(x)$ at $x$, leaving (4.13) on $\hat{f}_{++}$. Cut $\tfrac12\{S_0,S_0\}_d$ (3.3) between antifield and interaction vertices.

Both cuts carry $\delta^{(d)}(x-y)$ (Figure 2.2). Their hat numerators multiply $1/\varepsilon$ poles.

> **Theorem 4.5 (All-loop extraction of $s_n\mathcal{O}$, singular-part cancellation, and one-loop $s_1\mathcal{O}$ in BMHV).**

Insert the full BMHV defect $\tfrac12\{S_0,S_0\}_d$ (3.3) on arbitrary separated physical fields and antifields ($\Phi^\ddagger \neq 0$) at $x_1, \dots, x_m \neq x$.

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

(1) All-loop recursion ($n \ge 1$).

Once $s_0\mathcal{O}, \dots, s_{n-1}\mathcal{O}$ are determined, $\hbar^n s_n\mathcal{O}$ is fixed by the order-$\hbar^n$ correlator identity

$$
\begin{aligned}
  &\hbar^n\Big\langle\Phi_1\cdots\Phi_m\,(s_n\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x) - \sum_{\substack{k=0\\\mathrm{lower\ loops}}}^{n-1}\hbar^k\,[s_k\mathcal{O}](x)\Big)\Big\rangle\Big|_{\hbar^n}.
  \end{aligned} \tag{4.15}
$$

(2) Cancellation of the singular counterterms at $n = 1$.

In uniform physical $\mathrm{MS}$ use action residue $\mathfrak{s}_1$ and insertion residue $\mathfrak{o}_1(X)$ for $X$ with common pole $\frac{\alpha_{\mathfrak g}}{\varepsilon}$. At $d\to4$ they cancel on separated physical fields and antifields.

$$
\begin{aligned}
 S_{1,\mathrm{sing}}^{\mathrm{CT}}
 &=\frac{\alpha_{\mathfrak g}}{\varepsilon}\,\mathfrak{s}_1,\\
 \mathcal O_{1,\mathrm{sing}}^{\mathrm{CT}}
 &=\frac{\alpha_{\mathfrak g}}{\varepsilon}\,\mathfrak{o}_1(\mathcal O),\\
 (s_0\mathcal O)_{1,\mathrm{sing}}^{\mathrm{CT}}
 &=\frac{\alpha_{\mathfrak g}}{\varepsilon}\,\mathfrak{o}_1(s_0\mathcal O).
\end{aligned}
$$

$$
\lim_{d\to4}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{1,\mathrm{sing}}^{\mathrm{CT}},\, \mathcal{O}\big\}_d + \big\{S_0,\, \mathcal{O}_{1,\mathrm{sing}}^{\mathrm{CT}}\big\}_d - \big(s_0\mathcal{O}\big)_{1,\mathrm{sing}}^{\mathrm{CT}}\Big)(x)\Big\rangle_{\mathrm{tree}} = 0, \tag{4.16}
$$

For $s_0\mathcal O=0$, take the zero continuation of the variation.
Then $\mathfrak{o}_1(0)=0$, and (4.16) contains just the two antibrackets.

(3) Explicit one-loop formula.

All uncut one-loop graphs of $s_0\mathcal{O}$ cancel against $[s_0\mathcal{O}](x)$ in (4.15), and across all external fields and antifields

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

where $\langle\cdots\rangle_{\mathrm{1\text{-}loop,local\ }x}$ sums the bridgeless one-loop subgraphs around $x$.

Setting $\Phi^\ddagger = \mathfrak{c} = 0$ last projects $\hat{s}$ to the physical supercharge $Q_1$ on invariants.

> **Proof.**

(1) Extract the source coefficient. Coincident $\Delta_d S_J$-contractions on $S_J$ vanish as scaleless (radial integral above). Retain the evanescent tree bracket of (3.3).

$$
\begin{aligned}
 \left.\partial_{\mu_1}\cdots\partial_{\mu_r}\delta^{(d)}(x)\right|_{x=0}
 &=\int\frac{\mathrm d^d k}{(2\pi)^d}
       (\mathrm ik_{\mu_1})\cdots(\mathrm ik_{\mu_r})=0,\\
 \int_0^\mu\mathrm dk\,k^{d+r-1}+
 \int_\mu^\infty\mathrm dk\,k^{d+r-1}
 &=\frac{\mu^{d+r}}{d+r}-\frac{\mu^{d+r}}{d+r}=0 .
\end{aligned}
$$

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
 &\left.\mathrm e^{S_{\mathrm{tot}}/\hbar}
 \frac{\delta_r}{\delta J^I(x)}
 \left[\tfrac12\{S_J,S_J\}_d\,\mathrm e^{-S_J/\hbar}\right]\right|_{J=0}\\
 &\quad=\{S_{\mathrm{tot}},[\mathcal O_I](x)\}_d
 -\frac{1}{2\hbar}\{S_{\mathrm{tot}},S_{\mathrm{tot}}\}_d[\mathcal O_I](x).
\end{aligned}
$$

(2) Vacuum normalization multiplies (2.9). Separated $\Phi_1(x_1),\ldots,\Phi_m(x_m)$ give (4.14). At $n$ the $\hbar^k[s_k\mathcal O]$ term needs $n-k$ further correlator orders.

$$
\operatorname{Ren}\!\lim_{\varepsilon\to 0}\Big\langle \Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d - \hbar\Delta_d S_{\mathrm{tot}}\Big)\Big\rangle = 0, \tag{2.9}
$$

$$
\begin{aligned}
  &\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}](x)\Big\rangle_{\mathrm{ren}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}},\, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x)\Big)\Big\rangle.
  \end{aligned} \tag{4.14}
$$

$$
\begin{aligned}
 [\hbar^n]\langle\Phi_1\cdots\Phi_m[\hat s\mathcal O]\rangle_{\rm ren}
 &=\langle\Phi_1\cdots\Phi_m(s_n\mathcal O)\rangle_{\rm tree}\\
 &\quad+\sum_{\substack{0\le k<n\\\mathrm{lower\ loop\ orders}}}
 [\hbar^{\,n-k}]\langle\Phi_1\cdots\Phi_m[s_k\mathcal O]\rangle_{\rm ren}.
\end{aligned}
$$

Continue $S_0$ to $d=4-2\varepsilon$ dimensions with restriction $S$. Use the same lift of $s_0\mathcal O$ throughout (4.15). Changing it adds an evanescent local insertion.

$$
\begin{aligned}
  &\hbar^n\Big\langle\Phi_1\cdots\Phi_m\,(s_n\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x) - \sum_{\substack{k=0\\\mathrm{lower\ loops}}}^{n-1}\hbar^k\,[s_k\mathcal{O}](x)\Big)\Big\rangle\Big|_{\hbar^n}.
  \end{aligned} \tag{4.15}
$$

Add $(d-4)X$ with $X$ regular at $d=4$. Let $\operatorname{Res}_{\varepsilon=0}$ extract $1/\varepsilon$. For a simple pole the unsubtracted one-loop shift is

$$
\begin{aligned}
 \lim_{d\to4}(d-4)\langle\Phi_1\cdots\Phi_m X\rangle_{\rm 1\text{-}loop}
 &=-2\lim_{\varepsilon\to0}\varepsilon\langle\Phi_1\cdots\Phi_m X\rangle_{\rm 1\text{-}loop}\\
 &=-2\operatorname{Res}_{\varepsilon=0}\langle\Phi_1\cdots\Phi_m X\rangle_{\rm 1\text{-}loop}.
\end{aligned}
$$

Including evanescent scalars shifts the Konishi gaugino coefficient in (7.9) from $6g^2N/(16\pi^2)$ to $5g^2N/(16\pi^2)$ for $N$ colours (Section 7.2, note 5). Include the finite shift in (4.4).

$$
Q_1(\xi)\,Q_0(\xi')\mathcal{K} = a\Big[6\sum_{\substack{\mu\\\mathrm{vector}}}(\xi^{\mathsf{T}}\bar{\sigma}_\mu\lambda^A)(\xi'^{\mathsf{T}}\bar{\sigma}_\mu\lambda^A) + 3\sum_{\substack{m\\\mathrm{scalar}}}(\xi^{\mathsf{T}}\bar{\sigma}_m\lambda^A)(\xi'^{\mathsf{T}}\bar{\sigma}_m\lambda^A)\Big] = 6a\,B_V = \frac{\gamma_{\mathcal{K}}}{2}\,B_V, \tag{7.9}
$$

$$
\begin{aligned}
 &\text{action:} && S\longmapsto S+\delta S,\qquad
 \delta S=\sum_{\substack{n\ge1\\\rm loop\ orders}}\hbar^n\delta S_n,\\
 &\text{operator:} && [\mathcal O]\longmapsto
 \Big[\mathcal O+\sum_{\substack{n\ge1\\\rm loop\ orders}}\hbar^n(\mathcal O)_n\Big].
\end{aligned}\tag{4.4}
$$

(4) Expand the three insertions. Write $S_1=S_{1,\mathrm{sing}}^{\mathrm{CT}}+\delta S_1$ for the full one-loop coefficient of the action, so that $S_{\rm tot}=S_0+\hbar S_1+\mathcal O(\hbar^2)$.

$$
\begin{aligned}
[\mathcal O]&=\mathcal O+\hbar\big(\mathcal O_{1,\mathrm{sing}}^{\mathrm{CT}}+(\mathcal O)_1\big)+\mathcal O(\hbar^2),\\
[s_0\mathcal O]&=s_0\mathcal O+\hbar\big((s_0\mathcal O)_{1,\mathrm{sing}}^{\mathrm{CT}}+(s_0\mathcal O)_1\big)+\mathcal O(\hbar^2),\\
\{S_{\rm tot},[\mathcal O]\}_d
 &=\{S_0,\mathcal O\}_d+\hbar\{S_1,\mathcal O\}_d\\
 &\quad+\hbar\{S_0,\mathcal O_{1,\mathrm{sing}}^{\mathrm{CT}}+(\mathcal O)_1\}_d+\mathcal O(\hbar^2),\\
\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d
 &=\tfrac12\{S_0,S_0\}_d+\hbar\{S_0,S_1\}_d+\mathcal O(\hbar^2).
\end{aligned}
$$

Extract $\hbar^{-1}$,$\hbar^0$ before contraction. A joining tree gives $\hbar$. Each extra $\hbar^{-1}$ requires one $\hbar$.

$$
\begin{aligned}
-\frac{1}{2\hbar}\{S_{\rm tot},S_{\rm tot}\}_d[\mathcal O]
={}&-\frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal O\\
&-\{S_0,S_1\}_d\,\mathcal O
-\tfrac12\{S_0,S_0\}_d\big(\mathcal O_{1,\mathrm{sing}}^{\rm CT}+(\mathcal O)_1\big)
+\mathcal O(\hbar).
\end{aligned}
$$

The bridge momentum is physical for the four-dimensional insertion counterterm. Its hat component and single-hat projection vanish (the spinor identity in Section 3), so $\tfrac12\{S,S\}=0$ vanishes before pole multiplication.

$$
\begin{aligned}
C_d\hat\gamma^m&=(C\gamma_5)\otimes(\hat C\Gamma^m),&
(C\gamma_5)^T&=-C\gamma_5,\\
(C_d\hat\gamma^m)^T=C_d\hat\gamma^m
&\quad\Longrightarrow\quad(\hat C\Gamma^m)^T=-\hat C\Gamma^m,&
s_0^T\hat C\Gamma^m s_0&=0 .
\end{aligned}
$$

In lift $\{S_0,\mathcal O\}_d=s_0\mathcal O+(\{S_0,\mathcal O\}_d-s_0\mathcal O)$ the first summand and leading $-[s_0\mathcal O]$ insert opposite field copies at $x$. For $v$ vertices $S_{\rm int}$ fix the Wick pairing $G$, denoted $\langle\cdots\rangle_{G,\mathrm{free}}$.

$$
\begin{aligned}
 &\frac{(-1)^v}{v!\hbar^v}
 \langle\Phi_1\cdots\Phi_m(s_0\mathcal O)(x)\,S_{\rm int}^{\,v}\rangle_{G,\rm free}\\
 &\quad-\frac{(-1)^v}{v!\hbar^v}
 \langle\Phi_1\cdots\Phi_m(s_0\mathcal O)(x)\,S_{\rm int}^{\,v}\rangle_{G,\rm free}=0 .
\end{aligned}
$$

Use the same tree pairing and weight $-\hbar S_1/\hbar=-S_1$ for the external-leg counterterm.
In common field order,

$$
-\langle\Phi_1\cdots\Phi_m(s_0\mathcal O)(x)\,S_1\rangle_{G,\rm tree}
+\langle\Phi_1\cdots\Phi_m(s_0\mathcal O)(x)\,S_1\rangle_{G,\rm tree}=0 .
$$

Cut the $x$ bridge to the bulk loop. In channel $V\lambda$ choose probe $\mathcal O(x)=V_\rho{}^B(x)$ and bridge momentum $p$ with $p^2>0$.

> **Gaugino bubble with a gluon bridge**

![The gauginos carry $k$,$k+p$.
The gluon carries $p$, the external gaugino $-p$ and $\xi$ zero momentum.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-proof-bulk-directed.png)

Majorana closure and the two open contractions give the Clifford factor of Section 3.3.
Insert $\operatorname{tr}(\gamma^M\gamma_N)=4\delta^M{}_N$,$\gamma_M\gamma_N\gamma^M=2\gamma_N-\gamma_N\gamma_M\gamma^M=(2-d)\gamma_N$.
Bubble $I_0$ with normalization $\mathcal N_{\rm loop}$ gives $\lim_{\varepsilon\to0}\varepsilon\mathcal N_{\rm loop} I_0(p^2)=1/(16\pi^2)$.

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

$$
\begin{aligned}
 -\tfrac12\gamma_M\operatorname{tr}(\gamma^M\gamma_N)-\gamma_M\gamma_N\gamma^M
 &=-2\gamma_N-(2-d)\gamma_N=(d-4)\gamma_N,\\
 \lim_{d\to4}\frac{(d-2)(d-4)}{2(d-1)}\,\mathcal N_{\rm loop} I_0(p^2)
 &=\frac{2}{6}\frac{-2}{16\pi^2}=-\frac{1}{24\pi^2},\\
 \left.\lim_{d\to4}\Big(\tfrac12\{S_0,S_0\}_d\Big)_{\rm 1\text{-}loop,irr}\right|_{V\lambda}
 &=+\left.\frac{\hbar g^2C_2(\mathfrak g)}{24\pi^2}\{S,S_V\}\right|_{V\lambda}.
\end{aligned}
$$

The sign in the last line follows from $(\partial^\mu F_{\mu\nu})_{\rm linear}=-(p^2\bar g_{\nu\rho}-p_\nu p_\rho)V^\rho$ in the local form of the bubble.

> **Restoring vertex with the same gluon bridge**

![The bracket $\{S,\delta S_1\}$ carries bridge momentum $p$, gaugino momentum $-p$ and ghost $\xi(0)$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-proof-tree-directed.png)

Choose $\delta S_1=-g^2 C_2(\mathfrak g)S_V/(24\pi^2)$ in (3.9). The shared Feynman-gauge gluon propagator contributes $\hbar/p^2$.

$$
\delta S_{\mathrm{recover\ susy}} = \hbar\big(a\,S_V + b\,S_\lambda\big),\qquad
a - b = -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2}, \tag{3.9}
$$

$$
\begin{aligned}
 \hbar\{S,\delta S_1\}\big|_{V\lambda}
 &=-\left.\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}\{S,S_V\}\right|_{V\lambda},\\
 -\frac1\hbar\,\frac{\hbar}{p^2}
 \left(\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}
       -\frac{\hbar g^2 C_2(\mathfrak g)}{24\pi^2}\right)&=0 .
\end{aligned}
$$

With common tree factor, loop and counterterm cancel by Section 3.4.

> **Reduce the evanescent numerator in (4.17) before $d\to4$. Projection gives $d-4$, so a simple pole leaves a finite term.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

> **Two-gaugino triangle on $\hat f_{++}{}_A\,\partial_{+\dot b}\hat f_{++}{}_B$**

![Cut (4.13) marks the first letter. Clockwise from $x$ use $\ell,\ell+p_1,\ell+p_1+p_2$ with parameters $r_1,r_2,1-r_1-r_2$ and insertion momentum $q=-p_1-p_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-proof-triangle-directed.png)

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

The upper, right and lower lines carry $\ell$, $\ell+p_1$ and $\ell+p_1+p_2$, respectively, with $r_1,r_2,1-r_1-r_2$ on $R_1=\{r_1,r_2\ge0,\ r_1+r_2\le1\}$. The second letter carries $k^{\prime\prime}=\ell+p_1+p_2$.

$$
\begin{aligned}
 \ell&=l-(1-r_1)p_1-(1-r_1-r_2)p_2,\\
 k^{\prime\prime}&=l+r_1p_1+(r_1+r_2)p_2,\\
 \Delta_r&=r_1r_2p_1^2+r_2(1-r_1-r_2)p_2^2
              +r_1(1-r_1-r_2)(p_1+p_2)^2,\\
 \frac{1}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2}
 &=2\int_{R_1}\frac{\mathrm dr_1\,\mathrm dr_2}
 {[(\ell+(1-r_1)p_1+(1-r_1-r_2)p_2)^2+\Delta_r]^3}.
\end{aligned}
$$

At nonexceptional Euclidean momenta $\Delta_r>0$ inside $R_1$. The shift preserves $\hat l$. Gaussian integration on chain $\Gamma^m\Gamma^n\hat l_m\hat l_n=\hat l^2$ at time $t>0$ gives

$$
\begin{aligned}
 \int\frac{\mathrm d^dl}{(2\pi)^d}\,\hat l^2\mathrm e^{-t l^2}
 &=\frac{d-4}{2t}(4\pi t)^{-d/2},\\
 \int\frac{\mathrm d^dl}{(2\pi)^d}\frac{\hat l^2}{(l^2+\Delta_r)^3}
 &=\frac{d-4}{4(4\pi)^{d/2}}\int_0^\infty \mathrm dt\,t^{1-d/2}\mathrm e^{-t\Delta_r}\\
 &=\frac{(d-4)\Gamma(2-d/2)}{4(4\pi)^{d/2}}\,\Delta_r^{d/2-2}
 \ \xrightarrow{d\to4}\ -\frac{1}{32\pi^2}.
\end{aligned}
$$

In (5.21) choose $C^E{}_{AF}C^F{}_{BG}$ and represent $\bar\lambda_{\dot a}{}^G$ by $-\tfrac12\partial_{+\dot a}\mathfrak c^G$. The undifferentiated numerator in Theorem 5.5-contraction gives $r_1$. Differentiating the second letter inserts $\mathrm i[r_1p_1+(r_1+r_2)p_2]_{+\dot b}$ in Lemma 5.4.

$$
\left.s_1\big[\hat{f}_{++}{}_A,\, \partial_{+\dot{b}}\hat{f}_{++}{}_B\big]\right|_{\text{Fig. 5.4(a)},\,\hat f(x_1)\mathfrak c(x_2)}
= \frac{g^2}{8\pi^2}\,C^E{}_{AF}C^F{}_{BG}\int_{R_1}\!\mathrm{d} r_1\,\mathrm{d} r_2\;r_1\big(r_1\,\partial_{+\dot{b}}\big|_{x_1} + (r_1 + r_2)\,\partial_{+\dot{b}}\big|_{x_2}\big)\big(\partial_{+\dot{a}}\hat{f}_{++}{}_E\big|_{x_1}\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^G\big|_{x_2}\big). \tag{5.21}
$$

$$
\begin{aligned}
 \int_{R_1}\mathrm dr_1\,\mathrm dr_2\,r_1^2
 &=\int_0^1\mathrm dr_1\,r_1^2(1-r_1)=\tfrac13-\tfrac14=\tfrac1{12},\\
 \int_{R_1}\mathrm dr_1\,\mathrm dr_2\,r_1(r_1+r_2)
 &=\tfrac1{12}+\tfrac12\int_0^1\mathrm dr_1\,r_1(1-r_1)^2\\
 &=\tfrac1{12}+\tfrac12\big(\tfrac12-\tfrac23+\tfrac14\big)=\tfrac18 .
\end{aligned}
$$

At coincident insertion points the two-gaugino triangle on $\hat f_{++}{}_A,\partial_{+\dot b}\hat f_{++}{}_B$ gives

$$
\begin{aligned}
 \frac{g^2}{8\pi^2}C^E{}_{AF}C^F{}_{BG}
 \Big[&\tfrac1{12}(\partial_{+\dot b}\partial_{+\dot a}\hat f_{++}{}_E)
             (\partial_+{}^{\dot a}\mathfrak c^G)\\
 &+\tfrac18(\partial_{+\dot a}\hat f_{++}{}_E)
             (\partial_{+\dot b}\partial_+{}^{\dot a}\mathfrak c^G)\Big](x).
\end{aligned}
$$

(8) Separate the pole and finite tree counterterms.

$$
\begin{aligned}
 &\{S_{1,\mathrm{sing}}^{\mathrm{CT}},\mathcal O\}_d
   +\{S_0,\mathcal O_{1,\mathrm{sing}}^{\mathrm{CT}}\}_d-(s_0\mathcal O)_{1,\mathrm{sing}}^{\mathrm{CT}},\\
 &\{\delta S_1,\mathcal O\}+s_0(\mathcal O)_1-(s_0\mathcal O)_1 .
\end{aligned}
$$

> **On physical $\varepsilon$-independent residues the extra derivative in (4.13) has zero hat momentum. The extra gluon is hatted. Both vanish, as does the $\lambda^{\ddagger-}$ gaugino term in Lemma 4.3.**

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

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

The remaining tree tensor is $\varepsilon$-independent. After the cancellations in (5)–(7), the coefficient of $1/\varepsilon$ in (4.15) is

$$
\begin{aligned}
 0=\alpha_{\mathfrak g}
 \Big\langle\Phi_1\cdots\Phi_m\Big(
    \{\mathfrak s_1,\mathcal O\}
    +s_0\big(\mathfrak o_1(\mathcal O)\big)
    -\mathfrak o_1(s_0\mathcal O)\Big)(x)\Big\rangle_{\rm tree}.
\end{aligned}
$$

Four-dimensional $\mathrm{MS}$ supplies $1/\varepsilon$ times this coefficient, giving (4.16). Another continuation retains $(d-4)/\varepsilon=-2$. The bridgeless loop and finite tree give (4.17).

The vanishing of the four-dimensional limit in (4.16) rests on a uniform subtraction across bulk and composite counterterms.

Distinct subtraction constants $S_{1,\mathrm{sing}}^{\mathrm{CT}} = (\frac{1}{\varepsilon} + c_S)\tilde{\mathfrak{s}}_1$, $\mathcal{O}_{1,\mathrm{sing}}^{\mathrm{CT}} = (\frac{1}{\varepsilon} + c_{\mathcal{O}})\tilde{\mathfrak{o}}_1(\mathcal O)$, $(s_0\mathcal{O})_{1,\mathrm{sing}}^{\mathrm{CT}} = (\frac{1}{\varepsilon} + c_{s_0\mathcal{O}})\tilde{\mathfrak{o}}_1(s_0\mathcal O)$ for $\mathcal{O}(\varepsilon^0)$ leave $(c_S - c_{s_0\mathcal{O}})\{\tilde{\mathfrak{s}}_1, \mathcal{O}\} + (c_{\mathcal{O}} - c_{s_0\mathcal{O}})\,s_0\big(\tilde{\mathfrak{o}}_1(\mathcal O)\big)$ in (4.16). This finite change (4.6) preserves $(\mathrm{BPS}_r, d_r)$ when $\tilde{\mathfrak{s}}_1$ is $s_0$-exact.

At two loops subtract the one-loop subdivergence where the hat part of $\{S_0, \hbar\mathcal{O}_{1,\mathrm{sing}}^{\mathrm{CT}}\}_d$ meets a $1/\varepsilon$ pole (Appendix B).

## 4.4 Worked example 1: the glueball and its counterterm insertions

Theorem 4.5(2) gives the residue identity (4.16).

> **Example 4.6 (The glueball $\mathcal{O} = \kappa^{AB}\hat{f}_{++}{}_A\hat{f}_{++}{}_B$).**

Since $s_0\mathcal{O} = 0$, the third counterterm $(s_0\mathcal{O})^{\mathrm{CT}}_{1,\mathrm{sing}}$ vanishes and (4.16) reduces to $\{S_{1,\mathrm{sing}}^{\mathrm{CT}}, \mathcal{O}\} + s_0\mathcal{O}^{\mathrm{CT}}_{1,\mathrm{sing}} = 0$.

Amputate outgoing gluons $V_{+\dot a}{}^A(p_i)$ with incoming vertex momenta $p_i$,$\partial_\mu\mapsto\mathrm i p_\mu$. At the insertion $q$ obeys $q+p_1+p_2=0$ for two gluons, $q+p_1+p_2+p_3=0$ for three.

Route $k$ clockwise and add each attached momentum. The double rail marks contact $\delta^{(d)}(x-y)$.

![Figure 4.1. Glueball $\mathcal O=\kappa_{AB}\hat f_{++}{}^A\hat f_{++}{}^B$. (a,b) pole. (c) operator counterterm. (d) $\bar\lambda VV$ action variation. (e) finite antifield test. Wavy gluons meet the zero-momentum ghost $\xi$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c4-route-overview.png)

> **Vertex rules**

![Expand $-S_{\rm gluon}^{(3)}/\hbar$,$-S_{\rm gluon}^{(4)}/\hbar$ for gluon vertices. The crossed vertex differentiates the composite source.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-vertex-rules-directed.png)

Suppress the momentum delta function. Take incoming legs $(p,\mu,A),(q,\nu,B),(r,\rho,C)$ or $j=1,2,3,4$ and gluon propagator $\hbar\kappa^{AB}g_{\mu\nu}/k^2$.

$$
\begin{aligned}
 -\hbar^{-1}\frac{\delta^3 S_{\rm gluon}^{(3)}}{\delta V^{\mu A}(p)\delta V^{\nu B}(q)\delta V^{\rho C}(r)}
 &=\frac{\mathrm i g}{\hbar}C_{ABC}\big[g_{\mu\nu}(p-q)_\rho+g_{\nu\rho}(q-r)_\mu+g_{\rho\mu}(r-p)_\nu\big],\\
 -\hbar^{-1}\frac{\delta^4 S_{\rm gluon}^{(4)}}{\delta V^{\mu_1 A_1}\delta V^{\mu_2 A_2}\delta V^{\mu_3 A_3}\delta V^{\mu_4 A_4}}
 &=-\frac{g^2}{4\hbar}\!\sum_{\substack{\sigma\in S_4\\\rm labelled\ gluon\ assignments}}\!
 \kappa_{EF}C^E{}_{A_{\sigma(1)} A_{\sigma(2)}}C^F{}_{A_{\sigma(3)} A_{\sigma(4)}}
 g_{\mu_{\sigma(1)}\mu_{\sigma(3)}}g_{\mu_{\sigma(2)}\mu_{\sigma(4)}} .
\end{aligned}
$$

$$
\begin{aligned}
 \left.\hat f_{++}{}^A\right|_V(p)&=\mathrm i p_{+\dot a}V_+{}^{\dot a A}(p),\qquad
 \left.\hat f_{++}{}^A\right|_{VV}(x)=\tfrac g2 C^A{}_{BC}V_{+\dot a}{}^B V_+{}^{\dot a C}(x),\\
 \left.\hat f_{++}{}^A\right|_{V(p_1)V(p_2)}&=g C^A{}_{BC}V_{+\dot a}{}^B(p_1)V_+{}^{\dot a C}(p_2).
\end{aligned}
$$

Amputate the external gluons.
Integrate with $\mu^{2\varepsilon}\mathrm d^dk/(2\pi)^d$.
Expand the propagators through quadratic external momentum for two gluons and linear momentum for three.

$$
\begin{aligned}
\frac1{(k+p)^2}\bigg|_{\deg p\le2}
 &=\frac1{k^2}-\frac{2k\cdot p+p^2}{(k^2)^2}
        +\frac{4(k\cdot p)^2}{(k^2)^3},\\
\left.\mu^{2\varepsilon}\!\int_{|k|>\mu}
  \frac{{\rm d}^d k}{(2\pi)^d(k^2)^2}\right|_{\rm pole}
 &=\left.\frac1{2^d\pi^{d/2}\Gamma(d/2)\varepsilon}\right|_{\rm pole}
 =\frac1{16\pi^2\varepsilon},\\
\left\langle\frac{k^{\mu_1}\cdots k^{\mu_{2j}}}{(k^2)^j}\right\rangle_{S^3}
 &=\frac{\displaystyle\sum_{\substack{\text{pairings of }1,\ldots,2j}}
                 \ \prod_{\{u,v\}\,\in\,\text{pairing}}g^{\mu_u\mu_v}}
              {4\cdot6\cdots(4+2j-2)} .
\end{aligned}
$$

Row $i$ and column $j$ multiply the following two-gluon tensor with $i,j\in\{1,2\}$.

$$
-\frac{2\alpha_{\mathfrak g}}{\varepsilon}\,\kappa_{AB}
  (p_i)_{+\dot a}V_+{}^{\dot a A}(p_1)\,(p_j)_{+\dot b}V_+{}^{\dot b B}(p_2).
$$

> **(a) Both letter bubbles**

The $j$th of $n$ gluons has endpoint slots $j$,$n+j$ and incoming momenta $-k_j$,$k_j$. The remaining slots are external. Each $\sigma_\mu$ projects to bispinors (Appendix A.4). Sum external permutations with the displayed graph factor.

> **(a) Both letter bubbles (continued).**

![Route $k$,$k+p_1$ on the upper and lower lines.
Attach both to either quadratic curvature.
The spectator carries $p_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-two-letter-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell,\ell+p_{\sigma(1)}),\qquad q_j=-k_j,\quad q_{2+j}=k_j\quad(1\leq j\leq 2),\\
q_{4+i}&=p_{\sigma(i)}\quad(1\leq i\leq 2),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_2\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{2}\frac{\hbar\kappa^{A_j A_{2+j}}g^{\mu_j\mu_{2+j}}}{k_j^2}\prod_{i=1}^{2}V^{\mu_{4+i} A_{4+i}}(p_{\sigma(i)})\\
&\quad\times\Big(2\mathrm i g\!\sum_{\substack{(i,j,h)\in\{(6,4,1)\}\\\rm linear\ curvature\ slot}}\!\kappa_{A_i B} C^B{}_{A_j A_h}(q_i)_{+\dot a}(\sigma_{\mu_i})_+{}^{\dot a}(\sigma_{\mu_j})_{+\dot b}(\sigma_{\mu_h})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_3A_2A_5}\big[g_{\mu_3\mu_2}(q_3-q_2)_{\mu_5}+g_{\mu_2\mu_5}(q_2-q_5)_{\mu_3}+g_{\mu_5\mu_3}(q_5-q_3)_{\mu_2}\big]\Big).
\end{aligned}
$$

Either ordering at one quadratic letter gives colour $C_{AEF}\kappa^{EG}\kappa^{FH}C_{BGH}=C_2(\mathfrak g)\kappa_{AB}$ per simple factor.
Extract order $\hbar$.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}^{(a)}\right|_{V(p_1)V(p_2),\rm pole}\\
 &=(-3)\frac{-2\alpha_{\mathfrak g}}{\varepsilon}\\
 \kappa_{AB}(p_1)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_2)_{+\dot b}V_+{}^{\dot b B}(p_2).
\end{aligned}
$$

> **(b) Mixed bubbles, seagull and triangle**

![Mixed curvature bubble.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-two-mixed-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell,\ell+p_{\sigma(1)}),\qquad q_j=-k_j,\quad q_{2+j}=k_j\quad(1\leq j\leq 2),\\
q_{4+i}&=p_{\sigma(i)}\quad(1\leq i\leq 2),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_2\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{2}\frac{\hbar\kappa^{A_j A_{2+j}}g^{\mu_j\mu_{2+j}}}{k_j^2}\prod_{i=1}^{2}V^{\mu_{4+i} A_{4+i}}(p_{\sigma(i)})\\
&\quad\times\Big(2\mathrm i g\!\sum_{\substack{(i,j,h)\in\{(4,1,6),(1,6,4)\}\\\rm linear\ curvature\ slot}}\!\kappa_{A_i B} C^B{}_{A_j A_h}(q_i)_{+\dot a}(\sigma_{\mu_i})_+{}^{\dot a}(\sigma_{\mu_j})_{+\dot b}(\sigma_{\mu_h})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_3A_2A_5}\big[g_{\mu_3\mu_2}(q_3-q_2)_{\mu_5}+g_{\mu_2\mu_5}(q_2-q_5)_{\mu_3}+g_{\mu_5\mu_3}(q_5-q_3)_{\mu_2}\big]\Big).
\end{aligned}
$$

Attach one end to each letter.
For fixed letter order, external cubic-vertex momentum $p_1$ or $p_2$ selects the diagonal entry.

Matrix entry $i,j$ multiplies $-2\alpha_{\mathfrak g}\kappa_{AB}(p_i)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_j)_{+\dot b}V_+{}^{\dot b B}(p_2)/\varepsilon$.

$$
\begin{pmatrix}\tfrac56&0\\0&\tfrac56\end{pmatrix}.
$$

![Quartic seagull.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-two-seagull-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell,\ell+p_{\sigma(1)}+p_{\sigma(2)}),\qquad q_j=-k_j,\quad q_{2+j}=k_j\quad(1\leq j\leq 2),\\
q_{4+i}&=p_{\sigma(i)}\quad(1\leq i\leq 2),\\
&[\hbar^1]\tfrac1{4}\!\sum_{\substack{\sigma\in S_2\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{2}\frac{\hbar\kappa^{A_j A_{2+j}}g^{\mu_j\mu_{2+j}}}{k_j^2}\prod_{i=1}^{2}V^{\mu_{4+i} A_{4+i}}(p_{\sigma(i)})\\
&\quad\times\Big(-2\kappa_{A_4A_1}(q_4)_{+\dot a}(\sigma_{\mu_4})_+{}^{\dot a}(q_1)_{+\dot b}(\sigma_{\mu_1})_+{}^{\dot b}\Big)\\
&\quad\times\Big(-\frac{g^2}{\hbar}\!\sum_{\substack{(i,j,h,t)\in\{(3,2,5,6),(3,5,2,6),(3,6,2,5)\}\\\rm quartic\ pairings}}\!\kappa_{EF}C^E{}_{A_iA_j}C^F{}_{A_hA_t}(g_{\mu_i\mu_h}g_{\mu_j\mu_t}-g_{\mu_i\mu_t}g_{\mu_j\mu_h})\Big).
\end{aligned}
$$

Connect both linear curvatures to the quartic vertex. Transfer $p_1+p_2$ gives equal coefficients for all four assignments.

Matrix entry $i,j$ multiplies $-2\alpha_{\mathfrak g}\kappa_{AB}(p_i)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_j)_{+\dot b}V_+{}^{\dot b B}(p_2)/\varepsilon$.

$$
\tfrac16\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

![Gluon triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-two-triangle-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell,\ell+p_{\sigma(1)},\ell+p_{\sigma(1)}+p_{\sigma(2)}),\qquad q_j=-k_j,\quad q_{3+j}=k_j\quad(1\leq j\leq 3),\\
q_{6+i}&=p_{\sigma(i)}\quad(1\leq i\leq 2),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_2\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{3}\frac{\hbar\kappa^{A_j A_{3+j}}g^{\mu_j\mu_{3+j}}}{k_j^2}\prod_{i=1}^{2}V^{\mu_{6+i} A_{6+i}}(p_{\sigma(i)})\\
&\quad\times\Big(-2\kappa_{A_6A_1}(q_6)_{+\dot a}(\sigma_{\mu_6})_+{}^{\dot a}(q_1)_{+\dot b}(\sigma_{\mu_1})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_4A_2A_7}\big[g_{\mu_4\mu_2}(q_4-q_2)_{\mu_7}+g_{\mu_2\mu_7}(q_2-q_7)_{\mu_4}+g_{\mu_7\mu_4}(q_7-q_4)_{\mu_2}\big]\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_5A_3A_8}\big[g_{\mu_5\mu_3}(q_5-q_3)_{\mu_8}+g_{\mu_3\mu_8}(q_3-q_8)_{\mu_5}+g_{\mu_8\mu_5}(q_8-q_5)_{\mu_3}\big]\Big).
\end{aligned}
$$

Each linear curvature meets a distinct cubic vertex carrying one external gluon.
Sum both orientations with weight $1/2$ at ranks two, four and six.

Matrix entry $i,j$ multiplies $-2\alpha_{\mathfrak g}\kappa_{AB}(p_i)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_j)_{+\dot b}V_+{}^{\dot b B}(p_2)/\varepsilon$.

$$
\begin{pmatrix}-1&-7/6\\-1/6&-1\end{pmatrix}.
$$

Shift the seagull loop momentum.
Add the three pole tensors in diagram order.

$$
\underbrace{\begin{pmatrix}5/6&0\\0&5/6\end{pmatrix}}_{\rm mixed\ bubbles}
+\underbrace{\begin{pmatrix}1/6&1/6\\1/6&1/6\end{pmatrix}}_{\rm seagull}
+\underbrace{\begin{pmatrix}-1&-7/6\\-1/6&-1\end{pmatrix}}_{\rm triangle}
=\begin{pmatrix}0&-1\\0&0\end{pmatrix}.
$$

$$
\left.\mathcal O_{\rm 1\text{-}loop}^{(b)}\right|_{V(p_1)V(p_2),\rm pole}
 =\frac{2\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}
 (p_1)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_2)_{+\dot b}V_+{}^{\dot b B}(p_2).
$$

> **(c) Composite pole vertex**

![The subtracted two-gluon pole enters the sourced action with coefficient $\hbar\mathcal O^{\rm CT}_{1,\rm sing}$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-counter-c-directed.png)

The nonlinear curvature completion appears in (4.19).

$$
\begin{aligned}
 \left.\mathcal O^{\rm CT}_{1,\rm sing}\right|_{V(p_1)V(p_2)}
 &=-\left.\big(\mathcal O_{\rm 1\text{-}loop}^{(a)}+\mathcal O_{\rm 1\text{-}loop}^{(b)}\big)\right|_{V(p_1)V(p_2),\rm pole}\\
 &=-\frac{8\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}(p_1)_{+\dot a}V_+{}^{\dot a A}(p_1)(p_2)_{+\dot b}V_+{}^{\dot b B}(p_2).
\end{aligned}
$$

> **(d) BV cut of the action counterterm**

![The double rail links the counterterm to $\mathcal O$. Its $\bar\lambda(p_1)V(p_2)V(p_3)$ component carries $p_1+p_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-counter-d-directed.png)

To compute $\{S_{1,\mathrm{sing}}^{\rm CT},\mathcal O\}$, use the bulk counterterm (3.12) and $\{\{S,\mathcal F\},\mathcal O\}=s_0\{\mathcal F,\mathcal O\}$, since $s_0\mathcal O=0$.

$$
S_{\rm ct}^{\rm MS,full}
=\frac{\alpha_{\mathfrak g}}{\varepsilon}
\left[-\tfrac32 g\frac{\partial S}{\partial g}
+\left\{S,-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda
 -\mathcal N_{\mathfrak c}-\tfrac12\mathcal F_{D^\ddagger\lambda^\ddagger}\right\}\right].
\tag{3.12}
$$

$$
\begin{aligned}
 g\partial_g\mathcal O
 &=g\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D},\\
 \{g\partial_g S,\mathcal O\}
 &=-s_0\!\left(g\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}\right).
\end{aligned}
$$

$$
\begin{aligned}
 \{\widehat{\mathcal N}_V,\mathcal O\}
 &=2\mathcal O+g\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}
 -4\mathrm i\hat f_{++}{}^A\lambda^{\ddagger-}{}_A,\\
 \{\mathcal N_\lambda,\mathcal O\}
 &=2\hat f_{++}{}^A(-2\mathrm i\lambda^{\ddagger-}{}_A).
\end{aligned}
$$

Leibniz differentiates both curvatures of $\mathcal O$. The ghost rescaling and $D^\ddagger\lambda^\ddagger$ shift vanish since $\mathcal O$ contains neither $\mathfrak c,\mathfrak c^\ddagger,D$ nor $\lambda$.

$$
\{S_{1,\mathrm{sing}}^{\mathrm{CT}},\mathcal O\}
 =\frac{\alpha_{\mathfrak g}}{\varepsilon}\,s_0\!\left(
 g\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}\right).\tag{4.18}
$$

$$
\left.\{S_{1,\rm sing}^{\rm CT},\mathcal O\}\right|_{\mathfrak c=\Phi^\ddagger=0,\,\bar\lambda V^2}
 =-\frac{4g\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}
 (\partial_{+\dot b}V_+{}^{\dot b A})C^B{}_{CD}\bar\lambda_{\dot a}{}^C V_+{}^{\dot a D}.
$$

> **(e) Finite restoring vertices**

![Two $\lambda^{\ddagger+}$ legs and two constant ghosts meet the finite vertex. Its cut requires a conjugate glueball gaugino.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-counter-e-directed.png)

$$
\frac{\delta S_V}{\delta\Phi^\ddagger_\Lambda}=0,\quad
\frac{\delta S_V}{\delta\lambda_\alpha{}^A}=0,\quad
\frac{\delta\mathcal O}{\delta V^{M\ddagger}{}_A}=0
\quad\Longrightarrow\quad \{S_V,\mathcal O\}=0 .
$$

$$
\frac{\delta\mathcal O}{\delta\lambda_\alpha{}^A}=0,\qquad
\left\{\int{\rm d}^4x\,\kappa^{AB}
 (\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A
 (\gamma_5\xi)_\beta\lambda^{\ddagger\beta}{}_B,\ \mathcal O\right\}=0 .
$$

For finite pure-field action $aS_V+bS_\lambda$ of (3.9) the Lemma 4.3 kinetic bracket gives

$$
\delta S_{\mathrm{recover\ susy}} = \hbar\big(a\,S_V + b\,S_\lambda\big),\qquad
a - b = -\frac{g^2 C_2(\mathfrak{g})}{24\pi^2}, \tag{3.9}
$$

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

$$
\begin{aligned}
 a-b&=-\tfrac23\alpha_{\mathfrak g},\\
 \left.\{aS_V+bS_\lambda,\mathcal O\}\right|_{\Phi^\ddagger=\mathfrak c=0}
 &=4\mathrm i b f_{++}{}^A\{S_\lambda,\lambda^{\ddagger-}{}_A\}
 =4b f_{++}{}^A(\nabla_{+\dot a}\bar\lambda^{\dot a})_A .
\end{aligned}
$$

Equation (4.12) fixes the coefficient of $\lambda^{\ddagger-}$.
The curvature and antifield give kinetic terms $-2\nabla_{+\dot a}\bar\lambda^{\dot a}$,$2\mathrm i(-\mathrm i)\nabla_{+\dot a}\bar\lambda^{\dot a}$.
A finite choice changes the equation-of-motion term.

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

Insert gluon and gaugino rescaling coefficients $-\delta Z_3^{\rm fin}/2,-\delta Z_2^{\rm fin}/2$ from (3.13).
Their brackets in (d) give $2\mathrm i(\delta Z_3^{\rm fin}+\delta Z_2^{\rm fin})s_0(\hat f_{++}{}^A\lambda^{\ddagger-}{}_A)$.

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

The two- and three-gluon poles in (a–c) fix the $\mathcal O$ component.

$$
\left.\mathcal O^{\mathrm{CT}}_{1,\mathrm{sing}}\right|_{\rm representative}
 =\frac{\alpha_{\mathfrak g}}{\varepsilon}\,\kappa_{AB}\hat f_{++}{}^A
 \left(4\hat f_{++}{}^B-g C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}\right).\tag{4.19}
$$

The $s_0$-kernel gives $4\alpha_{\mathfrak g}\mathcal O/\varepsilon$. Other mixing requires additional probes.

Apply $s_0$ to (4.19) and add (4.18).
Use common colour and field order.

$$
\begin{aligned}
 \{S_{1,\rm sing}^{\rm CT},\mathcal O\}+s_0\mathcal O_{1,\rm sing}^{\rm CT}
 &=\frac{g\alpha_{\mathfrak g}}{\varepsilon}(1-1)
 s_0\!\left(\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}\right)
 +\frac{4\alpha_{\mathfrak g}}{\varepsilon}s_0\mathcal O=0 .
\end{aligned}
$$

> **Three outgoing gluons**

The derivative on $\mathcal O=\kappa_{AB}\hat f_{++}{}^A\hat f_{++}{}^B$ has three cyclic placements.

$$
\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}
 =2\mathrm i g\!\sum_{\substack{(i,j,k)=(1,2,3),(2,3,1),(3,1,2)\\\rm cyclic\ external\ assignments}}
 C_{A_i A_j A_k}(p_i)_{+\dot b} V_+{}^{\dot b A_i}(p_i)
 V_{+\dot a}{}^{A_j}(p_j)V_+{}^{\dot a A_k}(p_k).
$$

![One cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-three-cubic-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell,\ell+p_{\sigma(1)}),\qquad q_j=-k_j,\quad q_{2+j}=k_j\quad(1\leq j\leq 2),\\
q_{4+i}&=p_{\sigma(i)}\quad(1\leq i\leq 3),\\
&[\hbar^1]\tfrac1{4}\!\sum_{\substack{\sigma\in S_3\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{2}\frac{\hbar\kappa^{A_j A_{2+j}}g^{\mu_j\mu_{2+j}}}{k_j^2}\prod_{i=1}^{3}V^{\mu_{4+i} A_{4+i}}(p_{\sigma(i)})\\
&\quad\times\Big(2g^2\!\sum_{\substack{(i,j,h,t)\in\{(4,1,6,7),(4,6,1,7),(4,7,1,6)\}\\\rm curvature\ pairings}}\!\kappa_{AB}C^A{}_{A_iA_j}C^B{}_{A_hA_t}(\sigma_{\mu_i})_{+\dot a}(\sigma_{\mu_j})_+{}^{\dot a}(\sigma_{\mu_h})_{+\dot b}(\sigma_{\mu_t})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_3A_2A_5}\big[g_{\mu_3\mu_2}(q_3-q_2)_{\mu_5}+g_{\mu_2\mu_5}(q_2-q_5)_{\mu_3}+g_{\mu_5\mu_3}(q_5-q_3)_{\mu_2}\big]\Big).
\end{aligned}
$$

Both curvatures are nonlinear. The cubic vertex supplies the pole's linear momentum.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\,\rm pole}&=-\tfrac{9}{4}\frac{\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}.
\end{aligned}
$$

![One quartic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-three-quartic-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_2)&=(\ell,\ell+p_{\sigma(1)}+p_{\sigma(2)}),\qquad q_j=-k_j,\quad q_{2+j}=k_j\quad(1\leq j\leq 2),\\
q_{4+i}&=p_{\sigma(i)}\quad(1\leq i\leq 3),\\
&[\hbar^1]\tfrac1{4}\!\sum_{\substack{\sigma\in S_3\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{2}\frac{\hbar\kappa^{A_j A_{2+j}}g^{\mu_j\mu_{2+j}}}{k_j^2}\prod_{i=1}^{3}V^{\mu_{4+i} A_{4+i}}(p_{\sigma(i)})\\
&\quad\times\Big(2\mathrm i g\!\sum_{\substack{(i,j,h)\in\{(4,1,7),(1,7,4),(7,4,1)\}\\\rm linear\ curvature\ slot}}\!\kappa_{A_i B} C^B{}_{A_j A_h}(q_i)_{+\dot a}(\sigma_{\mu_i})_+{}^{\dot a}(\sigma_{\mu_j})_{+\dot b}(\sigma_{\mu_h})_+{}^{\dot b}\Big)\\
&\quad\times\Big(-\frac{g^2}{\hbar}\!\sum_{\substack{(i,j,h,t)\in\{(3,2,5,6),(3,5,2,6),(3,6,2,5)\}\\\rm quartic\ pairings}}\!\kappa_{EF}C^E{}_{A_iA_j}C^F{}_{A_hA_t}(g_{\mu_i\mu_h}g_{\mu_j\mu_t}-g_{\mu_i\mu_t}g_{\mu_j\mu_h})\Big).
\end{aligned}
$$

Take one linear and one nonlinear curvature.
The rank-zero coefficients agree in both orders.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\,\rm pole}&=-\tfrac{9}{4}\frac{\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}.
\end{aligned}
$$

![Two cubic vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-three-two-cubic-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell,\ell+p_{\sigma(1)},\ell+p_{\sigma(1)}+p_{\sigma(2)}),\qquad q_j=-k_j,\quad q_{3+j}=k_j\quad(1\leq j\leq 3),\\
q_{6+i}&=p_{\sigma(i)}\quad(1\leq i\leq 3),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_3\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{3}\frac{\hbar\kappa^{A_j A_{3+j}}g^{\mu_j\mu_{3+j}}}{k_j^2}\prod_{i=1}^{3}V^{\mu_{6+i} A_{6+i}}(p_{\sigma(i)})\\
&\quad\times\Big(2\mathrm i g\!\sum_{\substack{(i,j,h)\in\{(6,1,9),(1,9,6),(9,6,1)\}\\\rm linear\ curvature\ slot}}\!\kappa_{A_i B} C^B{}_{A_j A_h}(q_i)_{+\dot a}(\sigma_{\mu_i})_+{}^{\dot a}(\sigma_{\mu_j})_{+\dot b}(\sigma_{\mu_h})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_4A_2A_7}\big[g_{\mu_4\mu_2}(q_4-q_2)_{\mu_7}+g_{\mu_2\mu_7}(q_2-q_7)_{\mu_4}+g_{\mu_7\mu_4}(q_7-q_4)_{\mu_2}\big]\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_5A_3A_8}\big[g_{\mu_5\mu_3}(q_5-q_3)_{\mu_8}+g_{\mu_3\mu_8}(q_3-q_8)_{\mu_5}+g_{\mu_8\mu_5}(q_8-q_5)_{\mu_3}\big]\Big).
\end{aligned}
$$

The nonlinear curvature and both cubic vertices each emit one gluon.
Exchanging curvature letters doubles the contribution.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\,\rm pole}&=\tfrac{3}{2}\frac{\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}.
\end{aligned}
$$

![One cubic and one quartic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-three-quartic-triangle-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_3)&=(\ell,\ell+p_{\sigma(1)},\ell+p_{\sigma(1)}+p_{\sigma(2)}+p_{\sigma(3)}),\qquad q_j=-k_j,\quad q_{3+j}=k_j\quad(1\leq j\leq 3),\\
q_{6+i}&=p_{\sigma(i)}\quad(1\leq i\leq 3),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_3\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{3}\frac{\hbar\kappa^{A_j A_{3+j}}g^{\mu_j\mu_{3+j}}}{k_j^2}\prod_{i=1}^{3}V^{\mu_{6+i} A_{6+i}}(p_{\sigma(i)})\\
&\quad\times\Big(-2\kappa_{A_6A_1}(q_6)_{+\dot a}(\sigma_{\mu_6})_+{}^{\dot a}(q_1)_{+\dot b}(\sigma_{\mu_1})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_4A_2A_7}\big[g_{\mu_4\mu_2}(q_4-q_2)_{\mu_7}+g_{\mu_2\mu_7}(q_2-q_7)_{\mu_4}+g_{\mu_7\mu_4}(q_7-q_4)_{\mu_2}\big]\Big)\\
&\quad\times\Big(-\frac{g^2}{\hbar}\!\sum_{\substack{(i,j,h,t)\in\{(5,3,8,9),(5,8,3,9),(5,9,3,8)\}\\\rm quartic\ pairings}}\!\kappa_{EF}C^E{}_{A_iA_j}C^F{}_{A_hA_t}(g_{\mu_i\mu_h}g_{\mu_j\mu_t}-g_{\mu_i\mu_t}g_{\mu_j\mu_h})\Big).
\end{aligned}
$$

Both curvatures are linear.
The cubic vertex emits one gluon, the quartic two.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\,\rm pole}&=\tfrac{3}{8}\frac{\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}.
\end{aligned}
$$

![Three cubic vertices.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-c45-three-box-directed.png)

$$
\begin{aligned}
(k_1,\ldots,k_4)&=(\ell,\ell+p_{\sigma(1)},\ell+p_{\sigma(1)}+p_{\sigma(2)},\ell+p_{\sigma(1)}+p_{\sigma(2)}+p_{\sigma(3)}),\qquad q_j=-k_j,\quad q_{4+j}=k_j\quad(1\leq j\leq 4),\\
q_{8+i}&=p_{\sigma(i)}\quad(1\leq i\leq 3),\\
&[\hbar^1]\tfrac1{2}\!\sum_{\substack{\sigma\in S_3\\\rm external\ assignments}}\!\mu^{2\varepsilon}\!\int\!\frac{\mathrm d^d\ell}{(2\pi)^d}\prod_{j=1}^{4}\frac{\hbar\kappa^{A_j A_{4+j}}g^{\mu_j\mu_{4+j}}}{k_j^2}\prod_{i=1}^{3}V^{\mu_{8+i} A_{8+i}}(p_{\sigma(i)})\\
&\quad\times\Big(-2\kappa_{A_8A_1}(q_8)_{+\dot a}(\sigma_{\mu_8})_+{}^{\dot a}(q_1)_{+\dot b}(\sigma_{\mu_1})_+{}^{\dot b}\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_5A_2A_9}\big[g_{\mu_5\mu_2}(q_5-q_2)_{\mu_9}+g_{\mu_2\mu_9}(q_2-q_9)_{\mu_5}+g_{\mu_9\mu_5}(q_9-q_5)_{\mu_2}\big]\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_6A_3A_{10}}\big[g_{\mu_6\mu_3}(q_6-q_3)_{\mu_{10}}+g_{\mu_3\mu_{10}}(q_3-q_{10})_{\mu_6}+g_{\mu_{10}\mu_6}(q_{10}-q_6)_{\mu_3}\big]\Big)\\
&\quad\times\Big(\frac{\mathrm i g}{\hbar}C_{A_7A_4A_{11}}\big[g_{\mu_7\mu_4}(q_7-q_4)_{\mu_{11}}+g_{\mu_4\mu_{11}}(q_4-q_{11})_{\mu_7}+g_{\mu_{11}\mu_7}(q_{11}-q_7)_{\mu_4}\big]\Big).
\end{aligned}
$$

Both curvatures are linear. Each cubic vertex emits one of the three external gluons.

$$
\begin{aligned}
\left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\,\rm pole}&=-\tfrac{3}{8}\frac{\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}.
\end{aligned}
$$

$$
\begin{aligned}
 \left.\mathcal O_{\rm 1\text{-}loop}\right|_{V(p_1)V(p_2)V(p_3),\rm pole}
 &=\frac{\alpha_{\mathfrak g}}{\varepsilon}\left[
 -\tfrac94+2(-\tfrac98)+2(\tfrac{21}{32}+\tfrac3{32})+\tfrac38
 -\left(\tfrac18+\tfrac14\right)\right]\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)}\\
 &=-\frac{3\alpha_{\mathfrak g}}{\varepsilon}\left.\mathcal O\right|_{V(p_1)V(p_2)V(p_3)} .
\end{aligned}
$$

Subtract the two- and three-gluon poles to fix the local polynomial.
The ordered Wick contractions use off-shell momenta.

$$
\left.\mathcal O^{\rm CT}_{1,\rm sing}\right|_{V^2+V^3}
 =\frac{\alpha_{\mathfrak g}}{\varepsilon}\kappa_{AB}(\partial_{+\dot b}V_+{}^{\dot b A})
 \left(4\partial_{+\dot a}V_+{}^{\dot a B}
       +3g C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D}\right).\tag{4.20}
$$

Table 4.1 gives the three terms of (4.16) on this representative.

| Vertex | Panel | Contribution to (4.16) |
| $\{S_{1,\rm sing}^{\rm CT},\mathcal O\}$ | (d) | $+\frac{g\alpha_{\mathfrak g}}{\varepsilon}s_0(\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D})$ |
| $s_0\mathcal O_{1,\rm sing}^{\rm CT}$ | (c) | $-\frac{g\alpha_{\mathfrak g}}{\varepsilon}s_0(\kappa_{AB}\hat f_{++}{}^A C^B{}_{CD}V_{+\dot a}{}^C V_+{}^{\dot a D})$ |
| $-(s_0\mathcal O)_{1,\rm sing}^{\rm CT}$ | — | $0$ since $s_0\mathcal O=0$ |
| Sum |  | 0 |

Table 4.1. One-loop glueball pole cancellation in four dimensions.

> **A BV cut pairs conjugate slots. The source derivative supplies $-1/\hbar$ at order $n$ in the source identity.**

$$
\begin{aligned}
 &\left.\mathrm e^{S_{\mathrm{tot}}/\hbar}
 \frac{\delta_r}{\delta J^I(x)}
 \left[\tfrac12\{S_J,S_J\}_d\,\mathrm e^{-S_J/\hbar}\right]\right|_{J=0}\\
 &\quad=\{S_{\mathrm{tot}},[\mathcal O_I](x)\}_d
 -\frac{1}{2\hbar}\{S_{\mathrm{tot}},S_{\mathrm{tot}}\}_d[\mathcal O_I](x).
\end{aligned}
$$

Expand $S_{\rm tot}$,$[\mathcal O]$ through $n$ at order $n$. Contract each proper divergent subgraph to minus its subtracted pole, inside out. Subgraphs avoiding $x$ renormalize the action. Those containing $x$ renormalize the operator. Include every compatible forest, even the empty one.

> **Subtracted $G$ with $d-4$ gives Laurent coefficient $[\varepsilon^0]((d-4)G)=-2[\varepsilon^{-1}]G$ in $[\varepsilon^j]$. Subtract lower $[s_k\mathcal O]$ for $k(4.15). Finite changes act by (4.6).**

$$
\begin{aligned}
  &\hbar^n\Big\langle\Phi_1\cdots\Phi_m\,(s_n\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x) - \sum_{\substack{k=0\\\mathrm{lower\ loops}}}^{n-1}\hbar^k\,[s_k\mathcal{O}](x)\Big)\Big\rangle\Big|_{\hbar^n}.
  \end{aligned} \tag{4.15}
$$

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0(\mathcal{O})_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{4.6}
$$

In the heat scheme use cut $K_\varepsilon$ and measure $-\hbar\Delta_\varepsilon\mathcal O^B$. In Paper II, (3.26) differentiate the bulk defect and subtract lower observable orders. Transport by Paper III, (2.2).
