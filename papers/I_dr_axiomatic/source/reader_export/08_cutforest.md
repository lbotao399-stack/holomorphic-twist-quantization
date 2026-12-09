# 8 Ordinary cuts: one graph formula for $s_n$ at every loop order

> **Theorem 4.5, (4.15), subtracts lower insertions $[s_k\mathcal{O}]$ from $s_n\mathcal{O}$. At one loop (4.17) splits physical cut $s_0\mathcal{O}$ from its evanescent remainder.**

$$
\begin{aligned}
  &\hbar^n\Big\langle\Phi_1\cdots\Phi_m\,(s_n\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x) - \sum_{\substack{k=0\\\mathrm{lower\ loops}}}^{n-1}\hbar^k\,[s_k\mathcal{O}](x)\Big)\Big\rangle\Big|_{\hbar^n}.
  \end{aligned} \tag{4.15}
$$

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

Sum graphs with one ordinary cut, the full $d$-dimensional antibracket, to obtain $\hat{s}\mathcal{O}$.

As $d \to 4$ cut loops shrink. Their divergences renormalize action $S_{\mathrm{tot}}$, operator $[\mathcal{O}]$ and lower variations $s_m\mathcal{O}$.

> **Ordinary cuts compute $s_n\mathcal{O}$ by (8.4). The holomorphic counterpart is the operatope integral [10,21].**

$$
s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} . \tag{8.4}
$$

For heat kernels and higher brackets see Paper II, Theorem 8.4, and Paper III, §8.3.

## 8.1 Ordinary-cut graphs

> **Definition 8.1 (Ordinary-cut graphs).**

Fix four-dimensional external fields and antifields $\Phi_1(x_1), \dots, \Phi_m(x_m)$ at points $x_i \neq x$.

An ordinary-cut graph $\Gamma$ is a connected regulated graph with

(a) a root at $x$ from $[\mathcal{O}](x)$,

(b) further vertices from $S_{\mathrm{tot}}$;

(c) one cut pairing field and antifield by $\delta^{(d)}$.

A root cut meets the root. A bulk cut joins two bulk vertices,

$$
\{S_{\mathrm{tot}}, [\mathcal{O}](x)\}_d \qquad\text{and}\qquad -\frac{1}{\hbar}\Big(\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\Big)[\mathcal{O}](x);
$$

and $d$-dimensional propagators on all other lines.

Total order equals loop number plus counterterm orders.

Include the symmetry factor and bulk-cut weight $-\frac{1}{\hbar}$ in $A_\Gamma$.

A classical graph admits finite counterterms and excludes singular ones.

> **The split $\{S_0, \mathcal{O}\}_d = s_0\mathcal{O} + (\{S_0, \mathcal{O}\}_d - s_0\mathcal{O})$ in (4.17) appears at the first collision.**

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

> **Proposition 8.2 (The quantum variation is the sum of the ordinary-cut graphs).**

$$
\big\langle\Phi_1\cdots\Phi_m\,[\hat{s}\mathcal{O}](x)\big\rangle_{\mathrm{ren}} = \lim_{\varepsilon\to0}\sum_{\substack{\Gamma\\\mathrm{ordinary\text{-}cut\ graphs}}}A_\Gamma . \tag{8.1}
$$

> **Proof.**

$$
\begin{aligned}
  &\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\hat{s}\mathcal{O}](x)\Big\rangle_{\mathrm{ren}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}},\, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x)\Big)\Big\rangle.
  \end{aligned} \tag{4.14}
$$

Terms $\{S_{\mathrm{tot}}, [\mathcal{O}](x)\}_d$ and $-\frac{1}{\hbar}(\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d)[\mathcal{O}](x)$ give root and bulk cuts, respectively.

Root-free bulk cuts multiply $\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d$, zero by Definition 4.4. Normalization removes vacuum components.

Singular vertices $S_{\mathrm{tot}}$,$[\mathcal{O}]$ in (8.1) subtract subgraphs avoiding the cut.

Subtract $\overline{\mathrm{MS}}$ poles using $\bar{R}(\Gamma)$ on divergent bridgeless subgraphs of $\Gamma$ avoiding the cut (Appendix B). Weight $\bar{R}(\Gamma)$ gives the ordinary-cut sum.

The derivation $\{S_{\mathrm{tot}}, -\}_d$ replaces a counterterm cut by cuts on its subgraph.

Contracting both endpoints without their cut gives a self-contraction, zero by $\Delta^{(d)} \equiv 0$.

## 8.2 Cores and collision values

As $d \to 4$ the contact loops shrink to the contact.

> **Definition 8.3 (Cores, strata and collision values).**

Let $\Gamma$ be a classical ordinary-cut graph with cut $c$.

(a) The tree core $\gamma_c$ comprises the cut and its endpoints.

A core $\gamma \supseteq \gamma_c$ of $\Gamma$ is connected and bridgeless. A root core contains the root.

Contract $\gamma$ in $\Gamma$ to obtain $\Gamma/\gamma$.

(b) Define the collision vertex recursively in line number.

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\varepsilon^{\le0}}, \tag{8.2}
$$

Here $\bar{R}(\gamma)$ amputates $\gamma$, and $\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')$ inserts $\operatorname{Loc}(\gamma')$ in $\gamma/\gamma'$. On physical states $[X]_{\varepsilon^{\le0}}$ retains $X$ through $\varepsilon^0$.

For a tree core, $\operatorname{Loc}(\gamma_c)$ is the endpoints' four-dimensional antibracket.

(c) The collision operators of order $n$ are

$$
C_n := \sum_{\substack{\gamma\\\mathrm{root\ cores\ of\ order\ }n}}\operatorname{Loc}(\gamma),\qquad
  B_n := \sum_{\substack{\gamma\\\mathrm{bulk\ cores\ of\ order\ }n}}\operatorname{Loc}(\gamma),
$$

Count isomorphism classes with symmetry factors. Each bulk cut in $B_n$ carries $1$ from $\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d$.

In each stratum of (8.2), replace $\gamma'$ by its collision value in $\gamma$.

Every loop core contains the tree stratum.

Subtracting the contact tree leaves the evanescent part of the $d$-dimensional $\bar{R}(\gamma/\gamma_c)$ vertex in $\bar{R}(\gamma)$.

$$
\bar{R}(\gamma) - \operatorname{Loc}(\gamma_c)\star\bar{R}(\gamma/\gamma_c) = \bar{R}(\gamma/\gamma_c)\big|_{\text{evanescent part of the cut vertex}} . \tag{8.3}
$$

> **A root cut inserts $\{S_0, \mathcal{O}\}_d - s_0\mathcal{O}$, with hat remainder (4.13) on each $\hat{f}_{++}$. A bulk cut inserts defect $\tfrac12\{S_0,S_0\}_d$ (3.3).**

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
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

Subtract through-cut subcores by their collision values (Appendix B(ii)). Counterterms in $\bar{R}$ remove subloops avoiding the cut.

![Figure 8.1(a). Two-loop root core before collision.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-81a-edges.png)

> **Root $-p$ and probe $p$ at $u$ exchange contact momentum $-p-k$. Sum compatible species in (8.2).**

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\varepsilon^{\le0}}, \tag{8.2}
$$

$$
\begin{aligned}
v:\quad -p-k&=\ell+(-p-k-\ell),\qquad w:\quad k+\ell=k+\ell,\\
u:\quad p+(k+\ell)+(-p-k-\ell)&=0,\qquad \gamma_c=\{\mathcal O,v\},\quad \gamma_1=\{\mathcal O,v,w\}.
\end{aligned}
$$

![Figure 8.1(b). Tree-core collision and its quotient.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-81b-edges.png)

> **Insert $\operatorname{Loc}(\gamma_c)$ with weight $-1$. The signed sum gives (8.3).**

$$
\bar{R}(\gamma) - \operatorname{Loc}(\gamma_c)\star\bar{R}(\gamma/\gamma_c) = \bar{R}(\gamma/\gamma_c)\big|_{\text{evanescent part of the cut vertex}} . \tag{8.3}
$$

$$
\begin{aligned}
\bar R(\gamma)&=\bar R(\gamma/\gamma_c)\big|_{\{S_0,\mathcal O\}_d},\\
\bar R(\gamma)-\operatorname{Loc}(\gamma_c)\star\bar R(\gamma/\gamma_c)&=\bar R(\gamma/\gamma_c)\big|_{\{S_0,\mathcal O\}_d-s_0\mathcal O}.
\end{aligned}
$$

![Figure 8.1(c). One-loop root-core collision.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-81c-edges.png)

> **The proper core gives $-1$ in (8.2). Either competing marked one-loop core collapses to a scaleless massless tadpole.**

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\varepsilon^{\le0}}, \tag{8.2}
$$

$$
\begin{aligned}
\gamma_1&=\{\mathcal O,v,w\},\qquad \text{contribution}=-\operatorname{Loc}(\gamma_1)\star\bar R(\gamma/\gamma_1),\\
\int\!\frac{\mathrm d^d k}{(2\pi)^d}\frac{(k^2)^j}{(k^2)^n}&=0\qquad\text{in massless dimensional regularization}.
\end{aligned}
$$

![Figure 8.1(d). Singular counterterm for the uncut triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-81d-edges.png)

> **Subtract the uncut triangle $vwu$ in $\bar R(\gamma)$ before the root cores of (8.2). At $\bar R$,**

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\varepsilon^{\le0}}, \tag{8.2}
$$

$$
\begin{aligned}
\operatorname{Loc}(\gamma)=\Big[&\bar R(\gamma)-\operatorname{Loc}(\gamma_c)\star\bar R(\gamma/\gamma_c)\\
&-\operatorname{Loc}(\gamma_1)\star\bar R(\gamma/\gamma_1)\Big]_{\varepsilon^{\le0}}.
\end{aligned}
$$

## 8.3 The cut-forest formula

> **Theorem 8.4 (Cut-forest formula in BMHV dimensional regularization).**

Assume the bulk master equation for $S_{\mathrm{tot}}$ and renormalize all operators, including $s_m\mathcal{O}$, by Definition 4.4 with $(s_m\mathcal{O})^{\mathrm{CT}}_k = (s_m\mathcal{O})^{\mathrm{CT}}_{k,\mathrm{sing}} + (s_m\mathcal{O})_k$.

(1) Collision.

For every core $\gamma$, bracket (8.2) is $\operatorname{Loc}(\gamma) + \mathcal{O}(\varepsilon)$ on four-dimensional external states. The local operator $\operatorname{Loc}(\gamma)$ has Laurent-polynomial coefficients in $\varepsilon$.

(2) Sum rule.

For every $n \ge 0$,

$$
s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} . \tag{8.4}
$$

Pole locking gives $\operatorname{pole}_\varepsilon C_n = \sum_{\substack{m

(3) Bulk cores.

$B_n = 0$ for every $n$.

At $n$ tree cores containing $\delta S_n$ sum to $s_0\,\delta S_n$. The remaining $n$ cores fix $\delta S_n$ modulo $s_0$-closed terms by cancellation.

(4) Finite counterterms.

At the first changed order $n$ of $\delta S_k$,$\mathcal{O}_k$,$(s_m\mathcal{O})_k$, the variation of $C_n$ sums tree cores with one changed vertex. Thus (8.4) gives (4.6).

$$
s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} . \tag{8.4}
$$

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0(\mathcal{O})_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{4.6}
$$

> **Proof.**

(1).

On physical external states the tree bracket's evanescent part vanishes by Lemma 4.3, proving (1) for trees.

In a loop core (8.3) leaves one evanescent vertex.

Induction subtracts through-cut subloops locally. $\bar{R}$ subtracts the others.

After subtractions the overall divergence at $d \to 4$ is polynomial in external momenta [7].

The evanescent numerator selects local order-$k$ pole coefficients through $\varepsilon^0$. Nonlocal terms begin at $\varepsilon$.

This is the evanescent-insertion form of Zimmermann’s identities [33, 34, 35, 7].

Expansion.

By (1) the remainder $\mathrm{rem}(\gamma)$ of (8.2) after subtracting $\operatorname{Loc}(\gamma)$ is $\mathcal{O}(\varepsilon)$.

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\varepsilon^{\le0}}, \tag{8.2}
$$

The union $\gamma_\Gamma$ of all $\Gamma$ cores is maximal. Bridges attach the rest of $\Gamma$ to $\gamma_\Gamma$.

Unfolding (8.2) gives

$$
\bar{R}(\Gamma) = \sum_{\substack{\gamma\subseteq\gamma_\Gamma\\\mathrm{cores}}}\operatorname{Loc}(\gamma)\star\bar{R}(\Gamma/\gamma) + \mathrm{rem}(\gamma_\Gamma)\star\bar{R}(\text{rest}).
$$

Summing the rests gives finite $S_{\mathrm{tot}}$ correlators from $\bar{R}(\text{rest})$ with remainder $\mathcal{O}(\varepsilon)$.

For fixed $\gamma$ the sum of $\bar{R}(\Gamma/\gamma)$ over $\Gamma$ gives correlator $\langle\Phi_1\cdots\Phi_m\,\operatorname{Loc}(\gamma)(x)\rangle_{\mathrm{bare}}$ before composite subtraction.

With Proposition 8.2,

$$
\big\langle\Phi_1\cdots\Phi_m\,[\hat{s}\mathcal{O}](x)\big\rangle_{\mathrm{ren}} = \lim_{\varepsilon\to0}\sum_{\substack{n\ge0\\\mathrm{orders}}}\hbar^n\Big(\big\langle\Phi_1\cdots\Phi_m\,C_n(x)\big\rangle_{\mathrm{bare}} - \tfrac{1}{\hbar}\big\langle\Phi_1\cdots\Phi_m\,B_n\,[\mathcal{O}](x)\big\rangle_{\mathrm{bare}}\Big). \tag{8.5}
$$

(3).

Definition 4.4 gives the bulk master equation, so $\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d$ correlators vanish as $d \to 4$.

Applying the same expansion to root-free bulk cuts gives the bulk master equation

$$
\sum_{\substack{n\ge0\\\mathrm{orders}}}\hbar^n\big\langle\Phi_1\cdots\Phi_m\,B_n\big\rangle_{\mathrm{bare}} = \mathcal{O}(\varepsilon) .
$$

At $\hbar^n$ the loop terms contain $B_k$ with $k

The tree correlator of $B_n$ is $\mathcal{O}(\varepsilon)$. If every tree probe is $\mathcal{O}(\varepsilon)$, its Laurent coefficients vanish.

Tree bulk cores containing $\delta S_n$ bracket it with $S_0$, giving $s_0\,\delta S_n$.

(2).

By Definition 4.4, $[s_m\mathcal{O}] = s_m\mathcal{O} + \sum_{\substack{k\ge1\\\mathrm{loop\ orders}}}\hbar^k(s_m\mathcal{O})^{\mathrm{CT}}_k$.

The left side of (8.5) is therefore

$$
\sum_{\substack{n\ge0\\\mathrm{orders}}}\hbar^n\big\langle\Phi_1\cdots\Phi_m\,D_n(x)\big\rangle_{\mathrm{bare}},\qquad D_n = s_n\mathcal{O} + \sum_{\substack{m<n\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} .
$$

At $B_n = 0$ the difference is an order-$\mathcal{O}(\varepsilon)$ correlator of $C_n - D_n$. Induction gives $C_n = D_n$, proving (8.4).

$$
s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} . \tag{8.4}
$$

Its pole and finite parts give the two assertions.

(4).

An order-$n$ core with an order-$n$ change has zero loops.

Tree cores add $\{\delta S_n, \mathcal{O}\} + s_0\mathcal{O}_n$ to $C_n$. The change in $D_n$ equals that in $s_n\mathcal{O}$ plus $(s_0\mathcal{O})_n$, giving (4.6).

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0(\mathcal{O})_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{4.6}
$$

## 8.4 The counterterms as subdivergences

Table 8.1.

Counterterms in the cut-forest formula.

| counterterm | place in the ordinary-cut graphs | fixed by |
| $S^{\mathrm{CT}}_{k,\mathrm{sing}}$, $\mathcal{O}^{\mathrm{CT}}_{k,\mathrm{sing}}$ | forests of $\bar{R}$: subloops that avoid the cut | finiteness; necessary |
| $(s_m\mathcal{O})^{\mathrm{CT}}_{k,\mathrm{sing}}$ | poles of the collision values $C_{m+k}$ | locking (8.4); generated, not chosen |
| restoring part of $\delta S_k$ | tree bulk cores | $B_k = 0$; necessary and finite |
| $s_0$-closed part of $\delta S_k$; $\mathcal{O}_k$; $(s_m\mathcal{O})_k$ | tree root cores with one finite vertex | free; change $s_n$ by (4.5) |

Subtract the collision poles, hence singular operator counterterms, by (8.4).

Finite counterterms of the $s_m\mathcal{O}$ shift $s_n\mathcal{O}$ by $-(s_m\mathcal{O})_{n-m}$.

> **Conjugation by (4.5) preserves every page $(\mathrm{BPS}_r, d_r)$.**

$$
\begin{aligned}
s_1'\mathcal O&=s_1\mathcal O+s_0(\mathcal O)_1-(s_0\mathcal O)_1,\\
s_2'\mathcal O&=s_2\mathcal O+s_0(\mathcal O)_2-(s_0\mathcal O)_2
  +s_1(\mathcal O)_1-(s_1'\mathcal O)_1,\\
s_n'\mathcal O&=s_n\mathcal O+\sum_{\substack{1\le k\le n\\\rm loop\ orders}}
 \big(s_{n-k}(\mathcal O)_k-(s_{n-k}'\mathcal O)_k\big),\qquad s'_0=s_0 .
\end{aligned}\tag{4.5}
$$

## 8.5 The first two orders

Order zero.

At $0$ the root $\mathcal{O}$ pairs with one $S_0$ vertex. These tree brackets sum to $C_0 = \{S, \mathcal{O}\} = s_0\mathcal{O}$ in four dimensions.

Order one.

At $1$ the root cores are

(i) Tree cores with a finite vertex, $\{\delta S_1, \mathcal{O}\} + s_0\mathcal{O}_1$.

(ii) bridgeless one-loop graphs containing cut and root.

> **Equation (8.3) gives the graphs of $\{S_0, \mathcal{O}\}_d - s_0\mathcal{O}$,$-\frac{\{S_0,S_0\}_d}{2\hbar}\,\mathcal{O}$. The forests in $\bar{R}$ replace the loop beside the cut by $S^{\mathrm{CT}}_{1,\mathrm{sing}}$ or $\mathcal{O}^{\mathrm{CT}}_{1,\mathrm{sing}}$ (Figure 4.1).**

$$
\bar{R}(\gamma) - \operatorname{Loc}(\gamma_c)\star\bar{R}(\gamma/\gamma_c) = \bar{R}(\gamma/\gamma_c)\big|_{\text{evanescent part of the cut vertex}} . \tag{8.3}
$$

Evanescent graphs are finite. Forest terms carry poles $\{S^{\mathrm{CT}}_{1,\mathrm{sing}}, \mathcal{O}\} + s_0\mathcal{O}^{\mathrm{CT}}_{1,\mathrm{sing}}$.

At $n = 1$ Theorem 8.4(2) gives (4.16). Formula (8.4) at $n = 1$ gives the one-loop result (4.17).

Figure 4.1(a)–(c) gives glueball one-loop forest terms. Example 4.6 gives pole locking for $(s_0\mathcal{O})^{\mathrm{CT}}_1 = 0$.

Order two.

Order two admits two-loop cores, one-loop cores with one finite order-one vertex, and trees of total vertex order two.

A two-loop core has tree and through-cut one-loop strata (Figure 8.1).

For the cubic glueball of Appendix B with $s_0\mathcal{O} = 0$, the order-$n = 2$ rule gives (B.1).

Rule (i) gives forest formula $\bar{R}$. Rule (ii) subtracts the one-loop core collisions.

Proposition B.1 evaluates $C_2$.

Two-loop cores give the $3 \to 2$ class. Forests and strata cancel auxiliary-mass logarithms, $\zeta(2)$ and double poles.

## 8.6 The same formula in the heat kernel and in the twist

The three regulators obey ordinary-cut formula (8.4). Table 8.2 gives their collision limits.

Table 8.2.

Cut forests in the three regulators.

|  | BMHV dimensional regularization | heat kernel (Paper II) | holomorphic twist (Paper III) |
| ordinary cut | $\delta^{(d)}$, a contact | $K_\varepsilon$, width $\sqrt{\varepsilon}$ | $+K^{\mathrm{hol}}_\varepsilon$ |
| tree stratum | evanescent split (8.3) | $K_\varepsilon \mapsto K_\varepsilon - K_0$ | absent |
| counterterm vertices | $\overline{\mathrm{MS}}$ poles, finite $\delta S_k$ | $\log\varepsilon$, $\varepsilon^{-k}$ and finite parts | none |
| collision value | Laurent part through $\varepsilon^0$ | proper-time integral over $[1,\infty)^E$ | operatope integral |

Rescale proper times by $\varepsilon$ at cut width $\sqrt{\varepsilon}$. Subtracting strata at infinity makes the $[1,\infty)^E$ integral converge (Paper II, Theorem 8.4).

Its tree stratum is $-K_0$ in Paper II, eq. (3.20).

In the ultraviolet-finite holomorphic twist [21], counterterm vertices are absent. The Laman bound eliminates every stratum.

The remaining core integrals sum to $Q_n\mathcal{O} = \frac{1}{(n+1)!}\{S_{\mathrm{hol,int}}^{\,n+1}, \mathcal{O}\}$ (Paper III, Proposition 8.4).
