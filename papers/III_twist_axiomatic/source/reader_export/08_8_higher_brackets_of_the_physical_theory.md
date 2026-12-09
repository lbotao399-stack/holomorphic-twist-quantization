# 8 Higher brackets of the physical theory and their quadratic identities

Use $P(\varepsilon,L)$, $\Delta_\tau$, $\{-,-\}_\tau$, $\mathcal{W}$, $S_{\mathrm{int}}[L;\mathcal{V}]$ [51, §3]. For defect $D_\tau(F) = QF + \frac{1}{2}\{F,F\}_\tau - \hbar\Delta_\tau F$, finite terms $\hbar^j\delta S_j$ in $S_{\mathrm{int}} = S_{\mathrm{cl}} + \hbar\,\delta S_1 + \hbar^2\delta S_2 + \cdots$ restore the QME.

Sources of operator parity stand on the left. Their partners obey $\mathrm{d} J' = (-1)^{|\mathcal{O}|+1}J$ [51, eq. (3.16)]. $|X|$ is total parity.

The triangle of $s_1$ is Figure 8.1(c),

$$
s_1\mathcal{O} \supset \tfrac{1}{2}\{S_{\mathrm{cl}}, S_{\mathrm{cl}}, \mathcal{O}\}^{(1)} . \tag{8.1}
$$

![**Figure 8.1.** (a) Three sources and one action. (b) Collapsing $X_I$ inserts the inner bracket. (c) Identical actions give $1/2$ in (8.1). Double rails mark the cut.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-br-overview.png)

> **Figure 8.1(a,c). Multiplicity of an interaction vertex.**

Extract $J_1J_2J_3$ for distinct sources. In (c) label the identical actions with weight $1/2!$. Above, cut $\{S_{\rm cl},\mathcal O\}_\varepsilon$. Below, expand $-S_{\rm cl}/\hbar$ by (8.2). Upper and lower vertices emit $p_1,p_2$, respectively. Contract Hessians cyclically in Koszul order.

$$
\begin{aligned}
&\frac{1}{2!}\int\!\frac{\mathrm d^4q}{(2\pi)^4}\Big\langle\partial^2 S_{\rm cl}\otimes\partial^2\mathcal O\otimes\partial^2(-S_{\rm cl}),\\
&\qquad K_\varepsilon(q)\otimes P(\varepsilon,L;q-p_1)\otimes P(\varepsilon,L;q-p_1-p_2)\Big\rangle.
\end{aligned}
$$

> **Figure 8.1(b). Collapsing the inner bracket.**

Collapsing $X_I$ inserts $\{X_I\}_\hbar$ in the outer bracket with Koszul sign $\epsilon(\sigma;X)$.

## 8.1 Several sources and the local defect

Smear $\mathcal{O}_i$ with $f_i\in C^\infty_c(\mathbb{R}^4)$. The sources $t_i$ have ghost number $-\mathrm{gh}(\mathcal{O}_i)$ and generate $\mathbb{A}_k = \mathbb{C}[t_1,\dots,t_k]/(t_1^2,\dots,t_k^2)$ with monomials $t_I$.

For $|I|\ge2$, $\mathcal{O}^{\mathrm{CT}}_I(\varepsilon)$ subtracts shrinking subgraphs through every $\mathcal{O}_i$, $i\in I$. Products $f_{i_1}\cdots f_{i_r}$ vanish without common support.

With single insertion $\mathcal{O}^B_{\{i\},\varepsilon}$ and $\mathcal{O}^B_{I,\varepsilon} = \mathcal{O}^{\mathrm{CT}}_I(\varepsilon)$ for $|I|\ge2$, $\mathbb{A}_k$-linearity gives the identity for $V_t$ and $S_\varepsilon[L;t]$ [S.8.1, 51, eq. (3.12)],

$$
\begin{gathered}
V_t = S^B_{\mathrm{int},\varepsilon} + \sum_{\substack{I\neq\emptyset\\\mathrm{source\ sets}}}t_I\,\mathcal{O}^B_{I,\varepsilon},\qquad S_\varepsilon[L;t] = \mathcal{W}\big(P(\varepsilon,L), V_t\big),\\
D_L\big(S_\varepsilon[L;t]\big) = \mathrm{e}^{S_\varepsilon[L;t]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\big(D_\varepsilon(V_t)\,\mathrm{e}^{-V_t/\hbar}\big).
\end{gathered} \tag{8.2}
$$

In $D_\varepsilon(V_t)$, $(-1)^{|t_I|}t_I(Q\mathcal{O}^B_{I,\varepsilon} + \{S^B_{\mathrm{int},\varepsilon},\mathcal{O}^B_{I,\varepsilon}\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B_{I,\varepsilon})$ gives I–V at sources [51, Proposition 8.1] and VII at contacts. For disjoint $I$, $J$, VI is $\frac{1}{2}\{t_I\mathcal{O}^B_{I,\varepsilon}, t_J\mathcal{O}^B_{J,\varepsilon}\}_\varepsilon$ with classical part $\{\mathcal{O}_i,\mathcal{O}_j\}_0$.

As $\varepsilon\to0^+$, VI and VII vanish off-diagonal [29, eq. (3.53)]. At coincidence insert a local $X$ via $X_R[L;\mathcal{V}] = \partial_\lambda S_{\mathrm{int}}[L;\mathcal{V} + \lambda X]|_{\lambda=0}$ in $\mathcal{V}$, with $\lambda^2 = 0$, $|\lambda| = |X|$.

> **Theorem 8.1** (Local defect with several sources).

Over pro-nilpotent dg base $(\mathbb{B},\mathrm{d}_{\mathbb{B}})$ fix a QME solution $S_{\mathrm{int}}$ and $\mathcal{V} = S_{\mathrm{int}} + t_1\mathcal{O}_1 + \dots + t_k\mathcal{O}_k$ over $\mathbb{B}\otimes\mathbb{A}_k$.

The unique odd local defect $D_{\mathrm{loc}}(\mathcal{V})$ with coefficients $D_{\mathrm{loc},I}$ of $t_I$ for $I\neq\emptyset$ satisfies

$$
(Q + \mathrm{d}_{\mathbb{B}})S_{\mathrm{int}}[L;\mathcal{V}] + \tfrac{1}{2}\big\{S_{\mathrm{int}}[L;\mathcal{V}], S_{\mathrm{int}}[L;\mathcal{V}]\big\}_L - \hbar\Delta_LS_{\mathrm{int}}[L;\mathcal{V}] = D_{\mathrm{loc}}(\mathcal{V})_R[L;\mathcal{V}]\qquad\text{for all } L > 0 . \tag{8.3}
$$

(1) $D_{\mathrm{loc},I}$ is $L$-independent and multilinear in $\mathcal{O}_i$, $i\in I$. (2) $D_{\mathrm{loc}}(\mathcal{V}) = Q\mathcal{V} + \frac{1}{2}\{\mathcal{V},\mathcal{V}\} + \mathcal{O}(\hbar)$, zero without sources. (3) For compact support $\bigcap_{i\in I}\operatorname{Supp} f_i = \emptyset$ implies $D_{\mathrm{loc},I} = 0$. (4) $k = 1$ gives $D_{\mathrm{loc}}(S_{\mathrm{int}} + t\mathcal{O}) = (-1)^{|\mathcal{O}|}t\,\hat{s}\mathcal{O}$. (5) For even $\mathcal{U}$ in a pro-nilpotent maximal ideal, $\mathcal{V} = S_{\mathrm{int}} + \mathcal{U}$ satisfies (8.3). In $\mathcal{U}$, $D_{\mathrm{loc}}(\mathcal{V})$ has symmetric multilinear coefficients $D_{\mathrm{loc},I}$.

> *Proof.*

Over $\mathbb{B}$, [51, Proposition 3.5] with $Q + \mathrm{d}_{\mathbb{B}}$ gives (4) at $k = 1$.

With $\mathrm{d} t_k' = (-1)^{|\mathcal{O}_k|+1}t_k$, $S_{\mathrm{int}} + t_k\mathcal{O}_k + t_k'\hat{s}\mathcal{O}_k$ solves the QME. Induction supplies the remaining defect $D'$.

At $t_k' = 0$ the $\mathrm{d} t_k'$-term yields $D_{\mathrm{loc}} = D'|_{t_k'=0} + (-1)^{|\mathcal{O}_k|}t_k\hat{s}\mathcal{O}_k$.

As $L\to0^+$, $X_R[L;\mathcal{V}]$ recovers the leading term of $X$, ensuring uniqueness.

Naturality, tree bridges, small parametrices and Wick expansion give (1), (2), (3), (5).

Proof in §S.8.2.

> **Definition 8.2** (Higher brackets of the physical theory).

For even local $\mathcal{V}$, assign $X_i$ square-zero parameters $\lambda_i$ of parity $|X_i|$. The graded-symmetric $\{X_1, \dots, X_k\}_{\mathcal{V}}$ has parity $1 + |X_1| + \dots + |X_k|$ and satisfies

$$
\begin{gathered}
\Big[D_{\mathrm{loc}}\Big(\mathcal{V} + \sum_{\substack{i\in\{1,\dots,k\}\\\mathrm{entries}}}\lambda_iX_i\Big)\Big]_{\lambda_1\cdots\lambda_k} = (-1)^{\epsilon(X)}\,\lambda_1\cdots\lambda_k\,\{X_1,\dots,X_k\}_{\mathcal{V}},\\
\epsilon(X) = \sum_{\substack{i\\\mathrm{entries}}}|X_i|\Big(1 + \sum_{\substack{j<i\\\mathrm{earlier\ entries}}}|X_j|\Big).
\end{gathered} \tag{8.4}
$$

At $\mathcal{V} = 0$, $\{X_1, \dots, X_k\}_\hbar$ has $\hbar^n$-coefficient $\{X_1,\dots,X_k\}^{(n)}$. At solution $S_{\mathrm{int}}$, $\{X_1,\dots,X_k\}_{S_{\mathrm{int}}}$ sums $\frac{1}{m!}\{S_{\mathrm{int}},\dots,S_{\mathrm{int}}, X_1,\dots,X_k\}_\hbar$ over $m\ge0$ with $m$ copies of $S_{\mathrm{int}}$.

At tree level $\{X\}^{(0)} = QX$, $\{X,Y\}^{(0)} = (-1)^{|X|}\{X,Y\}$. Dressing gives $\{\mathcal{O}\}_{S_{\mathrm{int}}} = \hat{s}\mathcal{O}$.

For $\{X_1,\dots,X_k\}^{(n)}$ at $\hbar^nt_1\cdots t_k$ [(8.2), (8.3), S.8.2], join $X_i^B$ and contact vertices with one defect (cut, cut self-loop or $Q$). Subtract collapsed lower brackets (Figure 8.1(b)) before $\varepsilon\to0^+$. Twisted integrals converge [39, Thm. 7].

## 8.2 The loop corrections $s_n$ as higher brackets

> **Theorem 8.3** (Bracket formula for the loop corrections).

For local $\mathcal{O}$, expand $\hat{s}\mathcal{O} = \{\mathcal{O}\}_{S_{\mathrm{int}}}$ by Definition 8.2 with $\delta S_0 = S_{\mathrm{cl}}$,

$$
s_n\mathcal{O} = \sum_{\substack{m\ge0\\\mathrm{interaction\ entries}}}\frac{1}{m!}\sum_{\substack{\ell + j_1 + \dots + j_m = n\\\mathrm{loop\ orders}}}\big\{\delta S_{j_1},\dots,\delta S_{j_m},\mathcal{O}\big\}^{(\ell)}, \tag{8.5}
$$

In $\ell$ each order-$\hbar^j$ singular counterterm contributes $j$ loops. Finite entries of orders $j_1,\dots,j_m$ carry $\frac{1}{m!}$ independently of graph automorphisms.

The sum is finite at fixed $n$ and output.

> *Proof.*

At $k = 1$, [8.1(4), (8.4)] give $\{\mathcal{O}\}_{S_{\mathrm{int}}} = \hat{s}\mathcal{O}$. Inserting $S_{\mathrm{int}} = \delta S_0 + \hbar\,\delta S_1 + \cdots$ gives (8.5) at $\hbar^n$.

$$
\begin{gathered}
\Big[D_{\mathrm{loc}}\Big(\mathcal{V} + \sum_{\substack{i\in\{1,\dots,k\}\\\mathrm{entries}}}\lambda_iX_i\Big)\Big]_{\lambda_1\cdots\lambda_k} = (-1)^{\epsilon(X)}\,\lambda_1\cdots\lambda_k\,\{X_1,\dots,X_k\}_{\mathcal{V}},\\
\epsilon(X) = \sum_{\substack{i\\\mathrm{entries}}}|X_i|\Big(1 + \sum_{\substack{j<i\\\mathrm{earlier\ entries}}}|X_j|\Big).
\end{gathered} \tag{8.4}
$$

$$
s_n\mathcal{O} = \sum_{\substack{m\ge0\\\mathrm{interaction\ entries}}}\frac{1}{m!}\sum_{\substack{\ell + j_1 + \dots + j_m = n\\\mathrm{loop\ orders}}}\big\{\delta S_{j_1},\dots,\delta S_{j_m},\mathcal{O}\big\}^{(\ell)}, \tag{8.5}
$$

At $\ell$ loops, $m$ entries $S_{\mathrm{cl}}$ and insertion $\mathcal{O}$ of valence $v_{\mathcal{O}}$ leave at least $m + v_{\mathcal{O}} - 2\ell$ external legs. Other entries cost $\hbar$.

With zero, one or two actions, $s_1$ gives the one-loop self-loop, bubble or triangle [51, Theorem 8.2, S.8.4].

At $S_{\mathrm{hol,int}}$, Laman counting reduces (8.5) to $Q_n\mathcal{O} = \frac{1}{(n+1)!}\{S_{\mathrm{hol,int}}^{\,n+1},\mathcal{O}\}$ [29, eq. (3.61)].

## 8.3 Brackets as collision values of ordinary-cut cores

Assign every vertex a source in the cut-forest formulas [50, Theorem 8.4], [51, Theorem 8.4].

A core is a connected bridgeless subgraph containing the defect.

Subtract proper cores at collapse and retain singular and constant $\varepsilon$-terms [51, eq. (8.4)],

$$
\operatorname{Loc}(\gamma) = \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\le0}, \tag{8.6}
$$

Here $\bar{R}$ subtracts defect-free subgraphs.

> **Proposition 8.4** (Brackets as collision values).

Use minimal singular subtraction, with finite counterterms as entries.

(1) The constant term in $\varepsilon$ gives

$$
\{X_1,\dots,X_k\}^{(n)} = \Big[\sum_{\substack{\gamma\\\mathrm{cores\ of\ order\ }n}}\operatorname{Loc}(\gamma)\Big]_{\varepsilon^0}, \tag{8.7}
$$

using each $X_1^B,\dots,X_k^B$ once, with contact vertices and sign (8.4).

$$
\begin{gathered}
\Big[D_{\mathrm{loc}}\Big(\mathcal{V} + \sum_{\substack{i\in\{1,\dots,k\}\\\mathrm{entries}}}\lambda_iX_i\Big)\Big]_{\lambda_1\cdots\lambda_k} = (-1)^{\epsilon(X)}\,\lambda_1\cdots\lambda_k\,\{X_1,\dots,X_k\}_{\mathcal{V}},\\
\epsilon(X) = \sum_{\substack{i\\\mathrm{entries}}}|X_i|\Big(1 + \sum_{\substack{j<i\\\mathrm{earlier\ entries}}}|X_j|\Big).
\end{gathered} \tag{8.4}
$$

Singular terms subtract lower brackets with remaining entries.

(2) By (8.5), $s_n\mathcal{O} = C_n - \sum_{\substack{m

$$
s_n\mathcal{O} = \sum_{\substack{m\ge0\\\mathrm{interaction\ entries}}}\frac{1}{m!}\sum_{\substack{\ell + j_1 + \dots + j_m = n\\\mathrm{loop\ orders}}}\big\{\delta S_{j_1},\dots,\delta S_{j_m},\mathcal{O}\big\}^{(\ell)}, \tag{8.5}
$$

(3) Twisted cores lack counterterms and proper-stratum contributions. Their $\varepsilon \to 0^+$ operatope integral gives $\operatorname{Loc}(\gamma)$ for $\gamma$ [8]. Thus $Q_n\mathcal{O} = \frac{1}{(n+1)!}\{S_{\mathrm{hol,int}}^{\,n+1},\mathcal{O}\}$ sums Laman cores [29, eq. (3.61)].

> *Proof.*

(1) Take the multilinear source coefficient of the cut-forest formula in (8.2).

(2) Group by entries.

Rootless bulk cores sum to $D_{\mathrm{loc}}(S_{\mathrm{int}})$, zero by (8.3) at $\mathcal{V} = S_{\mathrm{int}}$.

$$
(Q + \mathrm{d}_{\mathbb{B}})S_{\mathrm{int}}[L;\mathcal{V}] + \tfrac{1}{2}\big\{S_{\mathrm{int}}[L;\mathcal{V}], S_{\mathrm{int}}[L;\mathcal{V}]\big\}_L - \hbar\Delta_LS_{\mathrm{int}}[L;\mathcal{V}] = D_{\mathrm{loc}}(\mathcal{V})_R[L;\mathcal{V}]\qquad\text{for all } L > 0 . \tag{8.3}
$$

(3) Ultraviolet finiteness excludes counterterm vertices [39, Thm. 7].

The cofactor $\gamma/\gamma'$ of $\operatorname{Loc}(\gamma')\star A_{\gamma/\gamma'}$ has no heat edge.

Radial contraction annihilates each propagator one-form, so the antiholomorphic top degree vanishes [39, Prop. 5], [8, eq. (2.15)].

Subgraph bound $|I_S| \le 2|V_S| - 3$ [39, Prop. 5] and count $|I| = 2|V| - 3$ [39, Thm. 6] exclude bridges.

Take $\varepsilon \to 0^+$ to obtain the operatope integral [29, Def. 3.4].

For $L_\infty$ and page isomorphisms see 8.6, 4.7.

## 8.4 Quadratic identities

> **Theorem 8.5** (Quadratic identities).

For even local $\mathcal{V}$ use $D_{\mathrm{loc}}'(\mathcal{V})[Y] = \{Y\}_{\mathcal{V}}$ in direction $Y$,

$$
D_{\mathrm{loc}}'(\mathcal{V})\big[D_{\mathrm{loc}}(\mathcal{V})\big] = 0 . \tag{8.8}
$$

For homogeneous $X_1,\dots,X_N$ and Koszul sign $\epsilon(\sigma;X)$,

$$
\sum_{\substack{i\in\{1,\dots,N\}\\\mathrm{inner\ entries}}}\ \sum_{\substack{\sigma\in\mathrm{Sh}(i,N-i)\\\mathrm{unshuffles}}}\epsilon(\sigma;X)\,\Big\{\{X_{\sigma(1)},\dots,X_{\sigma(i)}\}_\hbar,\, X_{\sigma(i+1)},\dots,X_{\sigma(N)}\Big\}_\hbar = 0, \tag{8.9}
$$

Each coefficient at $n$ vanishes after summing over $a + b = n$.

The odd $L_\infty$ brackets on parity-graded functionals have dressed unary term $\hat{s}$. At arity two,

$$
\hat{s}\{X,Y\}_{S_{\mathrm{int}}} + \{\hat{s}X,Y\}_{S_{\mathrm{int}}} + (-1)^{|X|}\{X,\hat{s}Y\}_{S_{\mathrm{int}}} = 0 . \tag{8.10}
$$

> *Proof.*

For even $F$ set $\hat{s}_F = Q + \{F,-\}_L - \hbar\Delta_L$.

Then $0 = (Q - \hbar\Delta_L)^2\mathrm{e}^{-F/\hbar} = -\frac{1}{\hbar}\mathrm{e}^{-F/\hbar}(\hat{s}_FD_L(F) - \frac{1}{\hbar}D_L(F)^2)$,

yielding $\hat{s}_FD_L(F) = 0$.

Take odd square-zero $\lambda$ and $F = S_{\mathrm{int}}[L;\mathcal{V}]$.

The defect of $S_{\mathrm{int}}[L;\mathcal{V} + \lambda D_{\mathrm{loc}}(\mathcal{V})] = F + \lambda D_L(F)$ is $D_L(F) - \lambda\hat{s}_FD_L(F) = D_L(F)$.

Theorem 8.1(5) instead inserts $D_{\mathrm{loc}}(\mathcal{V}) - \lambda D_{\mathrm{loc}}'(\mathcal{V})[D_{\mathrm{loc}}(\mathcal{V})]$ plus a double defect.

For odd $Y$, $\mu = \lambda + \lambda'$ squares to zero.

Hence $\mathcal{V} + \mu Y$ is $\mu$-linear. Its double insertion vanishes.

Injectivity gives (8.8).

$$
D_{\mathrm{loc}}'(\mathcal{V})\big[D_{\mathrm{loc}}(\mathcal{V})\big] = 0 . \tag{8.8}
$$

Extract $t_1\cdots t_N$ at $\mathcal{V} = t_1X_1 + \dots + t_NX_N$ for (8.9). At a dressed background use $\mathcal{V}\mapsto D_{\mathrm{loc}}(S_{\mathrm{int}} + \mathcal{V})$.

$$
\sum_{\substack{i\in\{1,\dots,N\}\\\mathrm{inner\ entries}}}\ \sum_{\substack{\sigma\in\mathrm{Sh}(i,N-i)\\\mathrm{unshuffles}}}\epsilon(\sigma;X)\,\Big\{\{X_{\sigma(1)},\dots,X_{\sigma(i)}\}_\hbar,\, X_{\sigma(i+1)},\dots,X_{\sigma(N)}\Big\}_\hbar = 0, \tag{8.9}
$$

Proof in §S.8.5.

The pair $Q - \hbar\Delta_\varepsilon$, $\{-,-\}_\varepsilon$ has curvature $D_\varepsilon$. The odd parameter kills the double insertion.

On $\mathcal{F}$ the $\mathrm{BV}_\infty$ bound is $\Phi^{(n)}_k = 0$ for $k > n + 1$ [51, Theorem 8.2].

Lower brackets subtract ultraviolet strata. Singular and contact counterterms give vertices [51, eq. (3.23)], finite ones entries.

Input 2.7 defines $\mathcal{V}\mapsto Z(\mathcal{V}) = \mathcal{V} + \mathcal{O}(\hbar)$ with $Z(S_{\mathrm{int}}) = S_{\mathrm{int}} + \hbar\,\delta S_1 + \hbar^2\delta S_2 + \cdots$, $dZ_{S_{\mathrm{int}}}(\mathcal{O}) = \mathcal{O} + \hbar\mathcal{O}_1 + \hbar^2\mathcal{O}_2 + \cdots$. The defect of $S_{\mathrm{int}}[L;Z(\mathcal{V})]$ is $\widetilde{D}_{\mathrm{loc}}$.

> **Theorem 8.6** (Finite renormalizations act by isomorphisms of the brackets).

The defect transformation is

$$
Z'(\mathcal{V})\big[\widetilde{D}_{\mathrm{loc}}(\mathcal{V})\big] = D_{\mathrm{loc}}\big(Z(\mathcal{V})\big), \tag{8.11}
$$

Thus $Z$ gives an $L_\infty$ isomorphism from new brackets to old.

(1) $\widetilde{S}$ solves the new QME precisely when $Z(\widetilde{S})$ solves the old one.

(2) Dressed brackets are related by $\mathcal{V}\mapsto Z(\widetilde{S} + \mathcal{V}) - Z(\widetilde{S})$.

At linear order $\widetilde{\hat{s}} = (dZ_{\widetilde{S}})^{-1}\hat{s}[Z(\widetilde{S})]\,dZ_{\widetilde{S}}$ by (2.9), recovering Proposition 2.6 for $Z(S) = S$.

$$
\begin{align}
\hat{s}_{\widetilde{\mathcal{S}}}[S] &= (dZ_S)^{-1}\,\hat{s}_{\mathcal{S}}[Z(S)]\,dZ_S, \tag{2.9} \\
\widetilde{s}_1\mathcal{O} &= s_1\mathcal{O} + \big\{\delta S_1,\, \mathcal{O}\big\} + s\mathcal{O}_1 - (s\mathcal{O})_1,\qquad s\,\delta S_1 = 0 . \tag{2.10}
\end{align}
$$

(3) Exact $\hbar^n\delta S_n = \hbar^n s_0F$ generates a gauge-orbit change of $S_{\mathrm{int}}$.

The solution flow $\partial_\tau S_\tau = \hbar^n\{F\}_{S_\tau}$ from $S_0 = S_{\mathrm{int}}$ to $S_{\mathrm{int}} + \hbar^ns_0F + \mathcal{O}(\hbar^{n+1})$ at $\tau = 1$ identifies dressed brackets.

Non-exact $\delta S_n$ shifts a coupling along $H^0(\mathscr{O}_{\mathrm{loc}}, s_0)$, with $\mathscr{O}_{\mathrm{loc}}$ the local functionals.

> *Proof.*

Apply the chain rule $Y_{\widetilde{R}}[L;\mathcal{V}] = (Z'(\mathcal{V})[Y])_R[L;Z(\mathcal{V})]$ and injectivity for (8.11). Evaluation at $\widetilde{S}$ and $\widetilde{S} + \mathcal{V}$ gives (1), (2).

$$
Z'(\mathcal{V})\big[\widetilde{D}_{\mathrm{loc}}(\mathcal{V})\big] = D_{\mathrm{loc}}\big(Z(\mathcal{V})\big), \tag{8.11}
$$

By (8.8) along $F$, $\partial_\tau D_{\mathrm{loc}}(S_\tau) = \hbar^n\{F, D_{\mathrm{loc}}(S_\tau)\}_{S_\tau}$, hence $D_{\mathrm{loc}}(S_\tau) = 0$. The brackets follow by Lemma 4.13.

$$
D_{\mathrm{loc}}'(\mathcal{V})\big[D_{\mathrm{loc}}(\mathcal{V})\big] = 0 . \tag{8.8}
$$

Proof in §S.8.6.

At equal entries (8.8) gives anomaly consistency [23, eq. (364), S.8.7].

## 8.5 Several insertions and consequences

> **Corollary 8.7** (Ward identity at separated points).

For $\mathcal{O}_1,\dots,\mathcal{O}_k$ with disjoint supports, single-insertion counterterms suffice. The graded-symmetric insertion obeys the Ward identity [21],

$$
\hat{s}_L\big(\mathcal{O}_1\cdots\mathcal{O}_k\big)_R[L] = \sum_{\substack{j\in\{1,\dots,k\}\\\mathrm{insertions}}}(-1)^{|\mathcal{O}_1|+\dots+|\mathcal{O}_{j-1}|}\big(\mathcal{O}_1\cdots(\hat{s}\mathcal{O}_j)\cdots\mathcal{O}_k\big)_R[L]. \tag{8.12}
$$

> *Proof sketch.*

Use $t_j\mathcal{O}_j + t'_j\hat{s}\mathcal{O}_j$, $\mathrm{d} t'_j = (-1)^{|\mathcal{O}_j|+1}t_j$. Theorem 8.1(3),(4) cancels $\mathrm{d} t'_j$. The $t_1\cdots t_k$ coefficient gives (8.12).

Proof in §S.8.8.

> An integrated $\mathcal{J}$ gives the local $\delta_{\mathcal{J}}\hat{s} = (-1)^{|\mathcal{J}|}\{\mathcal{J},-\}_{S_{\mathrm{int}}}$ with tree term $\{\mathcal{J},-\}$. Equation (8.10) at $X = \mathcal{J}$ yields [§9]

$$
\hat{s}\{X,Y\}_{S_{\mathrm{int}}} + \{\hat{s}X,Y\}_{S_{\mathrm{int}}} + (-1)^{|X|}\{X,\hat{s}Y\}_{S_{\mathrm{int}}} = 0 . \tag{8.10}
$$

$$
\hat{s}\,\delta_{\mathcal{J}}\hat{s} + (-1)^{|\mathcal{J}|}\delta_{\mathcal{J}}\hat{s}\,\hat{s} = \delta_{\hat{s}\mathcal{J}}\hat{s} \tag{8.13}
$$

For several entries see S.8.4.

> At $S_{\mathrm{int}},\dots,S_{\mathrm{int}},\mathcal{O}$, (8.9) gives [29, eqs. (6.6)–(6.7)]

$$
\sum_{\substack{i\in\{1,\dots,N\}\\\mathrm{inner\ entries}}}\ \sum_{\substack{\sigma\in\mathrm{Sh}(i,N-i)\\\mathrm{unshuffles}}}\epsilon(\sigma;X)\,\Big\{\{X_{\sigma(1)},\dots,X_{\sigma(i)}\}_\hbar,\, X_{\sigma(i+1)},\dots,X_{\sigma(N)}\Big\}_\hbar = 0, \tag{8.9}
$$

Möbius inversion of (8.5) selects cut components meeting all $k$ factors in $\Phi^{(n)}_k$ for $s_n$ [51, Theorem 8.2, S.8.5].

$$
\hat{s}^2\mathcal{O} = -\big\{D_{\mathrm{loc}}(S_{\mathrm{int}}),\mathcal{O}\big\}_{S_{\mathrm{int}}} = 0,\qquad \sum_{\substack{a+b=n\\\mathrm{loop\ orders}}}s_as_b = 0, \tag{8.14}
$$

For invariant cubic perturbations of $\overline{W}$, (8.13) holds through two loops on the tested $\mathfrak{su}_2$, $\mathfrak{su}_2\oplus\mathfrak{u}_1$ and $\mathfrak{u}_1$ examples [S.8.11, computation].

See §9 for the physical proof of the $d_r$ derivation law.

> **Corollary 8.8** (The pages are rings and the $d_r$ are derivations).

Fix $S_{\mathrm{int}}$ matched to $S_{\mathrm{hol,int}}(\overline{W}(\hbar))$ [Theorem 4.7].

For $r\ge1$, leading representatives give $\mathrm{BPS}_r$ a graded-commutative product with derivation $d_r$.

For $s_0$-closed $A$, $B$, $\Phi^{(1)}_2(A,B) = s_1(AB) - s_1(A)B - (-1)^{|A|}As_1(B) \in s_0(\mathcal{F})$.

> *Proof.*

Multiplicative $\pi_\infty$ [4.8(1)] induces $\varphi_r$ [4.7(1)]. Thus $d_r = \varphi_r^{-1}d_r^{\mathrm{hol}}\varphi_r$ with $d_r^{\mathrm{hol}}$ a derivation [29, Thm. 6.4].

Assuming multisource transport, $\mathcal{T}_{\mathrm{twist}}$ is an $L_\infty$ morphism intertwining the brackets [29, Def. 3.4, S.8.6].
