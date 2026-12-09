# 8 The recursion to every loop order and the two-loop supercharge

In standard gauge the fan gives the three-letter part of $s_2$.

## 8.1 The master identity with one source and the recursion

The one-source identity generates $s_n$.

For $A$, $\mathrm{Fl}_{\varepsilon,L}(A) := \mathrm{e}^{S_\varepsilon[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}(A\,\mathrm{e}^{-S^B_\varepsilon/\hbar})$ denotes its flow and $\mathrm{Fl}^{\mathrm{c}}_{\varepsilon,L}(A;B)$ the sum of graphs joining $A$ to $B$.

> **Proposition 8.1** (One-source master identity).

With $D_\tau(F) = QF + \frac{1}{2}\{F,F\}_\tau - \hbar\Delta_\tau F$ and $\check{K}_\varepsilon = K_\varepsilon - K_0$,

$$
\hat{s}_{L,\varepsilon}\,\mathcal{O}_\varepsilon[L] = \mathrm{Fl}_{\varepsilon,L}\big(Q\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B\big) - \mathrm{Fl}^{\mathrm{c}}_{\varepsilon,L}\big(D_\varepsilon(S^B);\,\mathcal{O}^B\big), \tag{8.1}
$$

and the arguments split into five insertions,

$$
\begin{aligned}
Q\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B
&= \underbrace{s_0\mathcal{O}}_{\text{classical}}
+ \underbrace{\{S^B, \mathcal{O}^B\}_{\check{K}_\varepsilon}}_{\text{(I) cut at }\mathcal{O}}
\;\underbrace{-\,\hbar\Delta_\varepsilon\mathcal{O}^B}_{\text{(II) cut inside }\mathcal{O}}
+ \underbrace{s_0\big(\mathcal{O}^B - \mathcal{O}\big) + \{S^B - S_{\mathrm{cl}}, \mathcal{O}^B\}_0}_{\text{(V) counterterm vertices}},\\
D_\varepsilon(S^B) &= \underbrace{\tfrac{1}{2}\{S^B, S^B\}_{\check{K}_\varepsilon}}_{\text{(III) cut between vertices}}
\;\underbrace{-\,\hbar\Delta_\varepsilon S^B}_{\text{(IV) bulk tadpole}}
+ \underbrace{s_0\big(S^B - S_{\mathrm{cl}}\big) + \tfrac{1}{2}\big\{S^B - S_{\mathrm{cl}}, S^B - S_{\mathrm{cl}}\big\}_0}_{\text{(V) counterterm vertices}} .
\end{aligned} \tag{8.2}
$$

> *Proof.*

Apply Lemma 3.6 to the two connected flows and separate the terms of (3.21) by insertion.

$$
\begin{aligned}
Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B
&= s_0\mathcal{O} + s_0(\mathcal{O}^B - \mathcal{O}) + \{S^B - S_{\mathrm{int}},\, \mathcal{O}^B\}_0 + \{S^B, \mathcal{O}^B\}_{\check{K}_\varepsilon} - \hbar\Delta_\varepsilon(\mathcal{O}^B - \mathcal{O}),\\
E_\varepsilon(S^B)
&= s_0(S^B - S_{\mathrm{int}}) + \tfrac{1}{2}\{S^B - S_{\mathrm{int}},\, S^B - S_{\mathrm{int}}\}_0 + \tfrac{1}{2}\{S^B, S^B\}_{\check{K}_\varepsilon} - \hbar\Delta_\varepsilon S^B .
\end{aligned} \tag{3.21}
$$

> At one loop this gives (3.22).

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

Subtract the renormalized lower variations and strip the classical field map $T_L$ at $L$.

> **Theorem 8.2** (Recursion for the loop corrections).

Assume the scale-$L$ master equation holds through $\hbar^n$ modulo $\hbar^{n+1}$. Given $s_0, \dots, s_{n-1}$ and counterterms of $s_m\mathcal{O}$ through $\hbar^{n-m}$, the limit

$$
T_L(s_n\mathcal{O}) = \lim_{\varepsilon\to0^+}\Big[\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L] - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ loops}}}\hbar^m(s_m\mathcal{O})_\varepsilon[L]\Big]_{\hbar^n} \tag{8.3}
$$

exists, and $s_n\mathcal{O}$ is a local operator independent of $L$.

On $\mathcal{F}$, $s_n$ has differential order at most $n+1$. Its brackets $[\cdots[[s_n, a_1], a_2], \dots, a_k](1)$ vanish for $k > n+1$. Kernels through $n+1$ letters determine $s_n$.

> *Proof.*

By Proposition 3.5 the limiting bracket $(\hat{s}\mathcal{O})_R[L] - \sum_{\substack{m

Removing $\mathcal{O}$ in (8.1) bounds the marked component by $k \le n+1$ absorbed letters. The subtraction removes lower-$s_m\mathcal{O}$ spectator flows.

$$
\hat{s}_{L,\varepsilon}\,\mathcal{O}_\varepsilon[L] = \mathrm{Fl}_{\varepsilon,L}\big(Q\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B\big) - \mathrm{Fl}^{\mathrm{c}}_{\varepsilon,L}\big(D_\varepsilon(S^B);\,\mathcal{O}^B\big), \tag{8.1}
$$

If $[O_n] = 0 \in H^1(\mathscr{O}_{\mathrm{loc}}, s_0)$, remove the bulk defect with freedom $\delta S_n \in s_0(\mathscr{O}_{\mathrm{loc}}^{-1}) \oplus H^0(\mathscr{O}_{\mathrm{loc}}, s_0)$. Renormalize $\mathcal{O}, s_0\mathcal{O}, \dots, s_{n-1}\mathcal{O}$ and evaluate $s_n$ on at most $n+1$ letters. Relation $\sum_{\substack{k\in\{0,\dots,n\}\\\mathrm{loop\ orders}}} s_ks_{n-k} = 0$ induces $\mathrm{BPS}_{n+1}$.

## 8.2 Ordinary cuts and the cut-forest formula

The contact subtraction $-K_0$ in (3.20) extends to the lower variations $s_m\mathcal{O}$ in (8.3).

Keep every cut ordinary, $K_\varepsilon$, as it comes out of Lemma 3.6.

At $\varepsilon \to 0^+$ cut loops shrink to the mark. Their collision values sum to $s_n\mathcal{O}$.

For the dimensional prescription see Paper I (Theorem 8.4).

> **Definition 8.3** (Ordinary-cut graphs, cores and collision values in the heat kernel).

(a) A graph in (3.19) is $\mathcal{O}$-connected, with root $\mathcal{O}^B$, vertices $S^B$, lines $P(\varepsilon,L)$ and one mark.

Mark $K_\varepsilon$ from $\{S^B, \mathcal{O}^B\}_\varepsilon$ or $-\frac{1}{\hbar}\frac{1}{2}\{S^B, S^B\}_\varepsilon\,\mathcal{O}^B$, self-cut $-\hbar\Delta_\varepsilon$, or apply $Q_{\mathrm{BV}}$ to a vertex. A non-root vertex carries $-\frac{1}{\hbar}$.

Take the irreducible weight $A_\Gamma$. The order counts loops plus counterterm orders.

(b) A core $\gamma$ is connected, bridgeless and contains the mark. A root core contains $\mathcal{O}^B$.

The *minimal cores* comprise the cut and its endpoints, the marked vertex and the self-cut loop.

(c) The *collision value* of a core is

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\le0}, \tag{8.4}
$$

$\bar{R}$ inserts $S^B$ and $\mathcal{O}^B$ counterterms away from the mark. In $\gamma/\gamma'$ the contracted vertex carries $\operatorname{Loc}(\gamma')$. As $\varepsilon \to 0^+$, $[X]_{\le0}$ retains the $\varepsilon^{-k}\log^j\varepsilon$, $k, j \ge 0$ terms of $X$.

For minimal cores, $\operatorname{Loc}$ is $\{A, B\}_0$, $Q_{\mathrm{BV}} A$ and $[-\hbar\Delta_\varepsilon A]_{\le0}$.

(d) $C_n$ and $B_n$ sum the order-$n$ root and bulk collisions.

> The tree stratum replaces $K_\varepsilon$ by $K_0$, giving $\operatorname{Loc}(\gamma) = [\mathcal{I}_{\Gamma,c}(\check{K}_\varepsilon; P(\varepsilon,L))]_{\le0}$ at one loop [(3.20)].

$$
\{A, B\}_\varepsilon = \{A, B\}_0 + \{A, B\}_{\check{K}_\varepsilon},\qquad
\check{K}_\varepsilon(k)\,\delta^\Lambda{}_\Sigma = \big(K_\varepsilon(k) - K_0(k)\big)\delta^\Lambda{}_\Sigma = \big(\mathrm{e}^{-\varepsilon k^2} - 1\big)\delta^\Lambda{}_\Sigma . \tag{3.20}
$$

Beyond one loop contract each one-loop subcore through the cut to its collision value.

Rescale $\tau_e = \varepsilon u_e$. On each external monomial, $\bar{R}(\gamma)$ becomes $\varepsilon^{-k}\int_{[1,L/\varepsilon]^{E}}f_\gamma(u)\,\mathrm{d}^Eu$ with homogeneous $f_\gamma$ and $E$ uncut lines.

Subtract each stratum where its lines stay of order $1$ and the others grow.

At zero external momentum the scalar $\mathcal{O}$–$I_1$ triangle (Figure 3.3(a)) gives the Gaussian $(4\pi)^{-2}(\sum_{\substack{e\\\mathrm{lines}}}\tau_e)^{-2}$ and

$$
\begin{aligned}
\operatorname{Loc}(\gamma) &= \frac{1}{16\pi^2}\int_{[1,\infty)^2}\Big[\frac{1}{(1+a+b)^2} - \frac{1}{(a+b)^2}\Big]\mathrm{d} a\,\mathrm{d} b\\
&= \frac{1}{16\pi^2}\int_2^\infty(u-2)\Big[\frac{1}{(1+u)^2} - \frac{1}{u^2}\Big]\mathrm{d} u = \frac{1}{16\pi^2}\log\frac{2}{3},
\end{aligned} \tag{8.5}
$$

the value $-\log\frac{E}{E-1}$ of Lemma 3.8 at $E = 3$.

The ordinary cut grows as $\log\frac{L}{\varepsilon}$. Its tree stratum in $s_0\mathcal{O}$ renormalizes $(s_0\mathcal{O})^{\mathrm{CT}}_1$.

> **Theorem 8.4** (Cut-forest formula in the heat-kernel regularization).

Under the hypotheses of Theorem 8.2, with the counterterms of $\mathcal{O}$, $S_{\mathrm{int}}$ and the $s_m\mathcal{O}$ in $\mathbb{C}[\varepsilon^{-1}, \log\varepsilon]$:

(1) *Collision.*

For every core, (8.4) is $\operatorname{Loc}(\gamma) + \mathcal{O}(\varepsilon\log^j\varepsilon)$ with $\operatorname{Loc}(\gamma)$ local, $L$-independent and valued in $\mathbb{C}[\varepsilon^{-1}, \log\varepsilon]$.

Without counterterm vertices or cut-free subdivergences the integral converges absolutely and has zero $\log\varepsilon$:

$$
\operatorname{Loc}(\gamma) = \sum_{\substack{k\ge0\\\mathrm{pole\ orders}}}\varepsilon^{-k}\int_{[1,\infty)^E}\big(f_{\gamma,k} - \text{strata}\big)\,\mathrm{d}^Eu .
$$

(2) *Sum rule.*

$s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m}(\varepsilon)$.

Singular parts agree. The right-hand $\varepsilon^0$ coefficient gives $s_n\mathcal{O}$.

(3) *Bulk cores.*

$B_n = 0$, which fixes $\delta S_n$ modulo $s_0$-closed terms.

(4) *Low orders.*

At $n = 0$, $C_0 = Q_{\mathrm{BV}}\mathcal{O} + \{S_{\mathrm{int}}, \mathcal{O}\}_0 = s_0\mathcal{O}$.

At $n = 1$ use (3.22) and Lemma 3.8. For antifield-dependent $\mathcal{O}$, a self-cut of $\mathcal{O}$ contributes singular power $\varepsilon^{-2-j}$.

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

> *Proof.*

*(1).*

In rescaled variables a divergent sector has growing lines and short lines at order $1$.

The cut line has $u = 1$, so the short lines always contain the mark.

Contract the short clusters to vertices. The ultraviolet degree of the remaining long-line graph gives the sector degree.

A proper marked short core $\gamma'$ contributes $\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')$, removed by (8.4).

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\le0}, \tag{8.4}
$$

Ordinary counterterms renormalize short unmarked clusters [6, Ch. 2].

Every marked core meets every other at the mark. Apply Bogoliubov recursion (8.4) [28, 29].

Each subtraction lowers the large-parameter degree by one. Beyond $L/\varepsilon$ the $[\cdot]_{\le0}$-subtracted tail $\mathcal{O}(\varepsilon\log^j\varepsilon)$ carries all $L$ dependence.

On each external momentum monomial the subtracted integrand is homogeneous.

Without counterterm vertices or cut-free subdivergences, no $\log\varepsilon$ is generated.

*(2), (3).*

Replace correlators in Paper I (Theorem 8.4) by the flow $\mathrm{Fl}_{\varepsilon,L}$.

All cores lie in the bridgeless component $\gamma_\Gamma$ of $\Gamma$. Expand (8.4) on $\gamma_\Gamma$:

$$
\operatorname{Loc}(\gamma) := \Big[\bar{R}(\gamma) - \sum_{\substack{\gamma'\subsetneq\gamma\\\mathrm{proper\ cores}}}\operatorname{Loc}(\gamma')\star\bar{R}(\gamma/\gamma')\Big]_{\le0}, \tag{8.4}
$$

$$
\sum_{\substack{\Gamma\\\mathrm{ordinary\text{-}cut}}}A_\Gamma = \sum_{\substack{n\ge0\\\mathrm{orders}}}\hbar^n\Big[\mathrm{Fl}_{\varepsilon,L}(C_n) - \tfrac{1}{\hbar}\mathrm{Fl}^{\mathrm{c}}_{\varepsilon,L}(B_n;\,\mathcal{O}^B)\Big]_{\mathrm{irr}} + o(1),
$$

because the parts of $\Gamma$ outside $\gamma_\Gamma$ hang on bridges and are finite.

By Lemma 3.6 the left side tends to $(\hat{s}\mathcal{O})_R[L]$, the flow of

$$
\sum_{\substack{n\ge0\\\mathrm{orders}}}\hbar^n\Big(s_n\mathcal{O} + \sum_{\substack{m<n\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m}\Big).
$$

At $L$ the master equation gives $B_n = o(1)$. Induction in $n$ shows that $C_n$ minus its order-$n$ bracket is $o(1)$.

A polynomial in $\varepsilon^{-1}$ and $\log\varepsilon$ tending to zero is zero. Hence $B_n = 0$.

*(4).*

The minimal root cores of order $0$ are $Q_{\mathrm{BV}}\mathcal{O}$ and the brackets $\{I, \mathcal{O}\}_0$.

At order $1$ take the one-loop cores, the self-cut of $\mathcal{O}$ and the minimal one-counterterm cores giving $s_0\mathcal{O}^{\mathrm{CT}}_1 + \{S^{\mathrm{CT}}_{\mathrm{int},1}, \mathcal{O}\}_0$.

Counterterms of $S$ and $\mathcal{O}$ subtract unmarked subgraphs. Cancellation fixes the singular $s_m\mathcal{O}$, and $B_n = 0$ fixes finite $\delta S_n$ modulo §7.

At two loops with $s_0\mathcal{O} = 0$ the sum rule is (3.27).

At $\check{K}_\varepsilon$ retain two-loop cores and one-loop cores with one counterterm vertex. Remove each tree stratum.

The $s_1\mathcal{O}$ graphs without counterterm terms subtract one-loop strata through the cut and bridged two-loop graphs.

Its last line collects the minimal cores of order $2$.

## 8.3 The two-loop supercharge from the standard gauge

At two loops, cut each internal line of the three-letter fan, bubble and quartic topologies (Figure 8.1).

> **Figure 8.1**

![**Figure 8.1.** The fan has three cubic vertices. Two bubble spokes share a vertex. Four quartic-graph lines join the insertion, cubic vertex and quartic vertex (large dot).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-families.png)

With cut $c$ the saddle numerator is $U^{-2}N_c|_{\mathrm{saddle}} = (p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}})^2\,t_ct_{k_0}t_{k_1}t_{k_2}/U^4$, with Kirchhoff polynomial $U$ and output momenta $p_1, p_2$.

$t_c$ cancels the contact $-K_0$. The slice $t_c = \varepsilon$ has flat measure on

$$
R_2 = \Big\{(\alpha,\beta)\in\Delta^2\times\Delta^2:\ \tfrac{\alpha_0}{\beta_0}\ge\tfrac{\alpha_1}{\beta_1}\ge\tfrac{\alpha_2}{\beta_2}\Big\},\qquad \operatorname{vol} R_2 = \tfrac{1}{24}, \tag{8.6}
$$

in which line $c$ has the smallest proper time; the five chambers tile $R_2$,

$$
\sum_{\substack{c\in\{k_0,k_1,k_2,r_1,r_2\}\\\mathrm{cut\ positions}}} I_c[f] = \int_{R_2}f\,\mathrm{d}^2\alpha\,\mathrm{d}^2\beta , \tag{8.7}
$$

for every bounded $f$, including the derivative weights.

Chamber logarithms (Table 8.1) cancel on summation.

The bubble lines $e, e'$ share endpoints, so their saddle currents satisfy

$$
t_e\,\bar{q}_e = t_{e'}\,\bar{q}_{e'},\qquad q_{e,+\dot{a}}\,q_{e',+}{}^{\dot{a}} = 0 \tag{8.8}
$$

at the saddle, and every computed bubble numerator in $Q^{\mathrm{GF}}_{\mathrm{std}}$ carries this factor.

On a quartic graph ghost number fixes the $\xi$ power. Homogeneity gives numerator degree

$$
\deg N = 2 + d < 4 + d, \tag{8.9}
$$

with $d$ the derivative order of the input and $4 + d$ the degree of the three-letter structure.

> **Two-loop bubble A.**

![Bubble with $k_1,k_2$ entering the same cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-bubble-A.png)

For independent $+$ spinors set $k_0=\kappa_1 p_1+\kappa_2 p_2$, $k_1=\ell_1 p_1+\ell_2 p_2$. Normalize $\hat f_{++}\hat f_{++}\hat f_{++}\to\mathfrak c\,\hat f_{++}$ by its common fan coefficient times $(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2$. Cut order is $k_0,k_1,k_2,q_{L_3},q_{L_4}$.

$$
\big(\kappa_1\ell_2-\kappa_2\ell_1+\ell_1-\ell_2\big)\,\big(\kappa_1-1,\,0,\,0,\,\kappa_2-\kappa_1,\,-\kappa_2\big).
$$

Parallel-spoke stationarity kills $(q_{L_4})_{+\dot a}(k_1)_+{}^{\dot a}$. The $+$-spinor covariance vanishes by $\varepsilon_{++}=0$.

$$
\begin{aligned}
t_{k_1}\bar k_1&=t_{k_2}\bar k_2,\\
\bar q_{L_4}&=-\bar k_1-\bar k_2,\\
(\bar q_{L_4})_{+\dot a}(\bar k_1)_+{}^{\dot a}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

> **Two-loop bubble B.**

![Bubble with $k_0,k_1$ entering the same cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-bubble-B.png)

For independent $+$ spinors set $k_0=\kappa_1 p_1+\kappa_2 p_2$, $k_1=\ell_1 p_1+\ell_2 p_2$. Normalize $\hat f_{++}\hat f_{++}\hat f_{++}\to\mathfrak c\,\hat f_{++}$ by its common fan coefficient times $(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2$. Cut order is $k_0,k_1,k_2,q_{L_3},q_{L_4}$.

$$
\big(\kappa_1\ell_2-\kappa_2\ell_1\big)\,\big(0,\,0,\,-\kappa_2-\ell_2,\,-\kappa_1+\kappa_2-\ell_1+\ell_2,\,\kappa_1+\ell_1-1\big).
$$

Parallel-spoke stationarity kills $(k_0)_{+\dot a}(k_1)_+{}^{\dot a}$. The $+$-spinor covariance vanishes by $\varepsilon_{++}=0$.

$$
\begin{aligned}
t_{k_0}\bar k_0&=t_{k_1}\bar k_1,\\
(\bar k_0)_{+\dot a}(\bar k_1)_+{}^{\dot a}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

> **Cubic–quartic graph.**

![Spokes $k_1,k_2$ meet the quartic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-quartic-3.png)

Differentiate $-S_{\rm int}$ at the cubic and antifield-free quartic vertices. Cut each of $k_0,k_1,k_2,q_{L_3}$.

$$
\begin{aligned}
I_1&=\left.\delta^3(-S_{\rm int})\right|_{-k_0,q_{L_3},p_1},\qquad I_2=\left.\delta^4(-S_{\rm int})\right|_{-k_1,-k_2,-q_{L_3},p_2},\\
\mathcal I_{\Gamma,c}&=\int\!\frac{\mathrm d^4k_0\,\mathrm d^4k_1}{(2\pi)^8}\left[\,\mathcal O I_1 I_2\,\check K_\varepsilon(c)\!\!\!\prod_{\substack{e\in\{k_0,k_1,k_2,q_{L_3}\}\setminus\{c\}\\\mathrm{uncut\ edges}}}\!\!P(\varepsilon,L)(e)\right]_{EE^\prime}.
\end{aligned}
$$

$$
\begin{aligned}
\deg N&=2+d,\qquad (4+d)-(2+d)=2,\\
N\big|_{\mathrm{degree}\,4+d}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

> **Cubic–quartic graph.**

![Spokes $k_0,k_1$ meet the quartic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-quartic-4.png)

Differentiate $-S_{\rm int}$ at the cubic and antifield-free quartic vertices. Cut each of $k_0,k_1,k_2,q_{L_3}$.

$$
\begin{aligned}
I_1&=\left.\delta^3(-S_{\rm int})\right|_{-k_2,q_{L_3},p_2},\qquad I_2=\left.\delta^4(-S_{\rm int})\right|_{-k_0,-k_1,-q_{L_3},p_1},\\
\mathcal I_{\Gamma,c}&=\int\!\frac{\mathrm d^4k_0\,\mathrm d^4k_1}{(2\pi)^8}\left[\,\mathcal O I_1 I_2\,\check K_\varepsilon(c)\!\!\!\prod_{\substack{e\in\{k_0,k_1,k_2,q_{L_3}\}\setminus\{c\}\\\mathrm{uncut\ edges}}}\!\!P(\varepsilon,L)(e)\right]_{EE^\prime}.
\end{aligned}
$$

$$
\begin{aligned}
\deg N&=2+d,\qquad (4+d)-(2+d)=2,\\
N\big|_{\mathrm{degree}\,4+d}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

> **Cubic–quartic graph.**

![Spokes $k_0,k_1$ meet the cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-quartic-5.png)

Differentiate $-S_{\rm int}$ at the cubic and antifield-free quartic vertices. Cut each of $k_0,k_1,k_2,q_{L_3}$.

$$
\begin{aligned}
I_1&=\left.\delta^3(-S_{\rm int})\right|_{-k_0,-k_1,q_{L_3}},\qquad I_2=\left.\delta^4(-S_{\rm int})\right|_{-k_2,-q_{L_3},p_1,p_2},\\
\mathcal I_{\Gamma,c}&=\int\!\frac{\mathrm d^4k_0\,\mathrm d^4k_1}{(2\pi)^8}\left[\,\mathcal O I_1 I_2\,\check K_\varepsilon(c)\!\!\!\prod_{\substack{e\in\{k_0,k_1,k_2,q_{L_3}\}\setminus\{c\}\\\mathrm{uncut\ edges}}}\!\!P(\varepsilon,L)(e)\right]_{EE^\prime}.
\end{aligned}
$$

$$
\begin{aligned}
\deg N&=2+d,\qquad (4+d)-(2+d)=2,\\
N\big|_{\mathrm{degree}\,4+d}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

> **Cubic–quartic graph.**

![Spokes $k_1,k_2$ meet the cubic vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-two-loop-quartic-6.png)

Differentiate $-S_{\rm int}$ at the cubic and antifield-free quartic vertices. Cut each of $k_0,k_1,k_2,q_{L_3}$.

$$
\begin{aligned}
I_1&=\left.\delta^3(-S_{\rm int})\right|_{-k_1,-k_2,q_{L_3}},\qquad I_2=\left.\delta^4(-S_{\rm int})\right|_{-k_0,-q_{L_3},p_1,p_2},\\
\mathcal I_{\Gamma,c}&=\int\!\frac{\mathrm d^4k_0\,\mathrm d^4k_1}{(2\pi)^8}\left[\,\mathcal O I_1 I_2\,\check K_\varepsilon(c)\!\!\!\prod_{\substack{e\in\{k_0,k_1,k_2,q_{L_3}\}\setminus\{c\}\\\mathrm{uncut\ edges}}}\!\!P(\varepsilon,L)(e)\right]_{EE^\prime}.
\end{aligned}
$$

$$
\begin{aligned}
\deg N&=2+d,\qquad (4+d)-(2+d)=2,\\
N\big|_{\mathrm{degree}\,4+d}&=0,\qquad \mathcal A\big|_{3\to2}=0.
\end{aligned}
$$

Collapsing the cut loop in the subtraction of (8.3) leaves a bubble or zero-current self-loop.

<table><tr><th>cut line</th><th style="text-align:center">$k_0$, $k_2$</th><th style="text-align:center">$k_1$</th><th style="text-align:center">$r_1$, $r_2$</th></tr><tr><td>$I_c[1]$</td><td style="text-align:center">$\frac{1}{72}(27\log3 - 41\log2 - 1)$</td><td style="text-align:center">$\frac{1}{72}(24\log3 - 36\log2 - 1)$</td><td style="text-align:center">$\frac{1}{72}(3 + 59\log2 - 39\log3)$</td></tr></table>

**Table 8.1.**

The five chambers of (8.7) for $f = 1$: spokes $k_0, k_1, k_2$ and rails $r_1, r_2$ of Figure 8.2.

The sum is $\frac{1}{24} = \operatorname{vol} R_2$.

Route the two loop momenta $r_1,r_2$ through the rails. The cubic vertices carry $(-k_0,p_1,r_1)$, $(-k_1,-r_1,r_2)$ and $(-k_2,-r_2,p_2)$, so $k_0=p_1+r_1$, $k_1=r_2-r_1$, $k_2=p_2-r_2$.

For coincident undifferentiated inputs, the output derivatives in (8.10) are constant on $R_2$. Each cut gives $I_c[1]$.

$$
\begin{aligned}
(S_X)_{EU}&=\partial_E\partial_U(s_0X),\qquad B_2(X,Y,Z)=S_XMS_YMS_Z,\\
M_{\mathfrak c^A\hat f_{++B}}&=-M_{\hat f_{++B}\mathfrak c^A}=4\delta^A{}_B,\qquad M_{\bar\phi_I\hat\psi_+{}^J}=-M_{\hat\psi_+{}^J\bar\phi_I}=-\mathrm i\sqrt2\,\delta_I{}^J.
\end{aligned}
$$

> **Fan.** Cut on $k_0$.

![Fan with the cut on $k_0$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fan-cut-k0.png)

Contract the four Dolbeault numerators.

$$
\begin{aligned}
N_{k_0}&=\big((k_1)_{+\dot a}(r_1)_+{}^{\dot a}\big)\,\big((k_2)_{+\dot b}(r_2)_+{}^{\dot b}\big),\\
&\lim_{\varepsilon\to0^+}\int\!\frac{\mathrm d^4r_1\,\mathrm d^4r_2}{(2\pi)^8}\,N_{k_0}\,\check K_\varepsilon(k_0)\\
&\qquad{}\times \mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(r_1)\,\mathcal D_{\varepsilon,L}(r_2)=\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{(16\pi^2)^2}\,I_{k_0}[1].
\end{aligned}
$$

$$
\begin{aligned}\left. U^{-2}N_{k_0}\right|_{\rm saddle}&=(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2\,\frac{t_{k_0}t_{k_0}t_{k_1}t_{k_2}}{U^4},\\
I_{k_0}[1]&=\frac{27\log3-41\log2-1}{72},\\
\mathcal A\big|_{k_0,\,EE^\prime}&=\frac{B_2(X,Y,Z)_{EE^\prime}}{2(32\pi^2)^2}\,\frac{27\log3-41\log2-1}{72}\\
&\qquad{}\times \big(\nabla_{+\dot a}\nabla_{+\dot b}E\big)\big(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E^\prime\big).\end{aligned}
$$

> **Fan.** Cut on $k_1$.

![Fan with the cut on $k_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fan-cut-k1.png)

Contract the four Dolbeault numerators.

$$
\begin{aligned}
N_{k_1}&=\big((k_0)_{+\dot a}(-p_1)_+{}^{\dot a}\big)\,\big((k_2)_{+\dot b}(r_2)_+{}^{\dot b}\big),\\
&\lim_{\varepsilon\to0^+}\int\!\frac{\mathrm d^4r_1\,\mathrm d^4r_2}{(2\pi)^8}\,N_{k_1}\,\check K_\varepsilon(k_1)\\
&\qquad{}\times \mathcal D_{\varepsilon,L}(k_0)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(r_1)\,\mathcal D_{\varepsilon,L}(r_2)=\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{(16\pi^2)^2}\,I_{k_1}[1].
\end{aligned}
$$

$$
\begin{aligned}\left. U^{-2}N_{k_1}\right|_{\rm saddle}&=(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2\,\frac{t_{k_1}t_{k_0}t_{k_1}t_{k_2}}{U^4},\\
I_{k_1}[1]&=\frac{24\log3-36\log2-1}{72},\\
\mathcal A\big|_{k_1,\,EE^\prime}&=\frac{B_2(X,Y,Z)_{EE^\prime}}{2(32\pi^2)^2}\,\frac{24\log3-36\log2-1}{72}\\
&\qquad{}\times \big(\nabla_{+\dot a}\nabla_{+\dot b}E\big)\big(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E^\prime\big).\end{aligned}
$$

> **Fan.** Cut on $k_2$.

![Fan with the cut on $k_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fan-cut-k2.png)

Contract the four Dolbeault numerators.

$$
\begin{aligned}
N_{k_2}&=\big((k_0)_{+\dot a}(-p_1)_+{}^{\dot a}\big)\,\big((k_1)_{+\dot b}(r_1)_+{}^{\dot b}\big),\\
&\lim_{\varepsilon\to0^+}\int\!\frac{\mathrm d^4r_1\,\mathrm d^4r_2}{(2\pi)^8}\,N_{k_2}\,\check K_\varepsilon(k_2)\\
&\qquad{}\times \mathcal D_{\varepsilon,L}(k_0)\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(r_1)\,\mathcal D_{\varepsilon,L}(r_2)=\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{(16\pi^2)^2}\,I_{k_2}[1].
\end{aligned}
$$

$$
\begin{aligned}\left. U^{-2}N_{k_2}\right|_{\rm saddle}&=(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2\,\frac{t_{k_2}t_{k_0}t_{k_1}t_{k_2}}{U^4},\\
I_{k_2}[1]&=\frac{27\log3-41\log2-1}{72},\\
\mathcal A\big|_{k_2,\,EE^\prime}&=\frac{B_2(X,Y,Z)_{EE^\prime}}{2(32\pi^2)^2}\,\frac{27\log3-41\log2-1}{72}\\
&\qquad{}\times \big(\nabla_{+\dot a}\nabla_{+\dot b}E\big)\big(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E^\prime\big).\end{aligned}
$$

> **Fan.** Cut on $r_1$.

![Fan with the cut on $r_1$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fan-cut-r1.png)

Contract the four Dolbeault numerators.

$$
\begin{aligned}
N_{r_1}&=\big((k_2)_{+\dot a}(r_2)_+{}^{\dot a}\big)\,\big((k_0)_{+\dot b}(k_1)_+{}^{\dot b}\big),\\
&\lim_{\varepsilon\to0^+}\int\!\frac{\mathrm d^4r_1\,\mathrm d^4r_2}{(2\pi)^8}\,N_{r_1}\,\check K_\varepsilon(r_1)\\
&\qquad{}\times \mathcal D_{\varepsilon,L}(k_0)\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(r_2)=\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{(16\pi^2)^2}\,I_{r_1}[1].
\end{aligned}
$$

$$
\begin{aligned}\left. U^{-2}N_{r_1}\right|_{\rm saddle}&=(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2\,\frac{t_{r_1}t_{k_0}t_{k_1}t_{k_2}}{U^4},\\
I_{r_1}[1]&=\frac{3+59\log2-39\log3}{72},\\
\mathcal A\big|_{r_1,\,EE^\prime}&=\frac{B_2(X,Y,Z)_{EE^\prime}}{2(32\pi^2)^2}\,\frac{3+59\log2-39\log3}{72}\\
&\qquad{}\times \big(\nabla_{+\dot a}\nabla_{+\dot b}E\big)\big(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E^\prime\big).\end{aligned}
$$

> **Fan.** Cut on $r_2$.

![Fan with the cut on $r_2$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fan-cut-r2.png)

Contract the four Dolbeault numerators.

$$
\begin{aligned}
N_{r_2}&=\big((k_0)_{+\dot a}(-p_1)_+{}^{\dot a}\big)\,\big((k_1)_{+\dot b}(k_2)_+{}^{\dot b}\big),\\
&\lim_{\varepsilon\to0^+}\int\!\frac{\mathrm d^4r_1\,\mathrm d^4r_2}{(2\pi)^8}\,N_{r_2}\,\check K_\varepsilon(r_2)\\
&\qquad{}\times \mathcal D_{\varepsilon,L}(k_0)\,\mathcal D_{\varepsilon,L}(k_1)\,\mathcal D_{\varepsilon,L}(k_2)\,\mathcal D_{\varepsilon,L}(r_1)=\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{(16\pi^2)^2}\,I_{r_2}[1].
\end{aligned}
$$

$$
\begin{aligned}\left. U^{-2}N_{r_2}\right|_{\rm saddle}&=(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2\,\frac{t_{r_2}t_{k_0}t_{k_1}t_{k_2}}{U^4},\\
I_{r_2}[1]&=\frac{3+59\log2-39\log3}{72},\\
\mathcal A\big|_{r_2,\,EE^\prime}&=\frac{B_2(X,Y,Z)_{EE^\prime}}{2(32\pi^2)^2}\,\frac{3+59\log2-39\log3}{72}\\
&\qquad{}\times \big(\nabla_{+\dot a}\nabla_{+\dot b}E\big)\big(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E^\prime\big).\end{aligned}
$$

Sum the five edge cuts on the same external tensor.

$$
\begin{aligned}\sum_{\substack{c\in\{k_0,k_1,k_2,r_1,r_2\}\\\mathrm{cut\ positions}}}I_c[1]&=\frac{(54+24-78)\log3+(-82-36+118)\log2-2-1+6}{72}\\
&=\frac3{72}=\frac1{24}.\end{aligned}
$$

> **Theorem 8.5** (Two-loop supercharge of a general $\mathcal{N}=1$ theory).

Let $\mathfrak{g}$ be compact, $\mathcal{R}$ unitary with vanishing cubic anomaly, and $\overline{W} = \frac{1}{6}\overline{W}^{IJK}\bar{\phi}_I\bar{\phi}_J\bar{\phi}_K + (\text{mass and linear terms})$.

With heat-kernel minimal subtraction in $Q^{\mathrm{GF}}_{\mathrm{std}}$, the three-letter kernel of $s_2$ is the fan at all derivative orders (Figure 8.2). At $g^3$, $g^2\overline{W}$ on any word $\mathcal{O} = X_1(x_1)\cdots X_m(x_m)$ in $\mathfrak{c}^A, \hat{f}_{++}{}_A, \bar{\phi}_I, \hat{\psi}_+{}^I$,

$$
\begin{aligned}Q_2\,\mathcal{O}\big|_{3\to2} = \frac{1}{2(32\pi^2)^2}\sum_{\substack{(r_0,r_1,r_2)\\\mathrm{distinct\ positions}}}\epsilon_{\mathrm{K}}(r)&\sum_{\substack{E,E'\\\mathrm{outputs}}}B_2(X_{r_0},X_{r_1},X_{r_2})_{EE'}\\
&\times\int_{R_2}\mathrm{d}^2\alpha\,\mathrm{d}^2\beta\;\big(\nabla_{+\dot{a}}\nabla_{+\dot{b}}E\big)\big(x(\alpha)\big)\,\big(\nabla_+{}^{\dot{a}}\nabla_+{}^{\dot{b}}E'\big)\big(x(\beta)\big)\;\mathcal{O}_{\widehat{r}},\end{aligned} \tag{8.10}
$$

Moving three inputs forward gives Koszul sign $\epsilon_{\mathrm{K}}(r)$, leaving spectators $\mathcal{O}_{\widehat{r}}$. The currents determine $x(\alpha) = \sum_{\substack{k\\\mathrm{letters}}}\alpha_kx_{r_k}$, $x(\beta) = \sum_{\substack{k\\\mathrm{letters}}}\beta_kx_{r_k}$. Use $B_2(X,Y,Z) = S_XMS_YMS_Z$ with $(S_X)_{EU} = \partial_E\partial_U(s_0X)$ and pairings $M_{\mathfrak{c}^A\hat{f}_{++}{}_B} = -M_{\hat{f}_{++}{}_B\mathfrak{c}^A} = 4\,\delta^A{}_B$, $M_{\bar{\phi}_I\hat{\psi}_+^J} = -M_{\hat{\psi}_+^J\bar{\phi}_I} = -\mathrm{i}\sqrt{2}\,\delta_I{}^J$.

The chiral superpotential $W$ and the mass and linear terms of $\overline{W}$ drop out.

> *Proof.*

Tiling (8.7) sums the fan over $R_2$ with vertices $S_X$ and paired rails. Parallel currents remove bubbles (8.8). Quartics vanish by (8.9), and the subtractions vanish on three letters.

$$
\sum_{\substack{c\in\{k_0,k_1,k_2,r_1,r_2\}\\\mathrm{cut\ positions}}} I_c[f] = \int_{R_2}f\,\mathrm{d}^2\alpha\,\mathrm{d}^2\beta , \tag{8.7}
$$

$$
t_e\,\bar{q}_e = t_{e'}\,\bar{q}_{e'},\qquad q_{e,+\dot{a}}\,q_{e',+}{}^{\dot{a}} = 0 \tag{8.8}
$$

$$
\deg N = 2 + d < 4 + d, \tag{8.9}
$$

On the holomorphic plane, two $Q^{\mathrm{GF}}_{\mathrm{std}}$ cut numerators and the bubbles agree identically with the holomorphic calculation. The remaining cuts agree at the tested rational points.

The table of the two-loop tensors and two-loop graphs give tensors $B_2$ and standard-gauge evaluations for each coupling over tested derivative orders $0$–$2$.

![**Figure 8.2.** Three input spokes $k_0, k_1, k_2$ meet vertices $S_X, S_Y, S_Z$. Rails $r_1, r_2$ carry $M$. For $(\alpha, \beta)$ in $R_2$ the outputs $E, E'$ lie at $x(\alpha), x(\beta)$ in (8.10).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-q2-fan.png)

Three self-dual field strengths have no other two-loop contribution.

> **Example 8.6** (Three field strengths).

For a symmetric invariant tensor $h$ of $\mathfrak{g}$, with $D^{(2)}[E,E'] = (\nabla_{+(\dot{a}}\nabla_{+\dot{b})}E)(\nabla_+{}^{(\dot{a}}\nabla_+{}^{\dot{b})}E')$ and units $(32\pi^2)^{-2}$,

$$
Q_2[h^{ABC}\hat{f}_{++}{}_A\hat{f}_{++}{}_B\hat{f}_{++}{}_C] = +8\sqrt{2}\,g^3\,(h^{ABC}t_At_Bt_C)^L{}_M\,D^{(2)}[\bar{\phi}_L, \hat{\psi}_+{}^M]:
$$

gauge outputs cancel on the closed word, leaving the matter cubic Casimir of $\mathcal{R}$.

On a longer planar trace, the undifferentiated fan gives each face of $\operatorname{tr}(\cdots\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++}\cdots)$ the value

$$
\Big(\frac{N}{16\pi^2}\Big)^2\frac{g^3}{6}\Big[(\partial_{+\dot{a}}\partial_{+\dot{b}}\mathfrak{c})(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\hat{f}_{++}) - (\partial_{+\dot{a}}\partial_{+\dot{b}}\hat{f}_{++})(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\mathfrak{c})\Big],
$$

the two-loop value found in dimensional regularization in Paper I [26].

## 8.4 The gauge path, the scheme and the consistency at two loops

Along Lemma 4.3’s segment, transport $u_t$ satisfies $\partial_ts_{1,t} = [s_0, u_{1,t}]$ and $\partial_ts_{2,t} = [s_{1,t}, u_{1,t}] + [s_0, u_{2,t}]$. In $u_t$ insert $P'_t$ on one propagator or the boundary kernel on the cut.

Without a $\overline{W}$ vertex, projected three-letter transport vanishes along $Q^{\mathrm{GF}}_{1,t'}$. Along $Q^{\mathrm{GF}}_{t,0}$ the bubbles and projected quartics vanish. Each of eight fan numerators is linear in an antiholomorphic loop component and vanishes in the class.

On $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++}\hat{f}_{++})$, $\operatorname{tr}(\mathfrak{c}\hat{f}_{++}\hat{f}_{++})$ and $\operatorname{tr}(\bar{\phi}\hat{f}_{++}\hat{\psi}_+)$, projected $s_{2,t}$ numerators on the holomorphic plane are independent of $t$, $t'$. The three-letter class of $s_2$ agrees with split gauge.

The single-pairing integrals and two-letter transport $u_2$ remain open.

Records: two-loop transport.

> With finite operator counterterms $\hbar\mathcal{O}_1 + \hbar^2\mathcal{O}_2$ and coupling $\overline{W}(\hbar) = \overline{W} + \hbar\overline{W}_1 + \hbar^2\overline{W}_2$, scheme transport (2.8) gives

$$
\hat{s}'\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\big(\hat{s}'\mathcal{O}\big)_n = \hat{s}\Big(\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{O}_n\Big), \tag{2.8}
$$

$$
Q_2'\mathcal{O} = Q_2\mathcal{O} + (\partial_{\overline{W}}Q_1\cdot\overline{W}_1)\mathcal{O} + (\partial_{\overline{W}}Q_0\cdot\overline{W}_2)\mathcal{O} + Q_0\mathcal{O}_2 - (Q_0\mathcal{O})_2 + \big(Q_1 + \partial_{\overline{W}}Q_0\cdot\overline{W}_1\big)\mathcal{O}_1 - (Q_1'\mathcal{O})_1 . \tag{8.11}
$$

Local counterterms never lower the separated-letter count. On pairs $Q_0$ raises it and $Q_1$ preserves it. Matched couplings therefore preserve the three-letter kernel.

At $\hbar^2$, nilpotence $Q_0Q_2 + Q_2Q_0 + Q_1Q_1 = 0$ on triples and spectators uses $Q_1$ of (6.3) and fan $Q_2$. Anomalous matter violates the QME at $\hbar$.
