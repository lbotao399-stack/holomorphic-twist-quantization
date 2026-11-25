# $Q_n$ from graphs: the fan graph to all orders, and $Q_1,Q_2,Q_n$ on covariant operators of the original theory

Notation as in the paper *Proof of Holomorphic Twist* (there $Q_n$ is written $s_n$, $\hat s=s+\hbar s_1+\hbar^2s_2+\dots$). This note replaces the nilpotency argument of Stage 15 by an evaluation of the graphs. The closed formula that was Conjecture 10.9 of the paper is re-derived here; it is a theorem of Li, Liu and Chang, arXiv:2611.24160 (Theorem b-00088 and Theorem thm-sum-all-kernels (i) there), whose fan kernel in current-division coordinates is the flat measure on $R_n$ below (checked in [Comparison with arXiv 2611.24160.md](Comparison%20with%20arXiv%202611.24160.md)).

## 0. Result

Holomorphic theory with a cubic interaction (holomorphic BF theory, adjoint $\beta\gamma$ system, cubic superpotential), gauge $\bar\partial^*$, letters $c,b,\gamma,\beta$ at one point, $\kappa=N/16\pi^2$ in the planar matrix case.

**Theorem.** For every $n\ge1$:

1. The only graphs that contribute to $s_n$ are the *fan graphs*: the operator is joined by $n+1$ edges to $n+1$ cubic vertices $v_0,\dots,v_n$, which form a chain; the two free legs sit at $v_0$ and $v_n$. So $s_n$ acts on $n+1$ letters and returns two.
2. The sum over the $2n+1$ positions of the heat kernel of the Schwinger-parameter integrals of the fan is the integral of the *flat* measure over
$$R_n=\Big\{(\alpha,\beta)\in\Delta^n\times\Delta^n:\ \frac{\alpha_0}{\beta_0}\ge\frac{\alpha_1}{\beta_1}\ge\dots\ge\frac{\alpha_n}{\beta_n}\Big\},\qquad \operatorname{vol}R_n=\frac1{n!\,n!\,(n+1)!}.$$
3. Hence
$$s_n\big[X_0(z_0)\cdots X_n(z_n)\big]=\kappa^n\sum B_n(X_0\cdots X_n\to E\,E')\int_{R_n}d^n\alpha\,d^n\beta\ \big(\epsilon^{ij}\partial_i\otimes\partial_j\big)^n\,E\Big(\sum_j\alpha_jz_j\Big)\,E'\Big(\sum_j\beta_jz_j\Big),$$
$$B_n=(sX_0)_{E\,U_0}\{U_0,V_1\}(sX_1)_{V_1W_1}\{W_1,V_2\}\cdots(sX_n)_{V_nE'} .$$

Status of each part: 1 and 2 are proved for all $n$ (§§1–3). In 3 the letter structure and its sign are the Feynman rules of the chain; they were confirmed by exact Wick contraction in components for $n=1,2,3$ on all input words and for $n=4$ on 17 selected words (§4).

In the original theory, in an adapted scheme, $Q_n^{\rm phys}$ is this formula read through the exact map of Stage 15 (§5): covariant derivatives become ordinary derivatives, $\partial c$ becomes the gaugino.

## 1. One form for the heat kernel and the propagator; the Gaussian integral

**Attribution.** The method of this section is not new. It is the representation of Budzik, Gaiotto, Kulp, Wu and Yu, *Feynman diagrams in four-dimensional holomorphic theories and the Operatope* (arXiv:2207.14321): the single form $e^{-y\cdot x}d^2y$, $y=\bar x/t$, for the propagator and the cut propagator (their eqs. (13), (17), (18)); the Laman conditions (their (23), (24)); the integral as the flat measure $\prod_ed^2y_e$ with vertex delta functions over the region $\Delta_\Gamma$ cut out by $\sum_{e\in\ell}t_ey_e=0$ with positive $t_e$, the *operatope* (their (27)–(34)). Lemmas 1 and 2 below restate this in the heat-kernel BV setting of the paper (scale $L$, sum over the position of $K_L$). The classification of §2 (only fans) and the all-loop fan kernel of §3 are in Li, Liu and Chang, arXiv:2611.24160 (Proposition b-00210, Theorems b-00088 and thm-sum-all-kernels), derived there by iterated series–parallel reductions in current-division coordinates; `compare_fan_kernel.py` shows that their density is the Jacobian of the barycentric coordinates of the two output points, i.e. their kernel is the flat measure on $R_n$. What this note adds is only the one-step inverse Kirchhoff map and the component checks of §4.

Coordinates $x\in\mathbb C^2$ on an edge (difference of its end points), $y=\bar x/t$. With the normalization $D=[\bar\partial,\bar\partial^*]=-\sum_a\partial_a\partial_{\bar a}$,
$$\rho:=e^{-x\cdot y}\,dy_1\,dy_2=e^{-|x|^2/t}\Big[\frac{d^2\bar x}{t^2}-\frac{dt}{t^3}\big(\bar x_1d\bar x_2-\bar x_2d\bar x_1\big)\Big]=\pi^2\big(K_t-dt\,\bar\partial^*K_t\big).$$
So on the space of $(\bar x,t)$ the heat kernel and the integrand of the propagator $P(\varepsilon,L)=\int_\varepsilon^L\bar\partial^*K_t\,dt$ are the two components of one closed form which depends on $(\bar x,t)$ only through $y$.

Let $\Gamma$ be a graph with vertices $O,v_1,\dots,v_{V-1}$ and $E$ edges, external legs holomorphic zero-forms $e^{\lambda_v\cdot x}$, letters of $O$ zero-forms. The integrand with the heat kernel $K_L$ on the edge $c$ and $P(0,L)$ on the other edges is the restriction of $\prod_e\rho_e$ to the face $\{t_c=L,\ t_e\le L\}$ of the cube; the union over $c$ of these faces is a cross-section of the scaling $(\bar x,t)\to(s\bar x,st)$, under which $\prod_e\rho_e$ is basic.

**Lemma 1 (degree).** $\prod_e\rho_e$ has degree $2E$ on a space of dimension $2(V-1)+E-1$ (after the quotient). A non-zero top form needs $E=2V-3$, and for every subgraph $E'\le2V'-3$ (the forms of the subgraph depend on $2(V'-1)+E'-1$ functions only). These are the Laman conditions of Budzik–Gaiotto–Kulp–Wu–Yu. In particular no double edges, no wheels around $O$, no bridges.

**Lemma 2 (Gaussian integral = pull-back of a flat measure).** Let $J_v(y)=\sum_{e\ni v}\pm y_e$ be the divergence of $y$ at $v\ne O$, and $f$ linear coordinates on the space of flows (the $2n$-dimensional kernel of $J$, $n=E-V+1$ loops). Then
$$\int\prod_v d^2x_v\,d^2\bar x_v\ e^{\sum_v\lambda_v\cdot x_v}\prod_e\rho_e\ =\ \text{const}\cdot\ \mathrm{y}^*\big(d^{2n}f\big),$$
where $\mathrm y:t\mapsto y(\lambda,t)$ is the Kirchhoff map: $y_e(\lambda,t)$ are the currents in the network with resistances $t_e$, sources $\lambda_v\in\mathbb C^2$ at the vertices and sink $O$.

*Proof.* $\sum_ex_e\cdot y_e=x\cdot A(t)\bar x=x\cdot J$ with $A(t)$ the weighted Laplacian of the graph. Use $(J,t)$ as coordinates instead of $(\bar x,t)$: $\prod_ed^2y_e=\text{const}\prod_vd^2J_v\prod_\ell d^2f_\ell$ and, in these coordinates, $f=F(t)J$ is linear in $J$ and homogeneous of degree $0$ in $t$, so $\prod_vd^2J_v\prod_\ell d^2f_\ell=\prod_vd^2J_v\wedge\omega_t$ with $\omega_t=\prod_\ell d_tf^1_\ell\,d_tf^2_\ell$ at fixed $J$. The component of top degree in $d\bar x$ is $\det A(t)^2\prod_vd^2\bar x_v\wedge\omega_t$, and $\omega_t$ is a polynomial in $\bar x$. The Gaussian formula $\int d^mx\,d^m\bar x\,e^{-xA\bar x+\lambda x}g(\bar x)=\pi^m\det A^{-1}g(A^{-1}\lambda)$ (once for each of the two components) cancels $\det A^2$ and puts $J=\lambda$. $\square$

Consequences: the integral over the Schwinger parameters is the volume, in flat coordinates on the space of flows, of the set of flows of the form "Kirchhoff current for some positive resistances" (the operatope), with the polynomial insertions evaluated on the currents. It is finite. No Jacobian has to be computed. The identity $|{\rm Jacobian}|\prod_j\nu_j=U^2$ that `fan_measure.py` verifies exactly for $n\le7$ is this lemma for the fan, in the momentum-space form $N_c(\text{mean})\prod_{e\ne c}dt_e/U^2$ of the integrand.

The normalization is multiplicative: one constant $a$ per vertex and $b$ per edge, $ab=1$ from the classical differential (one vertex, one edge), so the $n$-loop fan carries $(ab)(ab^2)^n=\kappa_0^n$ with $\kappa_0$ fixed at one loop, $\kappa_0=1/16\pi^2$ (Theorem 8.1 of the paper).

## 2. Which graphs contribute to $s_n$

From Proposition 10.1(2) of the paper, $R^{(0)}_Ls_nO=\sum_{a+b=n}s^{(a)}_LR^{(b)}_LO-\sum_{b\ge1}R^{(b)}_Ls_{n-b}O$. Evaluate on holomorphic zero-form external legs (this determines the class of the local operator).

- A graph all of whose edges are propagators vanishes there: either the degree is wrong or $\prod\rho_e$ is a top form in functions of one variable too few. So $R^{(b)}_L(\cdot)=0$ for $b\ge1$ and $R^{(0)}_L=\mathrm{id}$ on such legs: the subtractions drop out.
- A term $\{I^{(a)}[L],R^{(b)}_LO\}_L$ has the edge $K_L$ as a bridge; by Lemma 1 it vanishes.
- What remains is $\Delta_L$ closing a loop: all Laman graphs containing $O$, the edge $K_L$ on any edge, $P(0,L)$ on the others.

With cubic vertices, $V-1=n+1$ vertices, $E=2n+1$ edges, and $O$ of degree $m$, the number of free legs is $m+1-n\le2$.

- By Lemma 2 the currents are $y=\sum_ic^{(i)}(t)\lambda_i$ over the free legs $i$. With one free leg, or two at the same vertex, all currents are proportional to one vector and the image of $\mathrm y$ has dimension $\le n<2n$: the pull-back of the top form vanishes.
- Two free legs at different vertices need $m=n+1$. No double edges: every vertex has exactly one edge to $O$. The $n$ remaining edges join $n+1$ vertices of residual degree $\le2$ without a cycle (a cycle with its spokes is a wheel, excluded by Lemma 1): a chain. $\square$

So for a cubic interaction $s_n$ is the fan, for any gauge group; the planar restriction only concerns the colour factor. (With a quartic vertex other Laman graphs have two free legs at different vertices and contribute; a renormalizable superpotential is cubic.)

**The other two-loop graph, checked by contraction** (`kite_wick.py`). At two loops the graph is $K_4$ minus an edge; with $O$ at a vertex of degree three it is the fan, with $O$ at a vertex of degree two it would map two letters to one letter with four derivatives. Exact Wick contraction in components, 16 input words, 5 positions of the heat kernel, two generic and two parallel momentum configurations: the numerator vanishes identically. For $b\,b\to c$ there are 12 non-zero individual contributions; the two orientations of the closed line around the triangle $(v_0,v_1,v_2)$ cancel, separately for the gauge loop and each matter loop. This is a second, independent reason for the vanishing.

## 3. The fan: the Kirchhoff map and the region $R_n$

Free legs with momenta $k$ at $v_0$, $k'$ at $v_n$. Currents on the spokes $q_j=\alpha_jk+\beta_jk'$ with $\sum\alpha_j=\sum\beta_j=1$, on the chain $r_j=-a_jk+b_jk'$, where $p_j=(a_j,b_j)$, $a_j=\sum_{i\ge j}\alpha_i$, $b_j=\sum_{i<j}\beta_i$, $p_0=(1,0)$, $p_{n+1}=(0,1)$. Flat coordinates on the flows: $\prod_{j=1}^nd^2q_j=\epsilon(k,k')^n\,d^n\alpha\,d^n\beta$.

Put $\nu_j=p_j\times p_{j+1}$ $(j=0..n)$ and $\mu_j=\alpha_{j-1}\beta_j-\alpha_j\beta_{j-1}=p_{j-1}\times p_{j+1}-\nu_{j-1}-\nu_j$ $(j=1..n)$. Resistances $t_j$ on the spokes, $u_j$ on the chain.

**Proposition.** The Kirchhoff map is a bijection from the positive resistances modulo scale onto the interior of $R_n$, with inverse
$$t_j=\frac{\tau}{\nu_j},\qquad u_j=\frac{\tau\,\mu_j}{\nu_{j-1}\nu_j}.$$

*Proof.* The loop law around the triangle $(O,v_{j-1},v_j)$ reads $(t_{j-1}+t_j+u_j)\,p_j=t_{j-1}p_{j-1}+t_jp_{j+1}$. Taking the cross product with $p_j$ gives $t_{j-1}\nu_{j-1}=t_j\nu_j=:\tau$; with $p_{j-1}$ it gives $u_j=\tau\mu_j/(\nu_{j-1}\nu_j)$. Conversely these $t,u$ satisfy the loop law by the identity $(p_{j-1}\times p_{j+1})\,p_j=\nu_jp_{j-1}+\nu_{j-1}p_{j+1}$ for three vectors in the plane. $\alpha_j,\beta_j>0$ by the maximum principle (they are the potentials of $v_j$, for a unit source at $v_0$ resp. $v_n$, divided by $t_j$), so $\nu_j=\alpha_jb_{j+1}+a_{j+1}\beta_j>0$, $\tau>0$ and $\mu_j>0$; $\mu_j>0$ for all $j$ is the chain of inequalities defining $R_n$. $\square$

With Lemma 2: the sum over the positions of the heat kernel is $\kappa_0^n\,\epsilon(k,k')^n\int_{R_n}d^n\alpha\,d^n\beta$ of the insertions. A derivative on the letter $X_j$ is a factor $q_j=\alpha_jk+\beta_jk'$: in position space the two surviving letters sit at $\sum\alpha_jz_j$ and $\sum\beta_jz_j$. Also (proved, by the three-term recursion of the tridiagonal loop matrix) $U=\tau^n/\prod_j\nu_j$, $\epsilon(q_j,r_j)=\nu_j\,\epsilon(k,k')$, $\epsilon(q_{j-1},q_j)=\mu_j\,\epsilon(k,k')$.

`fan_measure.py` (exact rational arithmetic, $n=1..7$, six random points each): positivity, the currents, the numerators at the mean, $U$, and $|{\rm Jacobian}|\prod\nu=U^2$: all true.

## 4. Letter structure and sign: exact Wick contraction

`fan_wick.py`, `fan_wick_n3.py`, `fan_wick_n4.py`. Components of holomorphic BF $+$ two adjoint flavours $+$ cubic potential (engine of Stage 9), operator $R(p_0)X_0(a_0)\cdots X_n(a_n)$ with a spectator $R$, vertices contracted one after the other, $\Delta$ on the marked edge and the contraction with $\bar\partial^*K$ on the others. For each position $c$ of the heat kernel
$$W_c=C\cdot N_c,\qquad N_{e_m}=\prod_{j\ne m}\epsilon(q_j,r_j),\qquad N_{r_m}=\epsilon(q_{m-1},q_m)\prod_{j\ne m-1,m}\epsilon(q_j,r_j).$$

| $n$ | words | positions | momentum configurations | $W_c/N_c$ the same for all positions | $C=B_n$, coefficient $+1$ | non-zero words |
|---|---|---|---|---|---|---|
| 1 | all 16 | 3 | 2 | yes | yes (table of Theorem 8.1) | 10 |
| 2 | all 64 | 5 | 2 | yes | yes | 20 = 20 |
| 3 | all 256 | 7 | 2 | yes | yes | 35 = 35 |
| 4 | 17 selected (6 gauge words, 7 with matter letters, 4 with $B_4=0$) | 9 | 1 | yes | yes | — |

(engine letters to paper letters: a sign $-1$ for each $c$ or $b$ in the input and output words, the same rule at every $n$.) Words with fewer than $n$ letters of type $b,\beta$ give zero, as the counting requires.

Why the pattern continues: with the heat kernel on $e_0$ the contraction is literally iterated, $W_{e_0}=\tau_n\circ\dots\circ\tau_1(sX_0)$, where $\tau_j$ attaches the vertex $v_j$ to the open letter and to $X_j$ with two propagators. Each link is the same even operation, with form factor $\epsilon(q_j,r_j)$ and letter part $\{U,V\}(sX_j)_{VW}$. The computation at $n=2,3$ tests links whose input and output are internal lines.

## 5. The original theory

**Foundation.** (Paper, Theorem 10.2 and Proposition 10.3.) In an adapted operator-mixing scheme $\iota_\infty^*Q_n^{\rm phys}=Q_n^{\rm hol}\iota_\infty^*$ for all $n$; $\iota_\infty^*$ is a quasi-isomorphism and on covariant letters it is exact:

| physical letter | image |
|---|---|
| $D_a=\partial_a+[\mathcal V_a,\cdot]$ | $\partial_a$ |
| $\bar\lambda_{\dot1},\ \bar\lambda_{\dot2}$ | $-\tfrac i2\partial_2c,\ \tfrac i2\partial_1c$ |
| $\bar\phi$ | $\gamma$ |
| $\psi:=\psi_1+\bar F^+$ | $-\beta$ |
| $F:=\lambda_2^++F^{2,0}$ | $i\,b$ |

**Formula.** For gauge-covariant letters $X_j\in\{\bar\phi,\bar\lambda_{\dot a},\psi,F\}$ with $X(z)=e^{z\cdot D}X$,
$$Q_n^{\rm phys}\big[X_0(z_0)\cdots X_n(z_n)\big]=\Big(\frac{g^2N}{16\pi^2}\Big)^n\sum B_n\int_{R_n}d^n\alpha\,d^n\beta\ \big(\epsilon^{ab}D_a\otimes D_b\big)^n\,E(\zeta)\,E'(\zeta'),\quad \zeta=\sum\alpha_jz_j,\ \zeta'=\sum\beta_jz_j,$$
with $B_n$ translated by the table and one rule for the ghost: an output letter is always differentiated $n\ge1$ times, and $\partial_1c=-2i\bar\lambda_{\dot2}$, $\partial_2c=2i\bar\lambda_{\dot1}$, i.e. $\epsilon^{ab}\partial_ac\otimes\partial_b=-2i\,\bar\lambda_{\dot a}\otimes D_a$. So the output is gauge covariant, with no bare ghost. Different ways of converting one derivative of $c$ differ by $D_1\bar\lambda_{\dot1}+D_2\bar\lambda_{\dot2}$, the gaugino equation, which is exact for the classical differential and maps to zero; different orderings of the $D$'s differ by $F^{2,0}$, which maps to zero.

**Tables.** `physical_Q.py` (calculator, any $n$, any number of derivatives), `physical_tables.py` → `physical_tables.md`, `physical_tables.json`: $Q_1$ on all pairs with at most three covariant derivatives (420 non-zero entries), $Q_2$ on all triples with at most one extra derivative (161), $Q_3$ on all quadruples (39). Units $\kappa^n$. Examples:

- $Q_1[\bar\phi\,\psi]=2\,(\bar\lambda_{\dot1}\bar\lambda_{\dot2}-\bar\lambda_{\dot2}\bar\lambda_{\dot1})$ (the Konishi anomaly, $g^2N/8\pi^2$).
- $Q_1[\bar\phi\,F]=-\bar\lambda_{\dot a}\,D_a\bar\phi-D_a\bar\phi\,\bar\lambda_{\dot a}$.
- $Q_1[F\,F]=-D_aF\,\bar\lambda_{\dot a}-\bar\lambda_{\dot a}\,D_aF-\tfrac12\epsilon^{ab}\big(D_a\bar\phi\,D_b\psi-D_a\psi\,D_b\bar\phi\big)$.
- $Q_1[D_1\bar\phi\,\psi]=\tfrac23D_1\bar\lambda_{\dot1}\bar\lambda_{\dot2}+\tfrac23\bar\lambda_{\dot1}D_1\bar\lambda_{\dot2}-\tfrac43D_1\bar\lambda_{\dot2}\bar\lambda_{\dot1}-\tfrac13\bar\lambda_{\dot2}D_1\bar\lambda_{\dot1}-\tfrac23D_2\bar\lambda_{\dot2}\bar\lambda_{\dot2}+\tfrac13\bar\lambda_{\dot2}D_2\bar\lambda_{\dot2}$.
- $Q_2[F\,F\,F]=\tfrac{i}{12}\big(D_1^2F\,D_2\bar\lambda_{\dot1}-D_1D_2F\,D_1\bar\lambda_{\dot1}+D_1D_2F\,D_2\bar\lambda_{\dot2}-D_2^2F\,D_1\bar\lambda_{\dot2}+D_1\bar\lambda_{\dot1}\,D_1D_2F-D_2\bar\lambda_{\dot1}\,D_1^2F+D_1\bar\lambda_{\dot2}\,D_2^2F-D_2\bar\lambda_{\dot2}\,D_1D_2F\big)+\tfrac{i}{24}\big(D_1^2\bar\phi\,D_2^2\psi-2D_1D_2\bar\phi\,D_1D_2\psi+D_2^2\bar\phi\,D_1^2\psi-D_1^2\psi\,D_2^2\bar\phi+2D_1D_2\psi\,D_1D_2\bar\phi-D_2^2\psi\,D_1^2\bar\phi\big)$.
- $Q_2[\bar\phi\,\psi\,F]=\tfrac{i}{12}\big(D_1\bar\lambda_{\dot1}D_1\bar\lambda_{\dot1}-D_1\bar\lambda_{\dot1}D_2\bar\lambda_{\dot2}+2D_2\bar\lambda_{\dot1}D_1\bar\lambda_{\dot2}+2D_1\bar\lambda_{\dot2}D_2\bar\lambda_{\dot1}-D_2\bar\lambda_{\dot2}D_1\bar\lambda_{\dot1}+D_2\bar\lambda_{\dot2}D_2\bar\lambda_{\dot2}\big)$.

**Direct graphs of the original theory.** `phys_deriv_direct.py` (engine of Stage 12: full physical theory, dynamical gauge multiplet, all fields in the loop, cutoff). All sixteen pairs of letters, all 20 patterns of third-order holomorphic derivatives on the two letters: physical triangle $=$ holomorphic triangle $=$ segment formula. With Stage 12 this covers derivative orders 0, 1, 2, 3 at two external legs.

## 6. Proof boundary

- **Proved for all $n$** (given the propositions of the paper it uses: the formula at the scale $L$, the absence of counterterms for composite operators in the holomorphic theory): only fan graphs; flat measure on $R_n$; normalization $\kappa^n$.
- **Letter structure $B_n$ with coefficient $+1$:** exact contraction for $n\le3$ on all words and all positions, $n=4$ on 17 words (`fan_wick_n4.log`); nilpotency through $n=5$ (Stage 15). For larger $n$ it rests on the iteration argument of §4, not on a computation.
- **Colour:** implemented for matrix letters in the planar limit. Statement 1 holds for any gauge group, but the non-planar orderings were not implemented.
- **Original theory:** $Q_n^{\rm phys}$ on covariant operators is obtained through the theorem of agreement and the exact map, in an adapted scheme; another scheme conjugates it by $dZ_I$. Direct graphs of the original theory exist at one loop and two external legs (derivative orders $\le3$). No graph of the original theory with three or more external legs — in particular none with a gauge-field leg coming from a covariant derivative — and none at two loops was evaluated directly.
- Covariant outputs are representatives modulo the image of the classical differential (gaugino equation, $[D_1,D_2]$).
