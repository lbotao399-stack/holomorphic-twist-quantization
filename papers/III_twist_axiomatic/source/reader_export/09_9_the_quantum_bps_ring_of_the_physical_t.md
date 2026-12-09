# 9 The quantum BPS ring of the physical theory

At coincidence $s_n$ meets up to $n + 1$ letters [51, Theorem 8.2, PDF]. At separation $\hat{s}$ acts factorwise (Corollary 8.7).

The line $\gamma$ joining $A$, $B$ defines $A\star B = AB + \hbar\{A, B\}^{(1),\gamma} + \hbar^2\{A, B\}^{(2),\gamma} + \cdots$. It induces products on $\hat{s}$-cohomology and $(\mathrm{BPS}_r, d_r)$ with derivation $d_r$ [29, Theorem 6.4].

The sphere identity [Theorem 9.6, Figure 9.1] is

$$
(A\star B)_R(0)[L] = \int_{S^3_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\,\big(A(x)B(0)\big)_R[L] + \hat{s}_L\int_{B_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\wedge\big(A^{(1)}(x)B(0)\big)^{\mathrm{coll}}_R[L], \tag{9.1}
$$

Here $\omega_{\mathrm{BM}}$ is the Bochner–Martinelli analogue of $\mathrm{d} z/(2\pi\mathrm{i} z)$ [9, §2.3], [10, §2.2], and $A^{(1)}$ the first descendant of $A$.

![**Figure 9.1.** (a) Smear $A(x)B(0)$ over $S^3_r$ with $\Omega\wedge\omega_{\rm BM}$. (b) Annular descent. (c) Collision in (9.1).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-ring-contour.png)

## 9.1 Point operators and the exactness of antiholomorphic translations

Fix standard-gauge $S_{\mathrm{int}}[L]$ quantizing $S(\xi_0)$ [4.4, 4.1]. Source $t\,\delta^{(4)}(y - x)$ inserts $A\in\mathcal{F}$ as $A_R(x)[L]$.

The translation-equivariant twist $\mathcal{T} = \mathcal{T}_{\mathrm{twist},\hbar}$ [4.7] and lift $\iota_\hbar$, $P_\hbar$ of (4.13) satisfy $\mathcal{T}\hat{s} = \hat{s}^{\mathrm{hol}}\mathcal{T}$, $\hat{s}\iota_\hbar = \iota_\hbar\hat{s}^{\mathrm{hol}}$, $\mathcal{T}\iota_\hbar = \operatorname{id}$, $\mathcal{T}P_\hbar = 0$ and

$$
\hat{s}P_\hbar + P_\hbar\hat{s} = \operatorname{id} - \iota_\hbar\mathcal{T} \tag{9.2}
$$

with $\hat{s}^{\mathrm{hol}}$ at matched $\overline{W}(\hbar)$ [Lemma S.9.1].

Use Corollary 8.7 pointwise.

> **Definition 9.1** (Regular joint insertions).

Regularity requires smearing $O_1,\dots,O_k\in\mathcal{F}$ with $f_1(x_1)\cdots f_k(x_k)$ to integrate smooth functional-valued $(O_1(x_1)\cdots O_k(x_k))_R[L]$ on $\mathrm{Conf}_k = \{x_i \neq x_j\}$.

Equation (8.12) holds pointwise on $\mathrm{Conf}_k$.

At $\xi_0{}^a = \delta^a{}_-$, $\{Q_a, \bar{Q}_{\dot{b}}\} = 2(\sigma^\mu)_{a\dot{b}}P_\mu$ makes $\bar{\partial}_{\dot{a}} = \partial/\partial x^{-\dot{a}}$ $Q_-$-exact [12, §2.1].

> **Proposition 9.2** (Quantum descent identity).

(1) Contraction $\iota_{\partial/\partial x^{-\dot{a}}}$ induces $\eta_{\dot{a}}$ on $\mathcal{F}_{\mathrm{hol}}$.

To all orders in $\hbar$, $\hat{s}^{\mathrm{hol}}\eta_{\dot{a}} + \eta_{\dot{a}}\hat{s}^{\mathrm{hol}} = \bar{\partial}_{\dot{a}}$, $\eta_{\dot{a}}\eta_{\dot{b}} + \eta_{\dot{b}}\eta_{\dot{a}} = 0$, $[\partial_\mu, \eta_{\dot{a}}] = 0$.

(2) On $\mathcal{F}[[\hbar]]$ the local $\hat{G}_{\dot{a}} = \iota_\hbar\eta_{\dot{a}}\mathcal{T} + P_\hbar\bar{\partial}_{\dot{a}}$ satisfies

$$
\hat{s}\hat{G}_{\dot{a}} + \hat{G}_{\dot{a}}\hat{s} = \bar{\partial}_{\dot{a}},\qquad
[\partial_\mu, \hat{G}_{\dot{a}}] = 0,\qquad
\mathcal{T}\hat{G}_{\dot{a}} = \eta_{\dot{a}}\mathcal{T}. \tag{9.3}
$$

> *Proof.*

(1) On $\mathscr{E}_{\mathrm{hol}}$, $\iota_c$ is skew for $\int\Omega\wedge(\alpha\wedge\beta)$, commuting with $\bar{\partial}^*$ and the heat kernel.

It kills $\int\Omega\wedge[\mathcal{P}]_{(0,2)}$ since $\mathbb{C}^2$ has no $(0,3)$-forms.

Thus $\eta_{\dot{a}}$ commutes with Wick contraction, the Laplacian and the counterterm-free interaction [3.6].

Apply Cartan’s identity $\bar{\partial}\iota_c + \iota_c\bar{\partial} = \partial/\partial x^{-\dot{a}}$ and insertion injectivity.

(2) The lift gives $[\hat{s},\iota_\hbar\eta_{\dot{a}}\mathcal{T}] = \bar{\partial}_{\dot{a}}\iota_\hbar\mathcal{T}$, $[\hat{s},P_\hbar\bar{\partial}_{\dot{a}}] = (\operatorname{id} - \iota_\hbar\mathcal{T})\bar{\partial}_{\dot{a}}$.

Their sum is $\bar{\partial}_{\dot{a}}$. Finally use $\mathcal{T}\iota_\hbar = \operatorname{id}$ and $\mathcal{T}P_\hbar = 0$.

Equivalently this is the $\{Q_-, \bar{Q}_{\dot{a}}\} = 2P_{-\dot{a}}$ Ward identity [S.9.2].

For $A\in\mathcal{F}[[\hbar]]$ the descendant $(0,\bullet)$-form is $\mathbf{A}(x) = \exp(\mathrm{d} x^{-\dot{a}}\hat{G}_{\dot{a}})A(x) = A^{(0)} + A^{(1)} + A^{(2)}$ with components $A^{(1)} = \mathrm{d} x^{-\dot{a}}\hat{G}_{\dot{a}}A$, $A^{(2)} = -\frac{1}{2}\mathrm{d} x^{-\dot{a}}\wedge\mathrm{d} x^{-\dot{b}}\hat{G}_{\dot{a}}\hat{G}_{\dot{b}}A$ [9, eq. (2.7)].

For $X = \mathrm{d} x^{-\dot{a}}\hat{G}_{\dot{a}}$, $[\hat{s}, X] = -\bar{\partial}$ and $[\bar{\partial}, X] = 0$ yield the $\mathrm{e}^{X}$-conjugated descent equations [S.9.3],

$$
(\hat{s} + \bar{\partial})\mathbf{A} = \exp\big(\mathrm{d} x^{-\dot{a}}\hat{G}_{\dot{a}}\big)(\hat{s}A),\qquad \mathcal{T}\mathbf{A} = \exp\big(\mathrm{d} x^{-\dot{a}}\eta_{\dot{a}}\big)(\mathcal{T}A), \tag{9.4}
$$

For $\hat{s}A = 0$, $\hat{s}A^{(1)} + \bar{\partial} A^{(0)} = 0$, $\hat{s}A^{(2)} + \bar{\partial} A^{(1)} = 0$, $\bar{\partial} A^{(2)} = 0$.

## 9.2 The point-split and the coincident products

The scale-$\infty$ propagator of the auxiliary pair [29, eq. (6.39)] is

$$
\omega_{\mathrm{BM}}(x) = -\frac{x^-{}_{\dot{a}}\,\mathrm{d} x^{-\dot{a}}}{8\pi^2|x|^4},\qquad
\mathrm{d}\big(\Omega\wedge\omega_{\mathrm{BM}}\big) = \delta^{(4)}(x)\,\mathrm{d}^4x,\qquad
\int_{S^3_r}\Omega\wedge\omega_{\mathrm{BM}} = 1, \tag{9.5}
$$

For $\hat{s}$-closed $A$, $B$ and regular joint insertions set $(A\star_rB)[L] = \int_{S^3_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\,(A(x)B(0))_R[L]$.

By $\bar{\partial}_x(A(x)B(0))_R[L] = -\hat{s}_L(A^{(1)}(x)B(0))_R[L]$ and Stokes, $(A\star_rB)[L]$ is $\hat{s}_L$-closed, and $\hat{s}_L$-exact for $\hat{s}$-exact $A$ or $B$. Its radial variation is [S.9.5]

$$
(A\star_{r_1}B)[L] - (A\star_{r_0}B)[L] = -\hat{s}_L\int_{r_0\le|x|\le r_1}\Omega\wedge\omega_{\mathrm{BM}}(x)\wedge\big(A^{(1)}(x)B(0)\big)_R[L]. \tag{9.6}
$$

The separated class extends across coincidence [10, §2.2]. On $AB$ the Leibniz defect of $\hat{s}$ is

$$
\hat{s}(AB) - (\hat{s}A)B - (-1)^{|A|}A\,\hat{s}B = \Phi_2(A,B) = \sum_{\substack{n\ge1\\\mathrm{loop\ orders}}}\hbar^n\,\Phi^{(n)}_2(A,B), \tag{9.7}
$$

Here $\Phi^{(n)}_2$ meets both factors and at most $n + 1$ letters, with two-site biderivation $\Phi^{(1)}_2$ [2.11].

Link $A$ to $B$ by Dolbeault pair $a_{\mathrm{aux}}, b_{\mathrm{aux}}$ of degrees $0$, $1$ [22, §§4.3, 4.5]. Use action $\int\Omega\wedge a_{\mathrm{aux}}\bar{\partial} b_{\mathrm{aux}}$, pairing $\{\int\Omega\wedge f\,a_{\mathrm{aux}}, b^{(0)}_{\mathrm{aux}}(y)\} = f(y)$, superfield $\mathbf{a}_{\mathrm{aux}}$ and projection $[\,\cdot\,]_{\mathrm{aux}=0}$.

The classical $s_{\mathrm{aux}}$ gives $\hat{s}_{\mathrm{tot}} = \hat{s}\otimes\operatorname{id} + \operatorname{id}\otimes s_{\mathrm{aux}}$. At $L' = \infty$, $b^{(0)}_{\mathrm{aux}}(0)$ pairs with $a^{(1)}_{\mathrm{aux}}(x)$ by $\omega_{\mathrm{BM}}(x)$. The heat kernel vanishes [S.9.6].

The integrated descendant

$$
\mathcal{J}_A = \int_{\mathbb{C}^2}\Omega\wedge\big[\mathbf{A}\,\mathbf{a}_{\mathrm{aux}}\big]_{(0,2)} = \int_{\mathbb{C}^2}\Omega\wedge\Big(A^{(0)}a^{(2)}_{\mathrm{aux}} + A^{(1)}\wedge a^{(1)}_{\mathrm{aux}} + A^{(2)}a^{(0)}_{\mathrm{aux}}\Big) \tag{9.8}
$$

> has the parity of $A$, is linear in $A$ and satisfies $\hat{s}_{\mathrm{tot}}\mathcal{J}_A = \mathcal{J}_{\hat{s}A}$, $\mathcal{J}_1 = \int\Omega\wedge a^{(2)}_{\mathrm{aux}}$ [S.9.7]. Use (8.13).

$$
\hat{s}\,\delta_{\mathcal{J}}\hat{s} + (-1)^{|\mathcal{J}|}\delta_{\mathcal{J}}\hat{s}\,\hat{s} = \delta_{\hat{s}\mathcal{J}}\hat{s} \tag{8.13}
$$

Over $\mathbb{C}[t, t']/(t^2, tt', t'^2)$ with $|t| = |A|$, $\mathrm{d} t' = (-1)^{|A|+1}t$ the differential of $S_{\mathrm{int}}[L] + t\,\mathcal{J}_{A,R}[L] + t'\,\mathcal{J}_{\hat{s}A,R}[L]$ [S.9.8, 8.1] is $\hat{s}_{\mathrm{tot}} + t\,\delta_A\hat{s} + t'\,\delta_{\hat{s}A}\hat{s}$. Local $\delta_A\hat{s} = (-1)^{|A|}\{\mathcal{J}_A,-\}_{S_{\mathrm{int}}}$ is $A$-linear, of parity $|A| + 1$, with tree part $\{\mathcal{J}_A, -\}$ and loops $\delta_As_n$. At $L$ let $\mathcal{Y}_A[L]$ denote the $t$-coefficient of $Y$.

$$
\hat{s}_{\mathrm{tot}}\,\delta_A\hat{s} + (-1)^{|A|}\,\delta_A\hat{s}\,\hat{s}_{\mathrm{tot}} = \delta_{\hat{s}A}\hat{s},\qquad
(\delta_A\hat{s}\,Y)_R = (-1)^{|A|}\hat{s}_L\mathcal{Y}_A + \{\mathcal{J}_{A,R}, Y_R\}_{L} - \mathcal{Y}_{\hat{s}Y}\ \ (\hat{s}A = 0). \tag{9.9}
$$

Auxiliary contraction gives the marked product [29, eq. (6.11)], [22, eq. (4.18)].

> **Definition 9.3** (Marked product).

In $A\star B = [\delta_A\hat{s}(b^{(0)}_{\mathrm{aux}}B)]_{\mathrm{aux}=0} = (-1)^{|A|}[\{\mathcal{J}_A, b^{(0)}_{\mathrm{aux}}B\}_{S_{\mathrm{int}}}]_{\mathrm{aux}=0}$ and $\{A, B\}^{(n),\gamma} = [\delta_As_n(b^{(0)}_{\mathrm{aux}}B)]_{\mathrm{aux}=0}$ the $n$-loop graphs join $A$ at $x$ to $B$ at $0$ by $\gamma$.

> **Theorem 9.4** (The marked product).

(1) The local bilinear $A\star B$ has parity $|A| + |B|$ and $\{A, B\}^{(0),\gamma} = AB$.

(2) For $A, B \in \mathcal{F}[[\hbar]]$,

$$
\hat{s}(A\star B) = (\hat{s}A)\star B + (-1)^{|A|}A\star(\hat{s}B). \tag{9.10}
$$

(3) $1\star B = B = B\star 1$.

(4) For $s$-closed $A, B$, $s\{A, B\}^{(1),\gamma} = -\Phi^{(1)}_2(A, B)$.

(5) Finite order-$t$ counterterms or shifts $\hat{G}_{\dot{a}} \mapsto \hat{G}_{\dot{a}} + \hat{s}H_{\dot{a}} - H_{\dot{a}}\hat{s}$ (even $H_{\dot{a}}$ commuting with $\partial_\mu$) change $\star$ by $[\hat{s}, h](A, B) = \hat{s}h(A,B) + h(\hat{s}A, B) + (-1)^{|A|}h(A, \hat{s}B)$ for odd local $h$.

> *Proof.*

(1) The unique tree pairing of $a^{(2)}_{\mathrm{aux}}$ with $b^{(0)}_{\mathrm{aux}}$ gives $A(0)B(0)$.

(2) For $Y = b^{(0)}_{\mathrm{aux}}B$, $\hat{s}_{\mathrm{tot}}Y = -b^{(0)}_{\mathrm{aux}}\hat{s}B$. Projecting (9.9) on $Y$ gives (9.10).

$$
\hat{s}_{\mathrm{tot}}\,\delta_A\hat{s} + (-1)^{|A|}\,\delta_A\hat{s}\,\hat{s}_{\mathrm{tot}} = \delta_{\hat{s}A}\hat{s},\qquad
(\delta_A\hat{s}\,Y)_R = (-1)^{|A|}\hat{s}_L\mathcal{Y}_A + \{\mathcal{J}_{A,R}, Y_R\}_{L} - \mathcal{Y}_{\hat{s}Y}\ \ (\hat{s}A = 0). \tag{9.9}
$$

$$
\hat{s}(A\star B) = (\hat{s}A)\star B + (-1)^{|A|}A\star(\hat{s}B). \tag{9.10}
$$

(4) Compare (9.10) and (9.7) at $\hbar$.

(3),(5) use the $L' = \infty$ insertion identity and conjugation of $\mathrm{d} + \hat{s}^{(t)}$ [4.13, S.9.6].

The triangle through $v$ in $S_{\mathrm{int}}$ and the bubble cancel the cross contraction (Figure 9.2) [29, eq. (6.17)],

$$
A\star B = AB + \hbar\{A,B\}^{(1),\gamma} + \mathcal{O}(\hbar^2),\qquad s\{A,B\}^{(1),\gamma} = -\Phi^{(1)}_2(A,B)\quad(sA = sB = 0). \tag{9.11}
$$

![**Figure 9.2.** (a) Auxiliary propagator $\omega_{\rm BM}$. (b,c) Sum the triangle and bubble cuts. (d) Their classical variation cancels the $A,B$ cross contraction in (9.11).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-ring-marked.png)

> **Figure 9.2(a). Tree-level auxiliary contraction.**

$$
\{A,B\}^{(0),\gamma}=A(0)B(0)\int_{S^3_r}\Omega\wedge\omega_{\rm BM}=A(0)B(0).
$$

> **Figure 9.2(b). Marked triangle on the pair in Example 9.9.**

For $A=\operatorname{tr}(\bar\phi\bar\phi)$, $K=\operatorname{tr}(\bar\phi\hat\psi_+)$ and $W=\overline W=0$, the two matter legs reach $\mathfrak c\gamma\beta$. Its free ghost carries the derivative in (9.15).

$$
\begin{aligned}
\frac{\mathrm i\sqrt2\,g}{16\pi^2}C^Y{}_{EX}\pi_\infty(\bar\lambda_{\dot a}{}^E)\pi_\infty((\nabla_+{}^{\dot a}\bar\phi)^X)\pi_\infty(\bar\phi_Y)\\
\quad=-\frac{\mathrm i\sqrt2\,g}{32\pi^2}C^Y{}_{EX}(\partial_{+\dot a}\mathfrak c^E)(\partial_+{}^{\dot a}\gamma^X)\gamma_Y.
\end{aligned}
$$

> **Figure 9.2(c). Marked bubble on the same pair.**

Two matter propagators from $\gamma\gamma$ would need two $\beta$ slots at $\gamma\beta$. The marked bubble therefore vanishes.

$$
\partial_{\beta^I}\partial_{\beta^J}(\gamma_X\beta^X)=0.
$$

> **Figure 9.2(d). Cross contraction of the two traces.**

The two $\bar\phi$ slots in $A$ give identical contractions with $\hat\psi_+$ in $K$, producing the factor $2$ in (9.14).

$$
\begin{aligned}
\frac{2\,\mathrm i\sqrt2\,g^2}{16\pi^2}\kappa_{YZ}C^Y{}_{EX}C^Z{}_{FW}\bar\lambda_{\dot a}{}^E\bar\lambda^{\dot a F}\bar\phi^X\bar\phi^W\\
\qquad=\Phi^{(1)}_2(A,K)=-s\{A,K\}^{(1),\gamma}.
\end{aligned}
$$

At $W=\overline W=0$ the $\bar\phi,\bar\phi$ pair vanishes, yielding $d_1[AK]=[A]d_1[K]$.

> **Corollary 9.5** (The one-loop differential is a derivation of the classical BPS ring).

$d_1$ is a graded derivation on $\mathrm{BPS}_1 = H^\bullet(\mathcal{F}, s)$. For $s$-closed $A, B$, $\Phi^{(1)}_2(A, B) = -s\{A, B\}^{(1),\gamma}$ exhibits (2.8) as $s$-exact.

$$
\langle\mathcal{X}, \mathcal{Y}\rangle_1 := s_1(\mathcal{X}\mathcal{Y}) - (s_1\mathcal{X})\,\mathcal{Y} - (-1)^{|\mathcal{X}|}\,\mathcal{X}\,(s_1\mathcal{Y}). \tag{2.8}
$$

In words with non-$s$-closed letters, $d_1$ uses the open-colour bracket [2.10, 2.11].

> *Proof.*

By Theorem 9.4(4), $d_1([A][B]) - (d_1[A])[B] - (-1)^{|A|}[A]\,d_1[B] = [\Phi^{(1)}_2(A, B)] = -[s\{A, B\}^{(1),\gamma}] = 0$.

> **Theorem 9.6** (Point-split equals corrected coincident product).

Assume regular joint insertions, $\hat{s}$-closed $A, B$ and $L, r > 0$.

By (9.1),

$$
(A\star B)_R(0)[L] = \int_{S^3_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\,\big(A(x)B(0)\big)_R[L] + \hat{s}_L\int_{B_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\wedge\big(A^{(1)}(x)B(0)\big)^{\mathrm{coll}}_R[L], \tag{9.1}
$$

$$
(A\star B)_R(0)[L] = (A\star_rB)[L] + \hat{s}_L\mathcal{Y}_r[L],\qquad \mathcal{Y}_r[L] = \int_{B_r}\Omega\wedge\omega_{\mathrm{BM}}(x)\wedge\big(A^{(1)}(x)B(0)\big)^{\mathrm{coll}}_R[L].
$$

At $x = 0$, $(\,\cdot\,)^{\mathrm{coll}}_R$ includes the order-$t$ counterterms of the deformed family.

Inserting $A\star B$ represents the $r$-independent class modulo $\hat{s}_L$-exact terms. Outside $B_r$ its primitive has scale-$L$ Gaussian tails.

> *Proof.*

For $Y = b^{(0)}_{\mathrm{aux}}(0)B(0)$, $\hat{s}_{\mathrm{tot}}Y = 0$ and the insertion identity gives $(\delta_A\hat{s}\,Y)_R = (-1)^{|A|}\hat{s}_L\mathcal{Y}_A + \{\mathcal{J}_{A,R}, Y_R\}_{L}$.

Since $K^{\mathrm{aux}}_\infty = 0$ the bracket drops. The kernel $\omega_{\mathrm{BM}}(x)$ selects $A^{(1)}\wedge a^{(1)}_{\mathrm{aux}}$, giving $(A\star B)_R(0)[L] = c'_A\hat{s}_L\mathcal{Y}_\infty[L]$ over $\mathbb{C}^2$.

Stokes on $|x|\ge r$ gives $\hat{s}_L(\mathcal{Y}_\infty - \mathcal{Y}_r) = (A\star_rB)[L]$. At tree level $c'_A = 1$.

Proof in §S.9.7.

## 9.3 Ring axioms and the comparison with the twist

Independent auxiliary pairs for $A$ and $D$ give both orders $A\star(D\star B)$, $D\star(A\star B)$ at $B$. Parallel kernels wedge to zero at $B$ [29, eq. (6.25)]. For closed $A, D, B$ the ternary identity gives $A\star(D\star B) - (-1)^{|A||D|}D\star(A\star B) = \hat{s}H(A, D, B)$ with local $H$ [29, eq. (6.23), S.9.11].

> **Theorem 9.7** (The quantum BPS ring of the physical theory).

(1) On $H^\bullet(\mathcal{F}[[\hbar]], \hat{s})$, $[A]\cdot[B] = [A\star B]$ is associative and graded-commutative, with unit $[1]$.

(2) For $r \ge 1$, $\star$ induces $[a]\cdot[b] = [ab]$ on $\mathrm{BPS}_r$, associative, graded-commutative and unital. $d_r$ obeys $d_r([a][b]) = (d_r[a])[b] + (-1)^{|a|}[a]\,d_r[b]$, and $\mathrm{BPS}_{r+1} = H(\mathrm{BPS}_r, d_r)$ as algebras.

(3) Theorem 9.4(5) gives choice independence. In [2.6, 4.14] the tree parts are multiplicative.

> *Proof.*

(1) By (9.10), $\star$ preserves closed pairs and $(A + \hat{s}X)\star(B + \hat{s}Y) - A\star B = \hat{s}(X\star B + (-1)^{|A|}A\star Y + X\star\hat{s}Y)$ [29, eq. (6.14)]. The common-root identity at $B = 1$ gives commutativity, then associativity.

$$
\hat{s}(A\star B) = (\hat{s}A)\star B + (-1)^{|A|}A\star(\hat{s}B). \tag{9.10}
$$

(2) For $r$-cycles satisfying $\hat{s}\tilde{a} = \hbar^ry + \cdots$, $\hat{s}\tilde{b} = \hbar^rz + \cdots$, apply (9.10) to obtain $\hat{s}(\tilde{a}\star\tilde{b}) = \hbar^r(yb + (-1)^{|a|}az) + \cdots$. For a boundary $\hat{s}w = \hbar^ka + \cdots$ yields $\hat{s}(w\star\tilde{b}) = \hbar^kab + \cdots$.

(3) The variation of $\star$ is $[\hat{s}, h]$.

Proof in §S.9.9.

The point-split axioms hold modulo $\hat{s}_L$-exact terms [Theorem 9.6].

The deformed twist $\mathcal{T} + t\,\mathcal{T}'_A + t'\mathcal{T}'_{\hat{s}A}$ has local $\mathcal{T}'_A$ of parity $|A|$ [S.9.12], target product $\star_{\mathrm{hol}}$ [29, eq. (6.11)] and triangle $\{a,b\}^{(1),\gamma}_{\mathrm{hol}}$ [29, eq. (6.31)].

> **Theorem 9.8** (The twist is a ring isomorphism).

Write $\mathcal{T}^\star(A, B) = (-1)^{|A|}[\mathcal{T}'_A(b^{(0)}_{\mathrm{aux}}B)]_{\mathrm{aux}=0}$.

(1) For $A, B\in\mathcal{F}[[\hbar]]$,

$$
\mathcal{T}(A\star B) - \mathcal{T}A\star_{\mathrm{hol}}\mathcal{T}B = \hat{s}^{\mathrm{hol}}\mathcal{T}^\star(A, B) + \mathcal{T}^\star(\hat{s}A, B) + (-1)^{|A|}\mathcal{T}^\star(A, \hat{s}B), \tag{9.12}
$$

equal to $\hat{s}^{\mathrm{hol}}\mathcal{T}^\star(A,B)$ for $\hat{s}$-closed $A, B$.

(2) At matched coupling $\mathcal{T}$ gives the graded-algebra isomorphisms $H^\bullet(\mathcal{F}[[\hbar]], \hat{s}) \cong H^\bullet(\mathcal{F}_{\mathrm{hol}}[[\hbar]], \hat{s}^{\mathrm{hol}}(\overline{W}(\hbar)))$, $(\mathrm{BPS}_r, \cdot) \cong (\mathrm{BPS}^{\mathrm{hol}}_r(\overline{W}(\hbar)), \cdot)$ intertwining $d_r$ and $d_r^{\mathrm{hol}}$ [29, Theorem 6.4].

> *Proof.*

(1) Twisting intertwines $\mathrm{d} + \hat{s}^{(t)}$ and $\mathrm{d} + \hat{s}^{\mathrm{hol},(t)}$. At order $t$ on $Y = b^{(0)}_{\mathrm{aux}}B$, $\mathcal{T}Y = b^{(0)}_{\mathrm{aux}}\mathcal{T}B$ and $\hat{s}_{\mathrm{tot}}Y = -b^{(0)}_{\mathrm{aux}}\hat{s}B$ give (9.12) after projecting off auxiliary fields.

$$
\mathcal{T}(A\star B) - \mathcal{T}A\star_{\mathrm{hol}}\mathcal{T}B = \hat{s}^{\mathrm{hol}}\mathcal{T}^\star(A, B) + \mathcal{T}^\star(\hat{s}A, B) + (-1)^{|A|}\mathcal{T}^\star(A, \hat{s}B), \tag{9.12}
$$

(2) Apply (1), [4.7(1)] and multiplicativity of $\pi_\infty$.

Page products are classical, loop dependence in $d_r$ [12, S.9.11].

## 9.4 One loop: the marked triangle and the Konishi product rule

At order $\hbar$ in (9.12), $\pi_\infty\Phi^{(1)}_2(A, B)$ is $s_{\mathrm{hol}}$-exact for $s$-closed $A$, $B$. Its primitive is $-\{\pi_\infty A, \pi_\infty B\}^{(1),\gamma}_{\mathrm{hol}}$ up to $K_{\mathcal{T}^{(1)}}(A,B) = \mathcal{T}^{(1)}_{\mathrm{twist}}(AB) - \mathcal{T}^{(1)}_{\mathrm{twist}}(A)\,\pi_\infty B - \pi_\infty A\,\mathcal{T}^{(1)}_{\mathrm{twist}}(B)$ [S.9.15, 2.10].

> **Example 9.9** (Benchmark: the Konishi anomaly of a double-trace product).

In $\mathcal{N}=1$ Yang–Mills with one adjoint chiral, $W = \overline{W} = 0$ and metric $\kappa^{XY}$, choose $A = \kappa^{XY}\bar{\phi}_X\bar{\phi}_Y = \operatorname{tr}(\bar{\phi}\bar{\phi})$ and the $Q_+$-descendant $K = \bar{\phi}_X\hat{\psi}_+{}^X = \operatorname{tr}(\bar{\phi}\hat{\psi}_+)$. Both are $s$-closed, with $\pi_\infty K = \mathrm{i}\sqrt{2}\,\gamma_X\beta^X$ [(3.16)].

(i) $\pi_\infty A = \operatorname{tr}(\gamma\gamma)$ lacks $\beta$ and $\mathfrak{b}$, giving $d_r[A] = 0$ for all $r$ [29, Corollary 4.12]. (ii) $d_1[K] = \frac{\mathrm{i}\sqrt{2}g^2}{16\pi^2}T(\mathrm{adj})\,[\kappa_{CD}\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}D}]$ [2.12]. (iii) In $\mathrm{BPS}_1$, $\Phi^{(1)}_2(A, K) = -s\{A, K\}^{(1),\gamma}$ gives $d_1[AK] = [A]\,d_1[K]$ independently of gauge, regulator and counterterms.

$$
\pi_\infty\Phi^{(1)}_2(A, K) + s_{\mathrm{hol}}\{\pi_\infty A, \pi_\infty K\}^{(1),\gamma}_{\mathrm{hol}} = s_{\mathrm{hol}} K_{\mathcal{T}^{(1)}}(A, K), \tag{9.13}
$$

The sole marked triangle uses vertex $\mathfrak{c}\gamma\beta$, ghost $\mathfrak{c}$ and lift $\pi_\infty\bar{\lambda}_{\dot{a}} = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$.

In standard and split gauges, (i)–(iii) hold for $s_1$ on $\mathfrak{su}_2$, $\mathfrak{su}_3$ [computation], giving $s_1A = 0$. Contracting $\bar{\phi}$ in $A$ with $\hat{\psi}_+$ in $K$ gives no pole and no cohomological $\log\frac{3}{2}$.

$$
\Phi^{(1)}_2(A,K) = \frac{2\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\,\kappa_{YZ}\,C^Y{}_{EX}C^Z{}_{FW}\,\bar{\lambda}_{\dot{a}}{}^E\bar{\lambda}^{\dot{a}F}\bar{\phi}^X\bar{\phi}^W , \tag{9.14}
$$

symmetric in $(E,F)$ and $s$-exact on this sector’s three-letter single traces. Modulo $s$-cocycles a primitive is

$$
\{A,K\}^{(1),\gamma} = +\frac{\mathrm{i}\sqrt{2}\,g}{16\pi^2}\,C^Y{}_{EX}\,\bar{\lambda}_{\dot{a}}{}^E(\nabla_+{}^{\dot{a}}\bar{\phi})^X\bar{\phi}_Y,\qquad
\pi_\infty\{A,K\}^{(1),\gamma} = -\frac{\mathrm{i}\sqrt{2}\,g}{32\pi^2}\,C^Y{}_{EX}\,(\partial_{+\dot{a}}\mathfrak{c}^E)(\partial_+{}^{\dot{a}}\gamma^X)\gamma_Y, \tag{9.15}
$$

This gives the signed triangle [29, eq. (6.31)]. Absent one-loop twist graphs joining $A$ and $K$, the transport class in (9.13) vanishes [S.9.13, other pairs].

$$
\pi_\infty\Phi^{(1)}_2(A, K) + s_{\mathrm{hol}}\{\pi_\infty A, \pi_\infty K\}^{(1),\gamma}_{\mathrm{hol}} = s_{\mathrm{hol}} K_{\mathcal{T}^{(1)}}(A, K), \tag{9.13}
$$
