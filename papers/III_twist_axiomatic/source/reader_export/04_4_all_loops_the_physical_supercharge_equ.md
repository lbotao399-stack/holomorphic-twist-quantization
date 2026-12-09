# 4 All loops: the physical supercharge equals the holomorphic supercharge

In gauges $Q^{\mathrm{GF}}_{\mathrm{std}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}}$ compare $\hat{s}$ (Proposition 2.4), pages $(\mathrm{BPS}_r, d_r)$ (Definition 2.5) and the Noether charge $Q_\hbar$. With QME-compatible counterterms, $Q_n$ agrees at matched couplings with its holomorphic counterpart [51, §6].

$$
\hat{s} = s + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n s_n,\qquad
Q_\hbar = \sum_{\substack{n\ge 0\\\mathrm{loop\ orders}}}\hbar^n Q_n . \tag{4.1}
$$

An exact counterterm $\hbar^n\delta S_n$ with $\delta S_n = sF_n$ redefines fields and antifields. Others shift couplings. Operator counterterm $\mathcal{O} \mapsto \mathcal{O} + \hbar^n\mathcal{O}_n$ conjugates $\hat{s}$, changing $s_n\mathcal{O}$ by $s\mathcal{O}_n - (s\mathcal{O})_n$, where $(A)_n$ renormalizes $A$ [51, eq. 2.9].

For $\overline{W}$, $\mathcal{T}_{\mathrm{twist}}$ matches the counterterm-free holomorphic quantization at $\overline{W}(\hbar) = \overline{W} + \hbar\overline{W}_1 + \hbar^2\overline{W}_2 + \cdots$ up to homotopy [§3, 4.6(2)].

Sections 4.1–4.3 construct $\mathcal{T}_{\mathrm{twist}}$ and $Q_\hbar$ [§4.3.1]. Sections 4.4–4.6 compute finite-counterterm [§4.5] and scale $\mu \mapsto \lambda\mu$ dependence of $\overline{W}(\hbar)$.

## 4.1 Existence of the physical quantization and restriction to the twisting supercharge

The twist acts on $S(\xi_0)$ quantizations (Definition 3.1) in gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$.

The $\mathcal{N}=1$ constant ghosts couple to antifields. Their algebra $\mathbb{A}_{\mathrm{sp}}$ has commuting $(\xi^a, \bar{\xi}^{\dot{a}})$ of dimension $-\frac{1}{2}$ and anticommuting $(a^\mu, \omega^{\mu\nu})$ of dimensions $-1, 0$, all of ghost number one.

For blocks $S_L^{\mu\nu}, S_R^{\mu\nu}$ of $S^{\mu\nu}$ (Appendix A), the Chevalley–Eilenberg differential [30, 5] is

$$
\begin{aligned}
\mathrm{d}_{\mathbb{A}}\omega^{\mu\nu} &= -\omega^\mu{}_\rho\,\omega^{\rho\nu},&\qquad
\mathrm{d}_{\mathbb{A}} a^\mu &= -\omega^\mu{}_\nu\,a^\nu + 2\mathrm{i}\,\xi^a(\sigma^\mu)_{a\dot{b}}\,\bar{\xi}^{\dot{b}},\\
\mathrm{d}_{\mathbb{A}}\xi^a &= +\tfrac{\mathrm{i}}{2}\omega_{\mu\nu}\,\xi^b(S_L^{\mu\nu})_b{}^a,&\qquad
\mathrm{d}_{\mathbb{A}}\bar{\xi}^{\dot{a}} &= -\tfrac{\mathrm{i}}{2}\omega_{\mu\nu}\,(S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}}\,\bar{\xi}^{\dot{b}},
\end{aligned} \tag{4.2}
$$

with $2\mathrm{i}\,\xi\sigma^\mu\bar{\xi}$ from $\{Q_a, \bar{Q}_{\dot{b}}\} = 2(\sigma^\mu)_{a\dot{b}}P_\mu$ and no $\xi\xi$ since $\{Q_a, Q_b\} = 0$.

The action $S_{\mathrm{ext}} = S_{\mathrm{free}} + S_{\mathrm{int,ext}}$ combines free $S_{\mathrm{free}}$, Poincaré and $\bar{\xi}^{\dot{a}}\bar{Q}_{\dot{a}}$ antifield terms, and closure term $\int\mathrm{d}^4x\,(2\mathrm{i}\,\xi\sigma^\rho\bar{\xi}\,V_\rho{}^A)\mathfrak{c}^\ddagger_A$. Then $Q_{\mathrm{BV}}$ extends to square-zero $s_{\mathrm{ext}} := Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}} + \{S_{\mathrm{int,ext}}, -\}$.

In Lorenz–Feynman gauge $Q^{\mathrm{GF}}_{\mathrm{LF}}$ the vertex bound $\Delta_{\mathrm{can}}(\mathcal{L}_v) \le 4$ holds. The superficial degree of a connected graph $\Gamma$ is

$$
4 - \sum_{\substack{\ell \in \mathrm{Ext}(\Gamma)\\\mathrm{external\ factors}}}\Delta_{\mathrm{can}}(\ell) + \sum_{\substack{v \in V(\Gamma)\\\mathrm{graph\ vertices}}}\big(\Delta_{\mathrm{can}}(\mathcal{L}_v) - 4\big) \;\le\; 4 - \sum_{\substack{\ell \in \mathrm{Ext}(\Gamma)\\\mathrm{external\ factors}}}\Delta_{\mathrm{can}}(\ell), \tag{4.3}
$$

At fixed ghost number, counterterms span a finite-dimensional space.

On $\mathcal{R}$ the Abelian generators $e_a$ of $\mathfrak{g} = \mathfrak{g}_{\mathrm{ss}}\oplus\mathfrak{a}$ act by $(t_a)^I{}_J = q_{a,I}\delta^I{}_J$ with kernel $\mathfrak{a}_0 \subset \mathfrak{a}$.

> **Theorem 4.1** (Existence with full $\mathcal{N}=1$ super-Poincaré symmetry).

Take compact reductive $\mathfrak{g} = \mathfrak{g}_{\mathrm{ss}}\oplus\mathfrak{a}$ with kinetic matrix $K$, FI parameter $\zeta \in \mathfrak{a}^*$, finite-dimensional $\mathcal{R}$ and potentials $W \in (\operatorname{Sym}^{\le 3}\mathcal{R}^*)^\mathfrak{g}$, $\overline{W} \in (\operatorname{Sym}^{\le 3}\mathcal{R})^\mathfrak{g}$ on flat $\mathbb{R}^4$ (cubic at $\mathfrak{a} \neq 0$). Require the cubic trace to vanish throughout $\mathfrak{g}$.

$$
\kappa^{\mathcal{R}}_{(ABC)} := \frac{1}{2}\operatorname{tr}_{\mathcal{R}}\!\big(T_A\{T_B, T_C\}\big) = \sum_{\substack{s \in \{1,\dots,M\}\\\mathrm{matter\ multiplets}}} \frac{1}{2}\operatorname{tr}_{\mathcal{R}_s}\!\Big(T^{(s)}_A\{T^{(s)}_B, T^{(s)}_C\}\Big) = 0\qquad\text{for all } A, B, C \in \mathfrak{g} . \tag{4.4}
$$

For Abelian $a, b, c$ and $A, B, C$ in $\mathfrak{g}_{\mathrm{ss}}$, these are $\mathfrak{g}_{\mathrm{ss}}$ cubic, Abelian cubic (including $\mathrm{U}(1)_a\mathrm{U}(1)_b^2$), and mixed $\mathrm{U}(1)$–$\mathfrak{g}_{\mathrm{ss}}^2$ anomalies,

$$
\operatorname{tr}_\mathcal{R}\big(t_{(A}t_Bt_{C)}\big) = 0,\qquad
\sum_{\substack{I\\\mathrm{weights}}}q_{a,I}\,q_{b,I}\,q_{c,I} = 0,\qquad
\operatorname{tr}_\mathcal{R}\big(t_a\,t_Bt_C\big) = 0, \tag{4.5}
$$

Here $\operatorname{tr}_\mathcal{R}(t_at_bt_C) = 0$ since $t_at_b$ is scalar and $t_C$ traceless on each $\mathfrak{g}_{\mathrm{ss}}$-irreducible summand.

Then $S_{\mathrm{ext}}$ admits a formal all-order quantization $\{S_{\mathrm{int}}[L]\}_{L>0}$ polynomial in $\mathbb{A}_{\mathrm{sp}}$ satisfying

$$
(Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}})S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = 0\qquad\forall\,L > 0, \tag{4.6}
$$

with local counterterms of canonical dimension at most 4.

Freedom at each order comprises shifts of $(g_{\mathrm{ss}}, K, \zeta, W, \overline{W})$, anomaly-kernel Abelian charge deformations preserving $W$, $\overline{W}$, free-factor $\mathfrak{a}_0$ cubic couplings and field–antifield redefinitions.

A singular one-loop Fayet–Iliopoulos term, allowed by the all-order QME, occurs iff some $a$ satisfies $\operatorname{tr}_\mathcal{R}(t_a) \neq 0$.

> *Proof.*

*Step 1.*

Apply 2.3(1) at each ghost coefficient. By (4.3) counterterms have dimension at most four.

$$
4 - \sum_{\substack{\ell \in \mathrm{Ext}(\Gamma)\\\mathrm{external\ factors}}}\Delta_{\mathrm{can}}(\ell) + \sum_{\substack{v \in V(\Gamma)\\\mathrm{graph\ vertices}}}\big(\Delta_{\mathrm{can}}(\mathcal{L}_v) - 4\big) \;\le\; 4 - \sum_{\substack{\ell \in \mathrm{Ext}(\Gamma)\\\mathrm{external\ factors}}}\Delta_{\mathrm{can}}(\ell), \tag{4.3}
$$

*Step 2.*

Assume (4.6) through $\hbar^n$. Its left side $\mathcal{E}[L] = \hbar^{n+1}O_{n+1}[L] + \cdots$ satisfies $D_L\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar} = -\hbar^{-1}\mathcal{E}[L]\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar}$ for $D_L = Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}} - \hbar\Delta_L$. Then $D_L^2 = 0 = \mathcal{E}[L]^2$ imply

$$
\big(Q_{\mathrm{BV}} + \mathrm{d}_{\mathbb{A}} + \{S_{\mathrm{int}}[L], -\}_L - \hbar\Delta_L\big)\mathcal{E}[L] = 0
\quad\Longrightarrow\quad s_{\mathrm{ext}}O_{n+1} = 0\ \ (L \to 0^+).
$$

*Step 3.*

By [5, §§7, 9(a), 10], $O_{n+1}$ consists of $r_d^{(n+1)}\Omega^{\mathrm{anom}}_d$ (symmetric invariant $d_{ABC}$), four Abelian families and $s_{\mathrm{ext}}F_{n+1}$.

*Step 4.*

The triangle for $r_d$ combines $\operatorname{tr}_{\mathfrak{g}_{\mathrm{ad}}}(\operatorname{ad}_x^3) = 0$ and $\operatorname{tr}_{\mathcal{R}}(T(x)^3) = \kappa^{\mathcal{R}}_{(ABC)}x^Ax^Bx^C = 0$. Adler–Bardeen gives $r_d^{(n+1)} = 0$ [30, §5]. Dimension, decoupling of $\mathfrak{a}_0$, $D^a$ and restriction to $\xi^-$ constrain the Abelian families [4.5(2), Remark 4.2].

*Step 5.*

After $S_{\mathrm{int},n+1} \mapsto S_{\mathrm{int},n+1} - F_{n+1}$ cancels $O_{n+1} = s_{\mathrm{ext}}F_{n+1}$, closed ghost-number-zero functionals remain free [30, §3.1], [5, §7].

Zero-momentum $D^a$ meets no $Q^{\mathrm{GF}}(0)$ entry. Its one-loop coefficients in $Q^{\mathrm{GF}}_{\mathrm{std}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}}$ are $\frac{g\,\operatorname{tr}_\mathcal{R}(t_a)}{16\pi^2}(\frac{1}{\varepsilon} - \frac{1}{L})$ and zero, respectively [computation].

> **Abelian auxiliary-field tadpole.**

![The oriented scalar propagator closes $(t_a)^J{}_I$ against $\delta^I{}_J$ at $D^a(0)$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-amp-tadpole.png)

The vertex $gD^a\bar\phi_J(t_a)^J{}_I\phi^I$ has one scalar contraction.

$$
\begin{aligned}
gD^a(0)(t_a)^J{}_I\delta^I{}_J\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,\mathcal D_{\varepsilon,L}(q)&=gD^a(0)\operatorname{tr}_{\mathcal R}(t_a)\int_\varepsilon^L\!\frac{\mathrm d\tau}{16\pi^2\tau^2}\\
&=\frac{gD^a(0)\operatorname{tr}_{\mathcal R}(t_a)}{16\pi^2}\Big(\frac1\varepsilon-\frac1L\Big).
\end{aligned}
$$

The split-gauge contraction vanishes since $P^{\mathrm{split}}_{\phi\bar\phi}=0$.

> Proof (continued).

Proof in §S.3.1.

> **Remark 4.2** (Abelian factors: steps to be completed).

(1) Chiral rescaling turns $D$-terms $\mathfrak{c}^a(\bar{\Phi}m_a\Phi)_D$ into $F$-terms. The $s_{\mathrm{ext}}\mathfrak{c}^a$ completion at higher constant-ghost order remains open. The $\mathfrak{a} \neq 0$ case is conditional.

(2) Mass products may enter $k_{[ab]}\int(-\mathrm{i}\mathfrak{c}^aD^b + \cdots)$. Symmetry of $\operatorname{tr}_\mathcal{R}(t_at_b)$ kills the antisymmetric one-loop coefficient. Higher loops remain open, requiring cubic $W$, $\overline{W}$ for $\mathfrak{a} \neq 0$.

Theorem 4.1 specializes to $\mathcal{N}=4$ super Yang–Mills.

> **Corollary 4.3** (Poincaré-supercharge existence for $\mathcal{N}=4$ super Yang–Mills).

At $\mathcal{N}=4$ couplings $\mathcal{R} = \mathbb{C}^3 \otimes \mathfrak{g}_{\mathrm{ad}}$, $W = +\frac{g}{6}\varepsilon_{ijk}\kappa_{AE}C^E{}_{BC}\Phi^{iA}\Phi^{jB}\Phi^{kC}$, $\overline{W} = W^\dagger$, all compact reductive $\mathfrak{g}$ admit all-order quantization preserving the full Poincaré supersymmetry of $\mathfrak{psu}(2,2|4)$ [3, 2].[1]

[1] At $r_i = \frac{2}{3}$ the mixed $R$–gauge–gauge trace $(1 + 3(\frac{2}{3}-1))\operatorname{tr}_{\mathfrak{g}_{\mathrm{ad}}}(t_A t_B)$ and the $\mathfrak{su}(3)$–gauge–gauge trace vanish [25, §2.1].

> *Proof.*

Since $\operatorname{tr}_\mathcal{R}(T(x)^3) = \pm3\mathrm{i}\,\operatorname{tr}_{\mathfrak{g}_{\mathrm{ad}}}(\operatorname{ad}_x^3) = 0$, the centre is trivial on adjoints ($\mathfrak{a}_0 = \mathfrak{a}$, $\operatorname{tr}_\mathcal{R}(t_a) = 0$), and invariance of $C_{ABC}$ implies that of $W$, Theorem 4.1 applies. The $\mathrm{SU}(4)_R$ rotations are unobstructed [3, §§3.1–3.2, 2, §3.2].

Retain the ghost $\xi^-$ of $Q_-$ at $\xi_0{}^a = \delta^a{}_-$ and transport to standard gauge.

> **Proposition 4.4** (Restriction of rigid ghosts commutes with renormalization).

Transport [4.1] along $Q^{\mathrm{GF}}_{\mathrm{cov}}(\textcolor{#a3271f}{\sigma})$, $\textcolor{#a3271f}{\sigma} \in [0,1]$ [§3] to gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$.

Setting $\xi^{+} = \bar{\xi}^{\dot{a}} = a^\mu = \omega^{\mu\nu} = 0$ leaves only $\xi^-$ and kills $\mathrm{d}_{\mathbb{A}}$.

Restriction commutes with Wick contraction, counterterm subtraction, $\Delta_L$ and source couplings.

At fixed external arity, evaluating the polynomial in $\xi^-$ at $\xi^- = 1$ quantizes $S(\xi_0)$.

> *Proof.*

By (4.2) and $\{Q_-, Q_-\} = 0$ the $(\xi^{+}, \bar{\xi}^{\dot{a}}, a^\mu, \omega^{\mu\nu})$ ideal is $\mathrm{d}_{\mathbb{A}}$-stable with zero-differential quotient $\mathbb{C}[\xi^-]$. BV operations are linear over the constant ghosts.

$$
\begin{aligned}
\mathrm{d}_{\mathbb{A}}\omega^{\mu\nu} &= -\omega^\mu{}_\rho\,\omega^{\rho\nu},&\qquad
\mathrm{d}_{\mathbb{A}} a^\mu &= -\omega^\mu{}_\nu\,a^\nu + 2\mathrm{i}\,\xi^a(\sigma^\mu)_{a\dot{b}}\,\bar{\xi}^{\dot{b}},\\
\mathrm{d}_{\mathbb{A}}\xi^a &= +\tfrac{\mathrm{i}}{2}\omega_{\mu\nu}\,\xi^b(S_L^{\mu\nu})_b{}^a,&\qquad
\mathrm{d}_{\mathbb{A}}\bar{\xi}^{\dot{a}} &= -\tfrac{\mathrm{i}}{2}\omega_{\mu\nu}\,(S_R^{\mu\nu})^{\dot{a}}{}_{\dot{b}}\,\bar{\xi}^{\dot{b}},
\end{aligned} \tag{4.2}
$$

For $k$ ghosts $\xi^-$ and fields $\varphi_1, \dots, \varphi_m$, $\mathrm{gh}(\mathfrak{c}^\ddagger) = -2$ gives the bound $0 = k + \mathrm{gh}(\varphi_1) + \cdots + \mathrm{gh}(\varphi_m) \ge k - 2m$, hence $k \le 2m$.

## 4.2 Matching physical and holomorphic quantizations: the matched coupling

Modulo $\hbar^{n+1}$, $\mathscr{T}^{(n)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}(\mathscr{E}, S_{\mathrm{susy}}^{(2)} + S_{\mathrm{int}})$ quantizes physical $\mathscr{E}$ with quadratic $S_{\mathrm{susy}}^{(2)}$, and $\mathscr{T}^{(n)}_{\bar{\partial}^*}(\mathscr{E}_{\mathrm{hol}}, S_{\mathrm{hol,int}})$ quantizes holomorphic $\mathscr{E}_{\mathrm{hol}}$ with interaction $S_{\mathrm{hol,int}}$ [§3].

A BV-exact velocity gives homotopy by orderwise field redefinitions.

Local cohomology in degrees $1$, $0$, $-1$ gives anomalies, coupling changes and symmetries [2.3(3)].

In the massless marginal sector take cubic $W$, $\overline{W}$ of $R$-charges $\pm 2$, with charges $r_I$ for $\phi^I$. The translation-, $G$- and $\mathrm{U}(2)_{\mathrm{tw}}$-invariant $\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm},k}$ satisfies

$$
\mathrm{tdeg} = \mathrm{gh} - R = k,\qquad \mathrm{wt}(\text{density}) = \Delta_{\mathrm{can}} + \tfrac{1}{2}R + \mathrm{tdeg} = 4 + k ,
$$

a grading that the antibracket preserves.

The weights $0$ of $\iota$, $\pi$ and $-1$ of $P_{\mathrm{ac},0}$ preserve the admissible tree complex. The projection terminates at $\pi_\infty(S_{\mathrm{int}}) = S_{\mathrm{hol,int}}$ for $r_I \in (0,2)$, including perturbative masses and FI terms [S.3.1].

> **Background Card: Comparing Quantizations Order by Order [ZK:21-bv-paqft]**

(a) Quantizations modulo $\hbar^{n+1}$ form a Kan simplicial set (each horn fills). $\pi_0$ labels classes, $\pi_{k\ge1}$ higher symmetries. Weak equivalence means bijective $\pi_0$ and isomorphic $\pi_k$ [45, Ch. I].

**(b)** A weak equivalence modulo $\hbar^n$ is one modulo $\hbar^{n+1}$ if it matches extendability and induces a bijection on extensions and isomorphisms on their symmetries (five lemma).

**(c)** Milnor’s sequence extends the equivalence to all orders [45, Ch. VI].

Orient $P^{\mathrm{hol}}(\varepsilon, L)$ from $(\mathfrak{b}, \beta)$ to $(\mathfrak{c}, \gamma)$. Vertices $\mathfrak{b}\mathfrak{c}\mathfrak{c}$, $\mathfrak{c}\gamma\beta$ have out-degree one, $\overline{W}$ zero (Figure 4.1). Connected $\Gamma$, possibly cut by $K_L$, obeys

$$
E = \sum_{\substack{v\in V(\Gamma)\\\mathrm{vertices}}}\mathrm{outdeg}(v) \le V,\qquad b_1(\Gamma) = E - V + 1 \le 1 . \tag{4.7}
$$

![**Figure 4.1.** (a) The three vertices have out-degrees $1,1,0$ in (4.7). (b) The oriented matter wheel gives the cubic trace in Theorem 4.5.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-hol-out-degree.png)

> **Figure 4.1(a). Three holomorphic vertex rules.**

$$
\begin{aligned}
-\frac{g}{2}C^A{}_{BC}\mathfrak b_A\mathfrak c^B\mathfrak c^C&\longmapsto -gC^A{}_{BC},\\
-\mathrm i g\mathfrak c^A(t_A)^J{}_I\gamma_J\beta^I&\longmapsto-\mathrm i g(t_A)^J{}_I,\\
+\overline W(\gamma)&\longmapsto+\partial^I\partial^J\partial^K\overline W.
\end{aligned}
$$

> **Figure 4.1(b). Matter wheel with three external ghosts.**

At $p_1+p_2+p_3=0$ contract each $P^{\rm hol}$ with its neighbouring vertices in cyclic order on $[\varepsilon,L]$.

$$
\begin{aligned}
&(-\mathrm i g)^3(t_A)^I{}_J(t_B)^J{}_K(t_C)^K{}_I\int\!\frac{\mathrm d^4q}{(2\pi)^4}\\
&\quad\times\Big\langle\mathfrak c^A(p_1)\otimes\mathfrak c^B(p_2)\otimes\mathfrak c^C(p_3),\\
&\qquad\qquad P^{\rm hol}(q)\otimes P^{\rm hol}(q+p_2)\otimes P^{\rm hol}(q-p_1)\Big\rangle.
\end{aligned}
$$

$$
\begin{aligned}
(-\mathrm i g)^3(t_A)^I{}_J(t_B)^J{}_K(t_C)^K{}_I&=(-\mathrm i g)^3\operatorname{tr}_{\mathcal R}(t_At_Bt_C),\\
\frac{1}{3!}\sum_{\substack{\sigma\in S_3\\\mathrm{external\ labels}}}\operatorname{tr}_{\mathcal R}(t_{\sigma(A)}t_{\sigma(B)}t_{\sigma(C)})&=\frac12\operatorname{tr}_{\mathcal R}\big(t_A(t_Bt_C+t_Ct_B)\big).
\end{aligned}
$$

For the obstruction replace each line in turn by $K^{\rm hol}_\varepsilon$ in its oriented slot. Cyclicity pairs two triples of external permutations.

> **Figure 4.1(b). Adjoint circulation.**

Route the adjoint $\mathfrak b,\mathfrak c$ wheel identically. Polarize its cubic trace,

$$
\begin{aligned}
\operatorname{tr}_{\mathfrak g_{\rm ad}}\big((\operatorname{ad}_x)^3\big)&=\operatorname{tr}_{\mathfrak g_{\rm ad}}\big(((\operatorname{ad}_x)^{\mathsf T})^3\big)\\
&=-\operatorname{tr}_{\mathfrak g_{\rm ad}}\big((\operatorname{ad}_x)^3\big)=0.
\end{aligned}
$$

Adjoint matrices are skew for the compact invariant inner product. Their polarized cubic trace vanishes.

> **Theorem 4.5** (All-order weak equivalence and anomaly criterion).

Assume compact reductive $\mathfrak{g}$, $W \in (\operatorname{Sym}^{\le 3}\mathcal{R}^*)^\mathfrak{g}$, $\overline{W} \in (\operatorname{Sym}^{\le 3}\mathcal{R})^\mathfrak{g}$ and, if massless, $r_I \in (0,2)$.

(1) For $1 \le n \le \infty$ the twist is a weak equivalence modulo $\hbar^{n+1}$, identifying components and every higher homotopy group (Card (a)).

It carries the physical QME obstruction to the holomorphic one,

$$
\begin{gathered}
\mathcal{T}_{\mathrm{twist}} : \mathscr{T}^{(n)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}\big(\mathscr{E}, S_{\mathrm{susy}}^{(2)}+S_{\mathrm{int}}\big) \xrightarrow{\;\mathrm{w.e.}\;} \mathscr{T}^{(n)}_{\bar{\partial}^*}\big(\mathscr{E}_{\mathrm{hol}}, S_{\mathrm{hol,int}}\big),\\
\big[O_{n+1}\big(\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})\big)\big] = \pi_\infty\big[O_{n+1}(S_{\mathrm{int}})\big] \in H^1\big(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big).
\end{gathered} \tag{4.8}
$$

(2) In gauge $\bar{\partial}^*$, $S_{\mathrm{hol,int}}[L]$ satisfies $S_{\mathrm{hol,int},n}[L] = 0$ for $n \ge 2$. By (4.4), $\mathscr{T}^{(\infty)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}(\mathscr{E}, S_{\mathrm{susy}}^{(2)}+S_{\mathrm{int}})$ is nonempty iff $\kappa^{\mathcal{R}}_{(ABC)} = 0$ for every $A, B, C \in \mathfrak{g}$.

$$
\kappa^{\mathcal{R}}_{(ABC)} := \frac{1}{2}\operatorname{tr}_{\mathcal{R}}\!\big(T_A\{T_B, T_C\}\big) = \sum_{\substack{s \in \{1,\dots,M\}\\\mathrm{matter\ multiplets}}} \frac{1}{2}\operatorname{tr}_{\mathcal{R}_s}\!\Big(T^{(s)}_A\{T^{(s)}_B, T^{(s)}_C\}\Big) = 0\qquad\text{for all } A, B, C \in \mathfrak{g} . \tag{4.4}
$$

> *Proof.*

(1) *Step 1.*

Dressing, transport and pushforward preserve families and truncation [3.7, 3.11, 3.8].

*Step 2.*

Pushforward intertwines $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} - \hbar\Delta_L$ and $\bar{\partial} - \hbar\Delta^{\mathrm{hol}}_L$, preserving obstructions. The leading obstruction is dressed by $P_{\mathrm{ac}}(L,\infty) = K_LP_{\mathrm{ac},0}$-trees giving $\pi_\infty$ as $L \to 0^+$,

$$
\hbar^nO^{\mathrm{hol}}_{n+1}[L]\,\mathrm{e}^{-\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})[L]/\hbar} = \pi\,\mathrm{e}^{\hbar\partial_{P_{\mathrm{ac}}(L,\infty)}}\Big(\hbar^nO_{n+1}[L]\,\mathrm{e}^{-S_{\mathrm{split}}[L]/\hbar}\Big) + \mathcal{O}(\hbar^{n+1}).
$$

*Step 3.*

By (3.14), $\pi_\infty$ is an isomorphism on $H^k$.

$$
\begin{gathered}
\iota_\infty := \big(\operatorname{id} + P_{\mathrm{ac},0}^{\mathrm{poly}} s_{\mathrm{int}}\big)^{-1}\iota_{\mathrm{alg}},\qquad P_{\mathrm{ac},\infty} := P_{\mathrm{ac},0}^{\mathrm{poly}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1},\\
\pi_\infty := \pi_{\mathrm{alg}}\big(\operatorname{id} + s_{\mathrm{int}}P_{\mathrm{ac},0}^{\mathrm{poly}}\big)^{-1} : \mathscr{O}_{\mathrm{loc}}(\mathscr{E}) \to \mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}),\qquad
\pi_\infty\circ s = s_{\mathrm{hol}}\circ\pi_\infty .
\end{gathered} \tag{3.14}
$$

*Step 4.*

Extendability agrees, and $\mathcal{T}_{\mathrm{twist}}$ acts by $\pi_\infty$ on $H^0$-torsors and symmetries $H^{-1}$. Apply Card (b)–(c).

(2) By (4.7), $S_{\mathrm{hol,int}}[L]$ stops at one loop. The obstructions are three-vertex wheels [3.6], the matter class $\int_{\mathbb{C}^2}\Omega\wedge[\kappa^{\mathcal{R}}_{(ABC)}\,\mathfrak{c}^A\wedge\partial_{+\dot{a}}\mathfrak{c}^B\wedge\partial_+{}^{\dot{a}}\mathfrak{c}^C]_{(0,2)}$ injective in $\kappa^\mathcal{R}$ [42, §4.2].

$$
E = \sum_{\substack{v\in V(\Gamma)\\\mathrm{vertices}}}\mathrm{outdeg}(v) \le V,\qquad b_1(\Gamma) = E - V + 1 \le 1 . \tag{4.7}
$$

Proof in §S.3.3.

For reductive $\mathfrak{g}$ the pair kernel [50, (6.14)] is $\zeta$- and $K$-independent, including Abelian factors [S.3.2].

On $\bar{\phi}_Im^I{}_J\hat{\psi}_+{}^J$ with $m \in \operatorname{End}_\mathfrak{g}(\mathcal{R})^R$ the result is $\frac{\mathrm{i}\sqrt{2}g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}(m\,t_At_B)\bar{\lambda}_{\dot{a}}{}^A\bar{\lambda}^{\dot{a}B}$. At $m = \mathbf{1}$ this is Konishi [2.12]. At $m = t_c$ the gauge-anomaly descendant vanishes iff $\kappa^\mathcal{R}_{(cAB)} = 0$ [S.3.3].

The gauge- and $R$-preserving flavour algebra $\mathfrak{f} := \operatorname{End}_\mathfrak{g}(\mathcal{R})^R$ of $\mathrm{Aut}_\mathfrak{g}(\mathcal{R})^R$ acts on marginal cubics $\mkern1.5mu\mathcal{W}_R := \{P(\gamma) \in (\operatorname{Sym}^3\mathcal{R})^\mathfrak{g} : R(P) = 2\}$ by $(m\cdot\overline{W})(\gamma) = \partial^I\overline{W}(\gamma)\,m^J{}_I\gamma_J$ with stabilizer $\operatorname{Stab}_\mathfrak{f}(\overline{W})$. At $\overline{W}(\hbar) \in \overline{W} + \hbar\mkern1.5mu\mathcal{W}_R[[\hbar]]$ write $S_{\mathrm{hol,int}}(\overline{W}(\hbar))[L]$ for counterterm-free quantization.

Admissible degree-$-1$ functionals are $\mathcal{G}(\mu) = \int_{\mathbb{C}^2}\Omega\wedge[\mu^B{}_A\mathfrak{b}_B\mathfrak{c}^A]_{(0,2)}$ for $\mu \in \operatorname{End}_\mathfrak{g}(\mathfrak{g})$ and the flavour generators

$$
\mathcal{M}(m) := -\int_{\mathbb{C}^2}\Omega\wedge\big[m^J{}_I\gamma_J\beta^I\big]_{(0,2)} \in \mathscr{O}_{\mathrm{loc}}^{\mathrm{adm},-1}(\mathscr{E}_{\mathrm{hol}}),\qquad
s_{\mathrm{hol}}\mathcal{M}(m) = -\int_{\mathbb{C}^2}\Omega\wedge\big[(m\cdot\overline{W})(\gamma)\big]_{(0,2)}. \tag{4.9}
$$

> **Theorem 4.6** (Admissible deformation cohomology and coupling comparison).

Assume compact reductive $\mathfrak{g} = \mathfrak{g}_{\mathrm{ss}}\oplus\mathfrak{a}$, $r_I \in (0,2)$ and $\kappa^{\mathcal{R}}_{(ABC)} = 0$ throughout $\mathfrak{g}$.

(1) For semisimple $\mathfrak{g}$ the cohomology of $(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}})$ in degrees $k = -1, 0$ is

$$
H^{-1}\big(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big) \cong \operatorname{Stab}_{\mathfrak{f}}(\overline{W}),\qquad
H^{0}\big(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big) \cong \mkern1.5mu\mathcal{W}_R \big/ (\mathfrak{f} \cdot \overline{W}), \tag{4.10}
$$

For any preserved compact flavour group $F \subset \mathrm{Aut}_\mathfrak{g}(\mathcal{R})^R$ the $F$-invariant part is $(\mkern1.5mu\mathcal{W}_R/\mathfrak{f}\cdot\overline{W})^F$.

For Abelian factors $H^{-2} \cong \mathfrak{a}_0$ and $\operatorname{Hom}(\mathfrak{a}, \mathfrak{a}_0) \oplus \operatorname{Stab}_\mathfrak{f}(\overline{W})/t(\mathfrak{a})$ replaces $\operatorname{Stab}_\mathfrak{f}(\overline{W})$. Degree $H^0$ gains charge deformations and free-factor brackets [7.7].

(2) Each $F$-equivariant $S_{\mathrm{int}} \in \mathscr{T}^{(\infty)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}(\mathscr{E}, S_{\mathrm{susy}}^{(2)}+S^{(\ge 3)})$ matches the counterterm-free holomorphic quantization at $\overline{W}(\hbar) = \overline{W} + \hbar\overline{W}_1 + \hbar^2\overline{W}_2 + \cdots$, $\overline{W}_n \in \mkern1.5mu\mathcal{W}_R^F$, modulo $\exp(\hbar\mathfrak{f}^F[[\hbar]])$ and BV homotopy,

$$
\mathrm{e}^{-\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}})[L]/\hbar} - \mathrm{e}^{-S_{\mathrm{hol,int}}(\overline{W}(\hbar))[L]/\hbar} \in \operatorname{im}\big(\bar{\partial} - \hbar\Delta^{\mathrm{hol}}_L\big)\qquad\text{for all } L > 0.
$$

When $(\mkern1.5mu\mathcal{W}_R/\mathfrak{f}\cdot\overline{W})^F = 0$, the matched coupling is $\overline{W}(\hbar) = \overline{W}$.

With Abelian factors, $(\overline{W}(\hbar), \tau(\hbar), \lambda(\hbar))$ includes anomaly-preserving infinitesimal charges $\tau_n$ and free brackets $\lambda_n$ modulo $\exp(\hbar\operatorname{End}(\mathfrak{a})[[\hbar]])$.

Counterterms $-\tau_n$, $-\lambda_n$ impose $\tau(\hbar) = \lambda(\hbar) = 0$ if the changed quantization extends to all orders. Charge extension remains open [7.8].[2]

[2] In effective theories Kähler and higher-derivative chiral $F$-terms vanish in $H^0(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}})$. Antichiral $F$-terms give $-\int_{\mathbb{C}^2}\Omega\wedge[\delta\overline{W}(\gamma)]_{(0,2)}$ [7.3].

> *Proof.*

(1) The weights [S.7.1] leave $\mathcal{G}(\mu) = \int\Omega\wedge[\mu^B{}_A\mathfrak{b}_B\mathfrak{c}^A]_{(0,2)}$, $\mathcal{M}(m) = -\int\Omega\wedge[m^J{}_I\gamma_J\beta^I]_{(0,2)}$ in degree $-1$, and $\bar{\partial}$-kinetics, cubic gauge and matter vertices, and marginal potentials in degree $0$.

The $\bar{\partial}$-kinetics are exact, $\mathcal{G}(\mu)$ shifts gauge couplings, and the $\overline{W}$ bracket is $m \mapsto m\cdot\overline{W}$ by (4.9). For Abelian factors see 7.7.

$$
\mathcal{M}(m) := -\int_{\mathbb{C}^2}\Omega\wedge\big[m^J{}_I\gamma_J\beta^I\big]_{(0,2)} \in \mathscr{O}_{\mathrm{loc}}^{\mathrm{adm},-1}(\mathscr{E}_{\mathrm{hol}}),\qquad
s_{\mathrm{hol}}\mathcal{M}(m) = -\int_{\mathbb{C}^2}\Omega\wedge\big[(m\cdot\overline{W})(\gamma)\big]_{(0,2)}. \tag{4.9}
$$

(2) At order $\hbar^n$, Lemma S.3.1 and Input 2.3(3) give the discrepancy

$$
j_n \in H^0\big(\mathscr{O}_{\mathrm{loc}}^{\mathrm{adm}}(\mathscr{E}_{\mathrm{hol}}), s_{\mathrm{hol}}\big)^F \cong \big(\mkern1.5mu\mathcal{W}_R/\mathfrak{f}\cdot\overline{W}\big)^F ;
$$

By (4.7), $\overline{W}$ enters only trees. Choose $\overline{W}_n$ representing $-j_n$. Classical flavour rotations [7.5(2)] give uniqueness. Abelian $j_n$ includes $\tau_n$, $\lambda_n$.

$$
E = \sum_{\substack{v\in V(\Gamma)\\\mathrm{vertices}}}\mathrm{outdeg}(v) \le V,\qquad b_1(\Gamma) = E - V + 1 \le 1 . \tag{4.7}
$$

Three adjoint multiplets give $\overline{W}(\hbar) = \overline{W}$ for $F = \mathrm{SU}(3)$ [proof, §S.3.5].

## 4.3 Local operators: the observable cohomology equivalence and the physical supercharge

Over square-zero $\mathbb{A}$ [51, eq. 3.16], insertion $\mathcal{O}_R[L]$ [2.4] gives $S_{\mathrm{int}}[L] + J\mathcal{O}_R[L] + J'\hat{s}_L\mathcal{O}_R[L]$ over $\mathbb{A}$. Each $\mathcal{T}_{\mathrm{twist}}$ factor acts [§S.3.6].

The physical differential is $\hat{s}^{\mathrm{phys}} = s + \hbar s_1^{\mathrm{phys}} + \cdots$ and that of $S_{\mathrm{hol,int}}(\overline{W}(\hbar))$ is $\hat{s}^{\mathrm{hol}}(\overline{W}(\hbar)) = s_{\mathrm{hol}} + \hbar s_1^{\mathrm{hol}} + \cdots$.

> **Background Card: Maps of $\hbar$-Filtered Complexes [ZK:21-bv-paqft]**

For $\hat{s} = s + \hbar s_1 + \cdots$ the pages are

$$
\mathrm{BPS}_1 = H(s),\qquad d_1 = [s_1],\qquad \mathrm{BPS}_{r+1} = H(\mathrm{BPS}_r, d_r):
$$

a class on $\mathrm{BPS}_r$ survives $r - 1$ loops. Its obstruction at $r$ loops is $d_r$.

(a) Filtered $T = T_0 + \hbar T_1 + \cdots$ intertwines $d_r$ on pages, isomorphically if $T_0$ is a quasi-isomorphism [40, §5.2].

**(b)** Conjugating by $\operatorname{id} + \hbar^nX$ changes $\hat{s}$ by $\hbar^n[s, X] + \mathcal{O}(\hbar^{n+1})$ and fixes $\mathrm{BPS}_{r\le n}$.

The source derivative of $\mathcal{T}_{\mathrm{twist}}$ acts on operator pages.

> **Theorem 4.7** (Completed observable cohomology equivalence and primitive recursion).

Take $S_{\mathrm{int}}$ quantizing $S(\xi_0)$ with $r_I \in (0,2)$, matched to $S_{\mathrm{hol,int}}(\overline{W}(\hbar))$ (Theorem 4.6).

(1) The quantum observable map

$$
\mathcal{T}_{\mathrm{twist},\hbar} := \frac{\mathrm{d}}{\mathrm{d} J}\mathcal{T}_{\mathrm{twist}}\Big(S_{\mathrm{int}} + \int\mathrm{d}^4x\,J\mathcal{O}\Big)\Big|_{J=0} = \pi_\infty + \hbar\mathcal{T}_{\mathrm{twist}}^{(1)} + \hbar^2\mathcal{T}_{\mathrm{twist}}^{(2)} + \cdots
$$

intertwines by $\mathcal{T}_{\mathrm{twist},\hbar}\hat{s}^{\mathrm{phys}} = \hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))\mathcal{T}_{\mathrm{twist},\hbar}$ and identifies $\hbar$-completed cohomology and pages $(\mathrm{BPS}_r^{\mathrm{phys}}, d_r^{\mathrm{phys}}) \xrightarrow{\cong} (\mathrm{BPS}_r^{\mathrm{hol}}(\overline{W}(\hbar)), d_r^{\mathrm{hol}}(\overline{W}(\hbar)))$ for $r \ge 1$.

(2) At orders $\hbar$ and $\hbar^2$ the intertwining relation gives

$$
\pi_\infty s_1^{\mathrm{phys}} - s_1^{\mathrm{hol}}\pi_\infty = s_{\mathrm{hol}}\mathcal{T}_{\mathrm{twist}}^{(1)} - \mathcal{T}_{\mathrm{twist}}^{(1)}s,\qquad
\pi_\infty s_2^{\mathrm{phys}} - s_2^{\mathrm{hol}}\pi_\infty = s_{\mathrm{hol}}\mathcal{T}_{\mathrm{twist}}^{(2)} - \mathcal{T}_{\mathrm{twist}}^{(2)}s + s_1^{\mathrm{hol}}\mathcal{T}_{\mathrm{twist}}^{(1)} - \mathcal{T}_{\mathrm{twist}}^{(1)}s_1^{\mathrm{phys}}.
$$

For $s$-closed $x_0$ with $[\pi_\infty x_0] = 0$ the completion $\hat{s}^{\mathrm{phys}}F_0$ is quantum-exact. A quantum cocycle $x_0 + \hbar x_1 + \hbar^2x_2 + \cdots$ is exact iff $sF_n = x_n - s_1F_{n-1} - s_2F_{n-2} - \cdots - s_nF_0$ is recursively solvable.[3]

[3] Descent $\bar{\partial}_{\dot{a}}\widehat{\mathcal{O}} = \hat{s}^{\mathrm{phys}}(\hat{G}_{\dot{a}}\widehat{\mathcal{O}})$ [9.2] maps to $\mathcal{T}_{\mathrm{twist},\hbar}\hat{G}_{\dot{a}} = \eta_{\dot{a}}\mathcal{T}_{\mathrm{twist},\hbar}$. Separated $\hat{s}^{\mathrm{phys}}$-cocycles are holomorphic [8.7, §9].

> *Proof.*

(1) *Step 1.*

The steps of $\mathcal{T}_{\mathrm{twist}}$ are linear over $\mathbb{A}$.

The $J$ coefficient is $(\mathcal{T}_{\mathrm{twist},\hbar}\mathcal{O})_R[L]$, the $J'$ coefficient the twist of $(\hat{s}^{\mathrm{phys}}\mathcal{O})_R[L]$. The QME over $\mathbb{A}$ and 2.4 identify the latter with

$$
\big(\hat{s}^{\mathrm{hol}}\mathcal{T}_{\mathrm{twist},\hbar}\mathcal{O}\big)_R[L] = \big(\mathcal{T}_{\mathrm{twist},\hbar}\hat{s}^{\mathrm{phys}}\mathcal{O}\big)_R[L].
$$

*Step 2.*

At $\hbar^0$, $P_{\mathrm{ac}}(L,\infty) \to \delta^{(4)}P_{\mathrm{ac},0}$ reduces the trees to those of $\pi_\infty$.

*Step 3.*

The $\hbar$-complete cone is acyclic modulo $\hbar$.

Each cocycle is therefore $y = D(w_0 + \hbar w_1 + \hbar^2w_2 + \cdots)$.

*Step 4.*

Card (a) gives the pages.

(2) Expand in $\hbar$; $\pi_\infty$ is an isomorphism on cohomology.

Proof in §S.3.6.

A prescription change [51, §3.3] absorbs the loop corrections of $\mathcal{T}_{\mathrm{twist},\hbar}$. Renormalize $\mathcal{O}$ as $Z\mathcal{O} := \mathcal{O} + \hbar\mathcal{O}_1 + \hbar^2\mathcal{O}_2 + \cdots$ by local invertible $Z$. Then $\hat{s}_L(Z\mathcal{O})_R[L] = ((Z^{-1}\hat{s}Z)\mathcal{O})'_R[L]$ and uniqueness [2.4] give

$$
\hat{s}' = Z^{-1}\hat{s}\,Z, \tag{4.11}
$$

which preserves the pages [51, eq. 2.8] (Card (b), Proposition 2.6).

Apply the letter dictionary of Proposition 3.4.

> **Proposition 4.8** (Iterated covariant-derivative collapse and source precomposition $dZ_{S_{\mathrm{int}}}$).

(1) At every arity $\pi_\infty V_{+\dot{a}}{}^A = 0$, $\pi_\infty f_{++}{}^A = 0$ and $\pi_\infty\bar{\lambda}_{\dot{a}}{}^A = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^{(0)A}$. Arbitrary holomorphic covariant derivatives satisfy $\pi_\infty(\nabla_{+\dot{a}_1}\cdots\nabla_{+\dot{a}_k}X) = \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}(\pi_\infty X)$.

(2) With the classical section $\iota_\infty$ of (3.14), $\pi_\infty\iota_\infty = \operatorname{id}$, set

$$
dZ_{S_{\mathrm{int}}} := \big(\operatorname{id} + \iota_\infty(\mathcal{T}_{\mathrm{twist},\hbar} - \pi_\infty)\big)^{-1} = \operatorname{id} + \hbar Z_1 + \hbar^2Z_2 + \cdots,\qquad
Z_n = -\iota_\infty\sum_{\substack{k\in\{1,\dots,n\}\\\mathrm{splits}}}\mathcal{T}_{\mathrm{twist}}^{(k)}Z_{n-k}.
$$

Then $\mathcal{T}_{\mathrm{twist},\hbar}\,dZ_{S_{\mathrm{int}}} = \pi_\infty$.

Source precomposition $J_b \mapsto J_a(dZ_{S_{\mathrm{int}}})^b{}_a$ fixes the bulk action and conjugates the physical differential,

$$
\widetilde{\hat{s}}^{\mathrm{phys}} = (dZ_{S_{\mathrm{int}}})^{-1}\hat{s}^{\mathrm{phys}}dZ_{S_{\mathrm{int}}},\qquad
\pi_\infty\widetilde{s}_n^{\mathrm{phys}} = s_n^{\mathrm{hol}}\pi_\infty\quad\text{for all } n \ge 0 .
$$

> *Proof sketch.*

(1) Proposition 3.4, multiplicativity of $\pi_\infty$, and induction on $k$.

(2) $\pi_\infty(\operatorname{id} + \iota_\infty(\mathcal{T}_{\mathrm{twist},\hbar} - \pi_\infty)) = \mathcal{T}_{\mathrm{twist},\hbar}$, and (4.11) gives $\pi_\infty\widetilde{\hat{s}}^{\mathrm{phys}} = \hat{s}^{\mathrm{hol}}\mathcal{T}_{\mathrm{twist},\hbar}\,dZ_{S_{\mathrm{int}}} = \hat{s}^{\mathrm{hol}}\pi_\infty$.

$$
\hat{s}' = Z^{-1}\hat{s}\,Z, \tag{4.11}
$$

Proof in §S.3.6.

### 4.3.1 Constructive calculation of the physical Noether supercharge

The twist kills $\ker\pi_\infty \ni V_{+\dot{a}}, \phi, \psi_-$. Before $Q_-$-cohomology lift $\hat{s}^{\mathrm{hol}}$ to $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ (Figure 4.2). For insertion $R_L^{\mathrm{phys}}\mathcal{O} = \mathcal{O}_R^{\mathrm{phys}}[L]$,

$$
\hat{s}^{\mathrm{phys}} - s = (R_L^{\mathrm{phys}})^{-1}\big(Q_{\mathrm{BV}} + \{S_{\mathrm{int}}^{\mathrm{phys}}[L], -\}_L - \hbar\Delta_L\big)R_L^{\mathrm{phys}} - s . \tag{4.12}
$$

> Perturbing the retraction $(\iota_\infty, \pi_\infty, P_{\mathrm{ac},\infty})$ by $\hat{s}^{\mathrm{phys}} - s$ with (3.11) gives $\iota_{\infty,\hbar}^{\mathrm{HPL}} = (\operatorname{id} + P_{\mathrm{ac},\infty}(\hat{s}^{\mathrm{phys}} - s))^{-1}\iota_\infty$ and $P_{\mathrm{ac},\infty,\hbar}^{\mathrm{HPL}} = P_{\mathrm{ac},\infty}(\operatorname{id} + (\hat{s}^{\mathrm{phys}} - s)P_{\mathrm{ac},\infty})^{-1}$, normalized against the twist as

$$
\begin{gathered}
\iota' := (\operatorname{id} + h_0\delta')^{-1}\iota_0,\qquad
\pi' := \pi_0(\operatorname{id} + \delta' h_0)^{-1},\qquad
h' := h_0(\operatorname{id} + \delta' h_0)^{-1},\\
d' := d_0 + \pi_0\delta'(\operatorname{id} + h_0\delta')^{-1}\iota_0 = \pi'(\delta_0 + \delta')\iota',
\end{gathered} \tag{3.11}
$$

$$
\iota_{\infty,\hbar} := \iota_{\infty,\hbar}^{\mathrm{HPL}}\big(\mathcal{T}_{\mathrm{twist},\hbar}\,\iota_{\infty,\hbar}^{\mathrm{HPL}}\big)^{-1},\qquad
P_{\mathrm{ac},\infty,\hbar} := \big(\operatorname{id} - \iota_{\infty,\hbar}\mathcal{T}_{\mathrm{twist},\hbar}\big)P_{\mathrm{ac},\infty,\hbar}^{\mathrm{HPL}}. \tag{4.13}
$$

At fixed arity retain $\xi^-$, giving $\mathbf{D}(\xi^-) = D_0 + \xi^-D_1 + (\xi^-)^2D_2 + \cdots$, $\hat{s}^{\mathrm{phys}} = \mathbf{D}(1)$, $\mathrm{gh}(D_k) = 1 - k$. Then $\mathbf{D}^2 = 0$ implies $D_0^2 = 0 = D_0D_1 + D_1D_0$ [29, App. B]. Here $D_0$ is quantum BRST and $D_1$ the $Q_-$ variation. Localizing to $\xi^-(x) \in C^\infty_c(\mathbb{R}^4)$ defines $j_-^\mu$.

![**Figure 4.2.** (a) Lift the cut holomorphic graph by $\iota_{\infty,\hbar}$, then apply $\pi_{\rm BRST,\infty}$ as in (4.13). (b) The physical charge is the renormalized current flux through $\partial B$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/p3-fig-shortcut-pipeline.png)

> **Figure 4.2(a). The marked BV contraction before transport.**

Fix $0

For bare insertion $\mathcal O^B$ and action $S^B$, the odd Laplacian gives three connected markings [Paper II, (3.19)], with $E_\varepsilon(S^B)=Q_{\mathrm{BV}}S^B+\tfrac12\{S^B,S^B\}_\varepsilon-\hbar\Delta_\varepsilon S^B$.

$$
\begin{aligned}
\mathrm e^{S^B/\hbar}(Q_{\rm BV}-\hbar\Delta_\varepsilon)\big(\mathcal O^B\mathrm e^{-S^B/\hbar}\big)\\
\quad=Q_{\rm BV}\mathcal O^B+\{S^B,\mathcal O^B\}_\varepsilon-\hbar\Delta_\varepsilon\mathcal O^B-\hbar^{-1}E_\varepsilon(S^B)\mathcal O^B.
\end{aligned}
$$

Unmarked lines carry $P(\varepsilon,L)$. The $[Q_{\rm BV},P]=K_\varepsilon-K_L$ term cancels the scale-$L$ endpoint. The master identity combines $K_0$ contacts into $s_0\mathcal O$.

$$
\check K_\varepsilon(k)\delta^\Lambda{}_\Sigma=(\mathrm e^{-\varepsilon k^2}-1)\delta^\Lambda{}_\Sigma.
$$

Retain the field–antifield identity until the other lines are integrated.

> **Figure 4.2(a). Lower-order insertions and their subtractions.**

After stripping external trees, $[\,\cdot\,]_{\hbar^n,\mathrm{irr}}$ denotes the loop coefficient. At order $n$, (2.3) gives

$$
s_n\mathcal O=\Big[\hat s_L\mathcal O_R[L]-\sum_{\substack{0\le m<n\\\mathrm{lower\ loops}}}\hbar^m(s_m\mathcal O)_R[L]\Big]_{\hbar^n,\mathrm{irr}}.
$$

Subtract before $\varepsilon\to0^+$ as in Paper II, (3.26). At fixed action a finite source change $Z=1+\hbar Z_1+\cdots$ sends $s_1$ to $s_1+sZ_1-Z_1s$.

> **Figure 4.2(b). Noether flux through the insertion sphere.**

Integrate the current Ward contact at $x\in B$ over $B$, dividing by $\hbar$.

$$
\hbar^{-1}\int_{\partial B}\mathrm d\Sigma_\mu\,j^\mu_{-,R}\;\Pi_{\mathrm{comp},\hbar}\mathcal O=Q_\hbar\Pi_{\mathrm{comp},\hbar}\mathcal O=\Pi_{\mathrm{comp},\hbar}\hat s^{\mathrm{hol}}\mathcal O\quad\text{in }H^0(D_0).
$$

Project (4.13) onto gauge-invariant operators modulo equations of motion.

> **Theorem 4.9** (Constructive representative comparison and quantum BRST reduction to $Q_\hbar$).

Take gauge-invariant covariant jets without bare $\mathfrak{c}^A$. Assume finite-dimensional $2(\Delta_{\mathrm{can}} + J_L)$ eigenspaces and the sourced Ward identity for renormalized currents and sources [6, 21, 2.4].

(1) The maps (4.13) satisfy $\mathcal{T}_{\mathrm{twist},\hbar}\iota_{\infty,\hbar} = \operatorname{id}$ and $\hat{s}^{\mathrm{phys}}P_{\mathrm{ac},\infty,\hbar} + P_{\mathrm{ac},\infty,\hbar}\hat{s}^{\mathrm{phys}} = \operatorname{id} - \iota_{\infty,\hbar}\mathcal{T}_{\mathrm{twist},\hbar}$. For each $\mathcal{O}$ and physical $\mathcal{P}$,

$$
\hat{s}^{\mathrm{phys}}\big(\iota_{\infty,\hbar}\mathcal{O}\big) = \iota_{\infty,\hbar}\big(\hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))\,\mathcal{O}\big),\qquad
\hat{s}^{\mathrm{phys}}\mathcal{P} = \iota_{\infty,\hbar}\hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))\mathcal{T}_{\mathrm{twist},\hbar}\mathcal{P} + \hat{s}^{\mathrm{phys}}P_{\mathrm{ac},\infty,\hbar}\hat{s}^{\mathrm{phys}}\mathcal{P}. \tag{4.14}
$$

(2) On gauge-invariant operators modulo equations of motion, $H^0(D_0)$, the localized Ward identity identifies $Q_\hbar = [D_1]$ with the outward flux $\hbar^{-1}\int_{\partial B}\mathrm{d}\Sigma_\mu\,j_{-,R}^\mu$.

Perturb the quantum $D_0$-retraction $(\iota_{\mathrm{BRST}}, \pi_{\mathrm{BRST}}, h_{\mathrm{BRST}})$ onto $H^0(D_0)$ by $D_k$, $k \ge 1$. The projection satisfies

$$
\begin{align}
&\pi_{\mathrm{BRST},\infty} := \pi_{\mathrm{BRST}}\Big(\operatorname{id} + \sum_{\substack{k\ge 1\\\mathrm{ghost\ powers}}}D_k h_{\mathrm{BRST}}\Big)^{-1}, \\
&Q_\hbar = \pi_{\mathrm{BRST}} D_1 \iota_{\mathrm{BRST}},\qquad
\pi_{\mathrm{BRST},\infty}\hat{s}^{\mathrm{phys}} = Q_\hbar\,\pi_{\mathrm{BRST},\infty}, \tag{4.15} \\
&Q_\hbar\big(\Pi_{\mathrm{comp},\hbar}\mathcal{O}\big) = \Pi_{\mathrm{comp},\hbar}\big(\hat{s}^{\mathrm{hol}}(\overline{W}(\hbar))\,\mathcal{O}\big), \tag{4.16}
\end{align}
$$

where $\Pi_{\mathrm{comp},\hbar} := \pi_{\mathrm{BRST},\infty}\iota_{\infty,\hbar}$ has the loop expansion $\Pi_{\mathrm{comp},\hbar} = \Pi_{\mathrm{comp}}^{(0)} + \hbar\Pi_{\mathrm{comp}}^{(1)} + \hbar^2\Pi_{\mathrm{comp}}^{(2)} + \cdots$ (Figure 4.2).

At orders $\hbar^n$, $n \in \{1, 2, 3\}$, with $s_0^{\mathrm{hol}} = s_{\mathrm{hol}}$,

$$
Q_n\,\Pi_{\mathrm{comp}}^{(0)} = \sum_{\substack{k\in\{0,\dots,n\}\\\mathrm{splits}}}\Pi_{\mathrm{comp}}^{(n-k)}s_k^{\mathrm{hol}} - \sum_{\substack{k\in\{0,\dots,n-1\}\\\mathrm{splits}}}Q_k\,\Pi_{\mathrm{comp}}^{(n-k)}, \tag{4.17}
$$

that is, $Q_1\Pi_{\mathrm{comp}}^{(0)} = \Pi_{\mathrm{comp}}^{(0)}s_1^{\mathrm{hol}} + \Pi_{\mathrm{comp}}^{(1)}s_{\mathrm{hol}} - Q_0\Pi_{\mathrm{comp}}^{(1)}$ and likewise at orders $\hbar^2$, $\hbar^3$.

> *Proof.*

(1) The chain map $\mathcal{T}_{\mathrm{twist},\hbar}\iota^{\mathrm{HPL}}_{\infty,\hbar}$ from $d'$ to $\hat{s}^{\mathrm{hol}}$ starts with $\pi_\infty\iota_\infty = \operatorname{id}$, hence is invertible, and

$$
\hat{s}^{\mathrm{phys}}\iota_{\infty,\hbar} = \iota^{\mathrm{HPL}}_{\infty,\hbar}d'(\mathcal{T}_{\mathrm{twist},\hbar}\iota^{\mathrm{HPL}}_{\infty,\hbar})^{-1} = \iota^{\mathrm{HPL}}_{\infty,\hbar}(\mathcal{T}_{\mathrm{twist},\hbar}\iota^{\mathrm{HPL}}_{\infty,\hbar})^{-1}\hat{s}^{\mathrm{hol}} = \iota_{\infty,\hbar}\hat{s}^{\mathrm{hol}};
$$

Apply $\operatorname{id} - \iota_{\infty,\hbar}\mathcal{T}_{\mathrm{twist},\hbar}$ to the homotopy identity (3.11).

$$
\begin{gathered}
\iota' := (\operatorname{id} + h_0\delta')^{-1}\iota_0,\qquad
\pi' := \pi_0(\operatorname{id} + \delta' h_0)^{-1},\qquad
h' := h_0(\operatorname{id} + \delta' h_0)^{-1},\\
d' := d_0 + \pi_0\delta'(\operatorname{id} + h_0\delta')^{-1}\iota_0 = \pi'(\delta_0 + \delta')\iota',
\end{gathered} \tag{3.11}
$$

(2) *Step 1.*

The localized breaking has $B_{n,0} = \partial_\mu C_n^\mu$ [1, Theorem 4.1], absorbed by $j_-^\mu \mapsto j_-^\mu - C_n^\mu$ [35, 36].

*Step 2.*

For $r$ insertions $D_{a_j}$ and $r - 1$ homotopies the ghost number $1 - (a_1 + \cdots + a_r)$ vanishes on $H^0(D_0)$ only for $r = a_1 = 1$.

*Step 3.*

$Q_\hbar\Pi_{\mathrm{comp},\hbar} = \pi_{\mathrm{BRST},\infty}\hat{s}^{\mathrm{phys}}\iota_{\infty,\hbar} = \Pi_{\mathrm{comp},\hbar}\hat{s}^{\mathrm{hol}}$, expanded in $\hbar$.

Proof in §S.3.7.

Conjugation (4.11) resums the Konishi charge in $g^2$, preserving pages. A zigzag gives $d_2 \neq 0$ with $s_2 = 0$, distinguishing $Q_n$, $s_n^{\mathrm{phys}}$, $d_r$ [§S.3.8].

## 4.4 Physical counterterms seen through the twist

Theorem 4.6 absorbs finite changes modulo $s$ into $\overline{W}(\hbar)$ (§S.3.11).

For $W = (\overline{W})^\dagger$ count $\phi$ and $\psi_-$ in $W$ with opposite antifield weights,

$$
\chi := \sum_{\substack{I\in\{1,\dots,\dim\mathcal{R}\}\\\mathrm{matter\ components}}}\big(\#\phi^I + \#\psi_-{}^I - \#\phi^\ddagger_I - \#\psi^{\ddagger -}{}_I\big), \tag{4.18}
$$

while counting $(\mathfrak{b}, \beta)$ legs reduces split-gauge graphs on the completed $\mathfrak{c}^A$, $\bar{\phi}_I$, $\hat{\psi}_+{}^I$, $\hat{f}_{++}{}^A$ of (3.7) to trees.

> **Theorem 4.10** (Bare split-gauge reduction and chiral-charge decoupling of $W = (\overline{W})^\dagger$).

Take gauge $Q^{\mathrm{GF}}_{\mathrm{split}}$, compact reductive $\mathfrak{g}$ including Abelian factors, and finite-dimensional $\mathcal{R}$.

(1) *Dropout of loops at $W = 0$.*

Under the vertex and bubble hypotheses [S.3.6], each connected holomorphic component $C$ with Dolbeault lines obeys

$$
0 \le \#\{\text{external }{(\mathfrak{b},\beta)}\text{ legs of }C\} = 1 - b_1(C) - V_{\overline{W}}(C) - E_{\mathrm{out}}(C), \tag{4.19}
$$

where $b_1(C)$ counts cycles, $V_{\overline{W}}(C)$ counts $\overline{W}$ vertices, and $E_{\mathrm{out}}(C)$ counts Dolbeault lines exiting $C$.

Thus $E_{\mathrm{out}}(C) \ge 1$ forces $b_1(C) = V_{\overline{W}}(C) = 0$ and $E_{\mathrm{out}}(C) = 1$. Remaining cycles are vanishing bubbles or tadpoles.

For completed $(\mathfrak{c}^A, \bar{\phi}_I, \hat{\psi}_+{}^I, \hat{f}_{++}{}^A)$ and jets $\partial_{+\dot{a}}$ each bare $Q^{\mathrm{GF}}_{\mathrm{split}}$ amplitude equals its $\pi_\infty\mathcal{O}$ holomorphic graph pointwise.

(2) *All-order decoupling of the physical $W(\phi) = (\overline{W}(\bar{\phi}))^\dagger$.*

For $W(\phi) = \frac{1}{2}m_{IJ}\phi^I\phi^J + \frac{1}{6}W_{IJK}\phi^I\phi^J\phi^K$ with charge (4.18), lines have $\chi(P^{\mathrm{split}}) = \chi(K_L) = 0$, mass and cubic vertices $\chi(\mathcal{L}_{W,\mathrm{mass}}) = +1$, $\chi(\mathcal{L}_{W,\mathrm{cubic}}) = +2$. All vertices satisfy $\chi(v) \ge 0$, $\pi$-projected legs $\chi \le 0$ and completed letters $\chi = 0$.

Total vertex charge equals $\chi_{\mathrm{ext}} \le 0$, excluding bare $W$ vertices. Every $W$-dependent counterterm lies in the contractible $F^1 := \{\chi \ge 1\}$.

> *Proof sketch.*

(1) Each holomorphic cubic vertex except $\overline{W}$ has one $(\mathfrak{b}, \beta)$ leg.

Each internal or outgoing Dolbeault line consumes one. Then $b_1(C) = E(C) - V(C) + 1$ gives (4.19).

The contact-line matching [S.3.7] leaves only vanishing $(K_L, P_{\mathrm{ac}})$ bubbles or tadpoles.

Matter terms cancel pairwise, the ghost term has $C^B{}_{BA} = 0$, and the quartic term vanishes.

(2) The lines pair letters of opposite charge.

$\phi^\ddagger$ and $\psi^{\ddagger -}$ occur in charge-$0$ BRST vertices.

Projection kills $\phi$, $\psi_-$ and $\psi^{\ddagger -}$ [eq. S.2.6].

The Euler homotopy built from $\delta_0\phi^I = -\mathrm{i}\sqrt{2}\psi_-{}^I$ contracts $F^1$.

Proof in §S.3.9.

The $W$-dependent counterterms lie in $F^1$, leaving only the antichiral cubic.

> **Proposition 4.11** (The twist sees $\delta S$ through $\overline{W}$ alone).

Under 4.6 let $F$-equivariant $S_{\mathrm{int}}, S'_{\mathrm{int}} \in \mathscr{T}^{(\infty)}_{Q^{\mathrm{GF}}_{\mathrm{std}}}(\mathscr{E}, S_{\mathrm{susy}}^{(2)}+S^{(\ge 3)})$ agree modulo $\hbar^n$. Their order-$\hbar^n$ difference $\delta S \in \mathscr{O}_{\mathrm{loc}}^{\mathrm{adm},0}(\mathscr{E})$ satisfies $s\,\delta S = 0$.

Let $P \in \mkern1.5mu\mathcal{W}_R^F$ be the cubic for which $\pi_\infty\delta S$ contains $-\int_{\mathbb{C}^2}\Omega\wedge[P(\gamma)]_{(0,2)}$.

Then the matched couplings of Theorem 4.6(2) satisfy

$$
\overline{W}'(\hbar) = \overline{W}(\hbar) + \hbar^n P + \mathcal{O}(\hbar^{n+1}) \qquad\text{modulo } \exp(\hbar\mathfrak{f}^F[[\hbar]]). \tag{4.20}
$$

(1) If $\pi_\infty\delta S$ lacks a $\gamma$ cubic, $\delta S$ fixes $\overline{W}(\hbar)$ up to field–antifield redefinition. This covers $s$-exact $\delta S$, coupling shifts and $\delta S$ in $F^1$ at every $W$ [4.10]. (2) Physical $\overline{W} \mapsto \overline{W} + \hbar^n\delta\overline{W}$ shifts $\overline{W}(\hbar)$ by $\delta\overline{W}$ modulo $\mathfrak{f}\cdot\overline{W}$. Homotopy requires $\delta\overline{W} = m\cdot\overline{W}$ for $m \in \mathfrak{f}^F$, giving $\gamma \mapsto (1 + \hbar^n m)\gamma$ for $\delta S$.

> *Proof.*

The order-$\hbar^n$ class of $\pi_\infty\delta S$ in $H^0 \cong \mkern1.5mu\mathcal{W}_R/(\mathfrak{f}\cdot\overline{W})$ is its $\gamma^3$ coefficient since $s_{\mathrm{hol}}\mathcal{G}(\mu)$ lacks $\gamma^3$. No loop contains $\overline{W}$. Uniqueness [4.6(2)] gives (4.20).

(1) The charge $\chi$ is nonnegative on vertices, zero on lines and nonpositive on $\pi$-leaves [4.10]. A tree of $\pi_\infty$ through $\delta S \in F^1$ would give

$$
1 \;\le\; \chi(\delta S) + \sum_{\substack{v\\\mathrm{other\ vertices}}}\chi(v) \;=\; \sum_{\substack{\ell\\\mathrm{leaves}}}\chi(\ell) \;\le\; 0 .
$$

For (2), $\pi_\infty(S_{\mathrm{int}}) = S_{\mathrm{hol,int}}$ is linear in $\overline{W}$.

Proof in §S.3.10.

Konishi number leaves one $\overline{W}$ vertex [S.3.8]. In $\pi_\infty X$ the $\gamma^3$ coefficient $L_X(\overline{W})$ is $W$-independent, linear in $\overline{W}$, $\mathrm{Aut}_\mathfrak{g}(\mathcal{R})^R$-equivariant [S.3.9].

One-loop graph counterterms rotate $\overline{W}$ by ideal $\mathfrak{g}_u$ Casimirs $C_{(u)} = \kappa^{AB}_{(u)}t_At_B$,

$$
L_X(\overline{W}) = m_X\cdot\overline{W},\qquad m_X = \sum_{\substack{u\\\mathrm{ideals}}}a_u\,C_{(u)} \in \mathfrak{f},
$$

with kinematic coefficients $a_u$. At $\hbar$ this gives $\overline{W}(\hbar) = \overline{W} + \mathcal{O}(\hbar^2)$ modulo $\exp(\hbar\mathfrak{f})$ [S.3.10].

For a multiplicity-one $\mathrm{Aut}_\mathfrak{g}(\mathcal{R})^R$-summand of $\mkern1.5mu\mathcal{W}_R$ containing $\overline{W}$, graph counterterms give $\overline{W}(\hbar) = \overline{W}$ modulo $\exp(\hbar\mathfrak{f}[[\hbar]])$ to all orders, including $\mathcal{N}=4$ without $\mathrm{SU}(3)$ [S.3.11, S.3.12].

> **Remark 4.12** (The general case).

On repeated summands $L_X$ is a matrix. Pair exchange $\kappa^{AB}_{(u)}t^{(i)}_At^{(j)}_B$ on irreducible legs $i \neq j$ equals $\frac{1}{2}(C^{(k)}_{(u)} - C^{(i)}_{(u)} - C^{(j)}_{(u)})$, with Casimir $C^{(i)}_{(u)}$ on $i$ and third leg $k$. Nonadditive Casimir functions and closed strings can leave $\mathfrak{f}\cdot\overline{W}$ beyond one loop.

Theorem 4.16 identifies a finite reparametrization, removable by Theorem 4.14(3).

## 4.5 Counterterm independence at all loops

One-loop counterterms enter $s_1$ by the contact derivation $\{S_1^{(0)}, -\}$ [S.1.2].

The first action difference $\hbar^n\delta S_n$ is $s$-closed. Its bulk insertion, propagator tree and cut induce a bracket and operator conjugation,

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\big\{\delta S_n,\, \mathcal{O}\big\} + s\mathcal{O}_n - (s\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}),
$$

Below $n$ pages agree. Under $\mathcal{O} \mapsto \mathcal{O} + \hbar^n\mathcal{O}_n$ the antichiral class $P$ of $\delta S_n$ gives $d_n'$ as $d_n$ for $\overline{W} + \hbar^nP$ [S.3.13].

A bulk homotopy acts on local operators through its generator $\Psi$.

> **Lemma 4.13** (Homotopies of quantizations act on local operators).

A homotopy $S_{\mathrm{int}}(t) + \mathrm{d} t\,\Psi(t)$ from $S_{\mathrm{int}}(0)$ to $S_{\mathrm{int}}(1)$ is a $1$-simplex of $\mathscr{T}^{(\infty)}$ with BV-exact velocity generated by $\Psi(t)$.

Suppose that it is constant modulo $\hbar^n$.

A filtered map $T = \operatorname{id} + \mathcal{O}(\hbar^n)$ on $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ satisfying $\hat{s}(1)\,T = T\,\hat{s}(0)$ exists uniquely up to homotopy.

It fixes $\mathrm{BPS}_1$ and intertwines $d_r$ on every page.

At the Wilsonian scale $L$ its generator is $-\{\Psi(t)[L], -\}_L$:

$$
\partial_t S_{\mathrm{int}}(t)[L] = \hat{s}_{L,t}\Psi(t)[L],\qquad
\partial_t\hat{s}_{L,t} = \big[\hat{s}_{L,t}, \{\Psi(t)[L], -\}_L\big],\qquad
\partial_tT_{L,t} = -\{\Psi(t)[L], -\}_L\,T_{L,t}. \tag{4.21}
$$

> *Proof sketch.*

Take the $\mathrm{d} t$ coefficient and differentiate $\{-,-\}_L$. The linear defect $\hat{s}_{L,t}T_{L,t} - T_{L,t}\hat{s}_{L,0}$ vanishes at $t = 0$. Lifting sources gives local $T$.

Proof in §S.3.14.

By Theorems 4.6 and 4.7, counterterms affect the pages through $\overline{W}(\hbar)$.

> **Theorem 4.14** (Counterterm independence of the pages and recovery of the holomorphic $Q_n$).

Assume the hypotheses of Theorem 4.6.

Fix $F$-equivariant $S_{\mathrm{int}}$, $S'_{\mathrm{int}}$ quantizing $S(\xi_0)$ in gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$ with QME-compatible counterterms and arbitrary operator prescriptions.

Theorem 4.6(2) gives their matched couplings $\overline{W}(\hbar)$ and $\overline{W}'(\hbar)$.

(1) If $\overline{W}'(\hbar) \in \exp(\hbar\mathfrak{f}^F[[\hbar]])\cdot\overline{W}(\hbar)$, the filtered $T = \operatorname{id} + \mathcal{O}(\hbar)$ satisfies $\hat{s}'T = T\hat{s}$ and gives $(\mathrm{BPS}_r', d_r') \cong (\mathrm{BPS}_r, d_r)$ for every $r \ge 1$.

(2) At matched coupling $\mathcal{T}_{\mathrm{twist},\hbar}$ identifies physical and holomorphic pages,

$$
\mathcal{T}_{\mathrm{twist},\hbar} : \big(\mathrm{BPS}_r^{\mathrm{phys}}, d_r^{\mathrm{phys}}\big) \xrightarrow{\ \cong\ } \big(\mathrm{BPS}_r^{\mathrm{hol}}(\overline{W}(\hbar)), d_r^{\mathrm{hol}}(\overline{W}(\hbar))\big),\qquad r \ge 1 . \tag{4.22}
$$

Only $\overline{W}(\hbar)$ modulo field–antifield redefinitions enters the pages.

The first discrepancy shifts $\overline{W}(\hbar)$ by its antichiral class [4.11].

(3) Orderwise antichiral counterterms $-\hbar^n\!\int\mathrm{d}^2\bar{\theta}\,\overline{W}_n(\bar{\Phi})$ impose $\overline{W}(\hbar) = \overline{W}$.

At $\overline{W}(\hbar) \in \exp(\hbar\mathfrak{f}^F[[\hbar]])\cdot\overline{W}$ the pages and $Q_n$ on $Q_-$-cohomology are those of the counterterm-free holomorphic theory at $\overline{W}$.

> *Proof.*

(1) For $\overline{W}'(\hbar) = \exp(\hbar m)\cdot\overline{W}(\hbar)$, $\exp(-\hbar m)$ takes $S'_{\mathrm{int}}$ to $S''_{\mathrm{int}}$ at $\overline{W}(\hbar)$. By $\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}}) \simeq S_{\mathrm{hol,int}}(\overline{W}(\hbar)) \simeq \mathcal{T}_{\mathrm{twist}}(S''_{\mathrm{int}})$ and 4.5(1), $S_{\mathrm{int}} \simeq S''_{\mathrm{int}}$. Compose [4.13, (4.11)] for $T = \operatorname{id} + \mathcal{O}(\hbar)$.

$$
\hat{s}' = Z^{-1}\hat{s}\,Z, \tag{4.11}
$$

(2) Apply Theorem 4.7(1), Lemma S.3.13 and Proposition 4.11.

(3) The counterterm is $s$-closed. Transfer [4.5] kills higher obstructions. Apply 4.11 to $P = -\overline{W}_n$,

$$
S_{\mathrm{int}} \mapsto S_{\mathrm{int}} - \hbar^n\!\int\mathrm{d}^2\bar{\theta}\,\overline{W}_n(\bar{\Phi}),\qquad \overline{W}(\hbar) \mapsto \overline{W}(\hbar) - \hbar^n\overline{W}_n + \mathcal{O}(\hbar^{n+1}) .
$$

Proof in §S.3.15.

For restored BMHV use Input 2.7. Graph counterterms satisfy $\overline{W}(\hbar) \in \exp(\hbar\mathfrak{f})\cdot\overline{W}$ at one loop and to all orders for multiplicity-free $\overline{W}$ [S.3.10, S.3.11].

## 4.6 Renormalization-scale dependence and the non-renormalization of $\overline{W}$

Since $\int\mathrm{d}^2\bar{\theta}\,P(\bar{\Phi})$ is closed for every $P \in \mkern1.5mu\mathcal{W}_R$, finite counterterms move $\overline{W}(\hbar)$ arbitrarily.

The antichiral beta function is the flavour rotation $\beta_{\overline{W}} = \gamma_{\bar{\Phi}}\cdot\overline{W}$.

For length scaling $\mu \mapsto \lambda\mu$ [14, Ch. 4], $D_\lambda$ acts on fields and antifields by $x \mapsto \lambda x$, $\lambda^{\mathrm{wt}}$ and fixes $\xi_0$ since $\mathrm{wt}(\xi^-) = 0$,

$$
S_{\mathrm{int}}^{(\lambda\mu)}[L] := D_\lambda^*\big(S_{\mathrm{int}}^{(\mu)}[\lambda^2L]\big), \tag{4.23}
$$

and on holomorphic quantizations with weights $\mathrm{wt}(\mathfrak{c}) = 1$, $\mathrm{wt}(\mathfrak{b}) = 2$, $\mathrm{wt}(\gamma_I) = 1 + \frac{1}{2}r_I$, $\mathrm{wt}(\beta^I) = 2 - \frac{1}{2}r_I$ (Table A.1).

> **Lemma 4.15** (Subtraction-scale shifts and the twist).

Under 4.6, $S_{\mathrm{int}}^{(\lambda\mu)}$ is $F$-equivariant for each $\lambda > 0$ in gauge $Q^{\mathrm{GF}}_{\mathrm{std}}$ on $S(\xi_0)$. Families $\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}}^{(\lambda\mu)})[L]$, $D_\lambda^*\big(\mathcal{T}_{\mathrm{twist}}(S_{\mathrm{int}}^{(\mu)})[\lambda^2L]\big)$ are homotopic. At $\overline{W} \in \mkern1.5mu\mathcal{W}_R$ the holomorphic prescription satisfies $D_\lambda^*\big(S_{\mathrm{hol,int}}(\overline{W})[\lambda^2L]\big) = S_{\mathrm{hol,int}}(\overline{W})[L]$.

> *Proof sketch.*

Under $D_\lambda^*$ a weight-$w$ density scales by $\lambda^{w-4}$, while $P(\varepsilon, L)$, $P^{\mathrm{hol}}(\varepsilon, L)$ scale to $(\varepsilon/\lambda^2, L/\lambda^2)$. Gauge fermions, action and $\mathcal{T}_{\mathrm{twist}}$ preserve the weights [S.3.1].

Proof in §S.3.16 and the repository note.

Uniqueness [4.6(2)] determines the running of the matched coupling $\overline{W}_\mu(\hbar)$ of $S_{\mathrm{int}}^{(\mu)}$.

> **Theorem 4.16** (The renormalization group acts on twisted quantizations by flavour rotations).

Under 4.6 take $F$-equivariant $S_{\mathrm{int}}^{(\mu)}$ quantizing $S(\xi_0)$ in $Q^{\mathrm{GF}}_{\mathrm{std}}$ with arbitrary finite counterterms.

For scale ratio $\lambda > 0$ the matched couplings agree modulo $\exp(\hbar\mathfrak{f}^F[[\hbar]])$,

$$
\overline{W}_{\lambda\mu}(\hbar) \in \exp\big(\hbar\mathfrak{f}^F[[\hbar]]\big)\cdot\overline{W}_\mu(\hbar). \tag{4.24}
$$

Equivalently, $S_{\mathrm{int}}^{(\lambda\mu)}$ is homotopic to $S_{\mathrm{int}}^{(\mu)}$ rotated by $\bar{\phi} \mapsto \bar{\phi}\,\mathrm{e}^{\hbar m_\lambda}$ with $m_\lambda \in \mathfrak{f}^F[[\hbar]]$.

(1) The $\log\mu$ parts of $S_{\mathrm{int}}^{(\mu)}$, including antichiral, BV, gauge and $W$ terms, induce field–antifield and flavour redefinitions. (2) Pages $(\mathrm{BPS}_r, d_r)$ agree at $\lambda\mu$ and $\mu$ for $r \ge 1$. (3) Choose $S_{\mathrm{int}}^{(\mu)}$ with $\overline{W}_\mu(\hbar) = \overline{W}$ [4.14(3)]. Then $\overline{W}_{\lambda\mu}(\hbar) \in \exp(\hbar\mathfrak{f}^F[[\hbar]])\cdot\overline{W}$ and $\beta_{\overline{W}} = \mu\partial_\mu\overline{W}_\mu$ satisfies $\beta_{\overline{W}} = \gamma_{\bar{\Phi}}\cdot\overline{W}$ with $\gamma_{\bar{\Phi}} \in \mathfrak{f}^F[[\hbar]]$ for each $(\mathfrak{g}, \mathcal{R}, \overline{W})$. (4) The scale-independent shift $\overline{W}_\mu(\hbar) - \overline{W}$ modulo $\exp(\hbar\mathfrak{f}^F)$ is removable [4.14(3)].

> *Proof.*

Lemma 4.15(2)–(3) and Theorem 4.6(2) give, with $\simeq$ denoting homotopy,

$$
\mathcal{T}_{\mathrm{twist}}\big(S_{\mathrm{int}}^{(\lambda\mu)}\big)[L] \simeq D_\lambda^*\Big(\mathcal{T}_{\mathrm{twist}}\big(S_{\mathrm{int}}^{(\mu)}\big)[\lambda^2L]\Big) \simeq D_\lambda^*\Big(S_{\mathrm{hol,int}}\big(\overline{W}_\mu(\hbar)\big)[\lambda^2L]\Big) = S_{\mathrm{hol,int}}\big(\overline{W}_\mu(\hbar)\big)[L],
$$

and uniqueness gives (4.24). Theorem 4.5(1) identifies the $m_\lambda$-rotation with $S_{\mathrm{int}}^{(\lambda\mu)}$ up to homotopy.

$$
\overline{W}_{\lambda\mu}(\hbar) \in \exp\big(\hbar\mathfrak{f}^F[[\hbar]]\big)\cdot\overline{W}_\mu(\hbar). \tag{4.24}
$$

(1) Homotopies are canonical [4.13], gauge directions exact [S.7], and $W$-directions lie in $F^1$ [4.10].

(2) Theorem 4.14(1).

(3) $\beta_{\overline{W}} = \partial_{\log\lambda}\overline{W}_{\lambda\mu}|_{\lambda=1} = \gamma_{\bar{\Phi}}\cdot\overline{W}$ with $\gamma_{\bar{\Phi}} = \hbar\,\partial_{\log\lambda}m_\lambda|_{\lambda=1}$, $m_1 = 0$.

(4) This is (4.24) for one quantization.

Proof in §S.3.16.

Exactness of $g\,\partial_gS$ after twisting yields the canonical transformation in (1).

> **Remark 4.17** (Relation to the supersymmetric non-renormalization theorems).

Superspace loops give $D$-terms [46], holomorphy protects the potential [49], and two-loop $\beta_{Y^{ijk}} = Y^{ijp}\gamma_p{}^k + (k \leftrightarrow i) + (k \leftrightarrow j)$ [47] rotates flavour [4.16(3)].

In the massless marginal sector $D$-terms and chiral $F$-terms are $Q_-$-exact [Appendix A]. The holomorphic theory is scale independent [§S.3.11].
