# 9 Conclusion

BMHV dimensional regularization of $\gamma_5$ computes the quantum supercharge on composite operators of four-dimensional $\mathcal{N}=1$ gauge theories from Feynman graphs.

Finite counterterm (3.13) removes the evanescent supersymmetry breaking. One-loop counterterm freedom consists of a coupling shift and canonical field redefinitions.

Uniform MS cancels one-loop poles (Theorem 4.5). Cut residues give simplex kernel (6.14), external gluons the connection. Chiral $\gamma_5$ terms cancel noncovariant contractions.

Two rational momentum configurations test both orderings of two-loop holomorphic fan (B.2) on the cubic glueball.

Along $Q^{\mathrm{GF}}_{t,0} = (1 - t)Q^{\mathrm{GF}}_{\mathrm{std}} + tQ^{\mathrm{GF}}_{\mathrm{mid}}$, $t \in [0,1]$ to split gauge, the kernel agrees with Paper II. Paper III compares the twist at matched couplings.

In dimensionally reduced $\mathcal{N}=4$ SYM, $\mathfrak{psl}(4|4)$ ghosts yield $\frac{\gamma_{\mathcal{K}}}{2}B_V$,$\{Q,S\} = D + M + R$,$\{Q,\bar{Q}\} = P$ on Konishi and protected bilinears.

• Complex representations at order $g^3$.

The graph check of Proposition 6.5 covers one multiplet and block-adapted bases. Matching mixed-basis rings to the antifield equation-of-motion graph remains open.

• $\mathcal{N}=4$.

Along $\eta$ restoration requires the arity-two identity at $(\xi,\eta)$. The continuation changes $B_V$. Finite redefinitions preserve $S_1Q_0\mathcal{K} = \frac{1}{2}(\xi,\eta)D_1\mathcal{K}$.

• Two-loop words.

Remaining two-loop tests include ghost, derivative and gaugino words beyond $\operatorname{tr}(\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++})$ with subgraph insertions $\delta S_1$,$(\mathcal{O})_1$, and Theorem 5.7(2) on a non-BPS example.

> **Computing the quantum supercharge on a composite operator**

Step 1. Write the operator in BPS letters.

Write the invariant in $\bar{\phi}_I$,$\hat{\psi}_+{}^I$,$\hat{f}_{++}{}^A$,$\bar{\lambda}_{\dot{a}}{}^A$ and symmetrized $\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}$ (§§4.2,6). By (5.24), antisymmetrization inserts $\hat{f}_{++}$.

$$
\big[\nabla_{+\dot{a}},\, \nabla_{+\dot{b}}\big]X = -\mathrm{i} g\,\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}f_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X = +\mathrm{i} g\,\varepsilon_{\dot{a}\dot{b}}\,f_{++}{}^A\rho_{\mathcal{V}}(t_A)X.
   \tag{5.24}
$$

Step 2. Restore the bulk master equation.

Restore the bulk identity by (3.13) and, for complex matter, BRST counterterms [4]. Matched finite redefinitions conjugate page maps (§4.1).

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

Step 3. Evaluate the cut graphs.

Sum operator cut $\{S_0, \mathcal{O}\}_d - s_0\mathcal{O}$ and bulk cut $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}$ of (4.17) on bridgeless one-loop graphs with $\omega \ge 0$ in (5.26), or use $R_1$ kernel (6.14), masters (5.7) and lift (5.25).

$$
\begin{aligned}
  \hbar\Big\langle\Phi_1\cdots\Phi_m\,(s_1\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}
  &= \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_0,\, \mathcal{O}(x)\big\}_d - s_0\mathcal{O}(x) - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)\Big)\Big\rangle_{\mathrm{1\text{-}loop,local\ }x}\\
  &\quad + \hbar\Big\langle\Phi_1\cdots\Phi_m\,\Big(\{\delta S_1, \mathcal{O}\} + s_0(\mathcal{O})_1 - (s_0\mathcal{O})_1\Big)(x)\Big\rangle_{\mathrm{tree}},
  \end{aligned} \tag{4.17}
$$

$$
\omega = \Delta_{\mathrm{can}}(\mathcal{O}) + \tfrac{k}{2} - \sum_{\substack{i\in\{1,\dots,m\}\\\mathrm{external\ fields}}}\Delta_{\mathrm{can}}(\Phi_i) \tag{5.26}
$$

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

Step 4. Read off the invariant.

Take $s_0$-cohomology by $\bar{\lambda} \equiv -\frac{1}{2}\nabla_+\mathfrak{c}$ (Proposition 5.3). At $\Phi^\ddagger = \mathfrak{c} = 0$ read $Q_1$ and differential $d_1 = [s_1]$ (Definition 4.2). At $n$ loops subtract lower variations from the $n$-loop core sum via (8.4), as in (B.1).

$$
s_n\mathcal{O} = C_n - \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ orders}}}(s_m\mathcal{O})^{\mathrm{CT}}_{n-m} . \tag{8.4}
$$

$$
\hbar^2\,s_2\mathcal{O}\big|_{3\to2} = \lim_{\varepsilon\to 0}\sum_{\substack{G\\\mathrm{two\text{-}loop\ bridgeless\ graphs}}}\Big(\mathcal{A}_G - \sum_{\substack{\gamma\subset G\\\mathrm{one\text{-}loop\ subgraphs}}} T(\gamma)*G/\gamma\Big)\Big|_{3\to2}, \tag{B.1}
$$
