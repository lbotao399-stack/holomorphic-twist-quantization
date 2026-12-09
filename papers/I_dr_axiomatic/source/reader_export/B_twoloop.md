# B Two loops in dimensional regularization

For general $\mathcal{N}=1$, the two-loop counterpart of the one-loop kernel (§§5–6) is the three-letter fan (Paper II, Theorem 8.5). Its two parameter pairs span cell $R_2$ of volume $\frac{1}{24}$.

> **Evaluate the three-to-two fan on $\mathcal{O} := \operatorname{tr}(\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++})$ in Feynman-gauge BMHV using letters (4.12), including $\frac{g}{2}[V_{+\dot{a}}, V_+{}^{\dot{a}}]$ in $f_{++}$, at derivative degree $0$ and coupling order $g^3$.**

$$
\begin{gathered}
\hat{f}_{++}{}^A := f_{++}{}^A + 2\mathrm{i}\kappa^{AB}\lambda^{\ddagger -}{}_B,\qquad
s_0\hat{f}_{++}{}^A = +g C^A{}_{BC}\mathfrak{c}^B\hat{f}_{++}{}^C,\qquad
s_0\hat{f}_{++}{}_A = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C,\\[2pt]
s_0 V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\bar{\lambda}_{\dot{a}}{}^A,
\end{gathered} \tag{4.12}
$$

Paper III, Supplementary Proposition S.5.6(3), assumes the separated letter-lowering kernel $3 \to 2$ of $s_2\mathcal{O}$ is invariant under gauge, regulator, finite counterterm, representative and operator-renormalization changes.

Paper III derives this from the open letter-grading claim in (2) (Supplementary Remark S.5.7). The scheme independence is conditional. The calculated fan agreement holds independently.

### B.0.1 The two-loop correlator formula

> **In the BMHV recursion (4.15) of Theorem 4.5(1), $n = 2$ on $\mathcal{O}$ has $s_0\mathcal{O} = 0$. Thus (4.13), including gauge term $g[\widehat{V}, \lambda_+]$,**

$$
\begin{aligned}
  &\hbar^n\Big\langle\Phi_1\cdots\Phi_m\,(s_n\mathcal{O})(x)\Big\rangle_{\mathrm{tree}}\\
  &\quad = \lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\,\Big(\big\{S_{\mathrm{tot}},\, [\mathcal{O}](x)\big\}_d - \frac{1}{\hbar}\big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d\big)\,[\mathcal{O}](x) - \sum_{\substack{k=0\\\mathrm{lower\ loops}}}^{n-1}\hbar^k\,[s_k\mathcal{O}](x)\Big)\Big\rangle\Big|_{\hbar^n}.
  \end{aligned} \tag{4.15}
$$

$$
\big\{S_0,\, \hat{f}_{++}{}_A\big\}_d = +g C^C{}_{AB}\mathfrak{c}^B\hat{f}_{++}{}_C - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A = s_0\hat{f}_{++}{}_A - 2\mathrm{i}\,\Gamma^m\big(\hat{\nabla}_m\lambda_+\big)_A. \tag{4.13}
$$

$$
\big\{S_0, \mathcal{O}\big\}_d = -6\mathrm{i}\,\operatorname{tr}\big(\hat{f}_{++}\,\hat{f}_{++}\,\Gamma^m\hat{\nabla}_m\lambda_+\big)
$$

is supported on the hat directions and has no classical remainder.

> **Figure B.1(a)**

![Figure B.1(a). Theta topology with one massless internal gauge propagator.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-b1a-edges.png)

Insert $-6\mathrm i\,\operatorname{tr}(\hat f_{++}\hat f_{++}\Gamma^m\hat\nabla_m\lambda_+)$ with $\xi(0)$ at the mark. Gaugino–gluon and three-gluon vertices give external factor $\bar\lambda_{\dot a}{}^C(p_1)V_{+\dot b}{}^D(p_2)$. Before Taylor expansion the scalar denominators and measure are

$$
\begin{aligned}
&\int\frac{\mathrm d^d k\,\mathrm d^d\ell}{(2\pi)^{2d}}\frac{1}{[(\ell+p_1)^2+m^2](\ell^2+m^2)(k-\ell)^2(k^2+m^2)[(k-p_2)^2+m^2]},\\
\frac{\mathrm d^Dk\,\mathrm d^D\ell}{(2\pi)^{2D}}&=(4\pi)^{-D}\frac{\mathrm d^Dk\,\mathrm d^D\ell}{\pi^D},\\
&\int_0^\infty\!\mathrm d\beta\,\frac{\beta^{\nu_b-1}}{[\alpha\gamma+(\alpha+\gamma)\beta]^{D/2}}\\
&\qquad=\frac{(\alpha\gamma)^{\nu_b-D/2}}{(\alpha+\gamma)^{\nu_b}}\,\frac{\Gamma(\nu_b)\Gamma(D/2-\nu_b)}{\Gamma(D/2)}.
\end{aligned}
$$

After Taylor expansion the $k,k-\ell,\ell$ vacuum propagators have Schwinger parameters $\alpha,\beta,\gamma$ and powers $\nu_a,\nu_b,\nu_c$. With $P$ inverse Gaussian determinants the dimension shifts to $D=d+2P$. Substitution $x=\alpha+\gamma$,$u=\alpha/x$ gives

$$
\begin{aligned}
&\int \frac{\mathrm d^D k\,\mathrm d^D\ell}{\pi^D}\frac1{(k^2+m^2)^{\nu_a}[(k-\ell)^2]^{\nu_b}(\ell^2+m^2)^{\nu_c}}\\
&=(m^2)^{D-\nu_a-\nu_b-\nu_c}\frac{\Gamma(\nu_a+\nu_b-D/2)\Gamma(\nu_c+\nu_b-D/2)}{\Gamma(\nu_a)\Gamma(\nu_c)}\\
&\quad\times\frac{\Gamma(D/2-\nu_b)\Gamma(\nu_a+\nu_b+\nu_c-D)}{\Gamma(D/2)\Gamma(\nu_a+\nu_c+2\nu_b-D)},\\
D=3,\ (\nu_a,\nu_b,\nu_c)=(2,1,2):\quad&\frac{\Gamma(3/2)^2\Gamma(1/2)\Gamma(2)}{m^4\Gamma(3/2)\Gamma(3)}=\frac{\pi}{4m^4}.
\end{aligned}
$$

The theta family has $24\,240$ labelled Wick contractions. Each repeated action vertex carries its inverse multiplicity factorial.

> **Figure B.1(b)**

![Figure B.1(b). Figure-eight topology at the quartic gauge vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-b1b-edges.png)

The quartic seagull $\tfrac{g^2}{4}C^A{}_{BC}C_{ADE}V_M{}^BV_N{}^CV^{MD}V^{NE}$ closes its unused slots into a massive tadpole. Its scalar integrand and zero-momentum vacuum term are

$$
\begin{aligned}
&\int\frac{\mathrm d^dq\,\mathrm d^d\ell}{(2\pi)^{2d}}\frac1{[(q+p_1)^2+m^2](q^2+m^2)^2(\ell^2+m^2)},\\
\frac{\mathrm d^Dk}{(2\pi)^D}&=(4\pi)^{-D/2}\frac{\mathrm d^Dk}{\pi^{D/2}},\\
\int\frac{\mathrm d^Dk}{\pi^{D/2}(k^2+m^2)^\nu}&=(m^2)^{D/2-\nu}\frac{\Gamma(\nu-D/2)}{\Gamma(\nu)},\\
\int\frac{\mathrm d^dq\,\mathrm d^d\ell}{\pi^d(q^2+m^2)^3(\ell^2+m^2)}&=(m^2)^{-2\varepsilon}\frac{\Gamma(1+\varepsilon)\Gamma(\varepsilon-1)}2,\qquad d=4-2\varepsilon.
\end{aligned}
$$

Fourth-degree expansion in $p_1,p_2$ shifts the master powers. Add $2\,304$ figure-eight and $24\,240$ theta contractions before projection (released Wick sum).

> **Figure B.1(c)**

![Figure B.1(c). Contracted subgraph and its reduced outer triangle.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-late-b1c-edges.png)

In (B.1) insert $-T(\gamma)$ in the outer loop, projecting to $\bar\lambda_{\dot a}{}^C(p_1)V_{+\dot b}{}^D(p_2)$. Subtract the inner pole and, for a defect subgraph, the finite hat-trace residue.

$$
\hbar^2\,s_2\mathcal{O}\big|_{3\to2} = \lim_{\varepsilon\to 0}\sum_{\substack{G\\\mathrm{two\text{-}loop\ bridgeless\ graphs}}}\Big(\mathcal{A}_G - \sum_{\substack{\gamma\subset G\\\mathrm{one\text{-}loop\ subgraphs}}} T(\gamma)*G/\gamma\Big)\Big|_{3\to2}, \tag{B.1}
$$

$$
\begin{aligned}
&-T(\gamma)\!\int\!\frac{\mathrm d^d q}{(2\pi)^d}\frac{1}{[(q+p_1)^2+m^2](q^2+m^2)[(q-p_2)^2+m^2]},\\
\int\!\frac{\mathrm d^dq}{\pi^{d/2}(q^2+m^2)^3}&=(m^2)^{-1-\varepsilon}\frac{\Gamma(1+\varepsilon)}{2},\\
(d-4)\frac1\varepsilon&=-2,\qquad \operatorname{vol}(R_2)=\frac1{4!}=\frac1{24}.
\end{aligned}
$$

> **At each momentum planar projection extracts $(2,2)$ in (B.1). Target $(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2/24$ in the calculation becomes $(-1)(\mathrm i/2)^{-2}/24=1/6$ in these conventions.**

$$
s_2\operatorname{tr}\big(\cdots\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++}\cdots\big)\Big|_{3\to 2}
= +\Big(\frac{N}{16\pi^2}\Big)^2\frac{g^3}{6}\,\Big[\big(\partial_{+\dot{a}}\partial_{+\dot{b}}\mathfrak{c}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\hat{f}_{++}\big) - \big(\partial_{+\dot{a}}\partial_{+\dot{b}}\hat{f}_{++}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\mathfrak{c}\big)\Big], \tag{B.2}
$$

$$
\begin{aligned}
\left.\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{24}\right|_{p_{1,+\dot a}p_{2,+}{}^{\dot a}=89/100}&=\frac{7921}{240000},\\
\left.\frac{(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2}{24}\right|_{p_{1,+\dot a}p_{2,+}{}^{\dot a}=-1663/1512}&=\frac{2765569}{54867456}.
\end{aligned}
$$

Source $-6\mathrm i\,\operatorname{tr}(\hat f_{++}\hat f_{++}\Gamma^m\hat\nabla_m\lambda_+)$ meets probes $\bar\lambda_{\dot a}{}^C(p_1)$,$V_{+\dot b}{}^D(p_2)$ and a constant zero-momentum supersymmetry ghost.

$$
\begin{aligned}
\text{(a)}:\quad &\big[(\ell+p_1)^2+m^2\big](\ell^2+m^2)(k-\ell)^2(k^2+m^2)\big[(k-p_2)^2+m^2\big],\\\text{(b)}:\quad &\big[(q+p_1)^2+m^2\big](q^2+m^2)^2(\ell^2+m^2),\\\text{(c)}:\quad &\big[(q+p_1)^2+m^2\big](q^2+m^2)\big[(q-p_2)^2+m^2\big],\qquad \text{vertex }-T(\gamma).
\end{aligned}
$$

After external Taylor expansion $P$ Gaussian pairings shift the dimension to $D=d+2P$. Propagator powers are $\nu_a,\nu_b,\nu_c$. The massive–massless–massive theta gives

$$
\begin{aligned}
&\int\frac{\mathrm d^D k\,\mathrm d^D\ell}{\pi^D}\frac{1}{(k^2+m^2)^{\nu_a}[(k-\ell)^2]^{\nu_b}(\ell^2+m^2)^{\nu_c}}\\&\quad=(m^2)^{D-\nu_a-\nu_b-\nu_c}\frac{\Gamma(\nu_a+\nu_b-D/2)\Gamma(\nu_c+\nu_b-D/2)\Gamma(D/2-\nu_b)\Gamma(\nu_a+\nu_b+\nu_c-D)}{\Gamma(\nu_a)\Gamma(\nu_c)\Gamma(D/2)\Gamma(\nu_a+\nu_c+2\nu_b-D)}.\\&\int\frac{\mathrm d^D k}{\pi^{D/2}(k^2+m^2)^{\nu_a}}=(m^2)^{D/2-\nu_a}\frac{\Gamma(\nu_a-D/2)}{\Gamma(\nu_a)}.
\end{aligned}
$$

> **Sum $24\,240$ theta and $2\,304$ figure-eight contractions ($26\,544$ total). Insert the pole prescription for each proper $\gamma$ before the outer integral, retaining finite $(d-4)\times\mathrm{pole}$ for operator subgraphs. The source gives the combined bare sum.**

$$
T_{\mathrm{sing}}(\gamma) = \operatorname{pole}_{\varepsilon\to 0}\Big[\gamma\big|_{\operatorname{tr}_{\widehat{\mathcal{S}}}(\mathbf{1})\,=\,1,\;\hat{g}^m{}_m\,=\,-2\varepsilon}\Big];
$$

At probes $\Phi_1 = \bar{\lambda}_{\dot{a}}{}^C(p_1)$,$\Phi_2 = V_{+\dot{b}}{}^D(p_2)$ separated from $x$, the recursion gives the finite local remainder $\hbar^2\langle\Phi_1\Phi_2\,(s_2\mathcal{O})(x)\rangle_{\mathrm{tree}}$, including letter lowering.

$$
\hbar^2\,s_2\mathcal{O}\big|_{3\to2} = \lim_{\varepsilon\to 0}\sum_{\substack{G\\\mathrm{two\text{-}loop\ bridgeless\ graphs}}}\Big(\mathcal{A}_G - \sum_{\substack{\gamma\subset G\\\mathrm{one\text{-}loop\ subgraphs}}} T(\gamma)*G/\gamma\Big)\Big|_{3\to2}, \tag{B.1}
$$

> **Sum over two-loop bridgeless $G$ for $\{S_0, \mathcal{O}(x)\}_d - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}(x)$. Value $\mathcal{A}_G$ of $G$ includes loop factor $\hbar^2$. Insert defect $\frac{1}{2}\{S_0, S_0\}_d$ (3.3). Reduce hat chains to $\mathrm{SO}(d-4)$ metrics, then take finite part $\lim_{\varepsilon\to 0}$ at $d \to 4$.**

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

In (B.1) each divergent one-loop $\gamma \subset G$ has counterterm $T(\gamma)$ with $d = 4 - 2\varepsilon$ given by two rules.

(i) $T(\gamma)$ subtracts the $1/\varepsilon$ pole of $\gamma$, evaluating hat Clifford cycles internal to $\gamma$ at $d - 4 = -2\varepsilon$.

$$
T_{\mathrm{sing}}(\gamma) = \operatorname{pole}_{\varepsilon\to 0}\Big[\gamma\big|_{\operatorname{tr}_{\widehat{\mathcal{S}}}(\mathbf{1})\,=\,1,\;\hat{g}^m{}_m\,=\,-2\varepsilon}\Big];
$$

(ii) For $\gamma$ containing $\{S_0, \mathcal{O}\}_d$ or $\tfrac12\{S_0,S_0\}_d$, $T(\gamma)$ also subtracts the finite local product of $(d-4)$ and the pole.

Operator subgraphs implement subtraction $-\hbar[s_1\mathcal{O}]$ in (4.15), $\tfrac12\{S_0,S_0\}_d$-subgraphs the finite restoring counterterm $\delta S_{\mathrm{fin}}^{(1)}$ (3.13).

Project external legs onto $\bar{\lambda}_{\dot{a}}{}^C(p_1)$,$V_{+\dot{b}}{}^D(p_2)$ using linear $\bar{\lambda}_{\dot{a}} = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}$ modulo $\operatorname{im} s_0$ for the gaugino–ghost equivalence and the linear part of $\hat{f}_{++}$.

The $\mathfrak{c}$,$\hat{f}_{++}$ output selects letter lowering. No incoming ghost occurs, excluding $\mathcal{O}(\xi^2)$ mixing.

Figure B.1 gives the theta and figure-eight graphs with their counterterms.

### B.0.2 The two-loop class

Use $N\times N$ matrices or traceless $\mathfrak{su}_N$ in orthonormal anti-Hermitian basis $T_A = -\mathrm{i} t_A$ (Appendix A), with $\kappa_{AB} = \delta_{AB}$,$\operatorname{tr}(T_A T_B) = -\delta_{AB}$,$C_{ACE}C_{BCE} = 2N\delta_{AB}$ on $\mathfrak{su}_N$.

Letters are matrices and words are traces. Use incoming output momenta $p_1, p_2$ and quote the class per planar colour face.

> **Proposition B.1 (Fan prediction for the two-loop BMHV supercharge $s_2$ on $\operatorname{tr}(\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++})$).**

At derivative order $0$ and coupling order $g^3$, (B.1) sums bridgeless two-loop BMHV graphs and one-loop counterterm graphs. The predicted letter-lowering $3 \to 2$ part of $s_2\operatorname{tr}(\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++})$ per planar colour face is

$$
\hbar^2\,s_2\mathcal{O}\big|_{3\to2} = \lim_{\varepsilon\to 0}\sum_{\substack{G\\\mathrm{two\text{-}loop\ bridgeless\ graphs}}}\Big(\mathcal{A}_G - \sum_{\substack{\gamma\subset G\\\mathrm{one\text{-}loop\ subgraphs}}} T(\gamma)*G/\gamma\Big)\Big|_{3\to2}, \tag{B.1}
$$

$$
s_2\operatorname{tr}\big(\cdots\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++}\cdots\big)\Big|_{3\to 2}
= +\Big(\frac{N}{16\pi^2}\Big)^2\frac{g^3}{6}\,\Big[\big(\partial_{+\dot{a}}\partial_{+\dot{b}}\mathfrak{c}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\hat{f}_{++}\big) - \big(\partial_{+\dot{a}}\partial_{+\dot{b}}\hat{f}_{++}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\mathfrak{c}\big)\Big], \tag{B.2}
$$

equivalently $+\big(\frac{N}{16\pi^2}\big)^2\frac{g^3}{6}\big(p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}}\big)^2\big(\mathfrak{c}(p_1)\,\hat{f}_{++}(p_2) - \hat{f}_{++}(p_1)\,\mathfrak{c}(p_2)\big)$ in momentum space.

The Paper II fan cell has $\operatorname{vol}(R_2) = \frac{1}{24}$ (Theorem 8.5).

The source curvature is $\mathrm i/2$ times that of (A.8). Its ghost reverses sign. Three inputs and one output convert $1/24$ to $(-1)(\mathrm i/2)^{-2}/24=1/6$. The two momentum tests are

$$
\begin{aligned}
f_{++}{}^A &:= +\mathrm{i}(S_L^{\mu\nu})_+{}^- f_{\mu\nu}{}^A = \partial_{+\dot{a}}V_+{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{+\dot{a}}{}^B V_+{}^{\dot{a}C},\\
f_{--}{}^A &:= -\mathrm{i}(S_L^{\mu\nu})_-{}^+ f_{\mu\nu}{}^A = \partial_{-\dot{a}}V_-{}^{\dot{a}A} + \tfrac{g}{2}C^A{}_{BC}V_{-\dot{a}}{}^B V_-{}^{\dot{a}C},\\
f_{+-}{}^A &:= -\mathrm{i}(S_L^{\mu\nu})_+{}^+ f_{\mu\nu}{}^A = \tfrac{1}{2}\big(\partial_{+\dot{a}}V_-{}^{\dot{a}A} + \partial_{-\dot{a}}V_+{}^{\dot{a}A} + g C^A{}_{BC}V_{+\dot{a}}{}^B V_-{}^{\dot{a}C}\big),
\end{aligned} \tag{A.8}
$$

$$
\begin{aligned}
\begin{array}{c|c|c|c}(p_{1,+\dot+},p_{1,+\dot-})&(p_{2,+\dot+},p_{2,+\dot-})&p_{1,+\dot a}p_{2,+}{}^{\dot a}&(p_{1,+\dot a}p_{2,+}{}^{\dot a})^2/24\\\hline (3/10,-7/10)&(11/10,2/5)&89/100&7921/240000\\(-5/7,2/3)&(4/9,9/8)&-1663/1512&2765569/54867456\end{array}
\end{aligned}
$$

The Paper II fan cell has $\operatorname{vol}(R_2) = \frac{1}{24}$ (Theorem 8.3).

The bridgeless two-loop graphs of $\{S_0, \mathcal{O}\}_d$ give the entire class.

Graphs $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}$ and counterterms $-T(\gamma)*G/\gamma$ cancel all $\log m^2$,$\zeta(2)$,$1/\varepsilon^2$ terms of the genuine graphs and give zero in the class.

Diagrammatic check.

Taylor-expand the theta arcs $k$,$\ell$ with auxiliary mass $m > 0$ to degree $4$ in $p_1, p_2$. Line $k - \ell$ remains massless and momentum-independent externally. All figure-eight lines are massive.

Every term of $\{S_0, \mathcal{O}\}_d$ carries $d - 4$, so infrared rearrangement affects the finite limit only at $\varepsilon$.

Wick-reduce barred and hatted numerators separately to mass-$(m, 0, m)$ masters exact in $\varepsilon$. Subgraph pole and $(d-4)\times\mathrm{pole}$ give counterterm vertex $-T(\gamma)$.

On the holomorphic plane $p_i\cdot p_j = 0$ covariance under $\mathrm{SU}(2)_-$ admits only $(p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}})^2$ at bidegree $(2,2)$. One value fixes each coefficient.

At both rational momenta the $1/\varepsilon^2$ poles, $\log m^2$ in the $1/\varepsilon$ pole and coefficients $\varepsilon^0$ of $\log m^2$,$\log^2m^2$,$\zeta(2)$ cancel. Longitudinal, other bidegrees, $-\frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}$ and counterterms vanish in the class. Both orders give

$$
\begin{aligned}
  &\lim_{\varepsilon\to 0}\sum_{\substack{G\\\mathrm{two\text{-}loop\ graphs}}}\Bigg[\mathcal{A}_G\Big(\big\{S_0, \mathcal{O}\big\}_d - \frac{1}{2\hbar}\{S_0,S_0\}_d\,\mathcal{O}\Big) - \sum_{\substack{\gamma\subset G\\\mathrm{one\text{-}loop\ subgraphs}}} T(\gamma)*G/\gamma\Bigg]\\
  &\qquad = +\hbar^2\Big(\frac{N}{16\pi^2}\Big)^2\frac{g^3}{6}\big(p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}}\big)^2\big(\mathfrak{c}(p_1)\,\hat{f}_{++}(p_2) - \hat{f}_{++}(p_1)\,\mathfrak{c}(p_2)\big).
  \end{aligned}
$$

Four holomorphic derivatives give $(\mathrm{i} p)^4$, the momentum form of (B.2) (the two-loop evaluation).

$$
s_2\operatorname{tr}\big(\cdots\hat{f}_{++}\,\hat{f}_{++}\,\hat{f}_{++}\cdots\big)\Big|_{3\to 2}
= +\Big(\frac{N}{16\pi^2}\Big)^2\frac{g^3}{6}\,\Big[\big(\partial_{+\dot{a}}\partial_{+\dot{b}}\mathfrak{c}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\hat{f}_{++}\big) - \big(\partial_{+\dot{a}}\partial_{+\dot{b}}\hat{f}_{++}\big)\big(\partial_+{}^{\dot{a}}\partial_+{}^{\dot{b}}\mathfrak{c}\big)\Big], \tag{B.2}
$$

> **Quadratic $f_{++}$ and gauge $g[\widehat{V}, \lambda_+]$ in $\{S_0, \hat{f}_{++}{}_A\}_d$ reproduce the fan by (5.25) (Paper III, Corollary 6.2).**

$$
\partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\hat{f}_{++}{}_E \;\longmapsto\; \nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_k)}\hat{f}_{++}{}_E,\qquad
  \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}\mathfrak{c}^E \;\longmapsto\; -2\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}{}^E \tag{5.25}
$$

Testing ghost words $\operatorname{tr}(\mathfrak{c}\,\hat{f}_{++}\,\hat{f}_{++})$,$\operatorname{tr}(\hat{f}_{++}\,\mathfrak{c}\,\hat{f}_{++})$,$\operatorname{tr}(\hat{f}_{++}\,\hat{f}_{++}\,\mathfrak{c})$ with output $\mathfrak{c}\mathfrak{c}$ requires the $\mathcal{O}(\xi^2)$ mixing vertex $S_{\lambda\mathfrak{c}'}$ of Theorem 5.1(2). For $Q_n$ at $n \ge 2$ the fan in Papers II–III incorporates the graph subtractions.
