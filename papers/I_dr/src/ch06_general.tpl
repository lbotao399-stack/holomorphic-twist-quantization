\section{General \texorpdfstring{$\mathcal{N}=1$}{N=1} gauge theories in single-Majorana BMHV}\label{sec:general}\label{subsec:bmhv-general}

We now couple the vector multiplet on any compact Lie algebra $\fg$ ($[t_A, t_B] = \ii C^C{}_{AB}t_C$, $\kappa_{AB}$) to chiral and antichiral matter $(\phi^I, \psi_a{}^I, F^I; \bar{\phi}_I, \bar{\psi}_{\dot{a}I}, \bar{F}_I)$ in an arbitrary finite-dimensional unitary representation $\cR$, with $\nabla_\mu\phi^I = \partial_\mu\phi^I - \ii gV_\mu{}^A(t_A)^I{}_J\phi^J$ and renormalizable superpotentials $W(\phi) = \frac{1}{6}y_{IJK}\phi^I\phi^J\phi^K$ and $\Wb(\bar{\phi}) = \frac{1}{6}\Wb^{IJK}\bar{\phi}_I\bar{\phi}_J\bar{\phi}_K$ (plus mass and linear terms). In four dimensions the matter and Yukawa densities are
%%SRC ch03 1692 1698
The supersymmetry variations used below are $Q_-\psi_+{}^I = +\ii\sqrt{2}F^I$, $Q_-\bar{\phi}_I = 0$, and $s_0\bar{F}^{\ddagger I} = F^I + \partial^I\Wb(\bar{\phi}) + \cdots$ for the antifield of $\bar{F}_I$. Alongside $(\ghc^A, \fhat{}_A)$ the matter sector contributes two off-shell $s_0$-covariant BPS letters, the antichiral scalar $\bar{\phi}_I$ and the BV-completed chiral fermion
%%SRC ch03 1702 1705
whose antifield term cancels $Q_-\psi_+{}^I$ off shell; the Yukawa terms add $-2\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\hat{\psi}_+{}^I$ to $s_0\fhat{}_A$.

\subsection{Single-Majorana BMHV continuation with chiral \texorpdfstring{$\gamma_5$}{gamma5} gauge coupling}\label{subsec:bmhv-majorana}

For chiral matter in an arbitrary unitary representation, such as $\mathbf{3}\oplus\bar{\mathbf{3}}$ or $\mathbf{3}$ of $\mathfrak{su}_3$, we keep a single four-component Majorana spinor per chiral multiplet, contracting dual indices with the reference pairing $\delta_{IJ}$ of a unitary basis of $\cR$:
%%SRC ch03 1710 1721
%%SRC ch03 1722 1722

%%SRC ch03 1724 1744

Inverting the free kinetic operator and computing $\{S_d, S_d\}_d$ separate the chiral four-dimensional propagation of $\Psi_{\mathcal{A}}{}^I$ from its hat propagation and fix both master-equation defects, BRST and supersymmetry.

%%SRC ch03 1748 1769

\begin{proof}
In~(a), $P_L\bar{\slashed{p}} = \bar{\slashed{p}}P_R$, $P_L\hat{\slashed{p}} = \hat{\slashed{p}}P_L$ and $\bar{\zeta}^{\mathcal{A}}(\hat{\gamma}^mP_L\xi)_{\mathcal{A}} = 0$ by Lemma~\ref{lem:bmhv-pp}; the last relation removes the hat derivative from $\bar{\zeta}^{\mathcal{A}}\{S_d, \Psi_{\mathcal{A}}{}^I\}_d$, and $\{S_d, \bar{F}^{\ddagger I}\}_d$ cancels the auxiliary piece $F^I$ as in four dimensions. Item~(b) follows from~\eqref{eq:bmhv-nonab-equiv}--\eqref{eq:bmhv-J-equiv}. In~(c), at $g = 0$ the scalar--fermion terms of the variation cancel through $\gamma^N\gamma^M\partial_N\partial_M = \partial^2$, which holds in $d$ dimensions, and the auxiliary terms cancel because $C_d\bar{\gamma}^\mu P_L$ and $C_d\hat{\gamma}^mP_L$ obey the same transposition rule. For the BRST part, lower the matter indices of the chiral generator with $\delta_{IJ}$ and split it into its antisymmetric and symmetric parts. The barred terms are gauge invariant. Varying the hat kinetic term, the term with $\hat{\partial}_m\ghc$ keeps the antisymmetric generator; in the term with $\ghc$ undifferentiated the antisymmetric generator gives one half of a total hat derivative, which removes one half of the first term after a second integration by parts, while the symmetric generator gives~\eqref{eq:bmhv-delta-brst}; the remaining half is~\eqref{eq:bmhv-dbrst-36}. The derivation is written out in the extended article (\ghkey{ext-dr}{Section~3.5.1}), and the vertex function of the variation is evaluated with explicit spinor components in \ghkey{dr-delta-brst}{the repository}.
\end{proof}

Both parts of $\Delta_{\mathrm{BRST}}$ enter the graphs below. The symmetric part cancels the non-covariant contractions on the Konishi pair and on $\hat{\psi}_+{}^I\hat{\psi}_+{}^J$; on $\hat{\psi}_+{}^I\fhat{}_B$ each part supplies one half of the covariant densities of the ghost triangle and of the ghost-mixing box. All surviving covariant contractions reduce by three universal identities, the representation bracket $[t_A, t_B] = \ii C^C{}_{AB}t_C$, the Jacobi identity of $C^A{}_{BC}$, and the $\fg$-invariance $(t_A)^{(M}{}_I\Wb^{JK)I} = 0 = y_{I(JK}(t_A)^I{}_{M)}$ of the superpotentials; we refer to them as the colour rules. To compare triangles, boxes and bubbles on one footing, every Feynman-simplex integral is pushed forward onto $R_1$ and its mirror cell $\bar{R}_1$, the copy of $R_1$ with $x'$ and $x''$ exchanged.

At a corner $x = e_i$ of the Feynman simplex, zero momentum on line $i$ fixes the momenta $(k', k'')$ of the two letters to one of the corner pairs $(p_1, p_2)$, $(p_2, p_1)$, $(0, p_1 + p_2)$, $(p_1 + p_2, 0)$: triangles span $R_1$ or $\bar{R}_1$, boxes repeat one corner, and bubbles sit at a corner. Grouping the lines with a common corner $k$ into fibres $I_k$, with fibre sums $y_k$, and integrating each fibre with the Euler--Dirichlet beta integral pushes every graph forward to an exact polynomial density on $R_1$ or $\bar{R}_1$ (or a point mass),
\begin{equation}\label{eq:bmhv-dirichlet-push}
\int_{\Delta_{n-1}}\prod_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i^{a_i}\,\ee^{\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{lines}}} x_i N_{k(i)}}\,\dd x
= \int_{\Delta_{K-1}}\prod_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}}\frac{y_k^{|a_k|+|I_k|-1}\prod_{i\in I_k}a_i!}{(|a_k|+|I_k|-1)!}\,\ee^{\sum_{\substack{k\in\{1,\dots,K\}\\\mathrm{corners}}} y_k N_k}\,\dd y,
\end{equation}
with $N_k$ the exponent at corner $k$, $k(i)$ the corner of line $i$ and $|a_k| := \sum_{\substack{i\in I_k\\\mathrm{corner\ fiber}}}a_i$; we refer to this as the Dirichlet pushforward.

\subsection{Worked example 3: the Konishi pair}\label{subsec:bmhv-konishi}

The third worked example is the pair of matter letters that builds the colour-open Konishi operator $\mathcal{O}_{\mathrm{Kon},I}{}^J := \bar{\phi}_I\hat{\psi}_+{}^J$, the operator whose one-loop lifting is the Konishi anomaly.

\begin{example}[The Konishi pair $\bar{\phi}_I(x')\,\hat{\psi}_+{}^J(x'')$ and the pair $\hat{\psi}_+{}^I(x')\,\hat{\psi}_+{}^J(x'')$]\label{ex:bmhv-konishi}
Both letters carry no hat remainder, $\{S_d, \mathcal{O}\}_d - s_0\mathcal{O} = 0$ by~\eqref{eq:bmhv-matter-bps-exact}, so the whole one-loop supercharge comes from the bulk cut $-\frac{1}{\hbar}(\Delta_{\mathrm{SUSY}} + \Delta_{\mathrm{BRST}})\,\mathcal{O}$ (Figure~\ref{fig:bmhv-matter-pure}). On the Konishi pair three graphs contribute: one with the supersymmetry breaking and two with the BRST breaking, each closing a matter line, a gaugino line and the chirality-preserving hat part of the Majorana propagator.
\end{example}

%%SRC ch03 1821 1826

Evaluating each panel with the master integrals~\eqref{eq:bmhv-hat-master} and the Dirichlet pushforward~\eqref{eq:bmhv-dirichlet-push}, and reading $\bar{\lambda}_{\dot{a}} \mapsto -\frac{1}{2}\partial_{+\dot{a}}\ghc$ by Lemma~\ref{lem:bmhv-representatives}(b), gives the per-diagram densities on $R_1$, in units of $\frac{\ii\sqrt{2}\,g^2}{32\pi^2}(\partial_{+\dot{a}}\ghc^C|_{x_1})(\partial_+{}^{\dot{a}}\ghc^E|_{x_2})$ on $\bar{\phi}_I\hat{\psi}_+{}^J$ and of $-\frac{2\ii g}{32\pi^2}$ on $\hat{\psi}_+{}^I\hat{\psi}_+{}^J$:
%%SRC ch03 1829 1839
%%SRC ch03 1840 1842
%%SRC ch03 1843 1845
At coincident points, with $\int_{R_1}\dd r_1\,\dd r_2 = \frac{1}{2}$ and $\partial_{+\dot{a}}\ghc^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$, the merged weight gives the class $s_1(\bar{\phi}_I\hat{\psi}_+{}^J) \equiv \frac{\ii\sqrt{2}\,g^2}{16\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}$ of Section~\ref{subsec:bmhv-covariant-census}; its trace $\mathcal{O}_{\mathrm{Kon},I}{}^I$ is lifted by the gaugino bilinear $\tr_\cR(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$, the Konishi anomaly with the coefficient of~\cite{Konishi,CDSW}, whose normalization is derived in Paper~III (Proposition~\IIIref{prop:konishi-norm}). The superpotential enters the Konishi pair through no graph at this order; it enters the other matter pairs through the single family $\Wb^{IJK}$ (panels (b1)--(b3)).

\subsection{The remaining pairs, diagram by diagram}\label{subsec:bmhv-mixed}

On the mixed gauge--matter pairs $\bar{\phi}_I\fhat{}_B$ and $\hat{\psi}_+{}^I\fhat{}_B$, and on the matter loop inside $\fhat{}_A\fhat{}_B$, the operator cut $\{S_d, \fhat{}_B\}_d - s_0\fhat{}_B$~\eqref{eq:bmhv-Ef} acts alongside the bulk cut (Figure~\ref{fig:bmhv-matter-mixed}).

%%SRC ch03 1849 1854

Pushing each panel forward onto $R_1$ gives the per-diagram weights on every surviving colour structure:
%%SRC ch03 1857 1873
All densities refer to the coordinates~\eqref{eq:R1-def}. On the sixth line the $\mathcal{O}(\xi^2)$ ghost-mixing box (b4) is the sum of four graphs, the insertion of $\Delta_{\mathrm{BRST}}^{\mathrm{sym}}$ or $\Delta_{\mathrm{BRST}}^{\mathrm{anti}}$ in both orientations; as in pure SYM, the loop momentum of the derivative coupling of $\Delta_{\mathrm{BRST}}$ pairs with a barred loop momentum through the second master integral of~\eqref{eq:bmhv-hat-master}, so its density carries momentum terms.

On the colour structure $\ii(t_F)^I{}_KC^F{}_{BE}$ the four graphs of the box (b4) push forward to the density $W_{\mathrm{box}} = 2r_1r_2 + (\text{terms linear in the external momenta})$, which equals $\frac{1}{2}r_1$ up to a total derivative on $R_1$ of a vector field with zero normal component on $\partial R_1$; it therefore integrates like $\frac{1}{2}r_1$ for every derivative pattern (extended article, \ghkey{ext-dr}{equation~(3.93)}; \ghkey{dr-box-ibp}{the box integration by parts}).

Adding the antisymmetric hat-gluon coupling of Lemma~\ref{lem:bmhv-general}(c) to the action removes $\Delta_{\mathrm{BRST}}^{\mathrm{anti}}$; the class of $s_1$ is the same on every pair and at every derivative order, through a finite redistribution of weights with no new pole. The census of every graph across all BPS pairs is in the repository (\ghkey{dr-majorana}{single-Majorana evaluation of every pair}).

Combining the per-diagram merges with Theorem~\ref{thm:bmhv-alld} yields the complete one-loop supercharge of the general four-dimensional $\mathcal{N}=1$ gauge theory directly in dimensional regularization.

%%SRC ch03 1956 1985

\begin{proof}
Sum all bridgeless one-loop graphs of~\eqref{eq:bmhv-s1} with $\Delta_0$ replaced by $\Delta_{\mathrm{SUSY}} + \Delta_{\mathrm{BRST}}$, each with and without one $\mathcal{O}(\xi^2)$ insertion of $S_{\lambda\ghc'}$, and both output representatives of Lemma~\ref{lem:bmhv-representatives}(b); the finite counterterms enter through $\{\delta S_1, \mathcal{O}\}$, a single-letter derivation that leaves the two-letter class unchanged. The per-diagram sums~\eqref{eq:bmhv-pure-matter-diag}--\eqref{eq:bmhv-mixed-matter-diag} cancel every non-covariant contraction between $\Delta_{\mathrm{SUSY}}$ and $\Delta_{\mathrm{BRST}}$, the surviving contractions reduce by the colour rules, and the Dirichlet pushforward~\eqref{eq:bmhv-dirichlet-push} pushes every graph forward to densities on $R_1$ and $\bar{R}_1$, which equal $1$ pointwise on the channels without $S_{\lambda\ghc'}$. On the channels with $S_{\lambda\ghc'}$, inside $\fhat\hat{\psi}_+$, $\hat{\psi}_+\fhat$, $\ghc\fhat$ and $\fhat\ghc$, the polynomial densities are traded for linear ones by integration by parts as in~\eqref{eq:bmhv-ibp-R1} and as for the box (b4) in Section~\ref{subsec:bmhv-mixed}; the boundary terms vanish or cancel along the diagonal shared by the two cells, and the densities merge to $1$. The chiral vertices of $W(\phi)$ pair with the chirality-preserving hat propagator on external BPS legs and cannot assemble the $\hat{\ell}^2$ numerator of a pole (Figure~\ref{fig:bmhv-matter-mixed}(c4)), and mass and linear terms lower the superficial degree of divergence, so no structure with $y_{IJK}$, masses or linear terms survives.
\end{proof}

Every graph of Definition~\ref{def:bmhv-general}, evaluated with symbolic colour and symbolically in the derivative generators of both letters, agrees with~\eqref{eq:all-16-general} colour structure by colour structure on every pair, output channel and ghost representative, in both versions of the scheme (\ghkey{dr-majorana-compare}{pair-by-pair comparison}, \ghkey{dr-taylor}{Taylor patterns}). The same kernel is obtained in Paper~II from the heat-kernel regularization (Paper~II, eq.~\IIref{eq:all-16-general}).

\subsection{The matter sector to all orders in \texorpdfstring{$g$}{g} and the ultraviolet truncation}\label{subsec:bmhv-matter-fullg}

Attaching further external gauge bosons upgrades every $\partial_{+\dot{a}}$ in~\eqref{eq:all-16-general} to $\nabla_{+\dot{a}}$ to all orders in $g$, through order-$g^3$ boxes, seagulls and non-abelian hat graphs, while power counting removes all poles at orders $g^{\ge 4}$ (Figure~\ref{fig:bmhv-matter-fullg}).

%%SRC ch03 2018 2023

Evaluating each panel shows how the order-$g^3$ rational weights complete the covariant derivatives of both output letters at once.

%%SRC ch03 2027 2062

\begin{proof}
At order $g^2$, contract the two terms of the pair $(\bar{\phi}_I, \fhat{}_B)$ in~\eqref{eq:all-16-general} with $\kappa^{IB}$. For the adjoint generators $(t_A)^I{}_J = \ii C^I{}_{AJ}$ and $\kappa^{AB}C^E{}_{AF}C^F{}_{BG} = -C_2(\fg)\delta^E{}_G$ they give $+4g^2C_2(\fg)(\partial_{+\dot{a}}\ghc^E)(\partial_+{}^{\dot{a}}\bar{\phi}_E)$ and $-4g^2C_2(\fg)(\partial_{+\dot{a}}\bar{\phi}_E)(\partial_+{}^{\dot{a}}\ghc^E)$, which add; with $\int_{R_1}\dd r_1\,\dd r_2 = \frac{1}{2}$ and $\partial_{+\dot{a}}\ghc \mapsto -2\bar{\lambda}_{\dot{a}}$ this is the class. The off-shell graphs add the equation-of-motion term of~\eqref{eq:bmhv-phif-g2-36}, which is $s_0$-exact on this contraction because the Yukawa part of $s_0(2\ii\lambda^{\ddagger -}{}_C)$ vanishes on $\kappa^{CD}\bar{\phi}_D$ by the antisymmetry of $C_{JCI}$. At order $g^3$ the bridgeless graphs of Figure~\ref{fig:bmhv-matter-fullg}(a1)--(b3) give the weights~\eqref{eq:bmhv-matter-g3-sum}; no graph with $\Delta_{\mathrm{BRST}}$, with the quartic part of $\Delta_{\mathrm{SUSY}}$ or with $S_{\lambda\ghc'}$ contributes to this channel. Comparing with the order-$g$ parts of $(\nabla_{+\dot{a}}\bar{\phi})^C$ and $(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$ fixes the split $\frac{5}{4} = 1 + \frac{1}{4}$ (\ghkey{dr-g3-matter}{graph by graph}). At orders $g^{\ge 4}$,~\eqref{eq:bmhv-power-count} gives $\omega = 1 - N_{V,\mathrm{ext}} \le -1$. Item~(2) follows as in the proof of Proposition~\ref{prop:bmhv-covariant}(2): once the bulk master equation holds, $d_1 = [s_1]$ preserves the gauge-invariant BPS ring, and a two-letter covariant word is fixed by its two-field truncation.
\end{proof}

The adjoint trace above uses the gauge-invariant reference pairing of a real basis. When the pairing is not invariant, for the adjoint in a complex basis or for an adjoint block accompanied by complex representations, four order-$g^3$ graphs carry non-covariant contractions from the chirality-preserving part of the Majorana propagator, and no other one-loop graph cancels them: the matter loops break the BRST identity of the gaugino sector by a finite amount, and the finite counterterm that restores it also completes $s_1$. The matter-loop insertion of $\Delta_{\mathrm{BRST}}$ with external $(\ghc, \lambda, \bar{\lambda})$ at order $g^3$ is a pure $\lambda\bar{\lambda}\,\partial\ghc$ structure, because the matter ring routes no momentum through the inserted vertex. The bulk master equation is therefore restored at this order by a finite non-invariant counterterm $N_{ABE}\lambda_-{}^A\bar{\lambda}^BV_+{}^E$ in $\delta S_1$, fixed by
\begin{equation}\label{eq:bmhv-g3-restoring}
s_{\mathrm{BRST}}\big(N_{ABE}\,\lambda_-{}^A\bar{\lambda}^BV_+{}^E\big) = -\big\langle\Delta_{\mathrm{BRST}}\big\rangle_{\ghc\lambda\bar{\lambda}},
\end{equation}
which vanishes for a real representation in a real basis. Through the antifield $\lambda^{\ddagger -}$ in $\fhat{}_B$ its bracket adds to $s_1(\eta^{IB}\bar{\phi}_I\fhat{}_B)$ a multiple of $\eta^{CB}N_{BDE}\bar{\phi}_C\bar{\lambda}^DV_+{}^E$; for the adjoint in a complex basis the graphs together with this bracket give the covariant completion of~\eqref{eq:bmhv-phif-g2-36} with the weights $\frac{5}{4} = 1 + \frac{1}{4}$ of~\eqref{eq:bmhv-matter-g3-sum} (\ghkey{dr-g3-restoring}{order-$g^3$ counterterm}, \ghkey{dr-g3-matter}{order-$g^3$ matter graphs}).

For a single multiplet, and for the adjoint with complex blocks in a block basis once the one-site antifield term of the complex blocks is added, the completion is covariant up to the gaugino equation-of-motion operator, which vanishes on BPS states. When the reference pairing joins the adjoint block to complex blocks, non-covariant residues of $0.49$ and $0.56$ remain for $\mathfrak{su}_3$ with $\mathbf{8}\oplus\mathbf{3}\oplus\bar{\mathbf{3}}$ and $\mathbf{8}\oplus\mathbf{3}$; the completion of Proposition~\ref{prop:bmhv-matter-fullg}(2) holds there for the classes.

\subsection{Assembled covariant results for every pair class}\label{subsec:bmhv-covariant-census}

At coincident points, where $\int_{R_1}\dd r_1\,\dd r_2 = \frac{1}{2}$, each pair class follows from~\eqref{eq:bmhv-alld} or~\eqref{eq:all-16-general} through the lift~\eqref{eq:bmhv-lift}, $\partial_{+\dot{a}}\ghc^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$ and $\partial_{+\dot{a}} \mapsto \nabla_{+\dot{a}}$ on the other letters, modulo $\im s_0$:
%%SRC ch03 2118 2128
together with the mirror pairs, obtained by $x' \leftrightarrow x''$, and the zero classes on $(\ghc, \ghc)$, $(\ghc, \bar{\phi})$, $(\ghc, \hat{\psi}_+)$, $(\bar{\phi}, \bar{\phi})$ and on the gaugino pairs $(\bar{\lambda}, \bar{\lambda})$ and $(\bar{\lambda}, \partial\ghc)$.

\subsection{A non-BPS matter composite}\label{subsec:bmhv-nonbps-matter}

Theorem~\ref{thm:bmhv-nonbps}(2) shows by nilpotency that an $s_0$-exact composite stays exact at one loop; the graphs exhibit the mechanism.
\begin{example}[Explicit graphs on a non-BPS composite]\label{ex:bmhv-nonbps-phi}
Take the simplest non-BPS matter composite, $\mathcal{W}_{\dot{a}} = \kappa^{AB}\bar{\phi}_A(\nabla_{-\dot{a}}\phi)_B$ with $s_0\mathcal{W}_{\dot{a}} = -\ii\sqrt{2}\,\kappa^{AB}\bar{\phi}_A(\nabla_{-\dot{a}}\psi_-)_B$ at $\ghc = 0$, for one adjoint chiral multiplet in a real basis with $\Delta_{\mathrm{BRST}} = 0$ and $W = \Wb = 0$. Both operators have vanishing operator cut by Lemma~\ref{lem:bmhv-pp}, and conservation of $J_L$ leaves two channels, $(\bar{\phi}, \psi_-)$ and $(\bar{\lambda}, V_{-\dot{a}})$, for the bulk-cut graphs on $\mathcal{W}_{\dot{a}}$. Their non-vanishing values, $\pm\frac{\sqrt{2}}{24}$ and $\pm\frac{\sqrt{2}}{12}$ in the first channel and $\pm\frac{\ii}{12}$ in the second, in units of $\frac{g^2C_2(\fg)}{16\pi^2}$, cancel in pairs within each channel, and no graph reaches $s_1(s_0\mathcal{W}_{\dot{a}})$ (\ghkey{dr-nonbps}{evaluation of the non-BPS graphs}). What remains is the canonical rescaling $\{S, z_\phi\int\dd^4x\,\phi^I\phi^\ddagger{}_I\}$ of~\eqref{eq:working-action-ambiguity}, with $z_\phi$ the rescaling of $\phi$ relative to $\psi$, and at $\ghc = \Phi^\ddagger = 0$
%%SRC ch03 2211 2214
so the identity $s_1(s_0\mathcal{W}) = -s_0(s_1\mathcal{W})$ of~\eqref{eq:bmhv-nonbps-exact} holds term by term, with explicit $s_0$-primitive $z_\phi\mathcal{W}$.
\end{example}

At one loop the kernel~\eqref{eq:all-16-general} depends neither on the cubic anomaly trace nor on the finite counterterms restoring the bulk master equation~\cite{BIMS2020}: an order-$\hbar$ counterterm meets $\mathcal{O}$ at tree level and acts on BPS words as a derivation, one letter at a time (Paper~III, Theorem~\IIIref{thm:ren-bracket}).
