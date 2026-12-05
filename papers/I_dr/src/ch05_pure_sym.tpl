\section{Pure \texorpdfstring{$\mathcal{N}=1$}{N=1} SYM: every letter to all orders in the coupling}\label{sec:pure-sym}

This section evaluates the one-loop formula~\eqref{eq:bmhv-s1} on the letters of Section~\ref{subsec:bmhv-letters}: the letters $(\ghc^A, \fhat{}_A)$ to all orders in $g$, the gaugino--ghost equivalence, every derivative pattern and the external gauge legs (the second worked example, Section~\ref{subsec:bmhv-allorders}), and the non-BPS letters.

\subsection{The letters \texorpdfstring{$(\ghc^A, \fhat{}_A)$}{(c, f)} to all orders in \texorpdfstring{$g$}{g}}\label{subsec:bmhv-fullg-pure}

The finite restoring counterterm drops out of these words: $\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}$ of~\eqref{eq:bmhv-full-finite-ct} depends on $V_\mu{}^A$ and on $\lambda^{\ddagger +}{}_A$ alone (since $(\gamma_5\xi_0)_\alpha = (-1, 0, 0, 0)_\alpha$), whereas $(\ghc^A, \fhat{}_A, \bar{\lambda}_{\dot{a}}{}^A)$ depend on $(\ghc, V_\mu, \bar{\lambda}_{\dot{a}}, \lambda^{\ddagger -})$. Figure~\ref{fig:bmhv-composite} draws every contributing diagram class with its external supersymmetry-ghost legs.

%%SRC ch03 733 738

The theorem below collects the value of every diagram class of the figure (\ghkey{dr-engine}{one-loop engine}, \ghkey{dr-g2split}{per-graph split}, \ghkey{dr-master}{master integrals}); its first item is the single-letter variation, on which the two-letter results build.

%%SRC ch03 742 798

\emph{Step 2: $\ghc^A\fhat{}_B$ and $\fhat{}_A\ghc^B$, panels (a3), (a4), (b2).} On $\ghc^A\fhat{}_B$ the operator cut is $+2\ii\,\ghc^A\Gamma^m(\hat{\nabla}_m\lambda_+)_B$, while $-\frac{1}{\hbar}\Delta_0\,(\ghc\fhat)$ vanishes on two-site channels by ghost-number conservation. The two orientations of $\Gamma_{\mathrm{tri},\ghc\lambda}$ at $\mathcal{O}(\xi)$ (weight $\int_{\Delta_2}x_1\,\dd^2x = \frac{1}{6}$ each) and the two zero-momentum boxes $\Gamma_{\mathrm{box},S_{\lambda\ghc'}}$ at $\mathcal{O}(\xi^2)$ give equal halves at order $g^2$,
%%SRC ch03 801 804
At order $g^3\xi$ the gaugino-attachment ($+1$) and three-gluon-attachment ($-1$) boxes in (b2) covariantize $\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}D} \mapsto (\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$ by the Jacobi identity (Section~\ref{subsec:bmhv-extV}), the box $\Gamma_{\mathrm{box},\mathrm{gh}^2}$ cancels, $+\frac{1}{6} - \frac{1}{6} = 0$, and the connected antifield box supplies the $\lambda^{\ddagger -}\ghc\ghc$ term. Adding $s_0\mathcal{O}_1 - (s_0\mathcal{O})_1$ and reading $\bar{\lambda}^{\dot{a}D}\partial_{+\dot{a}}\ghc^E$ through $\partial_{+\dot{a}}\ghc^E \mapsto -2\bar{\lambda}_{\dot{a}}{}^E$ modulo $\im s_0$ (Proposition~\ref{prop:bmhv-gaugino-equiv}) gives~\eqref{eq:bmhv-flb}.

%%SRC ch03 807 818
The class shares of (a1) and (a2) are therefore $\frac{1}{3}$ and $\frac{2}{3}$ of~\eqref{eq:bmhv-ff}; the coefficient $+\frac{4}{3} = \frac{8}{3} + \frac{8}{3} - 4$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ collects all three families, and $-\frac{2}{3}$ comes from (a2) alone. Contracting~\eqref{eq:bmhv-ff} with $\kappa^{AB}$ uses $\kappa^{AB}C^E{}_{AF}C^F{}_{BG} = \kappa^{AB}C^F{}_{AG}C^E{}_{BF} = -C_2(\fg)\delta^E{}_G$, and the two terms add to the class. At order $g^3$ (b3) the graphs of Section~\ref{subsec:bmhv-g3-explicit} cancel all $V_{-\dot{a}}$, $\lambda_a$ and $\partial_{-\dot{a}}$ structures and fix the coefficient $+\frac{g}{2}$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$. At order $g^4$ (b4) the pentagon and box families sum, with no free parameter, to $(-\frac{7}{48})_{\mathrm{lin}\times\mathrm{lin}} + (+\frac{19}{48})_{\mathrm{lin}\times\mathrm{nl}} + (-\frac{30}{48})_{\mathrm{nl}\times\mathrm{nl}} = -\frac{3}{8} = -\frac{1}{2} + \frac{1}{8}$, the order-$g^4$ coefficient of the right-hand side of~\eqref{eq:bmhv-glueball-fullg}: $\frac{1}{8}$ is the order-$g^4$ part of $\frac{1}{2}gCV_+V_+\mathsf{E}$, the order-$g^4$ parts $\pm\frac{1}{6}$ of the other two exact terms cancelling, and the coefficient $\frac{g}{6}$ would give $\frac{1}{24}$ instead.
\end{proof}


\subsection{Order-\texorpdfstring{$g^3$}{g\^{}3} graphs on the glueball and the completion of \texorpdfstring{$\mathcal{B}_{\mathrm{glue}}^{(1)}$}{B\_glue}}\label{subsec:bmhv-g3-explicit}

The order-$g^3$ graphs are the one-loop scattering of a gaugino and two gluons off the glueball; they decide how the nonlinear parts of $\nabla_{+\dot{a}}\fhat$ and of the $\lambda_-$ equation of motion enter. Five graph families occur, boxes, triangles with the quartic vertex, curvature triangles, hat-gluon triangles and bubbles, all evaluated at general off-shell momenta. The four structures of~\eqref{eq:bmhv-glue-T} are related by one identity, which lets the three-field data fix the last coefficient of $\mathcal{B}_{\mathrm{glue}}^{(1)}$.


%%SRC ch03 919 926

\begin{proof}
Invariance of $\kappa$ and the product rule with~\eqref{eq:bmhv-fpp-def} write the left-hand side as $\partial_{+\dot{a}}(\kappa_{AB}\fpp{}^A\bar{\lambda}^{\dot{a}B} + V_+{}^{\dot{a}B}\mathsf{E}_B)$, whose three-field part vanishes by $X^{\dot{a}}Y^{\dot{b}} - X^{\dot{b}}Y^{\dot{a}} = \varepsilon^{\dot{a}\dot{b}}X_{\dot{c}}Y^{\dot{c}}$ applied to the antisymmetric pair of gluons. Independence follows from the two- and three-field matrix elements.
\end{proof}

At three fields the lemma trades $\frac{1}{2}gCV_+V_+\mathsf{E}$ for the other three structures, so the order-$g^3$ data on $(\bar{\lambda}, V, V)$ fix the explicit $VV\lambda^{\ddagger -}$ coefficient of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ once the order-$g^2$ data have fixed the other two.


The order-$g^3$ graphs then fix the explicit coefficient $\frac{g}{2}$ of $\mathcal{B}_{\mathrm{glue}}^{(1)}$ and show that it has no explicit ghost term. In units of $\frac{g^nC_2(\fg)}{16\pi^2}$, at $\ghc = \Phi^\ddagger = 0$ the order-$g^3$ graphs give
%%SRC ch03 942 945
the coefficient $\frac{g}{6}$ in place of $\frac{g}{2}$ would require $(\frac{11}{3}, \frac{2}{3}, -\frac{1}{3})$ on the right instead. At order $g^4$ on $(\bar{\lambda}, V, V, V)$ the four structures span one direction, and the pentagon and box sum $-\frac{3}{8} = -\frac{1}{2} + \frac{1}{8}$ of the proof of Theorem~\ref{thm:bmhv-vs-hk} fixes the same coefficient ($\frac{1}{24}$ instead of $\frac{1}{8}$ with $\frac{g}{6}$). With one external ghost and one external $\lambda^{\ddagger -}$, the graphs with the BRST antifield vertex and the ghost--gluon vertex give at orders $g^2$ and $g^3$ exactly the ghost part of $s_0\mathcal{B}_{\mathrm{glue}}^{(1)}$,
%%SRC ch03 949 951
where $\frac{g}{6}$ would reverse the sign of the second coefficient; no other ghost channel exists at $\mathcal{O}(\xi^1)$.\footnote{The $\mathcal{O}(\xi^2)$ channels, which carry the antifield lines of $\Delta_0$ or the antighost through the gauge-fixing mixing, are outside these graphs; the difference of the two sides of~\eqref{eq:bmhv-glueball-fullg} is $s_0$-closed and vanishes on every $\mathcal{O}(\xi^1)$ channel.}



On the glueball each family is gauge covariant by itself, whereas single graphs within a family are not; at order $g^3$ the family sums on the three independent structures of~\eqref{eq:bmhv-glue-g3} are $(\frac{4}{3}, 3, -\frac{2}{3})$ for the boxes, $(-\frac{1}{3}, -\frac{2}{3}, 1)$ for the curvature triangles and $(-5, -15, 5)$ for the hat-gluon triangles, and the per-graph values are listed in the repository (\ghkey{dr-offshell}{off-shell graphs of this section}).

With open colour indices the one-site graphs at order $g^3$ equal $s_1(\fhat{}_A)\fhat{}_B + \fhat{}_As_1(\fhat{}_B)$ with~\eqref{eq:bmhv-s1-fhat}, and the two-site graphs the covariant completion of~\eqref{eq:bmhv-ff} plus an $s_0$-exact term and the two-site counterpart of the residual of~\eqref{eq:bmhv-s1-fhat} (\ghkey{dr-open}{open-index evaluation}).

\subsection{The non-abelian equivalence \texorpdfstring{$\bar{\lambda}_{\dot{b}}{}^B \equiv -\frac{1}{2}(\nabla_{+\dot{b}}\ghc)^B$}{lambda-bar = -1/2 nabla c} and the physical \texorpdfstring{$Q_1$}{Q\_1}}\label{subsec:bmhv-gaugino-equiv}

The outputs above are written in raw fields and antifields, whereas physical semi-chiral operators at ghost number zero are built from $\bar{\lambda}_{\dot{b}}{}^B$ and $\fpp{}^A$. We now establish the exact non-abelian relation between $\bar{\lambda}_{\dot{b}}{}^B$ and $(\nabla_{+\dot{b}}\ghc)^B$, show how its contraction with a covariant composite places the full covariant derivative on the partner letter, and verify it on the BMHV diagrams of $\fhat{}_A\bar{\lambda}_{\dot{b}}{}^B$ (Figure~\ref{fig:bmhv-gaugino-equiv}).

%%SRC ch03 1026 1031

%%SRC ch03 1035 1062

\begin{proof}
Item~(1): $s_{\mathrm{BRST}}(\nabla_{+\dot{b}}\ghc)^B = -s_{\mathrm{BRST}}^2V_{+\dot{b}}{}^B = 0$ and $Q_-(\nabla_{+\dot{b}}\ghc)^B = -2gC^B{}_{DE}\ghc^D\bar{\lambda}_{\dot{b}}{}^E$ give the second equation of~\eqref{eq:bmhv-nonab-equiv}, and the first is the last equation of~\eqref{eq:bmhv-letters} solved for $\bar{\lambda}_{\dot{b}}{}^B$. Multiplying by $J_B$, the two connection terms of $s_0(J_BV_{+\dot{b}}{}^B)$ cancel after relabelling, which gives the first relation of~\eqref{eq:bmhv-J-equiv}; varying $\mathcal{K}(V_+, J)$ in the same way, the terms $(\partial_+\ghc)V_+J$ and $g^2\ghc V_+V_+J$ cancel by the Jacobi identity. Inserting $\bar{\lambda} = -\frac{1}{2}\nabla_+\ghc$ into~\eqref{eq:bmhv-flb} and~\eqref{eq:bmhv-ff} gives the displayed classes. Item~(2): the triangles of Figure~\ref{fig:bmhv-gaugino-equiv}(a), (b), integrated with~\eqref{eq:bmhv-hat-master} and read through $\bar{\lambda}_{\dot{a}}{}^C(p) \mapsto -\frac{\ii}{2}p_{+\dot{a}}\ghc^C(p)$, sum to $\frac{1}{6}(p_{1,+\dot{b}} + 2p_{2,+\dot{b}})(-p_{1,+\dot{a}}p_{2,+}{}^{\dot{a}})$ in a common normalization. The ratio $\frac{1}{3}:\frac{2}{3}$ is that of the derivative weights $\int_{R_1}r_1\,\dd r_1\,\dd r_2 = \frac{1}{6}$ and $\int_{R_1}(r_1 + r_2)\,\dd r_1\,\dd r_2 = \frac{1}{3}$ of the bilocal kernel of Theorem~\ref{thm:bmhv-alld} below, which neither cut has alone, and the order-$g^3$ boxes covariantize the derivatives as in Step~2 of the proof of Theorem~\ref{thm:bmhv-vs-hk}.
\end{proof}

\subsection{Worked example 2: derivative patterns and external gauge legs}\label{subsec:bmhv-allorders}

By Proposition~\ref{prop:bmhv-gaugino-equiv}, every classical BPS word of pure $\mathcal{N}=1$ SYM reduces in $s_0$-cohomology to covariant-derivative towers on $(\ghc^A, \fhat{}_A)$. Separated-point products encode all towers at once: the Taylor coefficients of $\fhat{}_A(x')\,\fhat{}_B(x'')$ in $(x' - x)^{+\dot{a}}$ and $(x'' - x)^{+\dot{a}}$ are the words $(\partial_+^I\fhat{}_A)(x)(\partial_+^J\fhat{}_B)(x)$, with $\partial_+^I = \partial_{+\dot{a}_1}\cdots\partial_{+\dot{a}_k}$ for a multi-index $I$. Both the derivative patterns and the higher orders in $g$ follow from a geometric property of the graphs: the Feynman parameters of a contributing one-loop triangle are the coordinates of the two-simplex
%%SRC ch03 1084 1088
whose points interpolate along the segment from $x'$ to $x''$. Combining the denominators $D_i = (\ell + P_i)^2$ of an $n$-line graph with Feynman parameters $x_i$ and shifting $\ell \mapsto \ell - \sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i$ gives $(\ell^2 + \Delta_x)^n$ with
where $\Delta_x = \sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i^2 - (\sum_{\substack{i\in\{1,\dots,n\}\\\mathrm{internal\ lines}}}x_iP_i)^2$; on holomorphic external momenta ($P_i\cdot P_j = 0$) $\Delta_x$ vanishes, and at general momenta the master integrals~\eqref{eq:bmhv-hat-master} are independent of it. Figure~\ref{fig:bmhv-feynman-cell} draws the three graph types with the Feynman parameter of every internal line.

%%SRC ch03 1101 1169

The lemma below turns the picture into a statement about every contributing order-$g^2$ graph.

%%SRC ch03 1173 1185

\begin{proof}
A three-propagator $1/\eps$ pole requires numerator loop degree two. The vertex~\eqref{eq:bmhv-Ef} carries one hat factor and hat momenta contract with hat momenta alone, so the pole is saturated by $\hat{\ell}^2$; terms of higher barred degree integrate by~\eqref{eq:bmhv-hat-master} to $\bar{g}^{\mu\nu}$, possibly times $\Delta_x$, and drop out by a charge count. The barred rotation group $\SU(2)_+\times\SU(2)_-$ is exact in BMHV, because its generators commute with $\gamma_5$ and with every hat generator, so every graph conserves the Cartan charge $J_L$ of $\SU(2)_+$ ($\pm\frac{1}{2}$ on a lower undotted index $\pm$; $Q_-$ carries $-\frac{1}{2}$). On $(\partial_+^{m_1}\fhat{}_A)(\partial_+^{m_2}\fhat{}_B)$ the output carries $J_L = \frac{3}{2} + \frac{m_1+m_2}{2}$ and consists of one gaugino, one gluon and $m_1 + m_2 + 2$ momenta; the parity of dotted indices selects $\bar{\lambda}_{\dot{a}}$, and the largest charge of this content equals the required one exactly when every gluon is $V_{+\dot{a}}$ and every momentum $p_{+\dot{a}}$. So no $V_{-\dot{a}}$, $p_{-\dot{a}}$, $p_i\cdot p_j$ or $\Delta_x$ occurs in any output; the same count saturates on the ghost pair. The Feynman parametrization $\frac{1}{D_1D_{\mathrm{m}}D_2} = 2\int_{R_1}\frac{\dd r_1\,\dd r_2}{(\ell^2+\Delta_x)^3}$ puts the measure on $R_1$; at the corners momentum conservation fixes $(k', k'')$ to $(p_1+p_2, 0)$ at $(0,0)$, to $(0, p_1+p_2)$ at $(1,0)$ and to $(p_1, p_2)$ at $(0,1)$, and affine interpolation gives~\eqref{eq:bmhv-feynman-cell}. Item~(b) follows from momentum conservation at the two-valent vertex $S_{\lambda\ghc'}$.
\end{proof}

The charge count says that the BPS letters behave as highest-weight states of $\SU(2)_+$: their outputs saturate $J_L$, so the evanescent loop integrals produce no antiholomorphic structure at any momenta. What off-shell outputs carry beyond the simplex densities is the $\lambda_-$ equation of motion, an $s_0$-exact shift by a higher-derivative $\lambda^{\ddagger -}$ operator counterterm in~\eqref{eq:working-ambiguity}. Summing the individual weights cancels every explicit $(r_1, r_2)$-dependence and leaves the flat measure on $R_1$ at every derivative order (\ghkey{dr-alld}{every derivative pattern}, \ghkey{dr-split-density}{per-diagram densities}).

%%SRC ch03 1203 1237


\subsubsection{Holomorphic derivatives inside the graphs}\label{subsec:bmhv-deriv-diagrams}

A holomorphic derivative $\partial_{+\dot{b}}$ on a letter at the operator point multiplies the operator vertex by $\ii k_{+\dot{b}}$, with $k$ the total momentum entering that letter; nothing else in the graph changes. Figure~\ref{fig:bmhv-deriv-diagrams} draws this factor on the triangles of the glueball pair and on the ghost-mixing box.

%%SRC ch03 1264 1332

Take the triangle $\Gamma_{\mathrm{tri},gg}$ of Figure~\ref{fig:bmhv-deriv-diagrams}(a), with the cut on $\fhat{}_A(x')$ and $\partial_{+\dot{b}}$ on $\fhat{}_B(x'')$, and route the loop momentum along the line from $x'$, so that the letters receive $k' = -\ell$ and $k'' = \ell + p_1 + p_2$. After the shift $\ell = l - (1 - r_1)p_1 - (1 - r_1 - r_2)p_2$ of the Feynman parametrization the derivative adds the factor $\ii(l + r_1p_1 + (r_1 + r_2)p_2)_{+\dot{b}}$ to the underived numerator, whose pole is saturated by $\hat{l}^2$. The loop momentum $l_{+\dot{b}}$ pairs with a barred $l$ into $\int\hat{l}^2\bar{l}_\mu\bar{l}_\nu/(l^2 + \Delta_r)^3$, a finite multiple of $\bar{g}_{\mu\nu}\Delta_r$, which vanishes on holomorphic momenta and drops out at general momenta by the charge count of Lemma~\ref{lem:bmhv-feynman-cell}. The derivative therefore acts as the affine factor $\ii(r_1p_1 + (r_1 + r_2)p_2)_{+\dot{b}}$ times the density $r_1$ of Step~1 in the proof of Theorem~\ref{thm:bmhv-alld}; in position space $\ii p_{i,+\dot{b}}$ is $\partial_{+\dot{b}}$ on the output at $x_i$:
%%SRC ch03 1345 1348
A derivative on $\fhat{}_A$ gives the factor $\ii k'_{+\dot{b}} \mapsto \ii((1 - r_1)p_1 + (1 - r_1 - r_2)p_2)_{+\dot{b}}$ in the same way, and every other triangle behaves identically, because its pole is also saturated by $\hat{l}^2$ with three propagators. The exponential $\ee^{\theta'\cdot\nabla}$ on $\fhat{}_A$ and $\ee^{\theta''\cdot\nabla}$ on $\fhat{}_B$, with constant holomorphic displacements, generates all factors at once and moves the two outputs to the interpolated points of the displaced letters $x' + \theta'$ and $x'' + \theta''$, so each triangle evaluates its own density on the shifted arguments and the merged density is the Hermite--Genocchi divided difference~\eqref{eq:bmhv-alld-gen}. Diagram by diagram, the first-order weights of $\partial_{+\dot{b}}$ on $(p_1, p_2)$ are $(\frac{1}{12}, \frac{1}{8})$ from $\Gamma_{\mathrm{tri},gg}$ and $(\frac{1}{12}, \frac{5}{24})$ from $\Gamma_{\mathrm{tri},3g}$ on the first structure of~\eqref{eq:bmhv-alld}, and $(\frac{1}{24}, \frac{1}{12})$ and $(\frac{1}{8}, \frac{1}{4})$ on the second; each pair sums to $(\frac{1}{6}, \frac{1}{3})$, the Taylor coefficient of the flat density, so that
%%SRC ch03 1379 1385
and the second-order pattern carries the weights $\frac{1}{12}, \frac{1}{8}, \frac{1}{4}$ on the outputs with both derivatives at $x_1$, one at each point, and both at $x_2$. On the ghost pair the $\mathcal{O}(\xi^2)$ boxes of Figure~\ref{fig:bmhv-deriv-diagrams}(c) have four propagators, and the loop momentum of $\ii k'_{+\dot{b}}$ pairs with a barred loop momentum of $S_{\lambda\ghc'}$ into the second master integral of~\eqref{eq:bmhv-hat-master}; this is the origin of the term linear in $x'' - x'$ in $W_{S_{\lambda\ghc'}}$, and each box gives
%%SRC ch03 1389 1393
which matches each triangle at first order, as the boundary-free integration by parts~\eqref{eq:bmhv-ibp-R1} requires (\ghkey{dr-deriv}{derivative orders on the glueball pair}, \ghkey{dr-cf-deriv}{on the ghost pair}).

\subsubsection{Parallel transport and the completion to all orders in \texorpdfstring{$g$}{g}}

At nonzero coupling, separated-point products become gauge covariant through straight-line parallel transport, which upgrades~\eqref{eq:bmhv-alld} to all orders in $g$ on arbitrary towers of holomorphic covariant derivatives. Two inputs force the form of the result: transport generates symmetrized covariant strings, and the commutator of two holomorphic covariant derivatives is itself a letter.

\begin{proposition}[Parallel transport, symmetrized $\nabla_+$ strings, and the completion to all orders in $g$]\label{prop:bmhv-covariant}
Let $X$ be a field in a finite-dimensional representation $(\mathcal{V}, \rho_{\mathcal{V}})$ of $\fg$, with $\nabla_\mu X = \partial_\mu X - \ii gV_\mu{}^A\rho_{\mathcal{V}}(t_A)X$, and $\mathcal{U}_{\mathrm{pt}}(x, y) = \mathcal{P}\exp\big(-\ii g\int_0^1\dd u\,(y - x)^\mu V_\mu{}^A(x + u(y - x))\,\rho_{\mathcal{V}}(t_A)\big)$ the straight-line transporter from $y$ to $x$.
\begin{enumerate}[label=(\arabic*),leftmargin=*]
  \item Along holomorphic displacements $\alpha^+ = (\alpha^{+\dot{a}}, 0)$ the Taylor expansion of $\mathcal{U}_{\mathrm{pt}}(x, x + \alpha^+)X(x + \alpha^+)$ contains the totally symmetrized holomorphic covariant derivatives alone, and an antisymmetrized pair produces the self-dual curvature letter:
%%SRC ch03 1405 1410
  \item Dressing each bilocal input and each interpolated output at $x_1, x_2 \in [x', x'']$ by $\mathcal{U}_{\mathrm{pt}}(x, x_i)$, the two-letter part of $[s_1]$ on every gauge-invariant pure-SYM word in symmetrized covariant derivatives of $\fpp$ and $\bar{\lambda}$ equals, to all orders in $g$, the Taylor coefficient of~\eqref{eq:bmhv-alld} read through the lift
%%SRC ch03 1412 1415
  on the output letters. At zero derivatives this reproduces~\eqref{eq:bmhv-glueball-fullg}, and words of three or more covariant letters arise from the commutators~\eqref{eq:bmhv-nabla-commutator} alone.
\end{enumerate}
\end{proposition}

\begin{proof}
Along $x + s\alpha^+$, $\frac{\dd}{\dd s}\big(\mathcal{U}_{\mathrm{pt}}(x, x + s\alpha^+)X(x + s\alpha^+)\big) = \mathcal{U}_{\mathrm{pt}}(x, x + s\alpha^+)(\alpha^{+\dot{a}}\nabla_{+\dot{a}}X)(x + s\alpha^+)$, and iterating at $s = 0$ gives Taylor coefficients that see the symmetric part of the string alone. In any representation $[\nabla_\mu, \nabla_\nu]X = -\ii gf_{\mu\nu}{}^A\rho_{\mathcal{V}}(t_A)X$; its contraction with $\sigma^\mu{}_{+\dot{a}}\sigma^\nu{}_{+\dot{b}}$ is antisymmetric in $\dot{a}\dot{b}$ and equals $-\varepsilon_{\dot{a}\dot{b}}\fpp{}^A$ times $-\ii g\rho_{\mathcal{V}}(t_A)X$ by~\eqref{eq:bmhv-fpp-def} and $\varepsilon^{\dot{a}\dot{b}}\varepsilon_{\dot{a}\dot{b}} = -2$, which is item~(1). For item~(2), $\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}$ restores $\hat{s}^2 = 0$, so $s_1$ induces $d_1 = [s_1]$ on $\BPS_1$ (Definition~\ref{def:bps-pages}), the ring of gauge-invariant words in symmetrized covariant derivatives of $\fpp$ and $\bar{\lambda}$. A two-letter word with symmetrized strings is fixed by its two-field truncation, because the gauge-field terms of covariant derivatives carry at least three fields and any reordering costs an extra letter $\fpp$ by item~(1). Its coefficients are therefore fixed to all orders in $g$ by the order-$g^2$ graphs~\eqref{eq:bmhv-alld}, the transported kernel is covariant by item~(1), and~\eqref{eq:bmhv-nonab-equiv} gives the second rule of~\eqref{eq:bmhv-lift}. Paper~III develops this covariantization to all loops (Proposition~\IIIref{prop:connection}).
\end{proof}

\subsubsection{External gauge fields \texorpdfstring{$V_{+\dot{a}}$}{V+} and the assembly of \texorpdfstring{$\nabla_{+\dot{a}}$}{nabla+}}\label{subsec:bmhv-extV}

Proposition~\ref{prop:bmhv-covariant} fixes the all-order result by gauge covariance; we now exhibit the graphs that realize it at the first order where it is visible, with one external gluon $V_{+\dot{a}}$. An external gluon attaches to an internal line through a cubic vertex (a box), through the quartic vertex (a seagull), or to the operator itself: through $g\partial_g\fhat$, through the hat gluon of the cut~\eqref{eq:bmhv-Ef}, or through the order-$g$ part of $\nabla_{+\dot{b}}$ on a letter with derivatives. With the canonical dimensions $\Delta_{\mathrm{can}}(V) = \Delta_{\mathrm{can}}(\bar{\phi}) = 1$, $\Delta_{\mathrm{can}}(\lambda) = \Delta_{\mathrm{can}}(\psi) = \frac{3}{2}$, $\Delta_{\mathrm{can}}(\ghc) = 0$, $\Delta_{\mathrm{can}}(\fhat) = 2$, $\Delta_{\mathrm{can}}(\xi) = -\frac{1}{2}$, a graph of $s_1\mathcal{O}$ at order $\xi^k$ with external fields $\Phi_1, \dots, \Phi_m$ has a local part with
%%SRC ch03 1438 1440
powers of the external momenta, and a $1/\eps$ pole of the evanescent numerator requires $\omega \ge 0$. Each additional external gluon raises the order in $g$ by one and lowers $\omega$ by one: on $\fhat{}_B$ and on $\ghc^A\fhat{}_B$ the orders $g^2, g^3, g^4$ have $\omega = 1, 0, -1$, on $\kappa^{AB}\fhat{}_A\fhat{}_B$ the order $g^n$ has $\omega = 4 - n$, and on $\bar{\phi}_I\fhat{}_B$ the outputs $\bar{\phi}\bar{\lambda}V^{N_{V,\mathrm{ext}}}$ have $\omega = 1 - N_{V,\mathrm{ext}}$. So order $g^3$ is the last one to compute on these letters (Figure~\ref{fig:bmhv-extV}).

%%SRC ch03 1445 1541

On the single letter $\fhat{}_B$ the order-$g^2$ graph gives the equation of motion $-2g^2C_2(\fg)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}})_B$; at order $g^3$ the external gluon attaches to the gaugino line or to the gluon line of this loop, in units of $\frac{g^3C_2(\fg)}{16\pi^2}C_{BDE}V_{+\dot{a}}{}^E\bar{\lambda}^{\dot{a}D}$:
%%SRC ch03 1544 1546
where $2$ is the order-$g^3$ term of the covariant equation of motion. On the ghost pair the external gluon attaches to each internal line of the triangle $\Gamma_{\mathrm{tri},\ghc\lambda}$; in units of $\frac{g^3}{16\pi^2}V_{+\dot{a}}{}^F\bar{\lambda}^{\dot{a}D}\ghc^E$ each graph carries its own colour structure,
%%SRC ch03 1550 1557
the last step by the Jacobi identity. The sum is the order-$g^3$ term of $\frac{g^2}{16\pi^2}C_{AEG}\kappa^{GH}C_{BDH}(\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D\ghc^E$ in~\eqref{eq:bmhv-cf-raw}, so the graphs complete $\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}D} \mapsto (\nabla_{+\dot{a}}\bar{\lambda}^{\dot{a}})^D$ exactly, while the order-$g^3\xi^2$ boxes have $\omega = -1$ and vanish. These sums are the first Taylor coefficient of the transporters of Proposition~\ref{prop:bmhv-covariant}: $\mathcal{U}_{\mathrm{pt}}(x, x + \alpha^+)X(x + \alpha^+) = X + \alpha^{+\dot{a}}(\partial_{+\dot{a}}X + gC^A{}_{BC}V_{+\dot{a}}{}^BX^C) + \cdots$ for an adjoint $X$, and the graphs supply exactly the term $gC^A{}_{BC}V_{+\dot{a}}{}^BX^C$ next to every derivative of the order-$g^2$ graphs. The graphs are evaluated one by one in \ghkey{dr-g3-letter}{the repository}.

\subsection{Antiholomorphic covariant derivatives and non-BPS letters}\label{subsec:bmhv-nonbps}

To complete the picture we evaluate $s_1$ on the excluded sector: the antiholomorphic covariant derivatives $\nabla_{-\dot{a}}$ and the non-BPS letters $V_{-\dot{a}}{}^A$, $\lambda_\pm{}^A$, $D^A$, $-D^A + \ii f_{+-}{}^A$ and $\ii f_{--}{}^A$. Two mechanisms occur: on the single letter $\lambda_+{}^A$ an antifield bubble of the bulk cut cancels against the finite restoring counterterm, and on the composite $\ghc^A\lambda_+{}^B$, which is not $s_0$-closed, a box survives whose role is fixed by nilpotency. The theorem shows that this sector carries no one-loop information.


%%SRC ch03 1648 1674

\begin{proof}
Lemma~\ref{lem:bmhv-pp}(b) gives $\{S_d, \Phi\}_d = s_0\Phi$ with zero hat remainder on all non-BPS elementary letters. For $V_{-\dot{a}}{}^A$, $\lambda_-{}^A$ and $D^A$, both $-\frac{1}{\hbar}\Delta_0\,\Phi$ and $\{\delta S_{\mathrm{recover\ susy}}^{\mathrm{part}}, \Phi\}$ vanish at one loop, since $S_V$ starts at valence two and $((\gamma_5\xi_0)_\alpha\lambda^{\ddagger\alpha})^2 = (\lambda^{\ddagger +})^2$ brackets with $\lambda_+$ alone. On $\lambda_+{}^A$ the $\mathcal{O}(\xi^2)$ antifield bubble~\eqref{eq:bmhv-xi2-antifield-defect} gives $-\frac{g^2C_2(\fg)}{16\pi^2}\kappa^{AB}\lambda^{\ddagger +}{}_B$, cancelled by $+\frac{g^2C_2(\fg)}{16\pi^2}\kappa^{AB}\lambda^{\ddagger +}{}_B$ from the finite restoring counterterm. The order-$\hbar$ part of $\hat{s}^2 = 0$, $s_1(s_0\Phi) = -s_0(s_1\Phi)$, gives the second line of~\eqref{eq:bmhv-nonbps} and~\eqref{eq:bmhv-nonbps-exact}. Ghost-number conservation kills $-\frac{1}{\hbar}\Delta_0\,(\ghc\Phi)$ at $\mathcal{O}(\xi)$, chirality kills the box of $S_{\lambda\ghc'}$ and $\Delta_0$ on $\ghc^AV_{-\dot{b}}{}^B$ and $\ghc^A\lambda_-{}^B$, and its two orientations on $\ghc^A\lambda_+{}^B$ give~\eqref{eq:bmhv-c-lambdaplus}.
\end{proof}

Item~(2) is verified graph by graph on the non-BPS matter composite $\bar{\phi}_I(\nabla_{-\dot{a}}\phi)^I$ in Section~\ref{subsec:bmhv-nonbps-matter}.
