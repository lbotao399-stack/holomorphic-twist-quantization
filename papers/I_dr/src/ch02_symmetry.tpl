\section{Symmetries after quantization: Ward identities and the quantum master equation}\label{sec:symmetry}

A symmetry of a quantum field theory is the family of its Ward identities on renormalized correlation functions. This section explains, in standard quantum-field-theoretic terms, how such identities fail in a naive treatment of supersymmetry, how the Batalin--Vilkovisky (BV) quantum master equation (QME) packages all of them into one identity, how the loop corrections $s_1, \dots, s_n$ of a symmetry on composite operators are defined, and which consistency conditions they satisfy. Two familiar examples then show the possible fates of an evanescent master-equation defect in dimensional regularization: scale invariance (Section~\ref{subsec:scale-anomaly-showcase}) and the chiral $\mathrm{U}(1)_R$ symmetry in the BMHV scheme (Section~\ref{subsec:chiral-r-anomaly}).

\subsection{Tree-level breakdown of the naive supersymmetry Ward identity}\label{subsec:ward-schwinger}

We use flat $\RR^4$ with metric $g_{\mu\nu} = \delta_{\mu\nu}$ and the conventions of Appendix~\ref{app:conventions}, which follow~\cite{Weinberg}. The naive requirement of quantum supersymmetry is $\dsusy\langle\mathcal{O}_1(x_1)\cdots\mathcal{O}_m(x_m)\rangle = 0$, with the classical supersymmetry variation acting on every insertion. In any $O(4)$-covariant gauge this fails already at tree level ($g = 0$, $\hbar^0$) whenever a gauge potential $V_\mu{}^A$ enters. Consider pure $\mathcal{N}=1$ super Yang--Mills theory with the Majorana gaugino $\lambda_\alpha{}^A = (\lambda_a{}^A, \bar{\lambda}^{\dot{a}A})_\alpha$, $\alpha \in \{1,2,3,4\}$, the charge-conjugation tensors $C^{\alpha\beta}$, $C_{\alpha\beta} = -C^{\alpha\beta}$ and the row spinor $\bar{\lambda}^{\alpha A} := \lambda_\beta{}^A C^{\beta\alpha}$. The Dirac matrices $(\gamma^\mu)_\alpha{}^\beta$, the chirality matrix $(\gamma_5)_\alpha{}^\beta = \diag(\mathbf{1}_2, -\mathbf{1}_2)_\alpha{}^\beta$ and the Lorentz spin generator $S^{\mu\nu} := -\frac{\ii}{4}[\gamma^\mu, \gamma^\nu]_-$ are those of Appendix~\ref{app:conventions}. In Lorenz--Feynman gauge, with the gauge-fixing term $+\frac{1}{2}\kappa_{AB}(\partial^\mu V_\mu{}^A)(\partial^\nu V_\nu{}^B)$ next to the term $-\frac{1}{2}\kappa_{AB}D^AD^B$ of the auxiliary field and the Fourier convention $\Phi(x) = \int\frac{\dd^4p}{(2\pi)^4}\ee^{\ii p\cdot x}\Phi(p)$, the free propagators of the gluon, the gaugino, the Faddeev--Popov ghost $\ghc^A$ and antighost $\ghc'_A$, and the mixed gluon--auxiliary pair are
%%SRC ch02 32 39
For a constant commuting spinor $\xi_\delta$ with $\bar{\xi}^\alpha := \xi_\delta C^{\delta\alpha}$, the off-shell Wess--Zumino-gauge supersymmetry variations are
%%SRC ch02 41 44
with the field strength $f_{\rho\tau}{}^B$ of Appendix~\ref{app:conventions}. On the two-point function $\langle V_\mu{}^A(p)\,\lambda_\sigma{}^B(-p)\rangle_0$ the variation of the gluon (a) and of the gaugino (b), evaluated with $\slashed{p}\gamma_\mu = 2p_\mu\mathbf{1}_4 - \gamma_\mu\slashed{p}$ at general off-shell $p_\mu$ (Figure~\ref{fig:tree-ward}(a)--(b)), give
\begin{equation}\label{eq:tree-feynman-failure}
\text{(a)} = \hbar\kappa^{AB}\,\frac{-2p_\mu\xi_\sigma + (\gamma_\mu\slashed{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(b)} = \hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma - (\gamma_\mu\slashed{p})_\sigma{}^\delta\xi_\delta}{p^2},\qquad
\text{(a)} + \text{(b)} = -\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2} \neq 0.
\end{equation}

%%SRC ch02 68 73

The longitudinal remainder arises because the gauge-fixing term breaks supersymmetry. It is repaired by combining supersymmetry with the BRST symmetry into one transformation $s$: promote $\xi_\alpha$ to a constant commuting ghost of ghost number $+1$, next to the Faddeev--Popov ghost, whose BRST transformation is $s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\ghc)^A = -\partial_\mu\ghc^A - gC^A{}_{BC}V_\mu{}^B\ghc^C$. The gauge-fixing fermion $\Psi_{\mathrm{LF}} = -\int\dd^4x\,\ghc'_A(\partial^\mu V_\mu{}^A + \frac{1}{2}\kappa^{AB}B'_B)$ shifts the gluon antifield by $\partial^\nu\ghc'_A$ (the gauge-fixed slice of the next subsection), and since the full variation $sV_\nu{}^A = -\partial_\nu\ghc^A - \ii\bar{\xi}^\alpha(\gamma_\nu)_\alpha{}^\beta\lambda_\beta{}^A + \cdots$ couples to that antifield, the action acquires the ghost kinetic term and the quadratic $\xi$--$\lambda$--$\ghc'$ vertex
%%SRC ch02 79 81
whose stripped Feynman rule, with the antighost leg $\ghc'_C(-p)$ ordered before the gaugino leg $\lambda_\beta{}^{C'}(p)$ and the external $\xi$ leg drawn in Figure~\ref{fig:tree-ward}(c), is $-\frac{1}{\hbar}\delta^C{}_{C'}\,\xi_\delta C^{\delta\alpha}\slashed{p}{}_\alpha{}^\beta$.
Through this vertex the BRST part $-\partial_\mu\ghc^A$ of $sV_\mu{}^A$ contributes the third tree diagram (Figure~\ref{fig:tree-ward}(c)),
\begin{equation}\label{eq:tree-brst-rescue}
\text{(c)} = \big\langle(-\partial_\mu\ghc^A)(p)\,\lambda_\sigma{}^B(-p)\big\rangle_{0,S_{\lambda\ghc'}} = (+\ii p_\mu)\Big(\frac{\delta^A{}_C}{p^2}\Big)\Big(-\frac{\ii\hbar\kappa^{CB}}{p^2}\Big)\xi_\delta\big(C^{\delta\alpha}(\slashed{p}^2)_\alpha{}^\gamma C_{\gamma\sigma}\big) = +\hbar\kappa^{AB}\,\frac{p_\mu\xi_\sigma}{p^2},
\end{equation}
so that $\text{(a)} + \text{(b)} + \text{(c)} = 0$ for all off-shell $p_\mu$. BV is the extension of BRST that packages gauge transformations, global symmetries and equations of motion into one calculus suited to ultraviolet regularization.

\subsection{The formal BV path integral and the quantum master equation}\label{subsec:bv-path-integral}

In a formal path integral $\int\mathcal{D}\Phi\,\ee^{-S_{\mathrm{phys}}[\Phi]/\hbar}$, a shift $\Phi^\Lambda \mapsto \Phi^\Lambda + \epsilon(x)R^\Lambda[\Phi](x)$ of the integration variables expresses translation invariance of the measure: the integral of the total functional derivative $\frac{\delta_l}{\delta\Phi^\Lambda(x)}\big(R^\Lambda\mathcal{O}_1\cdots\mathcal{O}_m\ee^{-S_{\mathrm{phys}}/\hbar}\big)$ vanishes, the generalized Schwinger--Dyson equation, whose expansion produces the variation of the insertions, the variation of the action and the Jacobian $\delta_lR^\Lambda/\delta\Phi^\Lambda$ of the change of variables~\cite{Fujikawa}. Coupling antifields $\Phi^\ddagger_\Lambda(x)$ of opposite statistics and ghost number $-1 - \mathrm{gh}(\Phi^\Lambda)$ into the classical BV action $S = S_{\mathrm{phys}} + \int\dd^4x\,R^\Lambda[\Phi]\Phi^\ddagger_\Lambda + \mathcal{O}((\Phi^\ddagger)^2)$ packages variations and equations of motion into the antibracket and the BV Laplacian,
%%SRC ch02 118 121
An antifield is thus a source for the variation of its field, and $s\mathcal{O} = s_0\mathcal{O} := \{S, \mathcal{O}\}$ generates the symmetry on fields and the equations of motion on antifields; integer subscripts on $s_n$ count loop orders. The BV Laplacian of the Boltzmann weight collects the two parts of the symmetry defect,
%%SRC ch02 125 127
and the \textbf{quantum master equation} is $\frac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S = 0$. Figure~\ref{fig:bv-cuts} draws its two terms as contractions: the antibracket joins an antifield of one vertex to a field of another, and the Laplacian joins them at the same point, where on $\int R^\Lambda\Phi^\ddagger_\Lambda$ it is the formal measure Jacobian $-\hbar\sum_{\substack{\Lambda\\\mathrm{fields}}}\int\dd^4x\,\delta_lR^\Lambda/\delta\Phi^\Lambda$.

%%SRC ch02 130 184

Correlation functions are integrals over a gauge-fixed slice $\mathcal{L}$, on which the antifields are fixed by a gauge-fixing fermion, $\Phi^\ddagger_\Lambda = \delta_l\Psi/\delta\Phi^\Lambda$; in BV terminology $\mathcal{L}$ is a Lagrangian submanifold, the subspace on which the antibracket vanishes. Expanding $\Delta_{\mathrm{BV}}(\mathcal{O}_{\mathrm{tot}}\ee^{-S/\hbar})$ for $\mathcal{O}_{\mathrm{tot}} := \mathcal{O}_1\cdots\mathcal{O}_m$ with~\eqref{eq:primer-qme} turns this equation into the BV master identity
\begin{equation}\label{eq:primer-master-identity}
\big\langle(s - \hbar\Delta_{\mathrm{BV}})\mathcal{O}_{\mathrm{tot}}\big\rangle - \frac{(-1)^{|\mathcal{O}_{\mathrm{tot}}|}}{\hbar}\Big\langle\mathcal{O}_{\mathrm{tot}}\big(\tfrac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S\big)\Big\rangle = 0,
\end{equation}
the BV form of the Ward identity $\langle\delta\mathcal{O}_{\mathrm{tot}}\rangle - \frac{1}{\hbar}\int\dd^4x\,\epsilon(x)\langle(\partial_\mu j^\mu)\mathcal{O}_{\mathrm{tot}}\rangle = 0$. It is a formal tautology, valid whether or not $S$ is symmetric; its content lies in the QME defect $\frac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S$, which acquires a meaning once a regulator is chosen, since $\Delta_{\mathrm{BV}}$ differentiates twice at one point.

\subsection{Regularization and the renormalized master equation}\label{subsec:ren-qme}

Introduce a regulator with parameter $\eps$ and local counterterms, $S_{\mathrm{tot}}(\eps) = S_{\mathrm{reg}}(\eps) + \sum_{\substack{\ell\ge 1\\\mathrm{loop\ orders}}}\hbar^\ell S_{\mathrm{ct}}^{(\ell)}(\eps)$, and write $\{-,-\}_\eps$, $\Delta_\eps$ for the regularized antibracket and Laplacian; in dimensional regularization they are the $d$-dimensional ones, built on $\delta^{(d)}(x-y)$. The scheme \emph{preserves the symmetry} when the renormalized QME defect vanishes in all elementary-field correlation functions,
%%SRC ch02 210 212
where $\operatorname{Ren}\lim_{\eps\to 0}$ is the limit of correlators computed with $S_{\mathrm{tot}}(\eps)$. By~\eqref{eq:primer-master-identity} this is equivalent to $\operatorname{Ren}\lim_{\eps\to 0}\langle(s - \hbar\Delta_\eps)(\Phi_1\cdots\Phi_m)\rangle = 0$, and in gauge-theory terminology it is the \textbf{Slavnov--Taylor identity} of the renormalized theory. We call~\eqref{eq:ren-qme-criterion} the \textbf{renormalized master equation}.

Conventional dimensional regularization of vectorlike gauge theories preserves gauge invariance, $\{S_d, S_d\} = 0$, and the $d$-dimensional Laplacian annihilates local functionals because $\delta^{(d)}(0) = \int\frac{\dd^dk}{(2\pi)^d}1 = 0$. In chiral gauge theories $\gamma_5$ is intrinsically four-dimensional, and the consistent BMHV scheme~\cite{BM1977,BIKMS2021,BIKMSW2023} splits the metric into a four-dimensional and an evanescent part on which $\gamma_5$ acts differently,
%%SRC ch02 232 235
so that $\{S_d, S_d\} \neq 0$ at $d \neq 4$ and finite symmetry-restoring counterterms are needed, as worked out for the Standard Model in~\cite{Weisswange2026,KSW2026}. With both supersymmetry and gauge symmetry, every consistent all-loop regulator leaves a nonvanishing defect; dimensional reduction~\cite{Stockinger2005}, superspace and higher-derivative regulators meet it in their own form. In BMHV it is the classical master-equation breaking $\Delta_0 := \frac{1}{2}\{S_d, S_d\}$ of the $d$-dimensional action, \emph{evanescent} in the sense that it vanishes at $d = 4$, yet finite after its insertion into $1/\eps$-divergent loops.


\subsection{The quantum differential on composite operators}\label{subsec:quantum-differential}

The same identity defines the quantum corrections on composite operators. Each local operator is renormalized by local counterterms, $[\mathcal{O}](x) := \mathcal{O}(x) + \hbar\,\mathcal{O}_1^{\mathrm{CT}}(x) + \hbar^2\mathcal{O}_2^{\mathrm{CT}}(x) + \cdots$, which keep its separated-point correlators with elementary fields finite; external fields and antifields stay nonzero throughout, and the counterterms of $S_{\mathrm{tot}}$ satisfy~\eqref{eq:ren-qme-criterion}. Apply~\eqref{eq:primer-master-identity} to $\Phi_1(x_1)\cdots\Phi_m(x_m)\,[\mathcal{O}](x)$ with $x_i \neq x$. The antibracket of local functionals at distinct points vanishes, so $s - \hbar\Delta_\eps$ acts on each factor separately, and the terms located at $x$ define the renormalized variation of $\mathcal{O}$ uniformly at every loop order:
%%SRC ch02 243 248
In dimensional regularization $\Delta_\eps$ vanishes on local functionals and the bracket reduces to $\{S_{\mathrm{tot}}, [\mathcal{O}](x)\}_d - \frac{1}{\hbar}(\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d)[\mathcal{O}](x)$. Each term is singular by itself, but the master equation removes the defect away from $x$ and ultraviolet divergences are local, so the sum has a finite limit, the correlator of a renormalized local operator $[\hat{s}\mathcal{O}](x)$~\cite{BM1977,BDQAP}. On products of renormalized composite operators at pairwise distinct points the identity becomes the renormalized Ward identity
%%SRC ch02 252 257
with $s_0\mathcal{O} = \{S, \mathcal{O}\}$ the classical variation and $s_n$ its $n$-loop correction. Once the scheme is fixed, $[\hat{s}\mathcal{O}]$ is the explicit limit~\eqref{eq:shat-correlator-def}, so $s_1, s_2, \dots$ are uniquely determined. Formally $(s - \hbar\Delta_{\mathrm{BV}})^2 = \{\frac{1}{2}\{S,S\} - \hbar\Delta_{\mathrm{BV}}S, -\}$, so $\hat{s}^2 = 0$ when the renormalized master equation holds; at order $\hbar$ this reads $s_0s_1 + s_1s_0 = 0$, so $s_1$ acts on the classical cohomology of $s_0$, the first quantum test of which classical invariants survive.

\subsection{Familiar example: scale invariance and scale-invariance breaking in dimensional regularization}\label{subsec:scale-anomaly-showcase}

Before supersymmetry, we sort out a familiar standalone example, unrelated to supersymmetry: classical scale invariance and its breaking in dimensional regularization, for pure $\mathcal{N}=1$ super Yang--Mills theory with compact gauge Lie algebra $\fg$ ($\kappa_{AB} = \delta_{AB}$, $[t_B, t_C] = \ii C^A{}_{BC}t_A$, $C_{ACE}C_{BCE} = C_2(\fg)\delta_{AB}$). The separated-point Ward identity yields directly on correlation functions the $\beta$-function trace anomaly, the elementary anomalous dimensions carried by antifield counterterms, and the composite anomalous dimension as the correction $s_1$ on a composite operator. Couple a constant Grassmann-odd ghost $\vartheta$ to the passive dilatation $\delta_{\mathrm{dil}}\Phi^\Lambda := -(x^N\partial_N + \Delta_d(\Phi^\Lambda))\Phi^\Lambda$ at $d = 4 - 2\eps$, with the $d$-dimensional engineering dimensions $\Delta_d(V_M, \lambda_{\mathcal{A}}, \ghc, \ghc') := (1 - \eps, \frac{3}{2} - \eps, -\eps, 2 - \eps)$, equal to their free values $(1, \frac{3}{2}, 0, 2) + \frac{d-4}{2}$, and canonical dimensions $\Delta_{\mathrm{can}} := \Delta_d|_{d=4}$. Let $S_d(\vartheta) := S_d + \vartheta\sum_{\substack{\Lambda\in\{V,\lambda,\ghc,\ghc'\}\\\mathrm{fields}}}\int\dd^dx\,\big(\!-x^N\partial_N - \Delta_d(\Phi^\Lambda)\big)\Phi^\Lambda\,\Phi^\ddagger_\Lambda$, where $S_d$ is the $d$-dimensional Lorenz--Feynman-gauge BV action of these fields with the auxiliary multiplier eliminated, written out in the extended article (\ghkey{ext-symmetry}{Section~2.2.1}); it consists of the free part $S_{\mathrm{free}}$, the cubic and quartic vertices $S_{\mathrm{int}}^{(3)}$ and $S_{\mathrm{int}}^{(4)}$ of orders $g$ and $g^2$, and the antifield vertices $S_{\mathrm{BRST}}^{\mathrm{int}}$ of order $g$. Integrating $-x^N\partial_N$ by parts brings down $+d$ and cancels the total dimension $d$ of every free term, whereas the vertices of order $g$ and $g^2$ have total dimension $d - \eps$ and $d - 2\eps$. Hence the four-dimensional action obeys $\{S(\vartheta), S(\vartheta)\} = 0$, while at $d = 4 - 2\eps$ the classical defect sits on the interactions:
%%SRC ch02 288 293

With the one-loop $\overline{\mathrm{MS}}$ counterterm, $S_{\mathrm{tot}}(\vartheta) = S_d(\vartheta) + \hbar S_{\mathrm{ct}}^{\overline{\mathrm{MS}}} + \hbar\mathcal{D}_{\mathrm{dil},1} + \mathcal{O}(\hbar^2)$, where $\hbar\mathcal{D}_{\mathrm{dil},1}$ is an antifield counterterm fixed below, the identity~\eqref{eq:primer-master-identity} holds on separated-point correlators of arbitrary local operators. The counterterm, evaluated from the self-energy and vertex graphs of Section~\ref{subsec:bmhv-sym-example}, is written with the field--antifield counting functionals $\widehat{\mathcal{N}}_V := \int\dd^4x\,V_\mu{}^A\widehat{V}^{\mu\ddagger}{}_A$ (with $\widehat{V}^{\mu\ddagger}{}_A := V^{\mu\ddagger}{}_A + \partial^\mu\ghc'_A$), $\mathcal{N}_\lambda := \int\dd^4x\,\lambda_\alpha{}^A\lambda^{\ddagger\alpha}{}_A$ and $\mathcal{N}_{\ghc} := \int\dd^4x\,\ghc^A\ghc^\ddagger_A$, and with $k \in \{0,1,2\}$ explicit powers of $g$ in its vertices it reads
%%SRC ch02 319 323
The first term renormalizes the coupling; the antibracket term rescales $V$, $\lambda$, $\ghc$ together with their antifields. Inside renormalized correlators the seemingly vanishing bracket $\frac{1}{2}\{S_{\mathrm{tot}}(\vartheta), S_{\mathrm{tot}}(\vartheta)\}|_{\vartheta^1}$ is finite, as the sum of two pieces (Figure~\ref{fig:scale-bulk}). A bridgeless one-loop subgraph with $k + 2$ external legs has $V_3 + 2V_4 = k + 2$ vertices weighted by their powers of $g$, so inserting $\Delta_{\mathrm{dil},0}$ multiplies its pole $-\frac{\hbar g^2C_2(\fg)}{16\pi^2\eps}\widetilde{S}_{\mathrm{ct}}^{(k)}$ by $(k+2)\eps\vartheta$, while the tree-level bracket $\hbar\{S_d(\vartheta), S_{\mathrm{ct}}^{\overline{\mathrm{MS}}}\}|_{\vartheta^1}$ multiplies the counterterm pole by $+k\eps\vartheta$. The coefficients $-(k+2) + k = -2$ cancel $k$ in every vertex sector:
%%SRC ch02 352 355

%%SRC ch02 344 349

Substituting~\eqref{eq:dil-sct-decomp} yields the exact one-loop bulk split
%%SRC ch02 357 367
The counting functionals enter in $\{S, -\}$-exact form: on fields they are equations of motion $\Phi^\Lambda\delta_lS/\delta\Phi^\Lambda$, and the dilatation antifield counterterm
\begin{equation}\label{eq:dil-antifield-cancel}
\hbar\mathcal{D}_{\mathrm{dil},1} := -\hbar\,\vartheta\Big(\gamma_V^{(1)}\widehat{\mathcal{N}}_V + \gamma_\lambda^{(1)}\mathcal{N}_\lambda + \gamma_{\ghc}^{(1)}\mathcal{N}_{\ghc}\Big)
\end{equation}
cancels them identically. A field with an anomalous dimension still transforms under scale transformations, by the modified rule $\Delta_{\mathrm{can}} \mapsto \Delta_{\mathrm{can}} + \gamma_\Phi(\hbar)$; a nonvanishing $\beta$-function is by contrast a genuine breaking. Since $g\frac{\partial S}{\partial g} = -\frac{1}{2}\int\dd^4x\,F^A_{\mu\nu}F^{A\mu\nu} - \{S, \widehat{\mathcal{N}}_V + \mathcal{N}_{\ghc}\}$, the remainder is a non-exact class in the local cohomology $H^1(\Oloc, s_0)$~\cite{BBH} of the local functionals $\Oloc$, the integrated trace anomaly:
%%SRC ch02 380 384
On single letters the antifield counterterm is the unique surviving source of $s_{\mathrm{dil},1}$: $S_{\mathrm{ct}}^{\overline{\mathrm{MS}}}$ is $\vartheta$-free, and the evanescent term $+\eps\vartheta\Phi^\Lambda$ of $\{S_d(\vartheta), \Phi^\Lambda\}$ multiplies a finite correlator. Hence $s_{\mathrm{dil},1}\Phi^\Lambda = \{\mathcal{D}_{\mathrm{dil},1}, \Phi^\Lambda\} = -\vartheta\gamma_\Lambda^{(1)}\Phi^\Lambda$, which shifts $\Delta_{\mathrm{can}}(\Phi^\Lambda) \mapsto \Delta_{\mathrm{can}}(\Phi^\Lambda) + \gamma_\Lambda(\hbar)$ with the values below~\eqref{eq:dil-qme-split}.

On a composite operator the same identity gives the composite anomalous dimension. For the gaugino bilinear $\mathcal{O}_\lambda := \frac{1}{2}\bar{\lambda}^{\mathcal{A}A}\lambda_{\mathcal{A}}{}^A$, the gluon-exchange triangle with the bulk cut, the evanescent scaling of $\mathcal{O}_\lambda$ and of its pole counterterm, and the single-letter shift by $\mathcal{D}_{\mathrm{dil},1}$ give $\gamma_{\bar{\lambda}\lambda}^{(1)} = -\frac{3g^2C_2(\fg)}{8\pi^2} = \frac{2\beta_1(g)}{g}$ (the four graphs are evaluated in the extended article, \ghkey{ext-symmetry}{Section~2.2.4}), so $g^2[\mathcal{O}_\lambda]$ is invariant under the renormalization group, and
%%SRC ch02 423 426
Substituting~\eqref{eq:dil-bulk-anomaly} and~\eqref{eq:dil-quantum-dim} into the separated-point Ward identity reproduces the Callan--Symanzik equation,
%%SRC ch02 475 480
Compared with~\eqref{eq:quantum-differential}, the scale Ward identity keeps a right-hand side, the non-exact bulk anomaly. Introducing the scale $\mu^\eps$ through $g_B = \mu^\eps Z_gg$ and differentiating at fixed bare parameters gives the same $\beta$-function and anomalous dimensions.

\subsection{Chiral \texorpdfstring{$\mathrm{U}(1)_R$}{U(1)\_R} anomaly in BMHV dimensional regularization}\label{subsec:chiral-r-anomaly}

The second example is the axial anomaly of pure $\mathcal{N}=1$ super Yang--Mills theory. The classical action is invariant under opposite phase rotations of the two Weyl gauginos,
$\delta_R\lambda_\alpha{}^A = +\ii\alpha_R(\gamma_5)_\alpha{}^\beta\lambda_\beta{}^A$, that is $\delta_R\lambda_a{}^A = +\ii\alpha_R\lambda_a{}^A$ and $\delta_R\bar{\lambda}^{\dot{a}A} = -\ii\alpha_R\bar{\lambda}^{\dot{a}A}$.
In dimensional regularization the measure tadpoles vanish, $\Delta_{\mathrm{BV}}^{(d)}S_{\mathrm{tot}} = 0$, so the Adler--Bell--Jackiw anomaly~\cite{Adler,BellJackiw} must emerge from the evanescent antibracket $\{S_d, S_d\} \neq 0$ of the BMHV scheme~\cite{BM1977,BIMS2020,BIKMSW2023}.

\begin{summaryblock}{Background Card: BMHV continuation of $\gamma_5$ [ZK:bmhv-chiral-r-anomaly-qme]}
Continue the gaugino to $d = 4 - 2\eps$ on $\C^4\otimes\widehat{\mathcal{S}}$, with an auxiliary spinor module $\widehat{\mathcal{S}}$ for the evanescent directions, combined indices $\mathcal{A} = (\alpha, \hat{\alpha})$, barred indices $\mu, \nu$ in four dimensions and hat indices $m, n$ in the $d - 4$ evanescent ones:
%%SRC ch02 505 515
so that $\{\gamma^M, \gamma^N\} = 2g^{MN}\mathbf{1}$, $\bar{\gamma}^\mu = \gamma^\mu$ of Appendix~\ref{app:conventions}, and $\hat{\gamma}^m := \gamma_5\otimes\Gamma^m$; the Majorana conjugate is $\bar{\lambda}^{\mathcal{A}A} := \lambda_{\mathcal{B}}{}^AC_d^{\mathcal{B}\mathcal{A}}$.
\end{summaryblock}

 A compactly supported odd function $\vartheta_R(\bar{x})$ probes nonzero momentum transfer through
%%SRC ch02 519 522
In the barred directions $\{\gamma_5, \bar{\gamma}^\mu\} = 0$ leaves the Noether divergence, while in the hat directions $[\gamma_5, \hat{\gamma}^m] = 0$ makes the two gaugino variations add:
%%SRC ch02 524 531
The gaugino kinetic term of the one-loop counterterm contributes $\hbar\frac{g^2C_2(\fg)}{16\pi^2\eps}\int\dd^4x\,\vartheta_R\,\partial_\mu J_R^\mu$, which turns the Noether term into the divergence of the rescaled current $(1 - \frac{\hbar g^2C_2(\fg)}{16\pi^2\eps})J_R^\mu$, the bare axial current, so $\Delta_{\mathrm{chiral},0}[\vartheta_R]$ is the sole BMHV breaking and every finite one-loop correction to the chiral Ward identity comes from the contractions of $\Delta_{\mathrm{chiral},0}[\vartheta_R]$. On two gluons, the uncrossed and crossed gaugino triangles with one cut vertex isolate $\hat{\ell}^2$ times the axial trace $\tr_{\C^4}(\gamma_5\bar{\gamma}^\mu\bar{\gamma}^\rho\bar{\gamma}^\nu\bar{\gamma}^\sigma)p_{1\rho}p_{2\sigma} = 4\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}$ ($\varepsilon^{0123} = +1$) and the adjoint trace $C_{ACD}C_{BCD} = C_2(\fg)\delta_{AB}$:
\begin{equation}\label{eq:chiral-r-triangle}
\lim_{\eps\to 0}\Delta_{\mathrm{chiral},0}[\vartheta_R]\Big|_{\mathrm{1\text{-}loop},\,V^2}
= +\ii\,\hbar\,\frac{g^2 C_2(\fg)}{8\pi^2}\!\int\!\frac{\dd^4p_1}{(2\pi)^4}\frac{\dd^4p_2}{(2\pi)^4}\,\vartheta_R(-p_1-p_2)\,\varepsilon^{\mu\rho\nu\sigma}p_{1\rho}p_{2\sigma}\,V_\mu{}^A(p_1)V_\nu{}^A(p_2),
\end{equation}
since the loop integral $\lim_{\eps\to 0}\int\frac{\dd^d\ell}{(2\pi)^d}\frac{\hat{\ell}^2}{\ell^2(\ell+p_1)^2(\ell+p_1+p_2)^2} = -\frac{1}{32\pi^2}$ is momentum independent: after Feynman parametrization the $\hat{\ell}$ integral carries $\frac{d-4}{d}$ times a $\frac{1}{\eps}$ pole, and the simplex has area $\frac{1}{2}$.


On external gauginos, the triangle with the derivative $\hat{\partial}_m\lambda$ and the bubble of the hat gluon together contribute $+\hbar\frac{g^2C_2(\fg)}{4\pi^2}\int\dd^4x\,\vartheta_R\,\partial_\mu J_R^\mu$~\cite{BM1977,BIMS2020}, and gauge invariance completes the two-gluon kernel non-abelianly:
%%SRC ch02 639 643
This defines the finite renormalized current $[J_R^\mu]_{\mathrm{ren}} := (1 - \frac{\hbar g^2C_2(\fg)}{4\pi^2})(1 - \frac{\hbar g^2C_2(\fg)}{16\pi^2\eps})J_R^\mu$, the non-exact one-loop anomaly and the anomalous Ward identity ($y \notin \{x_1, \dots, x_m\}$):
%%SRC ch02 645 652
No gauge-invariant local counterterm absorbs $\mathcal{A}_{\mathrm{chiral}}^{(1)}$, because the Chern--Simons current is gauge variant~\cite{BBH}. On an instanton of charge $k$ it gives $-2\ii\vartheta_R\hbar C_2(\fg)k$, the phase of the $2C_2(\fg)k$ gaugino zero modes, as Fujikawa's measure Jacobian~\cite{Fujikawa}, here obtained from $\{S_d, S_d\}$ alone.

\subsection{Three fates of an evanescent master-equation defect}\label{subsec:symmetry-to-susy}

Together with the supersymmetry computation of Section~\ref{sec:bmhv-action}, the two examples exhibit the three possible fates of an evanescent defect $\frac{1}{2}\{S_d, S_d\} \neq 0$:
\begin{enumerate}[label=(\arabic*),leftmargin=*]
  \item \textbf{scale symmetry}: $\{S, -\}$-exact anomalous dimensions, restored in the bulk by $\hbar\mathcal{D}_{\mathrm{dil},1}$, beside the non-exact parity-even trace anomaly~\eqref{eq:dil-bulk-anomaly};
  \item \textbf{chiral $\mathrm{U}(1)_R$ symmetry}: a finite renormalization of the axial current beside the non-exact parity-odd anomaly~\eqref{eq:chiral-r-anomaly}, carried by $\frac{1}{2}\{S_d, S_d\}$ instead of the formal measure Jacobian;
  \item \textbf{$\mathcal{N}=1$ supersymmetry}: an $s_0$-exact bulk defect, absorbed completely by a finite local counterterm, so that $\hat{s}^2 = 0$ holds and~\eqref{eq:quantum-differential} has no right-hand side. On composite operators the corrections $s_1, s_2, \dots$ then play the role that the anomalous dimensions play for scale invariance.
\end{enumerate}
