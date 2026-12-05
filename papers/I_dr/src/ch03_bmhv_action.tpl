\section{Restored supersymmetry: the BMHV action of pure \texorpdfstring{$\mathcal{N}=1$}{N=1} SYM at one loop}\label{sec:bmhv-action}\label{sec:dr}

We now carry out the program of Section~\ref{sec:symmetry} for supersymmetry in BMHV dimensional regularization~\cite{BM1977,BIKMS2021,BIKMSW2023}, in Lorenz--Feynman gauge, so that every step is an ordinary Feynman-diagram computation. We write the BMHV BV action of pure $\mathcal{N}=1$ super Yang--Mills theory (SYM) with all antifields, compute its master-equation breaking, test the one-loop Ward identities diagram by diagram, and fix the finite counterterm that restores the renormalized supersymmetry master equation.

\subsection{The BMHV BV action and its master-equation breaking}\label{subsec:bmhv-sym-example}

In the BMHV scheme every $d$-dimensional index splits into a four-dimensional barred part and an evanescent hat part, $g^{MN} = \bar{g}^{\mu\nu}\oplus\hat{g}^{mn}$ with $\hat{g}^m{}_m = d - 4$~\eqref{eq:regime-bmhv-split}. A loop momentum splits as $\ell^M = \bar{\ell}^\mu + \hat{\ell}^m$ with $\ell^2 = \bar{\ell}^2 + \hat{\ell}^2$, while external momenta and external field indices stay four-dimensional. We continue the four-component action $S_d$ (weight $\ee^{-S_d/\hbar}$, $d$-dimensional antibracket $\{-,-\}_d$) to $d = 4 - 2\eps$ in the spinor continuation~\eqref{eq:bmhv-gamma-cd}; its four-dimensional restriction $S = S_d|_{d=4}$ is the classical BV action, with classical differential $s_0 = \{S, -\}$. The computations use
%%SRC ch03 22 30
The hat generators are $\hat{\gamma}^m = \gamma_5\otimes\Gamma^m$, and the Majorana conjugate is $\bar{\lambda}^{\mathcal{A}A} = \lambda_{\mathcal{B}}{}^AC_d^{\mathcal{B}\mathcal{A}}$.

%%SRC ch03 33 33
%%SRC ch03 34 45
Here $+(\bar{\xi}\gamma^M\xi)a^\ddagger_M$ generates the super-Poincar\'e closure $\{S_d, a^M\}_d = \bar{\xi}\gamma^M\xi$; the constant $a^M, a^\ddagger_M$ carry no propagators. In strict $d = 4$, Fierz completeness makes $\{S, S\} = 0$ hold identically across all fields and antifields.

%%SRC ch03 48 58

\subsection{One-loop self-energies, BRST transversality and the minimal counterterm}\label{subsec:bmhv-selfenergies}

We use $d$-dimensional propagators with the loop factors $\mathcal{N}_{\mathrm{loop}} := \frac{\Gamma(2-d/2)}{(4\pi)^{d/2}}$, $\Delta_x := x(1-x)p^2$ and $I_0(p^2) := \int_0^1\dd x\,\Delta_x^{\frac{d}{2}-2}$:
%%SRC ch03 62 68
The one-loop diagrams of the gauge and gaugino two- and three-point functions are drawn in Figure~\ref{fig:sym-selfenergies}. The four amputated gluon self-energy bubbles (a1)--(a4), the gluon, ghost and gaugino loops and the tadpole, have the poles $\delta^{AB}\frac{g^2C_2(\fg)}{16\pi^2\eps}$ times $\frac{19}{12}p^2g^{\mu\nu} - \frac{11}{6}p^\mu p^\nu$, $\frac{1}{12}p^2g^{\mu\nu} + \frac{1}{6}p^\mu p^\nu$, $-\frac{2}{3}p^2g^{\mu\nu} + \frac{2}{3}p^\mu p^\nu$ and $0$ (\ghkey{dr-engine-selfenergy}{evaluation}), and they sum to the transverse vacuum polarization
%%SRC ch03 79 81

%%SRC ch03 83 88

%%SRC ch03 90 97
At this divergent level $S_{\mathrm{ct}}^{\overline{\mathrm{MS}}}$ is still supersymmetric: gauge and gaugino interactions share the coupling renormalization $\delta Z_g = -\frac{3}{2}\hat{\eps}$ modulo canonical field rescalings. Finite counterterms that break classical supersymmetry are needed in addition, as we now show.

%%SRC ch03 102 110


\subsection{The supersymmetry Ward identity and the restoring counterterm}\label{subsec:bmhv-susy-ward}

%%SRC ch03 120 130

%%SRC ch03 132 137


%%SRC ch03 163 163

Restrict first to the pure-field sector ($\Phi^\ddagger = \ghc' = D = 0$). With $S_V := \frac{1}{4}\int\dd^4x\,F^A_{\mu\nu}F^{A\mu\nu}$ and $S_\lambda := \frac{1}{2}\int\dd^4x\,\bar{\lambda}^{\alpha A}(\bar{\gamma}^\mu)_\alpha{}^\beta(\nabla_\mu\lambda_\beta)^A$, the gauge-invariant finite counterterm family (Figure~\ref{fig:sym-susy-ward-12}(R2))
%%SRC ch03 167 170
for instance $a = +\frac{g^2C_2(\fg)}{24\pi^2}$, $b = 0$, preserves $\delta\langle V_\mu\ghc'\rangle = 0$ and contributes $+\hbar\delta^{AB}\frac{a-b}{p^2}(p_\mu\xi_\sigma - (\bar{\gamma}_\mu\slashed{p})_\sigma{}^\delta\xi_\delta)$, which cancels~\eqref{eq:bmhv-vlam-sum} at all $p_\mu$; $a \neq b$ breaks classical supersymmetry to compensate the Fierz breaking of the regulator (\ghkey{dr-engine-restore}{evaluation}). In contrast with the scale example, no non-exact term arises in $H^1(\Oloc, s_0)$, and supersymmetry is recovered at one loop, and in fact at every loop order~\cite{MPW,Brandt} (Paper~III~\cite{PaperIII}, Section~\IIIref{sec:all-loop}).

\subsection{All one-loop subgraphs of the master equation, fields and antifields included}\label{subsec:bmhv-frontal-qme}

All these checks follow at once from the one-loop bridgeless subgraphs of $\frac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_d$ inserted into renormalized correlators~\eqref{eq:ren-qme-criterion}, with $S_{\mathrm{tot}} = S_d + \hbar S_{\mathrm{ct}}^{\overline{\mathrm{MS}},\mathrm{full}} + \hbar\,\delta S_1 + \mathcal{O}(\hbar^2)$ and the counterterms of Section~\ref{subsec:bmhv-antifield-ct}. On four-dimensional states the tree-level counterterm bracket vanishes, because $S_{\mathrm{ct}}^{\overline{\mathrm{MS}},\mathrm{full}}$ is $s_0$-closed, and so does the tree-level $\Delta_0$. The renormalized master equation therefore reduces to $\lim_{\eps\to 0}\Delta_0|_{\mathrm{1\text{-}loop,irr}} + \hbar\{S, \delta S_1\} = 0$, where in each UV-divergent bridgeless subgraph $(d-4)\times\frac{1}{\eps} \to -2$ leaves a local operator of dimension at most four and ghost number $+1$.

At $\mathcal{O}(\xi^0)$ no subgraph exists. At $\mathcal{O}(\xi^1)$ the $V\lambda$ bubble (Figure~\ref{fig:sym-susy-ward-12}(R1)), the $VV\lambda$ triangle and the $VVV\lambda$ box sum to $-\hbar\frac{g^2C_2(\fg)}{24\pi^2}\{S, S_V\}$, which reproduces~\eqref{eq:bmhv-vlam-sum} with its non-abelian completions and fixes $a - b$ in~\eqref{eq:bmhv-s-recover}; the $\lambda^3$ triangle vanishes because $\Sym^3((\tfrac{1}{2},0)\oplus(0,\tfrac{1}{2}))$ has no $\Spin(4)$-invariant pairing with $\xi$, and with antifields every $\mathcal{O}(\xi^1)$ subgraph is reducible or UV-convergent. At $\mathcal{O}(\xi^{\ge 2})$ the $D^\ddagger V^n$ loops vanish by $\{\bar{\gamma}^\mu, \gamma_5\} = 0$, the hat-gluon exchanges on the $\lambda^\ddagger$ line cancel within~\eqref{eq:bmhv-cme-defect}, and the $(\gamma_5\xi)(\bar{\xi}\gamma_5\hat{\gamma}^m\nabla_m\lambda)$ term leaves
%%SRC ch03 209 212
which equals $-\{S,\, \hbar\frac{g^2C_2(\fg)}{32\pi^2}\int\dd^4x\,((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A)^2\}$ and is cancelled by that single quadratic-antifield counterterm. The subgraphs are evaluated one by one in the extended article (\ghkey{ext-dr}{Section~3.1.6}).

\subsection{The full one-loop counterterm space}\label{subsec:bmhv-antifield-ct}

For four-dimensional external states at one loop the evanescent gauge components $\hat{V}_m{}^A$ propagate inside loops alone, so their separate counterterms, which enter at higher loops~\cite{BIMS2020,BIKMS2021}, are set aside. The $O(4)$-, parity- and colour-invariant renormalizable counterterms at fixed Feynman gauge span the pure-field monomials, the BRST antifield monomials at $\mathcal{O}(\xi^0)$, the supersymmetry antifield monomials at $\mathcal{O}(\xi^1)$, and two monomials at $\mathcal{O}(\xi^2)$. They are organized by the canonical BV generators of ghost number $-1$~\cite{MPW}, including the gauge-fixing generator with $\{S, \mathcal{F}_{\mathrm{gf}}\} = -\frac{1}{2}\int\dd^4x\,(\partial^\mu V_\mu{}^A - \ghc'^{\ddagger A})^2$:
%%SRC ch03 225 234
All $1/\eps$ poles of fields and antifields are absorbed by the $s_0$-invariant counterterm
%%SRC ch03 237 239
where the last generator keeps the $D\lambda^\ddagger$ counterterm zero while matching the kinetic pole on $D^\ddagger\slashed{\partial}\lambda$. At the finite level, requiring~\eqref{eq:bmhv-stot-frontal-expand}--\eqref{eq:bmhv-xi2-antifield-defect} to vanish leaves, together with the gauge-parameter direction $\hbar z_{\mathrm{gf}}\{S, \mathcal{F}_{\mathrm{gf}}\}$, a six-parameter affine family of finite one-loop counterterms at fixed gauge:
%%SRC ch03 243 253
The parameter $z_g$ is the \emph{finite coupling redefinition} $g \mapsto (1 + \hbar z_g)g$, spanning $H^0(\Oloc, s_0)$; the others are canonical field and antifield rescalings, the shift $D^A \mapsto D^A + \hbar z_{D^\ddagger\lambda^\ddagger}(\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}{}_A$, and a rescaling of the Lorenz gauge parameter. Including antifields lets the component kinetic coefficients vary,
%%SRC ch03 256 260
while every term $\{S, \mathcal{F}_{\mathrm{fin}}\}$ stays $s_0$-exact and leaves observables and cohomology classes unchanged. The apparent independence of $(z_V, z_\lambda, z_D)$ comes from the antifield sector: $\{S, z_\Phi\mathcal{N}_\Phi\}$ rescales $\Phi \mapsto (1 - \hbar z_\Phi)\Phi$ and $\Phi^\ddagger \mapsto (1 + \hbar z_\Phi)\Phi^\ddagger$ at once, which compensates unequal kinetic normalizations through the supersymmetry transformations carried by the antifields.\footnote{With $\{\mathcal{N}_\Phi, \Phi\} = +\Phi$ and $\{\mathcal{N}_\Phi, \Phi^\ddagger\} = -\Phi^\ddagger$, one has $\{S, z_\Phi\mathcal{N}_\Phi\} = -z_\Phi(\Phi\,\partial_\Phi - \Phi^\ddagger\partial_{\Phi^\ddagger})S$; for the gluon, $z_V = -\frac{1}{2}\hat{\eps}$ in~\eqref{eq:bmhv-sct-full} rescales $V_\mu \mapsto (1 + \frac{1}{2}\hat{\eps})V_\mu$ and gives $Z_V = 1 + \hat{\eps}$ on the kinetic term, and a finite $z_V$ shifts the coefficient of $S_V$ by $-2z_V$, as in~\eqref{eq:bmhv-ab-general}.} Modulo these infinitesimal canonical transformations the single physical deformation is $g\frac{\partial S}{\partial g} \in H^0(\Oloc, s_0)$, which rescales the three components $(gV_\mu, g\lambda_\alpha, gD)$ of the vector multiplet by the common factor $Z_g^{-2}$.

Two lessons follow. A finite regulator defect of the master equation either lies in the image of $s_0$ and is removed by a finite counterterm, as for supersymmetry, or it is a genuine anomaly, a nonzero class in $H^1(\Oloc, s_0)$, as for scale and chiral symmetry. And once the bulk master equation holds, $\hat{s}$ squares to zero, so renormalized observables are $\hat{s}$-closed operators modulo $\hat{s}$-exact ones; the next section makes this precise on composite operators.
