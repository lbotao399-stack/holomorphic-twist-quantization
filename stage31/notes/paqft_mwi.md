# pAQFT literature note: MWI, anomaly map, renormalized BV Laplacian, quantum BRST differential

Stage 31 literature note (2026-11-29). Purpose: exact, citable statements from the perturbative algebraic QFT
(pAQFT) literature that correspond to the loop-by-loop workflow for
$\hat s = s_0 + \hbar s_1 + \hbar^2 s_2 + \dots$ on renormalized local composite operators in Costello's
heat-kernel BV formalism (notation of `stage31/notes/brief.md`).

## How this note was made (read this before citing)

- Every formula in the sections marked **[SOURCE]** was transcribed from the arXiv LaTeX source of the paper
  (downloaded from arXiv `e-print/`), and its equation number was read off the arXiv PDF of the same version
  (`pdftotext`). Notation is the paper's own. Where a symbol is ambiguous I say so.
- Bibliographic data (journal, volume, issue, pages, DOI) were checked against Crossref
  (`api.crossref.org/works/<DOI>`) and the arXiv abstract page.
- **Equation numbers are those of the arXiv version named in each entry.** For Fröb (v3: "matches published
  version") and Brennecke–Dütsch (v4: "version to be printed in Rev. Math. Phys.") these should coincide with the
  journal. For Hollands the numbering differs between arXiv v3 (Feb 2008, the version closest to the 2008
  publication) and v4 (Mar 2018); both are given. For Fredenhagen–Rejzner, arXiv v3 (2014) postdates the
  journal version; I did not see the journal PDF, so the journal numbering is **not verified**.
- Statements marked **[INTERPRETATION]** are mine: they connect the pAQFT objects to the heat-kernel objects. No
  source compares the two formalisms beyond Fredenhagen–Rejzner Sect. 4.4 (quoted in Sect. 3) and the remarks
  quoted from Costello–Gwilliam.
- Notational clash, important: **Hollands' $\hat s$ and Taslimi Tehrani's $\hat s$ are the classical BV
  differential $(S,\cdot)$**, and their quantum BRST differential is $\hat q$. Fredenhagen–Rejzner's and Rejzner's
  $\hat s$ is the **quantum** BV operator. Fröb writes $\mathsf s$ (classical), $\hat{\mathsf s}$ (derivation on the
  free-field algebra) and $\mathsf q$ (quantum BRST differential on classical functionals). Our $\hat s$ (brief) is
  the quantum one, i.e. Hollands/Taslimi Tehrani's $\hat q$ and Fröb's $\mathsf q$.
- pAQFT works on Lorentzian globally hyperbolic spacetimes with weight $e^{iV/\hbar}$; our heat-kernel setting is
  Euclidean with weight $e^{I/\hbar}$. Factors of $i$ in the dictionary are therefore convention-dependent and are
  never claimed to match literally.

---

## 0. Heat-kernel side: the objects we map to

Our notation (brief, binding): $P(\varepsilon,L)=\int_\varepsilon^L dt\,Q^{GF}K_t$;
$S_{int,\varepsilon}[L]=W(P(\varepsilon,L),S^B_{int,\varepsilon})$;
$O_\varepsilon[L]=\frac{d}{dJ}W(P(\varepsilon,L),S^B+JO^B)|_{J=0}$, $O_R[L]=\lim_{\varepsilon\to0}O_\varepsilon[L]$;
$\hat s_L=Q+\{S[L],-\}_L-\hbar\Delta_L$; $\hat s_L O_R[L]=(\hat sO)_R[L]$ defines $\hat s=s_0+\hbar s_1+\dots$;
QME defect $\mathcal D[L]:=QS[L]+\tfrac12\{S[L],S[L]\}_L-\hbar\Delta_L S[L]$.

**[SOURCE] Costello–Gwilliam, vol. 2** (bibliography in Sect. 6.3). Read in the local file
`/Users/libotao/Documents/Codex/Renormalization of BV susy theories/sources/literature/Costello-Gwilliam-vol2.txt`,
which is the **27 October 2020 draft**; the numbering below is the draft's (CUP 2021 numbering not checked).

- Def. 7.2.9.1 (definition of a QFT): effective interactions $I[\Phi]$ for all parametrices $\Phi$, related by
  RG flow $I[\Phi]=W(P(\Phi)-P(\Psi),I[\Psi])$, each satisfying the $\Phi$-QME
  $(Q+\hbar\Delta_\Phi)e^{I[\Phi]/\hbar}=0$, "equivalently $QI[\Phi]+\hbar\Delta_\Phi I[\Phi]+\tfrac12\{I[\Phi],I[\Phi]\}_\Phi$"
  [sic, the draft omits "$=0$"], plus a locality axiom (support shrinks to the small diagonal as $\Phi\to0$).
  Note the sign: CG write $+\hbar\Delta_\Phi$, we write $-\hbar\Delta_L$.
- Def. 8.2.1.1: $\mathrm{Obs}^q_\Phi(M)=(\mathcal O(\mathcal E)[[\hbar]],\,Q+\hbar\Delta_\Phi+\{I[\Phi],-\}_\Phi)$.
- Def. 8.3.1.1 and Lemma 8.3.1.2: $W^\Phi_\Psi(f)$ defined by
  $I[\Phi]+\delta W^\Phi_\Psi(f)=W(P(\Phi)-P(\Psi),I[\Psi]+\delta f)$ ($\delta^2=0$) is an isomorphism
  $\mathrm{Obs}^q_\Psi\to\mathrm{Obs}^q_\Phi$; "the fact that $W^\Phi_\Psi$ intertwines the differentials
  $\hat Q_\Phi$ and $\hat Q_\Psi$ follows from the compatibility between the quantum master equation and the
  renormalization group equation described in Costello (2011b), Chapter 5".
- Def. 8.3.1.3: a global observable is a family $O[\Phi]$ with $W^\Phi_\Psi O[\Psi]=O[\Phi]$, and
  $\hat Q(O)[\Phi]=QO[\Phi]+\{I[\Phi],O[\Phi]\}_\Phi+\hbar\Delta_\Phi O[\Phi]$.
- Prop. 10.1.1.1: for a translation-invariant theory on $\mathbb R^n$, point observables $\mathrm{Obs}^q(p)$ are flat
  over $\mathbb C[[\hbar]]$ and reduce mod $\hbar$ to the classical point observables (proof uses a result of
  Costello 2011).
- Prop. 13.3.2.1 and its proof (obstruction to an inner action): a lift $\tilde I^L[\Phi]$ satisfying RG flow and
  locality "may not satisfy the quantum master equation ... The failure of the lift to satisfy the quantum master
  equation is independent of $\Phi$, as explained in Section 11, Chapter 5 of Costello (2011b), and therefore the
  obstruction is a local functional":
  $\alpha=d_{\mathcal L}\tilde I^L[\Phi]+Q\tilde I^L[\Phi]+\tfrac12\{\tilde I^L[\Phi],\tilde I^L[\Phi]\}_\Phi+\hbar\Delta_\Phi\tilde I^L[\Phi]$,
  with $d_{\mathcal L}\alpha=0$; lifting is equivalent to making $\alpha$ exact.

These are the heat-kernel statements that the pAQFT anomaly is compared with below.

---

## 1. S. Hollands, Renormalized quantum Yang–Mills fields in curved spacetime

**Bibliography (verified).** S. Hollands, "Renormalized quantum Yang–Mills fields in curved spacetime",
Rev. Math. Phys. **20** (2008), no. 9, 1033–1172, DOI 10.1142/S0129055X08003420, arXiv:0705.3340
(v1 23 May 2007; v3 28 Feb 2008; v4 14 Mar 2018, which adds a BRST-invariant-state section and corrects typos).
Equation numbers: **v3 / v4**.

**Setting / hypotheses.** Pure Yang–Mills (closed algebra) on a globally hyperbolic 4-manifold, gauge-fixed with
fields $\Phi=(A,B,C,\bar C)$ (vector potential, Nakanishi–Lautrup field, ghost, antighost) and antifields
$\Phi^\ddagger$; time-ordered products satisfying the renormalization conditions T1–T11 of Sect. 3; the Ward
identities T12a–c are the extra renormalization conditions to be proved. Interaction cut off by $f\in C_0^\infty$:
$F=\int\{f\lambda\mathcal L_1+f^2\lambda^2\mathcal L_2\}$.

**[SOURCE] Key statements.**

- Antibracket (58) (v3 and v4):
  $(F_1,F_2)=\int_M\big[\frac{\delta_R F_1}{\delta\Phi_i(x)}\wedge\frac{\delta_L F_2}{\delta\Phi^{\ddagger i}(x)}-\frac{\delta_R F_1}{\delta\Phi^{\ddagger i}(x)}\wedge\frac{\delta_L F_2}{\delta\Phi_i(x)}\big]$
  (v3 prints an extra sign factor in the second term that v4 has removed);
  $\hat sF=(S,F)$ (60); $\hat s=s+\sigma$ (61), $\sigma$ the Koszul–Tate differential. **This $\hat s$ is classical.**
- Renormalization ambiguity (Sect. 3.6): $\hat T(e^{iF/\hbar}_\otimes)=T(e_\otimes^{i[F+D(\exp_\otimes F)]/\hbar})$
  (251)/(254); Theorem 2 ("main theorem of renormalization theory", (260)/(263)):
  $\hat T_n(\mathcal O_1(x_1)\otimes\cdots\otimes\mathcal O_n(x_n))=\sum_{I_0\cup I_1\cup\dots\cup I_r}T_{r+1}\big(\bigotimes_{j\in I_0}\mathcal O_j(x_j)\otimes\bigotimes_k(\hbar/i)^{|I_k|}D_{|I_k|}[\bigotimes_{i\in I_k}\mathcal O_i(x_i)]\big)$,
  $D_n$ local, covariant, supported on the total diagonal, $D_n=O(\hbar)$ on $\hbar^0$ entries.
- Ward identity to be achieved (T12), (322)/(326):
  $[Q_0,T(e^{iF/\hbar}_\otimes)]=-\tfrac12 T\big((S_0+F,S_0+F)\otimes e^{iF/\hbar}_\otimes\big)$ modulo $\mathcal J_0$
  (ideal of the free field equations). Cases: T12a ($\mathcal O$ = interaction), T12b (plus BRST current
  $\gamma\wedge(\mathcal J_0+\lambda\mathcal J_1)$, first order in $\gamma$), T12c (plus strictly gauge-invariant $\Psi$
  of ghost number 0). Sect. 4.6: T12a $\Rightarrow d\mathcal J_I=0$; Sect. 4.7: T12b $\Rightarrow Q_I^2=0$;
  Sect. 4.8: T12c $\Rightarrow[Q_I,\Psi_I]=0$. Eq. (328)/(332): the naive "master BRST identity"
  $[Q_0,T_n(\dots)]=i\hbar\sum_i\pm T_n(\dots\hat s_0\mathcal O_i\dots)$ mod $\mathcal J_0$ is marked
  "(WRONG!)" when antifields are present.
- **Proposition 3 (Anomalous Ward Identity)**, (333)/(337): for any prescription satisfying T1–T11,
  $$\hat s_0\,T\big(e^{iF/\hbar}_\otimes\big)=\frac{i}{2\hbar}T\big((S_0+F,S_0+F)\otimes e^{iF/\hbar}_\otimes\big)+\frac{i}{\hbar}T\big(A(e^F_\otimes)\otimes e^{iF/\hbar}_\otimes\big),$$
  $A(e^F_\otimes)=\sum_{n\ge0}\frac1{n!}A_n(F^{\otimes n})$, $A_n$ local functionals supported on the total diagonal,
  with (i) $A(e^F)=O(\hbar)$; (ii) local and covariant; (iii) ghost number one; (iv) dimension 0; (v) real.
  $\hat s_0=s_0+\sigma_0$ acts as a graded derivation of the free algebra (unnumbered Lemma at the start of Sect. 4.4).
  Component form at order $n$: (337)/(341). Anomaly-free form: (336)/(340).
- **Proposition 4 ("Master Ward Identity")**, (342)/(346), quoted from Brennecke–Dütsch eq. (5.48):
  $B=\int\frac{\delta S_0}{\delta\Phi(x)}\wedge\psi(x)$, $\delta_BF=\int\frac{\delta F}{\delta\Phi(x)}\wedge\psi(x)$,
  $T\big((B+\delta_BF+\Delta_B(e^F_\otimes))\otimes e^{iF/\hbar}_\otimes\big)=\int\frac{\delta S_0}{\delta\Phi(x)}\star_\hbar T\big(\psi(x)\otimes e^{iF/\hbar}_\otimes\big)dx$,
  $\Delta_n=O(\hbar)$. With $\psi=\delta_LF/\delta\Phi^\ddagger$ one gets $\delta_BF=\tfrac12(F,F)$ (348 in v4).
- **Proposition 5 (consistency condition)**, (360)/(364):
  $$\big(S_0+F,A(e^F_\otimes)\big)-\tfrac12 A\big((S_0+F,S_0+F)\otimes e^F_\otimes\big)=A\big(A(e^F_\otimes)\otimes e^F_\otimes\big).$$
- Expansion (365)/(369): $A(e^F)=\sum_{n,m>0}\hbar^m\frac{\lambda^n}{n!}\int\mathcal A^m_n(x_1,\dots,x_n)f(x_1)\cdots f(x_n)$;
  $A^m$ = first nonzero $\hbar$-order, (367)/(371).
- **Proposition 6 ($\hbar$-expanded consistency)**, (368)/(372):
  $\big(S_0+F,A^m(e^F_\otimes)\big)-\tfrac12A^m\big((S_0+F,S_0+F)\otimes e^F_\otimes\big)=0$.
  Used with $H^1(\hat s|d,\mathcal P^4)$ to write $a^m=\hat sb^m+dc^m$ and remove the anomaly by
  $D_n(\mathcal L_1\otimes\dots)=-\hbar^m b^m_n\,\delta(x_1,\dots,x_n)$ (Sect. 4.4.1).
- **Anomaly under change of scheme.** v4 Lemma 10, (388):
  $\hat A(e^F)+D(\hat A(e^F)\otimes e^F)=(S_0+F,D(e^F))+A(e^{F+D(\exp_\otimes F)})+\tfrac12(D(e^F),D(e^F))+\tfrac12D((S_0+F,S_0+F)\otimes e^F)$;
  v4 Lemma 11, (389): if $D,A$ start at $\hbar^m$,
  $\hat A^m(e^F)=A^m(e^F)+(S_0+F,D^m(e^F))+\tfrac12D^m((S_0+F,S_0+F)\otimes e^F)$.
  v3 has the same relation as (385)–(386) **without** the term $\tfrac12D((S_0+F,S_0+F)\otimes e^F)$; v3 (406)–(407)
  give the analogue for an inserted $G$ ($G=\gamma\wedge\mathcal J$):
  $A^m(G\otimes e^F)+(S_0+F,D^m(G\otimes e^F))=\hat A^m(G\otimes e^F)$.
- **Quantum BRST differential** (Sect. 4.1.3), (289)–(290)/(292)–(293):
  "it follows from general arguments that $[Q_I,\mathcal O_I(x)]=(\hat q\mathcal O)_I(x)$ for all $x$, where $\hat q$ is
  a map $\hat q:\mathcal P^p(M)\to\mathcal P^p(M)[[\hbar]]$, $\hat q=\hat s+\hbar\hat q_1+\hbar^2\hat q_2+\dots$. Because
  $Q_I^2=0$, the map $\hat q$ is again a differential (the 'quantum BRST-differential'), $\hat q^2=0$". For strictly
  gauge-invariant $\Psi$ of ghost number 0 (invariant polynomials of $F,\mathcal DF,\dots$): $\hat q\Psi=\hat s\Psi=0$,
  hence $[Q_I,\Psi_I(x)]=0$ (291)/(294).

**What is proved.** Existence of T1–T11 prescriptions; Prop. 3 for any such prescription; Props. 5–6; removal of
the anomaly for T12a–c by finite renormalization using the vanishing of the relevant $H(\hat s|d)$ classes
(Sects. 4.4.1–4.4.3); $d\mathcal J_I=0$, $Q_I^2=0$, $[Q_I,\Psi_I]=0$ (Sects. 4.6–4.8). **Not given:** an explicit formula
for $\hat q_n$ on general operators; $\hat q$ is only asserted to exist and be nilpotent. The explicit formula comes
later in Taslimi Tehrani (Sect. 6.2) and Fröb (Sect. 5).

**Dictionary entry [INTERPRETATION].**
- Hollands' $A(e^F)$ in Prop. 3 $\leftrightarrow$ the local QME defect of the interaction $F$ (our $\mathcal D$),
  written as a local insertion; $A=O(\hbar)$ $\leftrightarrow$ no tree-level defect (CME holds).
- Prop. 5/6 $\leftrightarrow$ closedness of the leading defect under $s_0$ (Wess–Zumino), which is step 0 of the
  workflow ("can the defect be absorbed": exactness in $H^1(s_0|d)$ at ghost number 1, form degree 4).
- $\hat q=\hat s+\hbar\hat q_1+\dots$ with $[Q_I,\mathcal O_I]=(\hat q\mathcal O)_I$ $\leftrightarrow$ our
  $\hat s=s_0+\hbar s_1+\dots$ with $\hat s_LO_R[L]=(\hat sO)_R[L]$: $\hat q_n\leftrightarrow s_n$, and
  $\mathcal O\mapsto\mathcal O_I$ (interacting field) $\leftrightarrow O\mapsto O_R[L]$.
- Lemma 11 $\leftrightarrow$ how a finite counterterm $D^m$ at loop order $m$ shifts the leading defect:
  $\hat A^m=A^m+s(D^m)$-type coboundary.

---

## 2. F. Brennecke and M. Dütsch, Removal of violations of the Master Ward Identity in perturbative QFT

**Bibliography (verified).** F. Brennecke, M. Dütsch, "Removal of violations of the Master Ward Identity in
perturbative QFT", Rev. Math. Phys. **20** (2008), no. 2, 119–172, DOI 10.1142/S0129055X08003237,
arXiv:0705.3160 (v4 24 Jan 2008, "version to be printed in Reviews in Mathematical Physics"). Numbers from v4
(format (section.n)).

**Setting.** Real scalar field(s), off-shell formalism, retarded products $R$ and time-ordered products $T$ of
local functionals $\mathcal F_{loc}$; $S_0$ free action, $S\in\mathcal F_{loc}$ the interaction. $\mathcal J$ is the
ideal generated by the free field equation, $A\in\mathcal J_{loc}$.

**[SOURCE] Key statements.**

- Main theorem of renormalization, Theorem 3, (3.22)–(3.23): for two admissible $R,\hat R$ there is a unique
  symmetric linear $D:\mathbb T\mathcal F_{loc}\to\mathcal F_{loc}$ with $D(1)=0$, $D(F)=F$ and
  $\hat R(e_\otimes^{\lambda S},F)=R\big(e_\otimes^{D(e_\otimes^{\lambda S})},D(e_\otimes^{\lambda S}\otimes F)\big)$;
  properties (i) locality (support), (ii) $\delta D(e^F)/\delta\varphi=D(e^F\otimes\delta F/\delta\varphi)$,
  (iii) $D(e^F\otimes\varphi(h))=\varphi(h)$, (iv) reality, (v) Poincaré covariance, (vi) scaling; conversely any such
  $D$ gives an admissible $\hat R$. Unnumbered: $D(e^S)=S+O(\hbar)$, $D(e^S\otimes F)=F+O(\hbar)$. In $T$-products
  (3.28): $\hat T(e_\otimes^{iS/\hbar})=T(e_\otimes^{iD(e^S_\otimes)/\hbar})$.
- Classical off-shell MWI (5.5): $R_{cl}(e^S_\otimes,A+\delta_AS)=\int dx\,R_{cl}(e^S_\otimes,Q(x)\frac{\delta S_0}{\delta\varphi(x)})\in\mathcal J$,
  with $A=\int dx\,Q(x)\frac{\delta S_0}{\delta\varphi(x)}$ (5.1), $\delta_A=\int dx\,Q(x)\frac{\delta}{\delta\varphi(x)}$ (5.3);
  $T_{tree}$ form (5.9).
- **Theorem 7 (anomalous MWI; structure of anomalies).** Hypotheses: $R$ satisfies Initial Condition, Causality, GLZ
  relation; $A=\int dx\,h(x)Q(x)\frac{\delta S_0}{\delta\varphi(x)}\in\mathcal J_{loc}$, $h\in\mathcal D(\mathbb M)$,
  $Q\in\mathcal P$ (5.10). Then there is a unique linear symmetric map
  $\Delta_A:\mathbb T\mathcal F_{loc}\to\mathcal F_{loc}$ (5.11) implicitly defined by
  $$R\big(e^S_\otimes,\,A+\delta_AS+\Delta_A(e^S_\otimes)\big)=\int dy\,h(y)\,R(e^S_\otimes,Q(y))\frac{\delta S_0}{\delta\varphi(y)}\qquad(5.12)$$
  with (5.13): (i) linear in $A$; (iia) $\omega_0(\Delta_A(\otimes F_j))=0$ if $\cap_i\mathrm{supp}\frac{\delta F_i}{\delta\varphi}\cap\mathrm{supp}\frac{\delta A}{\delta\varphi}=\emptyset$;
  (iib) $\mathrm{supp}\frac{\delta\Delta_A(\otimes F_j)}{\delta\varphi}\subset\cap_i\mathrm{supp}\frac{\delta F_i}{\delta\varphi}\cap\mathrm{supp}\frac{\delta A}{\delta\varphi}$;
  (iii) $\Delta_A(1)=0$; (iv) $\Delta_A\equiv0$ iff the MWI holds for all $S$; (v) $\Delta_A(F_1\otimes\dots\otimes F_n)=O(\hbar)$
  for $n>0$, $F_i\sim\hbar^0$; (vi) kernel representation (5.14) with the recursion (5.15):
  $\Delta^n(\otimes_jL_j(x_j);Q(y))=-R(\otimes_jL_j(x_j);Q(y)\frac{\delta S_0}{\delta\varphi(y)})-\sum_lR(\otimes_{j\ne l}L_j(x_j);Q(y)\sum_a(\partial^a\delta)(x_l-y)\frac{\partial L_l}{\partial(\partial^a\varphi)}(x_l))-\sum_{I\ne\emptyset}R(\otimes_{i\in I}L_i(x_i);\Delta^{|I^c|}(\otimes_{j\in I^c}L_j(x_j);Q(y)))+R(\otimes_jL_j(x_j);Q(y))\cdot\frac{\delta S_0}{\delta\varphi(y)}$,
  $\mathrm{supp}\,\Delta^n\subset D_{n+1}$ (total diagonal) (5.18). Inductive definition (5.16)–(5.17).
- $T$-product form, **Lemma 11** (5.48):
  $$T\big(e_\otimes^{iS/\hbar}\otimes(A+\delta_AS+\Delta_A(e^S_\otimes))\big)=\int dy\,h(y)\,T(e_\otimes^{iS/\hbar}\otimes Q(y))\frac{\delta S_0}{\delta\varphi(y)}.$$
  Proper-vertex form, Corollary 12 (5.51):
  $\int dx\,h(x)\Gamma_T(e^S\otimes Q(x))\frac{\delta(S_0+\Gamma_T(e^S))}{\delta\varphi(x)}=\Gamma_T(e^S\otimes(A+\delta_AS+\Delta_A(e^S)))$.
  "As shown in (5.9) the MWI is satisfied by $T_{tree}$, i.e. it can be violated only by the contribution of the loop
  diagrams."
- Quantum Action Principle form (5.53)–(5.54): $\frac{\delta\Gamma(S_0,S')}{\delta\rho(x)}\frac{\delta\Gamma(S_0,S')}{\delta\varphi(x)}|_{\rho\equiv0}=\Delta(x)\cdot\Gamma(S_0,S)$,
  $\Delta(x)=Q(x)\frac{\delta(S_0+S)}{\delta\varphi(x)}+\tilde\Delta(e^S;Q(x))$, with $\Delta(x)\cdot\Gamma=Q\frac{\delta(S_0+S)}{\delta\varphi}+O(\hbar)$;
  insertions defined by an external field $\rho$ (5.52). Mass-dimension bound (Prop. 10):
  $\dim\Delta(x)\le\dim Q-\dim\varphi+d$ for renormalizable $S$.
- First order in $S$, Proposition 13 (5.55)–(5.59): the MWI can always be fulfilled at first order in $S$;
  $\Delta_A(S)=-\int dy\,h(y)\big(\Gamma_T(S\otimes Q(y)\frac{\delta S_0}{\delta\varphi(y)})-\Gamma_T(S\otimes Q(y))\frac{\delta S_0}{\delta\varphi(y)}\big)$ (5.56);
  after Wick expansion "the terms containing no contraction of $\delta S_0/\delta\varphi$ cancel" (5.57), and the
  counterterm is $\omega_0(D(\bar{\mathcal L}(x)\otimes\bar Q(y)\frac{\delta S_0}{\delta\varphi(y)}))=-\omega_0(\Gamma_T(\dots))$ (5.59).
- **Removal by induction in $\hbar$**, Sect. 5.4.2: assume the MWI fails only at $O(\hbar^k)$ (5.60)–(5.61),
  $\Delta^{(k)}_A(e^S)=O(\hbar^k)$; renormalize $\Gamma_T^{(k+1)}(e^F_\otimes)=\Gamma_T^{(k)}(e_\otimes^{D^{(k)}(e^F)})$ (5.63) with
  $D^{(k)}(e^F)=F+D^{(k)}_{>1}(e^F)$, $D^{(k)}_{>1}=O(\hbar^k)$ (5.64); the condition to remove the anomaly is
  $$\Delta^{(k)}_A(e^S)=D^{(k)}_{>1}\big(e^S\otimes(A+\delta_AS)\big)-\delta_AD^{(k)}_{>1}(e^S)-\int dy\,h(y)D^{(k)}_{>1}(e^S\otimes Q(y))\frac{\delta(S_0+S)}{\delta\varphi(y)}+O(\hbar^{k+1}).\qquad(5.68)$$
  Under the localized off-shell Noether assumption (5.69) it simplifies to (5.75) (with $h\to1$). Example $O(N)$:
  consistency condition $\delta_a\Delta^{(k)}_b-\delta_b\Delta^{(k)}_a=f_{abc}\Delta^{(k)}_c+O(\hbar^{k+1})$ (5.96), solved by
  coboundaries (5.97) (Lie algebra cohomology of semisimple $\mathfrak o(N)$, $N>2$).

**What is proved.** Theorem 7 (existence, uniqueness, locality, $O(\hbar)$ of $\Delta_A$) for any $R$ with the basic
axioms; Lemma 11, Cor. 12; Prop. 13; the $\hbar$-induction reduction (5.68); the $O(N)$ Ward identities.
**Consistency conditions for BRST are not derived here** (only the $O(N)$ Lie-algebra condition (5.96)); the BV/BRST
consistency conditions are in Hollands (Prop. 5), Fredenhagen–Rejzner ((73)–(74)), Fröb (Thm. 7),
Taslimi Tehrani ((81), (124)).

**Dictionary entry [INTERPRETATION].**
- $\Delta_A(e^S_\otimes)$ is the local functional whose interacting field is the MWI violation (5.12)/(5.48). Its
  heat-kernel analogue is the local $\Theta$ with $\mathcal D[L]=\Theta_R[L]$ (defect = renormalized insertion of a
  local functional), i.e. the "quantum action principle" in heat-kernel form; at the first nonvanishing $\hbar$-order
  $\Theta_m=\lim_{L\to0}\mathcal D_m[L]$, which is the brief's $\lim_{L\to0}$ formula.
- Property (v) $O(\hbar)$ $\leftrightarrow$ "MWI violated only by loop diagrams" $\leftrightarrow$ tree-level CME.
- Linearity in $A$ and the kernel (5.15) $\leftrightarrow$ the defect with an operator source: the derivative of the
  defect in the direction of an operator is what feeds $s_n$ (see Sect. 3 dictionary).
- (5.56)–(5.57): only contractions of $\delta S_0/\delta\varphi$ with a propagator survive; the kinetic operator applied to
  a propagator gives a delta function. This is the pAQFT counterpart of $QP(\varepsilon,L)=K_\varepsilon-K_L$, i.e. of the
  cut kernel $\check K_\varepsilon$ in the brief.
- (5.68) $\leftrightarrow$ the effect of a finite $\hbar^k$ counterterm $D^{(k)}_{>1}$ on the $\hbar^k$ defect: the defect
  shifts by "$D$ applied to the symmetry, minus the symmetry applied to $D$", the pAQFT form of an
  $s_0$-coboundary shift.

---

## 3. K. Fredenhagen and K. Rejzner, Batalin–Vilkovisky formalism in perturbative algebraic quantum field theory

**Bibliography (verified).** K. Fredenhagen, K. Rejzner, "Batalin–Vilkovisky formalism in perturbative algebraic
quantum field theory", Commun. Math. Phys. **317** (2013), no. 3, 697–725 (online 1 Nov 2012),
DOI 10.1007/s00220-012-1601-1, arXiv:1110.5232 (v1 24 Oct 2011; v2 28 Nov 2013; v3 12 Jun 2014). Sequential
equation numbering; **numbers are arXiv v3**, journal numbering not checked.

**Setting.** Closed gauge algebras ("we present our formalism for the case of closed algebras", Sect. 2.2). $S_0$:
quadratic part with antifield number 0; $V\in\mathcal T_r(BV_{loc}(M))$ the interaction (it contains the antifield
terms $\theta_0$, see Rejzner 2015). $\mathcal T_r$ = renormalized time-ordering operator, $\cdot_{\mathcal T_r}$ the
renormalized time-ordered product, shown to be an associative commutative binary product equivalent to the pointwise
product (Thm. 3.1 and Sect. 3.2); $\{X,Y\}_{\mathcal T_r}=\mathcal T_r\{\mathcal T_r^{-1}X,\mathcal T_r^{-1}Y\}$.

**[SOURCE] Unrenormalized identities (Sect. 2, regular functionals).**

- $\delta^{\mathcal T}_S=\mathcal T\circ\delta_{\mathcal T^{-1}S}\circ\mathcal T^{-1}$ (28) and
  $\delta^{\mathcal T}_S(X)=\delta_S(X)+i\hbar\triangle X$ (29): conjugating the Koszul map by time ordering produces the
  BV Laplacian. Equivalently $i\hbar\triangle(X)=\{X,S\}_{\mathcal T}-\{X,S\}_\star$ (37), and
  $\{X\cdot_{\mathcal T}Y,S\}_\star-\{X,S\}_\star\cdot_{\mathcal T}Y-(-1)^{|X|}X\cdot_{\mathcal T}\{Y,S\}_\star=-i\hbar\{X,Y\}_{\mathcal T}$ (38).
- $R_V(F)=(e^{iV/\hbar}_{\mathcal T})^{\star-1}\star(e^{iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}F)$ (18);
  quantum BV operator $\hat s=R_V^{-1}\circ\{\cdot,S_0\}_\star\circ R_V$ (40); QME (47) $\{e^{iV/\hbar}_{\mathcal T},S_0\}_\star=0$,
  equivalently $\tfrac12\{S_0+V,S_0+V\}_{\mathcal T}=i\hbar\triangle(S_0+V)$ (48);
  $\hat sX=e^{-iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}\{e^{iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}X,S_0\}_\star$ (49), (54) (with $S_0+\theta_0$);
  unnumbered: $\hat sF=\{F,S_0+V\}_{\mathcal T}-i\hbar\triangle F$.

**[SOURCE] Renormalized statements (Sect. 4.1).**

- Definition (67): $\hat s(X)=e^{-iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\{e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}X,S_0\}_\star$.
- **Proposition 4.1 (anomalous MWI in BV form)** (68)–(69): for $V\in\mathcal T_r(BV_{loc}(M))$ there is (as a formal
  power series in $V$) a map $\triangle_r:\mathcal T_r(BV_{loc}(M))\to\mathfrak A_{loc}(M)$ with
  $\mathrm{supp}\,\triangle_r(V)\subset\mathrm{supp}\,V$ and
  $$\int\Big(e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\frac{\delta V}{\delta\varphi^\ddagger(x)}\Big)\star\frac{\delta S_0}{\delta\varphi(x)}=e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\Big(\tfrac12\{V+S_0,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_r(V)\Big).\qquad(69)$$
  "The proof can be found in [Brennecke–Dütsch, Dütsch–Boas, Hollands]."
- **Renormalized BV Laplacian** (the name is Rejzner's 2015; FR call it "a linear operator"):
  $\triangle_V(X):=\frac{d}{d\lambda}\big|_{\lambda=0}\triangle_r(V+\lambda X)$, and
  $$\int\Big(e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\frac{\delta X}{\delta\varphi^\ddagger(x)}\Big)\star\frac{\delta S_0}{\delta\varphi(x)}=e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\big(\{X,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_V(X)\big),\qquad(70)$$
  $\mathrm{supp}\,\triangle_V(X)\subset\mathrm{supp}\,X\cap\mathrm{supp}\,V$. For $X=\int X(x)\frac{\delta}{\delta\varphi(x)}$ with $X(x)$, $V$
  antifield-free, (70) "reduces to the case studied in [BD, DB] and $\triangle_V(X)$ is the so called anomaly".
  Footnote 6: "In the original paper [BD] the anomaly term is denoted by $\triangle_X(V)$. We use an opposite
  convention."
- **Renormalized QME** (71): $\tfrac12\{V+S_0,V+S_0\}_{\mathcal T_r}=i\hbar\triangle_r(V)$. "The singular operator
  $\triangle$, which was independent of the interaction is now replaced by the finite expression, which in turn depends
  on $V$ in a nonlinear way."
- Intertwining (72): $\{\cdot,S_0\}_\star\circ R_V=R_V\circ\hat s$, $R_V(G)=(e^{iV/\hbar}_{\mathcal T_r})^{-1,\star}\star(e^{iV/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}G)$.
- Using (71) and (70) (unnumbered): $\hat sX=\{X,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_V(X)$.
- Nilpotency (unnumbered): $\hat s^2(X)=0$ (from $\{\{\cdot,S_0\}_\star,S_0\}_\star=0$); with the CME:
  $\{\triangle_V(X),V+S_0\}_{\mathcal T_r}+\triangle_V(\{X,V+S_0\}_{\mathcal T_r})-i\hbar\triangle_V(\triangle_V(X))=0$; for
  $s$-invariant $X$ the Wess–Zumino-type condition (73) $\{\triangle_V(X),V+S_0\}_{\mathcal T_r}=i\hbar\triangle_V(\triangle_V(X))$;
  for the anomaly itself (74) $\{\triangle_r(V),V+S_0\}_{\mathcal T_r}=i\hbar\triangle_V(\triangle_r(V))$.

**[SOURCE] Adiabatic limit, Stückelberg–Petermann group, solving the QME (Sect. 4.3).**

- Extended QME on natural transformations (79) $e^{-iS_1/\hbar}_{\mathcal T_r}\cdot_{\mathcal T_r}\{e^{iS_1/\hbar}_{\mathcal T_r},S_0\}_\star\sim0$,
  "equivalent to" (80) $\tfrac12\{S_0+S_1,S_0+S_1\}_{\mathcal T_r}-\triangle_{S_1}(S_1)\sim0$ (as printed; see caveats).
- Main theorem: $\hat{\mathcal S}=\mathcal S\circ Z$ (81), $Z$ in the Stückelberg–Petermann renormalization group
  $\mathcal R$: Z1 $Z(0)=0$; Z2 $Z^{(1)}(0)=\mathrm{id}$; Z3 $Z(A+B+C)=Z(A+B)-Z(B)+Z(B+C)$ if
  $\mathrm{supp}A\cap\mathrm{supp}C=\emptyset$; Z4 $\delta Z/\delta\varphi=0$. Then $\hat{\mathcal S}_V(F)=\mathcal S_{Z(V)}(Z_V(F))$,
  $Z_V(F)=Z(V+F)-Z(V)$, $\mathrm{supp}Z_V(F)\subset\mathrm{supp}F$ (82).
- Proposition 4.2: if $L_1$ solves the QME (79) for $\mathcal T_r$ and $e^{L_1}_{\mathcal T_r}=e^{Z(L_1)}_{\mathcal T_r'}$, then
  $Z(F)$ solves the QME for $\mathcal T_r'$.
- **Conjugation of the quantum BV operator** (83)–(84):
  $$\hat s_{Z(S_1)}\circ Z^{(1)}(S_1)=Z^{(1)}(S_1)\circ\hat s'_{S_1}.$$
- Solving the QME by $\hbar$-corrections: $W=\sum_n\hbar^nW_n$, $W_0=S_1$, (85)
  $\tfrac12\{W+S_0,W+S_0\}_{\mathcal T_r}-\triangle_r(W)\sim0$ (as printed); $\triangle_r(W)=\sum_k\frac{\hbar^k}{k!}\triangle_k(W)$;
  first order (86) $\{W_1,S_0+S_1\}_{\mathcal T_r}-i\triangle_0(S_1)\sim0$, with $\{\triangle_0(S_1),S_0+S_1\}\sim0$ from (74);
  order $n$ consistency (87) $\sum_{k=0}^n\binom nk\{\triangle(W)|_{\text{order }k},W_{n-k}\}=0$; QME at order $n+1$ (88)
  $\tfrac12\sum_{k=1}^n\binom{n+1}k\{W_k,W_{n+1-k}\}+\{W_{n+1},S_0+S_1\}-i\triangle(W)|_{\text{order }n}=0$. Solvable if
  "the first cohomology of $s$ on the space of actions" (local forms: $s$ mod $d$) vanishes. Then $Z(S_1)=W$ for some
  $Z\in\mathcal R$, so the violation can equally be absorbed into a redefinition of $\mathcal T_r$ ("This approach agrees
  with the one taken in [Hollands]").

**[SOURCE] Relation to the regularized QME (Sect. 4.4) — the one explicit bridge to Costello.**
"In particular we want to make contact with the works of K. Costello." Regularized time ordering
$\mathcal T_\Lambda:=\exp(i\hbar\mathcal D_\Lambda)$, $\mathcal D_\Lambda=\tfrac12\int dxdy\,(h_\Lambda-H)(x,y)\frac{\delta^2}{\delta\varphi(x)\delta\varphi(y)}$,
$h_\Lambda\to H_F:=H+i\Delta_D$ as $\Lambda\to\infty$. Regularized quantum BV operator (89):
$\hat s_\Lambda X=e^{-iV/\hbar}_{\mathcal T_\Lambda}\cdot_{\mathcal T_\Lambda}\{e^{iV/\hbar}_{\mathcal T_\Lambda}\cdot_{\mathcal T_\Lambda}X,S_0\}_\star$; regularized QME
$\{e^{iV/\hbar}_{\mathcal T_\Lambda},S_0\}_\star=0$; with
$\triangle_\Lambda:=\int\frac{\delta^2S_0}{\delta\varphi(z)\varphi(x)}(h_\Lambda-H)(x,y)\frac{\delta^2}{\delta\varphi^\ddagger(z)\delta\varphi(y)}$ and
$\{A,B\}_\Lambda:=\triangle_\Lambda(AB)-\triangle_\Lambda(A)B-(-1)^{|A|}A\triangle_\Lambda(B)$ the scale-$\Lambda$ QME reads
$\delta_\Lambda V+\tfrac12\{V,V\}_\Lambda-i\hbar\triangle_\Lambda V=0$. "This is exactly the form of the regularized QME
provided in [Costello, Renormalization and effective field theory]."

**What is proved.** Associativity of $\cdot_{\mathcal T_r}$ (Sect. 3.2); Prop. 4.1 is quoted, not reproved; (70)–(74),
(84), Prop. 4.2 are derived; the QME is reduced to $s$-cohomology of local functionals (Sect. 4.3).

**Dictionary entry [INTERPRETATION].**
- $-i\hbar\triangle_r(V)$ (renormalized QME defect, (69)/(71)) $\leftrightarrow$ the local functional $\Theta$ with
  $\mathcal D[L]=\Theta_R[L]$; at the first nonvanishing loop order, $\leftrightarrow\lim_{L\to0}\mathcal D[L]$. With
  $\triangle_r=\sum_k\frac{\hbar^k}{k!}\triangle_k$ (Sect. 4.3), the $\hbar^{k+1}$ term $-i\triangle_k/k!$ is the
  $(k+1)$-loop defect.
- $-i\hbar\triangle_V(X)$, the derivative of the anomaly at $V$ in direction $X$ $\leftrightarrow$
  $\hat s-s=\sum_{n\ge1}\hbar^ns_n$ on operators, via $\hat sX=\{X,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_V(X)$. In
  particular $s_nO\leftrightarrow$ the $\hbar^n$ coefficient of $-i\hbar\triangle_V(O)$, and "$s_n$ = derivative of the
  $n$-loop QME defect in the direction of the operator source", which is step 2 of the workflow.
- (72) $\{\cdot,S_0\}_\star\circ R_V=R_V\circ\hat s$ $\leftrightarrow$ $\hat s_LO_R[L]=(\hat sO)_R[L]$, with
  $R_V\leftrightarrow O\mapsto O_R[L]$.
- (29)/(37)/(38) and Sect. 4.4 $\leftrightarrow$ the heat-kernel identity $[Q,\partial_{P(\varepsilon,L)}]=-(\Delta_\varepsilon-\Delta_L)$:
  time ordering $\mathcal T=e^{i\hbar\mathcal D}$ plays the role of $e^{\hbar\partial_P}$, and conjugating the free
  differential by it produces the Laplacian. FR's $\triangle_\Lambda$ (kinetic operator applied to a regularized
  propagator difference) plays the role of $\Delta_\varepsilon$, with $\Lambda\to\infty\leftrightarrow\varepsilon\to0$. The
  anomalous MWI (69) is what survives of this identity after renormalization: it holds up to a local insertion.
- (84) $\leftrightarrow$ finite counterterms in $S^{CT}$ and $O^{CT}$ conjugate $\hat s$ by $Z^{(1)}(S_1)$, i.e.
  $s_k\mapsto s_k+[s_0,D_k]+(\text{products of lower-order }D\text{'s and }s\text{'s})$.
- (85)–(88) $\leftrightarrow$ step 0 (absorb the defect into $\hbar^nW_n$) and step 4 (freedom of redefinition).

---

## 4. K. Rejzner, Remarks on local symmetry invariance in pAQFT (closely tied to Sect. 3)

**Bibliography (verified).** K. Rejzner, "Remarks on local symmetry invariance in perturbative algebraic quantum
field theory", Ann. Henri Poincaré **16** (2015), no. 1, 205–238, DOI 10.1007/s00023-014-0312-x, arXiv:1301.7037
(v3 28 Nov 2013). Numbers from arXiv v3.

**[SOURCE] Key statements (Sect. 3.2).**

- MWI (37):
  $\{e^{iV/\hbar}_{\mathcal T},S_0\}_\star=\frac i\hbar e^{iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}\big(\{V,S_0\}_{\mathcal T}+\tfrac12\{V,V\}_{\mathcal T}-i\hbar\triangle(V)\big)$,
  $\triangle(V)$ local; $\triangle(V)=\sum_n\triangle^n(V^{\otimes n};V)$ with an explicit recursion (38) for
  $\triangle^n(V_1\otimes\dots\otimes V_n;V)$ (four terms: $-(i/\hbar)^{n+1}V_1\cdots V_n\cdot\{V,S_0\}$; the
  $\int\frac{\delta V}{\delta\varphi^\ddagger_\alpha}\cdot\frac{\delta V_i}{\delta\varphi^\alpha}$ term; $-\sum_I(i/\hbar)^{|I|}\cdot_{i\in I}V_i\cdot\triangle^{|I^c|}$;
  $+(i/\hbar)^{n+1}\int(V_1\cdots V_n\cdot\frac{\delta V}{\delta\varphi^\ddagger_\alpha})\star\frac{\delta S_0}{\delta\varphi^\alpha}$).
- "Using the above relation we define the **renormalized BV Laplacian** on $\mathfrak A_{loc}$ as
  $\triangle_V(X)=\frac{d}{d\lambda}|_{\lambda=0}\triangle(V+\lambda X)$", and (39)
  $$\triangle_V(X)=\frac i\hbar\Big(e^{-iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}\{e^{iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}X,S_0\}_\star-\{X,S_0+V\}+X\cdot_{\mathcal T}e^{-iV/\hbar}_{\mathcal T}\cdot_{\mathcal T}\{e^{iV/\hbar}_{\mathcal T},S_0\}_\star\Big).$$
  Expansion (40): $\triangle_V(X)=\sum_{n\ge1}n\triangle^n(V^{\otimes(n-1)}\otimes X;V)+\sum_{n\ge0}\triangle^n(V^{\otimes n};X)$ (only the
  first sum if $X$ has no antifields). Non-renormalized Laplacian (41)
  $\triangle_{nren}X=\sum_\alpha(-1)^{|\varphi_\alpha|(1+|X|)}\int dx\frac{\delta^2X}{\delta\varphi^\ddagger_\alpha(x)\delta\varphi^\alpha(x)}$, "not well defined
  on local functionals".
- Renormalized QME (42), equivalently $\tfrac12\{S_0+S_1,S_0+S_1\}-i\hbar\triangle(S_1)\sim0$; quantum BV operator (43); if
  (42) holds, (44)
  $$\hat s(X)=\{X,S_0+V\}_{\mathcal T}-i\hbar\triangle_V(X)=sX-i\hbar\triangle_V(X),$$
  and (45) $\{\cdot,S_0\}_\star\circ R^{\mathcal O}_{S_1}=R^{\mathcal O}_{S_1}\circ\hat s$.
- Fundamental theorem of calculus: $\triangle(V)=\int_0^1\triangle_{\lambda V}(V)\,d\lambda$, with footnote 3: "The first
  version of [FR] contains a notational inconsistency which suggests that $\triangle(V)=\triangle_V(V)$. This was corrected
  in the erratum to that paper." (I did not locate the erratum.)
- Extension to multilocal $X_1\cdot_{\mathcal T}\cdots\cdot_{\mathcal T}X_n$ (47)–(48) so that $\hat sX=sX-i\hbar\triangle_VX$ for all
  $X\in\mathcal T(BV)$; (49) $\triangle_V e^{iX/\hbar}_{\mathcal T}=e^{iX/\hbar}_{\mathcal T}\cdot_{\mathcal T}\big(\frac i\hbar(\triangle(V+X)-\triangle(V))+(\frac i\hbar)^2\tfrac12\{X,X\}_{\mathcal T}\big)$.
- Theorem 4.2 (65)–(66): if the QME holds and $\triangle(V)=0$, then for $F\in\mathfrak A_{loc}(\mathcal O)$,
  $\frac i\hbar[R_V(F),R_V(Q)]_\star\overset{o.s.}=R_V(sF-i\hbar\triangle_V(F))=R_V(\hat sF)$: the interacting BRST charge
  generates the quantum BV operator on shell.

**Dictionary entry [INTERPRETATION].** (39) is the cleanest pAQFT statement of workflow step 2: the quantum
differential on an operator equals [classical part] + [derivative of the anomaly in the operator direction], and when
the QME fails there is an extra term $X\cdot(\text{QME defect})$, which is not a derivation term. This is the exact
analogue of the "QME defect contribution to $s_n$" in the brief. The formula $\triangle(V)=\int_0^1\triangle_{\lambda V}(V)d\lambda$
is the pAQFT form of "the defect is recovered by integrating the operator-differential along the coupling".

---

## 5. M. B. Fröb, Anomalies in time-ordered products and applications to the BV–BRST formulation of quantum gauge theories

**Bibliography (verified).** M. B. Fröb, "Anomalies in time-ordered products and applications to the BV–BRST
formulation of quantum gauge theories", Commun. Math. Phys. **372** (2019), no. 1, 281–341,
DOI 10.1007/s00220-019-03558-6, arXiv:1803.10235 (v3 24 Sep 2019, "matches published version"). Theorems numbered
1–12, Definition 1; sequential equation numbers.

**Setting.** Curved spacetime, free-field algebra $\overline{\mathfrak A}_0$, locally covariant time-ordered products;
general BV–BRST theories **including open gauge algebras** (worked examples: Yang–Mills; $\mathcal N=1$ SYM in flat
space with gauge ghost $c$, constant bosonic Majorana susy ghost $\theta$ and constant odd translation ghost $\alpha^\mu$,
(126)–(134); a scalar field).

**[SOURCE] Key statements.**

- **Theorem 3** (70)–(72): for any derivation $D$ of $\overline{\mathfrak A}_0$ acting locally and covariantly and
  preserving support, there are multilinear $\mathcal D_n,\mathcal A_n:\mathcal F^{\otimes n}\to\mathcal F$,
  $\mathcal D_0=\mathcal A_0=0$, with
  $$D\,\mathcal T\big[\exp_\otimes(\tfrac i\hbar F)\big]=\frac i\hbar\mathcal T\Big[\big[\mathcal D(e^F_\otimes)+\mathcal A(e^F_\otimes)\big]\otimes\exp_\otimes(\tfrac i\hbar F)\Big],\qquad(71)$$
  properties: locality and covariance; graded symmetry; neutral element; quantum-number preservation; support on the
  total diagonal; order in $\hbar$: $\mathcal D_n(F^{\otimes n})=O(\hbar^0)$, $\mathcal A_n(F^{\otimes n})=O(\hbar)$ for $F=O(\hbar^0)$.
  "$\mathcal A$ is called the anomaly, and $\mathcal D$ the classical part." Order-by-order: (74)
  $DT_n(F^{\otimes n})=\sum_{k=1}^n\frac{n!}{k!(n-k)!}(\frac\hbar i)^{k-1}T_{n-k+1}[\hat{\mathcal D}_k(F^{\otimes k})\otimes F^{\otimes(n-k)}]$,
  $\hat{\mathcal D}=\mathcal D+\mathcal A$, and the inductive definition (75)–(76)
  $T_1[\hat{\mathcal D}_n(F^{\otimes n})]=(\frac i\hbar)^{n-1}N_n(F^{\otimes n})$, $N_n$ = LHS minus the $k<n$ terms.
- **Theorem 4** (inner $D$, $Q_{cl}$ at most quadratic): $\mathcal D_1(F)=\{Q_{cl},F\}$;
  $\mathcal D_2(F\otimes F)=\{Q_{cl},R^{cl}_1(F;F)\}-R^{cl}_1(F;\{Q_{cl},F\})-R^{cl}_1(\{Q_{cl},F\};F)$;
  $\mathcal D_k=0$ for $k\ge3$. **Theorem 5**: the same with the antibracket, $\mathcal D_1(F)=(Q,F)$,
  $\mathcal D_2(F\otimes F)=\iint\frac{\delta_RF}{\delta\Phi_K(x)}[G^{ret}_{KL}+G^{adv}_{KL}](x,y)(\frac{\delta_LQ}{\delta\Phi_L(y)},F)$, $\mathcal D_{k\ge3}=0$.
- **Theorem 6**: for the free Koszul–Tate differential $\hat{\mathsf s}_0^{(-1)}$, $\mathcal D_2(F\otimes F)=(F,F)$; for
  $\hat{\mathsf s}_0^{(0)},\hat{\mathsf s}_0^{(1)}$, $\mathcal D_2=0$. Remark: Hollands' anomalous Ward identity = this with the full
  free BRST differential; "the anomalous Master Ward Identity of Fredenhagen and Rejzner ... is the same result for the
  free Koszul–Tate differential only. We see that both results are compatible, and in particular no additional terms
  arise for open gauge algebras." Full free BRST form (154):
  $\hat{\mathsf s}_0\mathcal T[\exp_\otimes(\frac i\hbar F)]=\frac i\hbar\mathcal T\big[[\tfrac12(S_0+F,S_0+F)+\mathcal A(e^F_\otimes)]\otimes\exp_\otimes(\frac i\hbar F)\big]$.
- **Theorem 7** (consistency):
  $(S_0^{(0)}+F,\mathcal A^{(0)}[e^F])=\tfrac12\mathcal A^{(0)}[(S_0^{(0)}+F,S_0^{(0)}+F)\otimes e^F]+\mathcal A^{(0)}[\mathcal A^{(0)}[e^F]\otimes e^F]$,
  and the same with $S_0,\mathcal A$ for the full free BRST differential.
- **Theorem 8**: no anomaly if one entry contains only antifields (assuming perturbative agreement for linear terms);
  **Theorem 9**: perturbative agreement (158) can always be arranged by a field redefinition.
- **Theorem 10** (186): if $\mathcal A[\exp_\otimes(L)]=0$ (no anomaly for the cut-off interaction $L$), $\hat{\mathsf s}_0$ deforms
  to a nilpotent interacting $\hat{\mathsf s}=\hat{\mathsf s}_0+O(g)$ with
  $$\hat{\mathsf s}\,\mathcal T_L\big[\exp_\otimes(\tfrac i\hbar F)\big]=\frac i\hbar\mathcal T_L\Big[\big(\mathsf sF+\tfrac12(F,F)+\mathcal A(e^{L+F}_\otimes)\big)\otimes\exp_\otimes(\tfrac i\hbar F)\Big],\quad g|_{\mathrm{supp}F}=1.$$
  Explicitly $\hat{\mathsf s}\mathcal G=\hat{\mathsf s}_0\mathcal G+\frac1{i\hbar}[\mathcal T_L(\Delta Q^-),\mathcal G]_{\star_\hbar}$ (194),
  $\Delta Q=\int q=(S_0,L)+\tfrac12(L,L)=\tfrac12(S_0+L,S_0+L)$ (191). Off shell; no cohomological assumption on the BRST
  current. Remark: "their [FR] interacting BRST operator ... corresponds to our $\hat{\mathsf s}_0$ acting on an interacting
  time-ordered product ... In the formal algebraic adiabatic limit, when the quantum master equation ... holds, ...
  $\hat{\mathsf s}$ reduces to $\hat{\mathsf s}_0$ ... our construction is also applicable to theories with open gauge algebras
  (such as supersymmetric theories), which these other works do not cover."
- **Definition 1** (203a–d): quantum brackets
  $[-]_\hbar=0$; $[F_1]_\hbar=\mathsf sF_1+(-1)^{\epsilon_1}\mathcal A[F_1\otimes e^L_\otimes]$;
  $[F_1,F_2]_\hbar=(-1)^{\epsilon_1}(F_1,F_2)+(-1)^{\epsilon_1+\epsilon_2}\mathcal A[F_1\otimes F_2\otimes e^L_\otimes]$;
  $[F_1,\dots,F_k]_\hbar=(-1)^{\epsilon_1+\dots+\epsilon_k}\mathcal A[F_1\otimes\dots\otimes F_k\otimes e^L_\otimes]$, $k\ge3$.
  **$\mathsf qF_1:=[F_1]_\hbar$ is the quantum BRST differential**, $(F_1,F_2)_\hbar:=(-1)^{\epsilon_1}[F_1,F_2]_\hbar$ the
  quantum antibracket. Then (204): $\hat{\mathsf s}\mathcal T_L[\exp_\otimes(\frac i\hbar F)]=\frac i\hbar\mathcal T_L[[e^F]_\hbar\otimes\exp_\otimes(\frac i\hbar F)]$.
- **Theorem 11**: if $\mathcal A[\exp_\otimes(L)]=0$ the brackets form an $L_\infty$ algebra (b-picture) on $\mathcal F_V$,
  $g|_V=1$: (210) $\sum_{\ell=1}^n\frac{n!}{(n-\ell)!\ell!}[F^{n-\ell},[F^\ell]_\hbar]_\hbar=0$; (211a) $[[F]_\hbar]_\hbar=0$ ($\mathsf q^2=0$);
  (211b) $2[F,[F]_\hbar]_\hbar+[[F,F]_\hbar]_\hbar=0$; (211c). The $L_\infty$ grading is Grassmann parity, not ghost number,
  "whenever fermionic symmetries (such as supersymmetry) exist, since their ghosts are bosonic". Cohomology (212).
- **Theorem 12** (216)–(218): if $\mathcal A[\exp_\otimes(L)]=0$, $H^1(\mathsf s)=0$ and a contracting homotopy exists:
  every class in $H^0(\mathsf s)$ extends to $H^0(\mathsf q)$; $H^1(\mathsf q)=0$; contact terms $\mathcal C_n$ exist with
  $[\exp(F-\mathcal C(e^F))]_\hbar=0$. **Loop-by-loop recipe in the proof:** (220) $F=\sum_k\hbar^kF^{(k)}$;
  (221) $\mathsf q=\sum_k\hbar^k\mathsf q^{(k)}$, $\mathsf q^{(0)}=\mathsf s$ since $\mathcal A=O(\hbar)$;
  $$\mathsf sF^{(0)}=0,\qquad\mathsf sF^{(k)}=-\sum_{\ell=1}^k\mathsf q^{(\ell)}F^{(k-\ell)}\quad(k\ge1)\qquad(222)$$
  $$\mathsf s^2=0,\qquad\mathsf s\,\mathsf q^{(k)}=-\sum_{\ell=1}^k\mathsf q^{(\ell)}\mathsf q^{(k-\ell)}\quad(k\ge1)\qquad(223)$$
  (224) $\mathsf s\mathsf q^{(1)}F^{(0)}=-\mathsf q^{(1)}\mathsf sF^{(0)}=0$, hence by $H^1(\mathsf s)=0$, (225) $\mathsf q^{(1)}F^{(0)}=\mathsf sB^{(1)}$, and
  so on by induction.

**One-loop examples.** None: the paper computes the classical parts $\mathcal D_1,\mathcal D_2$ in closed form
(Thms. 4–6) and gives classical BV extensions (YM; $\mathcal N=1$ SYM with the open-algebra term
$\frac1{16}\int\chi^\ddagger_a(2\bar\theta\gamma^\rho\theta\gamma_\rho+\bar\theta\gamma^{[\rho}\gamma^{\sigma]}\theta\gamma_\rho\gamma_\sigma)\bar\chi^\ddagger_a$ in (134)), but it
does not evaluate any loop anomaly $\mathcal A$ explicitly.

**Dictionary entry [INTERPRETATION].**
- $\mathsf q=\sum_k\hbar^k\mathsf q^{(k)}$ (221) $\leftrightarrow$ our $\hat s=\sum_k\hbar^ks_k$; $\mathsf q^{(0)}=\mathsf s\leftrightarrow s_0$;
  $\mathsf q^{(k)}F=(-1)^{\epsilon_F}\mathcal A[F\otimes e^L]|_{\hbar^k}\leftrightarrow s_kO$ (derivative of the $k$-loop defect in
  the operator direction).
- (223) $\leftrightarrow$ the nilpotency hierarchy $\sum_{a+b=k}s_as_b=0$ (with $\mathsf s=s_0$): $s_0s_k+s_ks_0=-\sum_{a=1}^{k-1}s_as_{k-a}$.
- (222) and (224)–(225) $\leftrightarrow$ workflow step 5: correct the operator order by order, $O=O^{(0)}+\hbar O^{(1)}+\dots$,
  solving $s_0O^{(k)}=-\sum_{\ell\ge1}s_\ell O^{(k-\ell)}$, solvable when the relevant ghost-number-1 cohomology vanishes.
- Higher brackets $[F_1,\dots,F_k]_\hbar$ $\leftrightarrow$ the non-derivation part of $\hat s$ on products (the quantum
  antibracket): relevant when $s_n$ is evaluated on composite operators built from products.
- Theorem 10's requirement $\mathcal A[e^L]=0$ $\leftrightarrow$ the QME holds (defect absorbed) before $s_n$ is defined as
  a nilpotent differential.
- Fröb is the pAQFT reference that covers open algebras and constant susy ghosts, i.e. the setting of N=1 SYM with rigid
  ghosts.

---

## 6. Further primary sources (each one read and checked)

### 6.1 M. Dütsch and F.-M. Boas, The Master Ward Identity

**Bibliography (verified).** M. Dütsch, F.-M. Boas, "The Master Ward Identity", Rev. Math. Phys. **14** (2002),
no. 9, 977–1049, DOI 10.1142/S0129055X02001454, arXiv:hep-th/0111101 (v2 19 Jun 2002). Numbers from v2.

**[SOURCE].** Sect. 2.4: the MWI is the normalization condition (N), (43):
$-T_{n+1}(V\partial^\nu g\otimes W_1f_1\otimes\dots\otimes W_nf_n)=T_{n+1}((\partial^\nu V)g\otimes W_1f_1\otimes\dots)+i\sum_{m=1}^n\sum_{\chi,\psi\in G}(\pm)T_n\big(\Delta^\nu_{\chi,\psi}(\frac{\partial V}{\partial\chi}g,\frac{\partial W_m}{\partial\psi}f_m)\otimes W_1f_1\otimes\dots\hat m\dots\otimes W_nf_n\big)$,
an explicit formula for $\partial_x^\nu T(V,W_1,\dots)-T(\partial^\nu V,W_1,\dots)$ (42). "Generally we call any term that violates
the MWI (and cannot be removed by an admissible, finite renormalization of the T-products) an anomaly." Sect. 4.4: the
"master BRST-identity". Sect. 5.1: inductive definition of the violating local terms $a^{(n+1)\nu}$, $b^{(n+1)\nu}$
(257)–(259), local by causal factorization.

**Dictionary entry [INTERPRETATION].** Original form of the MWI; the anomaly-including version is BD Theorem 7.
Note: DB's own definition of "anomaly" excludes removable violations, whereas BD's $\Delta_A$ and FR's $\triangle_r$
include them (they are scheme-dependent). Our $s_n$ and QME defect are scheme-dependent objects in the BD/FR sense.

### 6.2 M. Taslimi Tehrani, Quantum BRST charge in gauge theories in curved space-time

**Bibliography (verified).** M. Taslimi Tehrani, "Quantum BRST charge in gauge theories in curved space-time",
J. Math. Phys. **60** (2019), no. 1, 012304, DOI 10.1063/1.5054129, arXiv:1703.04148 (v3 12 Aug 2018). Numbers from
v3. Notation: $\hat s$ = classical, $\hat s_0$ = free Slavnov–Taylor, $\hat q$ = quantum.

**[SOURCE].**
- Theorem 11 (76) (anomalous Ward identity, after Hollands):
  $\hat s_0T(e^{iF/\hbar}_\otimes)=\frac i{2\hbar}T((\hat S_0+F,\hat S_0+F)\otimes e^{iF/\hbar}_\otimes)+\frac i\hbar T(A(e^F_\otimes)\otimes e^{iF/\hbar}_\otimes)$,
  properties A1–A9 (A1: $O(\hbar)$; A3: total-diagonal support; A4: ghost number $+1$; A9: vanishes if one entry is a basic
  field or antifield (80)). Consistency (81):
  $(\hat S_0+F,A(e^F))+A(\{\tfrac12(\hat S_0+F,\hat S_0+F)+A(e^F)\}\otimes e^F)=0$. Theorem 12: if $H^1_4(\hat s|d)$ is trivial,
  a scheme with $A(e^L)=0$ exists.
- Theorem 17 (108)–(110): if $A(e^L)=0$,
  $[Q_L,T_L(e^{iF/\hbar}_\otimes)]\approx-T_L(\{\tfrac12(\hat S+F,\hat S+F)+\hat A(e^F_\otimes)\}\otimes e^{iF/\hbar}_\otimes)$, with interacting
  anomalies $\hat A_n(O_1\otimes\dots\otimes O_n)=A(O_1\otimes\dots\otimes O_n\otimes e^L_\otimes)$ (110). Interacting consistency,
  Theorem 19 (124)–(126).
- **Definition 20** (127)–(130): $\hat q:P(M)\to P(M)[[\hbar]]$, $\hat qO:=\hat sO+\hat A_1(O)$ (128);
  $(O_1,O_2)_\hbar:=(O_1,O_2)+(-1)^{\epsilon_1}\hat A_2(O_1\otimes O_2)$ (130). Then (132) $[Q_L,O_L(x)]=i\hbar(\hat qO(x))_L$,
  (133) for two factors. Corollary 21: (134) $\hat q^2=0$; (135) compatibility; (136) quantum Jacobi identity with an
  $\hat A_3$ defect. (137)/(140): $\hat q\hat A_1(O)+\hat A_1(\hat sO)=0$. Remark 22 (139): $\hat q\Phi=\hat s\Phi$,
  $\hat q\Phi^\ddagger=\hat s\Phi^\ddagger$.
- Proposition 25 (150)–(152): if $\hat sO=0$ (ghost number 0), $H^1(\hat s)$ trivial and $A(e^L)=0$, there is a scheme with
  $\hat qO=0$; scheme change of the first interacting anomaly, quoted from Hollands (152):
  $$\tilde A^m_{L,1}(O)=A^m_{L,1}(O)+\hat sD^m(O\otimes e^L_\otimes)-D^m(\hat sO\otimes e^L_\otimes)+A^k_{L,1}(D^l_{L,1}(O))-D^k_{L,1}(A^l_{L,1}(O)),\quad l+k=m$$
  (as printed; summation over $k+l=m$ implicit).

**Dictionary entry [INTERPRETATION].** (128) with (110) is the most direct literature form of "$s_n$ = classical
part + derivative of the anomaly": $\sum_{n\ge1}\hbar^ns_nO\leftrightarrow\hat A_1(O)=A(O\otimes e^L)$. (132)
$\leftrightarrow\hat s_LO_R[L]=(\hat sO)_R[L]$. (152) $\leftrightarrow$ conjugation of $\hat s$ by operator counterterms
$D_{L,1}$ at loop order $l$ together with action counterterms $D^m(\cdot\otimes e^L)$: the loop-by-loop form of
FR (84), and the precise content of workflow step 4.

### 6.3 Costello–Gwilliam vol. 2 and Costello 2011

- K. Costello, O. Gwilliam, *Factorization Algebras in Quantum Field Theory, Volume 2*, Cambridge University Press
  (2021), DOI 10.1017/9781316678664, ISBN 978-1-107-16315-7 (print) (Crossref). Series (New Mathematical Monographs 41)
  **not confirmed** by the Crossref record. Contents read from the 27 Oct 2020 draft (see Sect. 0). Relevant: Ch. 7
  (definition of a QFT, Def. 7.2.9.1), Ch. 8 (observables, Defs. 8.2.1.1, 8.3.1.3, Lemma 8.3.1.2), Prop. 10.1.1.1 (point
  observables), Ch. 13 (quantum Noether theorem; Sect. 13.3 obstruction theory, Prop. 13.3.2.1).
- K. Costello, *Renormalization and Effective Field Theory*, Mathematical Surveys and Monographs **170**, AMS (2011),
  DOI 10.1090/surv/170 (Crossref; the volume number is from the DOI path and FR's bibliography). **Not read** here; cited
  by FR Sect. 4.4 for the scale-$\Lambda$ QME and by CG for "the failure ... is independent of $\Phi$" (Ch. 5, Sect. 11).

### 6.4 K. Rejzner, Perturbative Algebraic Quantum Field Theory (book)

**Bibliography (verified via Crossref).** K. Rejzner, *Perturbative Algebraic Quantum Field Theory: An Introduction
for Mathematicians*, Mathematical Physics Studies, Springer, Cham (2016), DOI 10.1007/978-3-319-25901-7,
ISBN 978-3-319-25899-7 (print), 978-3-319-25901-7 (electronic). Chapter 7 "Gauge Theories", pp. 137–156,
DOI 10.1007/978-3-319-25901-7_7. **Full text not accessible** (SpringerLink requires authentication); no equation or
theorem numbers are given for it here. For citable statements use FR 2013 and Rejzner 2015 above.

---

## 7. Consolidated dictionary (pAQFT $\to$ heat-kernel)

All rows are **[INTERPRETATION]** unless the pAQFT column is the definition. "Our side" refers to the brief.

| Concept | pAQFT statement (exact source) | Our heat-kernel side | Support level |
|---|---|---|---|
| Anomaly / QME defect | $-i\hbar\triangle_r(V)$ in FR (69), (71); $\Delta_A(e^S)$ in BD (5.12), (5.48); $A(e^F)$ in Hollands Prop. 3, Fröb (154), TT (76) | local $\Theta$ with $\mathcal D[L]=\Theta_R[L]$; at first nonzero loop order $\Theta_m=\lim_{L\to0}\mathcal D_m[L]$ | Definitions are source; identification is mine. CG Prop. 13.3.2.1 states the heat-kernel defect is $\Phi$-independent and local; FR Sect. 4.4 matches the regularized pAQFT QME to Costello's form. |
| Locality, order $\hbar$ | BD Thm. 7 (ii), (v); Fröb Thm. 3 props. 5–6; Hollands Prop. 3 (i) | defect is a local functional; starts at one loop | Source on both sides (CG for locality). |
| Consistency (WZ) | Hollands Prop. 5 (360)/(364), Prop. 6 (368)/(372); FR (73)–(74); Fröb Thm. 7; TT (81), (124) | $s_0\Theta_m=0$ at the first nonzero order; full: $\hat s$-closedness up to "anomaly of the anomaly" | Source on pAQFT side. |
| Derivative of the anomaly | $\triangle_V(X)=\frac d{d\lambda}\triangle_r(V+\lambda X)$ (FR; Rejzner (39)); $\hat A_1(O)=A(O\otimes e^L)$ (TT (110)); $(-1)^\epsilon\mathcal A[F\otimes e^L]$ (Fröb (203b)) | $\sum_{n\ge1}\hbar^ns_n O$ = derivative of the defect in the direction of the operator source | Source for the pAQFT formula. |
| Quantum BRST differential | $\hat sX=\{X,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_V(X)$ (FR, unnumbered; Rejzner (44)); $\hat qO=\hat sO+\hat A_1(O)$ (TT (128)); $\mathsf qF=[F]_\hbar$ (Fröb (203b)); $\hat q=\hat s+\hbar\hat q_1+\dots$ (Hollands (290)/(293)) | $\hat s=s_0+\hbar s_1+\dots$; $s_n\leftrightarrow\hat q_n\leftrightarrow\mathsf q^{(n)}$ | Source for each pAQFT form. |
| Defining intertwining | $\{\cdot,S_0\}_\star\circ R_V=R_V\circ\hat s$ (FR (72), Rejzner (45)); $[Q_I,\mathcal O_I]=(\hat q\mathcal O)_I$ (Hollands); $[Q_L,O_L]=i\hbar(\hat qO)_L$ (TT (132)); Fröb (204) | $\hat s_LO_R[L]=(\hat sO)_R[L]$; $R_V$, $\mathcal O_I$, $\mathcal T_L(\cdot)\leftrightarrow O\mapsto O_R[L]$ | Source on each side separately. |
| Non-derivation term when QME fails | $X\cdot_{\mathcal T}e^{-iV/\hbar}\cdot\{e^{iV/\hbar},S_0\}_\star$ in Rejzner (39) | QME-defect contribution to $s_n$ (brief, step 2) | Source for (39). |
| Nilpotency hierarchy | Fröb (223) $\mathsf s\mathsf q^{(k)}=-\sum_{\ell=1}^k\mathsf q^{(\ell)}\mathsf q^{(k-\ell)}$; FR: $s\triangle_V+\triangle_Vs-i\hbar\triangle_V^2=0$ | $\sum_{a+b=k}s_as_b=0$ | Source. |
| Operator extension | Fröb (222), (224)–(225); TT Prop. 25 | step 5: $s_0O^{(k)}=-\sum_{\ell\ge1}s_\ell O^{(k-\ell)}$ | Source. |
| Laplacian from time ordering | FR (29) $\delta^{\mathcal T}_S=\delta_S+i\hbar\triangle$; (37); (38); regularized $\triangle_\Lambda$, Sect. 4.4 | $e^{\hbar\partial_P}Qe^{-\hbar\partial_P}=Q+\hbar(\Delta_\varepsilon-\Delta_L)$, i.e. $[Q,\partial_P]=-(\Delta_\varepsilon-\Delta_L)$ | FR Sect. 4.4 supports the regularized match; the rest is mine. |
| (Anomalous) MWI | BD (5.12)/(5.48); FR (69)/(70); Hollands Prop. 4 | the intertwining identity after renormalization: holds up to a renormalized local insertion ("QAP") | Interpretation. |
| Finite renormalization | BD Thm. 3 (3.23), (3.28); Hollands (251)/(254), Thm. 2, v4 Lemmas 10–11; FR (81)–(84), Stückelberg–Petermann group Z1–Z4; TT (152) | finite counterterms in $S^{CT}$, $O^{CT}$; $\hat s\mapsto Z^{(1)}\hat sZ^{(1)-1}$, i.e. $s_k\mapsto s_k+[s_0,D_k]+\dots$ | Source for pAQFT; the map to our counterterms is mine. |
| Removal of the defect | BD (5.60)–(5.68); FR (85)–(88); Hollands Sect. 4.4.1 ($a^m=\hat sb^m+dc^m$) | step 0 (absorb defect into $\hbar^nW_n$) | Source for pAQFT. |
| Cut kernel | BD (5.56)–(5.57): only contractions of $\delta S_0/\delta\varphi$ survive; Fröb Thm. 6 proof (Green's functions solve the field equation) | $QP(\varepsilon,L)=K_\varepsilon-K_L$, cut kernel $\check K_\varepsilon$ | Interpretation. |

---

## 8. Caveats and discrepancies found while reading

1. **FR arXiv v3, missing $i\hbar$.** (80) prints $\tfrac12\{S_0+S_1,S_0+S_1\}_{\mathcal T_r}-\triangle_{S_1}(S_1)\sim0$ and (85)
   prints $\tfrac12\{W+S_0,W+S_0\}_{\mathcal T_r}-\triangle_r(W)\sim0$, and Sect. 4.3 prints
   $\hat sX=\{X,L_0+L_1\}_{\mathcal T_r}-\triangle_{L_1}(X)$, all without the factor $i\hbar$ that (69)–(71) carry. (86)
   ($\{W_1,S_0+S_1\}-i\triangle_0(S_1)$) and (88) are consistent with $-i\hbar\triangle_r(W)$ in (85). Cite (69)–(71) and the
   unnumbered formula of Sect. 4.1 for normalizations.
2. **FR, $\triangle_{S_1}(S_1)$ versus $\triangle_r(S_1)$.** (80) uses $\triangle_{S_1}(S_1)$. Rejzner 2015, footnote 3, says
   this notation is inconsistent, the correct relation being $\triangle(V)=\int_0^1\triangle_{\lambda V}(V)d\lambda$, "corrected in
   the erratum". I did not find the erratum itself.
3. **Hollands v3 versus v4.** Equation numbers shift by 3–4 after Sect. 4.1. v4 Lemma 10 contains the term
   $\tfrac12D((S_0+F,S_0+F)\otimes e^F)$ that v3 (385)–(386) lacks. Cite v4 Lemmas 10–11 for the scheme-change formula, and
   state the version.
4. **What the pAQFT induction is over.** Epstein–Glaser induction is in the number of vertices $n$ (BD (5.16)–(5.17);
   Fröb (74)–(76); Hollands (337)/(341); Rejzner (38)); the $\hbar$-expansion is taken afterwards (BD Sect. 5.4.2; FR (85)–(88);
   Hollands (365)/(369); Fröb (221)). Our workflow is loop-by-loop from the start. $\hbar^m\leftrightarrow m$ loops is the
   standard counting (BD: violations come only from loop diagrams); no source states it as a theorem for the anomaly.
5. **Scope.** FR and Hollands treat closed algebras (Hollands: pure YM). Fröb covers open algebras and constant susy
   ghosts, and states that FR and TT do not. Our N=1 setting with rigid ghosts therefore matches Fröb's framework.
6. **Signature and $i$.** All pAQFT statements are Lorentzian with $e^{iV/\hbar}$; Costello–Gwilliam write
   $(Q+\hbar\Delta)e^{I/\hbar}=0$; the brief writes $-\hbar\Delta_L$. The dictionary matches structures, not factors of $i$ or signs.
7. **Hollands gives no explicit $\hat q_n$.** Cite TT Def. 20 / (128) or Fröb Def. 1 / (203b) for an explicit formula;
   cite Hollands only for the existence statement (289)–(290)/(292)–(293) and $\hat q\Psi=\hat s\Psi$.
8. **Rejzner's book** was not accessible; Costello 2011 was not read directly; CG vol. 2 numbering is from the 2020 draft.
9. **Different meanings of "anomaly".** Dütsch–Boas reserve the word for non-removable violations; BD, FR, Hollands, Fröb
   and TT use it for the scheme-dependent local violation itself. Our QME defect and $s_n$ correspond to the latter.

---

## 9. Shortest list of statements to cite

- Anomalous MWI, local and $O(\hbar)$: **Brennecke–Dütsch, Theorem 7, eq. (5.12), properties (5.13)**; $T$-product form
  **Lemma 11, eq. (5.48)**; removal by $\hbar$-induction **eq. (5.68)**.
- Renormalized QME and renormalized BV Laplacian: **Fredenhagen–Rejzner, Prop. 4.1, eqs. (69)–(71)**, with
  $\triangle_V(X)=\frac d{d\lambda}\triangle_r(V+\lambda X)$ and $\hat sX=\{X,V+S_0\}_{\mathcal T_r}-i\hbar\triangle_V(X)$; intertwining **(72)**;
  consistency **(73)–(74)**; Stückelberg–Petermann conjugation **(84)**; regularized QME in Costello's form **Sect. 4.4**.
- Name "renormalized BV Laplacian" and the explicit derivative formula: **Rejzner 2015, eqs. (37)–(39), (44)–(45)**, and
  $\triangle(V)=\int_0^1\triangle_{\lambda V}(V)d\lambda$.
- Quantum BRST differential on interacting fields: **Hollands, eqs. (289)–(290) [v3] / (292)–(293) [v4]**; explicit form
  **Taslimi Tehrani, Def. 20, eq. (128) with (110)**, $[Q_L,O_L]=i\hbar(\hat qO)_L$ **(132)**, $\hat q^2=0$ **(134)**.
- Off-shell, open-algebra version with the $\hbar$-hierarchy: **Fröb, Theorem 10 eq. (186), Definition 1 eq. (203b),
  Theorem 11 eqs. (210)–(211), proof of Theorem 12 eqs. (221)–(223)**.
- Consistency of the anomaly: **Hollands Props. 5–6, eqs. (360), (368) [v3] / (364), (372) [v4]**; **Fröb Theorem 7**.
- Heat-kernel counterpart of the anomaly: **Costello–Gwilliam vol. 2, Prop. 13.3.2.1** (draft numbering): the QME failure
  of an RG-compatible local lift is $\Phi$-independent and local.
