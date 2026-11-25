# The physical supercharge, source Ward identities, and loop coefficients

This note uses the notation of the author's Appendix B and the monograph. In particular, `D_k` is the coefficient of the **rigid supersymmetry ghost**, whereas `s_n` and `Q_n` are coefficients of **loop order**. These are different indices. The only additional field label is `j_{-,R}^mu`, the renormalized Noether current for the already normalized generator `Q_-`; its sign is fixed by the localized variation below. No field, coupling, spinor, or supercharge normalization is changed.

There are three separate statements to establish:

1. An anomaly-free physical theory has an extended quantum BV differential.
2. Its coefficient `D_1` acts on physical BRST cohomology as the normalized Noether supercharge.
3. A chosen comparison and source prescription allow that physical action to be computed from the holomorphic theory.

Stage 22 addresses the first statement. The source-linear master Ward identity supplies a local differential, but does not by itself specify a normalized Noether current. This note identifies the precise local Ward identity needed for the second statement. The third statement, including how to compute the unmarked comparison independently of the desired marked supercharge, is in [physical-shortcut-theorem.md](physical-shortcut-theorem.md).

## 1. A necessary component-convention correction

Before identifying a computed BV differential with a physical charge, the displayed component action must obey the classical master equation. Two transcription signs in the displayed action fail this requirement. They can be fixed without changing the author's normalization.

### 1.1 Matter connection and adjoint matrix connection

The manuscript and article use

$$
[t_B,t_C]=iC^A{}_{BC}t_A,\qquad
s_{\mathrm{BRST}}c^A=-\frac g2C^A{}_{BC}c^Bc^C,
$$

$$
s_{\mathrm{BRST}}\phi^I=igc^A(t_A)^I{}_J\phi^J,\qquad
s_{\mathrm{BRST}}V_\mu^A
=\partial_\mu c^A+gC^A{}_{BC}V_\mu^Bc^C.
$$

The flipped BV bracket does give the displayed matter variation: the right derivative of `(ig c t phi) phi^ddagger` with respect to `phi^ddagger` is `ig c t phi`. Changing the reading of left and right derivatives does not repair the connection sign.

The odd Leibniz rule gives, with matrix multiplication displayed,

$$
\begin{aligned}
s_{\mathrm{BRST}}^2\phi
&=ig(s_{\mathrm{BRST}}c^A)t_A\phi
-igc^At_A(s_{\mathrm{BRST}}\phi)\\
&=-\frac{ig^2}{2}C^A{}_{BC}c^Bc^Ct_A\phi
+g^2c^Bc^Ct_Bt_C\phi\\
&=-\frac{ig^2}{2}C^A{}_{BC}c^Bc^Ct_A\phi
+\frac{g^2}{2}c^Bc^C[t_B,t_C]\phi=0.
\end{aligned}
$$

For the previously displayed plus-sign connection, however,

$$
\begin{aligned}
&s_{\mathrm{BRST}}(\partial_\mu\phi+igV_\mu^At_A\phi)
-igc^At_A(\partial_\mu\phi+igV_\mu^Bt_B\phi)\\
&=2ig(\partial_\mu c^A)t_A\phi
+ig^2C^A{}_{BC}V_\mu^Bc^Ct_A\phi
-g^2V_\mu^Bc^C[t_B,t_C]\phi\\
&=2ig(\partial_\mu c^A)t_A\phi.
\end{aligned}
$$

Thus the compatible derivatives are

$$
(\nabla_\mu\phi)^I=\partial_\mu\phi^I-igV_\mu^A(t_A)^I{}_J\phi^J,
\qquad
(\nabla_\mu\bar\phi)_I=\partial_\mu\bar\phi_I
+igV_\mu^A\bar\phi_J(t_A)^J{}_I.
$$

The article already states the **plus-sign dual derivative** explicitly immediately before its equation `eq-ordered-scalar-variation`; this is a correction of the monograph's transcription, not a proposed change to the article's convention.

For adjoint matrices identified as `V=V^A t_A` and `X=X^B t_B`,

$$
-ig[V,X]=-igV^AX^B(iC^C{}_{AB}t_C)
=gC^C{}_{AB}V^AX^Bt_C.
$$

Consequently the component connection is `partial - ig[V,-]`. The curvature sign follows by an explicit expansion:

$$
\begin{aligned}
[\nabla_{+\dot+},\nabla_{+\dot-}]X
={}&-ig[\partial_{+\dot+}V_{+\dot-}
-\partial_{+\dot-}V_{+\dot+},X]
-g^2[[V_{+\dot+},V_{+\dot-}],X]\\
={}&-ig[f_{++},X],
\end{aligned}
$$

because the existing epsilon convention gives

$$
f_{++}^A=\partial_{+\dot+}V_{+\dot-}^A
-\partial_{+\dot-}V_{+\dot+}^A
+gC^A{}_{BC}V_{+\dot+}^BV_{+\dot-}^C.
$$

### 1.2 Antichiral Yukawa ordering

The author's exact canonical generator, equation `eq-B-12`, contains

$$
-\frac1{\sqrt2}\phi^I(\nabla_{+\dot a}\bar\psi^{\dot a})_I.
$$

Use the dual derivative just fixed and `Q_- V_{+\dot a}^A=-2\bar\lambda_{\dot a}^A`. The part of its variation with one antichiral gaugino is

$$
\begin{aligned}
Q_-\left[-\frac{ig}{\sqrt2}
\phi^IV_{+\dot a}^A\bar\psi_J^{\dot a}(t_A)^J{}_I\right]
\bigg|_{\bar\lambda\bar\psi\phi}
&=i\sqrt2g\phi^I(t_A)^J{}_I
\bar\lambda_{\dot a}^A\bar\psi_J^{\dot a}\\
&=i\sqrt2g\bar\psi_{\dot aJ}(t_A)^J{}_I
\bar\lambda^{\dot aA}\phi^I.
\end{aligned}
$$

The second equality includes **both** the Grassmann interchange and the epsilon-index interchange:

$$
\bar\lambda_{\dot a}\bar\psi^{\dot a}
=\bar\lambda_{\dot+}\bar\psi_{\dot-}
-\bar\lambda_{\dot-}\bar\psi_{\dot+}
=\bar\psi_{\dot+}\bar\lambda_{\dot-}
-\bar\psi_{\dot-}\bar\lambda_{\dot+}
=\bar\psi_{\dot a}\bar\lambda^{\dot a}.
$$

No other term of that generator produces this field content. Thus its coefficient is **plus** `i sqrt(2) g` when the antichiral fermions are ordered as in the displayed matter Lagrangian. The full component CME, rather than this isolated check, remains the appropriate gate for subsequent Feynman calculations; see the independent Stage 23 manuscript-action certificate.

## 2. The rigid-ghost coefficient on physical operators

Keep the selected rigid ghost until after renormalization:

$$
\mathbf D(\epsilon)=D_0+\epsilon D_1+\epsilon^2D_2+\cdots,
\qquad \mathbf D(\epsilon)^2=0.
$$

The first three coefficients give

$$
D_0^2=0,\qquad D_0D_1+D_1D_0=0,
\qquad D_1^2+D_0D_2+D_2D_0=0.
$$

Accordingly,

$$
P=H^0(D_0),\qquad Q_\hbar[\mathcal O]=[D_1\mathcal O]
$$

is well defined and squares to zero. Explicitly, `D_0 O=0` implies `D_0 D_1 O=0`, a replacement `O -> O+D_0F` changes `D_1O` by `-D_0D_1F`, and

$$
Q_\hbar^2[\mathcal O]=[-D_0D_2\mathcal O]=0.
$$

Here `P` is the relative BRST module in Appendix B: constant-gauge invariant local operators, independent of the undifferentiated gauge ghost, with the stated bounded finite-rank hypotheses. Its equations-of-motion quotient is implemented by antifields. Gauge-variant elementary fields, bare antifields, and arbitrary gauge-fixed representatives are not all elements of this physical quotient.

The Appendix B transfer then applies: its terms containing `D_{a_1},...,D_{a_n}` have ghost shift `1-a_1-...-a_n`. Since `P` is concentrated in ghost number zero, only the single `D_1` term survives. This algebraic argument identifies the total twisted complex with `(P,Q_hbar)`. The following current identity identifies **which physical symmetry** `Q_hbar` represents.

## 3. The localized current identity

### 3.1 What fixes the current

In the manuscript's `exp(+S/hbar)` convention, define the classical Noether current sign by localizing the already fixed transformation:

$$
\int d^4x\,\epsilon(x)(Q_-\varphi^\Lambda(x))
\frac{\delta_l S_{\rm phys}}{\delta\varphi^\Lambda(x)}
=\int d^4x\,(\partial_\mu\epsilon(x))j_-^\mu(x).
$$

The equality is for compactly supported test functions and is the ordinary Noether integration by parts. Total-divergence improvements of the current are allowed. Its engineering dimension is `7/2`. This equation fixes its sign using `Q_- phi=-i sqrt(2) psi_-`, rather than importing a different convention from a reference.

The quantum construction is operational:

1. Renormalize the **full** extended physical action with antifield sources, the rigid ghosts, and the elementary-field normalization fixed, as in Stage 22.
2. Localize the rigid ghosts in the Slavnov–Taylor identity. The coefficients of their spacetime derivatives define current insertions. This does not assert invariance under a new local supersymmetry.
3. Include the chosen composite sources and the current insertion in the same local extension prescription. Differentiate once in the selected supersymmetry ghost and once in the composite source. Keep the contact terms and the double insertions produced by gauge fixing.
4. Fix the finite current normalization to the same rigid generator used in the extended identity. Fix the finite composite-source basis independently. Pass to relative BRST cohomology only after these operations.

Rupp and Sibold perform the localized-ghost construction for supersymmetric Yang–Mills with matter, derive the current/charge identities, and explicitly retain the double-insertion terms in their equations (3.11)–(3.19). Their gauge-fixed charge is conserved on physical BRST classes. These statements are the relevant physical input from [hep-th/0101165, §3](https://arxiv.org/pdf/hep-th/0101165). They do not identify a finite source prescription in this repository's regulator automatically.

A joint local current/composite extension is needed when moving between their construction and the manuscript's standard gauge and heat-kernel prescription. The following lemma constructs its Ward normalization from the constant-ghost source identity, under precise local quantum-action-principle and source-realization hypotheses. A local BV gauge-family comparison transports the result when that comparison includes these sources. Bulk QME restoration with constant ghosts alone does not supply these analytic local-source hypotheses.

### 3.2 Constructing the single-current Ward normalization

**Lemma.** Work on flat `R^4`, with compactly supported test functions and a fixed finite collection of finite-jet composite sources. Suppose:

1. The extended constant-ghost source master Ward identity holds off shell through the required order, including the source differential determined by the ordinary source-action construction. It holds for arbitrary values of the fields, antifields and these sources, not only on physical matrix elements.
2. After the localized Ward identity has been imposed at lower orders, its first residual obeys the local quantum action principle: after retaining the required gauge-fixing double insertions and equation-of-motion contacts, the residual is a finite-jet local functional linear in the localized supersymmetry parameter. The same statement holds at the fixed source order under consideration.
3. The allowed current and mixed current/source counterterms include the finite-jet divergence primitives below, with their prescribed dimension and symmetry conditions. They may be realized by independent current-source terms and mixed source contact terms. If additional Ward identities are imposed on these sources, this admissibility is a condition on that joint source sector.

Then the localized identity with **one current insertion** can be imposed inductively without changing the constant-ghost bulk/source identity. No invariance under local supersymmetry is asserted.

**Proof.** At the first residual loop order `n`, write its local coefficient as

$$
\mathcal A^{(n)}(\epsilon,J)
=\int d^4x\sum_{|\alpha|\le N}
(\partial^\alpha\epsilon)B_{n,\alpha}(\varphi,\varphi^\ddagger,J).
$$

Here `alpha` is an ordinary spacetime derivative multi-index, and `B_{n,alpha}` are the local coefficients of this residual, not propagating fields. The constant-parameter identity implies

$$
\int d^4x\,B_{n,0}=0
$$

for arbitrary compactly supported fields and sources. Therefore all its Euler–Lagrange derivatives vanish. The null-Lagrangian theorem gives a local finite-jet current `C_n^mu` with

$$
B_{n,0}=\partial_\mu C_n^\mu.
$$

This is the precise application of [Barnich–Brandt–Henneaux, Theorem 4.1](https://arxiv.org/pdf/hep-th/0002245); it is stronger than merely saying that the integrated breaking is BRST exact. For field-dependent polynomial densities its primitive can be constructed by scaling all field and source jets and applying the following finite identity to each term:

$$
\begin{aligned}
&(\partial_{\mu_1}\cdots\partial_{\mu_r}\varphi)F
-(-1)^r\varphi\partial_{\mu_1}\cdots\partial_{\mu_r}F\\
&\quad=\sum_{\ell=0}^{r-1}(-1)^\ell\partial_{\mu_{r-\ell}}
\left[(\partial_{\mu_1}\cdots\partial_{\mu_{r-\ell-1}}\varphi)
(\partial_{\mu_{r-\ell+1}}\cdots\partial_{\mu_r}F)\right].
\end{aligned}
$$

The empty strings of derivatives are identities. Total derivatives are even, so the order of the two factors on the right produces no additional Grassmann interchange. The nondifferentiated remainder is the Euler–Lagrange derivative and vanishes. This construction uses finite derivatives and polynomial parameter integrals, with no spacetime inverse differential operator. A field-independent term is absent in the fermionic supercurrent breaking under consideration.

For each nonzero `alpha`, choose one index `mu(alpha)` with `alpha_mu>0`; `e_mu` is the unit derivative multi-index. Integrating precisely `|alpha|-1` derivatives by parts gives

$$
\begin{aligned}
\mathcal A^{(n)}(\epsilon,J)
&=\int d^4x\,(\partial_\mu\epsilon)K_n^\mu,\\
K_n^\mu
&=-C_n^\mu+
\sum_{\substack{\alpha\ne0\\\mu(\alpha)=\mu}}
(-1)^{|\alpha|-1}\partial^{\alpha-e_\mu}B_{n,\alpha}.
\end{aligned}
$$

Take the residual sign to be the left-hand side minus the right-hand side of the current Ward identity below. Adding `hbar^n K_n^mu` to the current prescription, including its source-dependent contact part, changes that residual by `-hbar^n int(partial_mu epsilon)K_n^mu` and cancels it. The change vanishes for constant `epsilon`. Induction constructs the single-current identity at every loop order and fixed source order.

The local QAP used here is the locality theorem for the first Ward breaking, not the claim that every anomaly can be removed. See [Brennecke–Dütsch, arXiv:0705.3160](https://arxiv.org/abs/0705.3160), and the graded-derivation Ward identity of [Fröb, Theorem 3, arXiv:1803.10235](https://arxiv.org/pdf/1803.10235). The constant-ghost identity and the admissibility of the current primitive are the additional hypotheses that make this particular residual removable. The lemma does not prove simultaneous Ward identities for arbitrary background currents or multiple current insertions.

The procedure is not a circular definition using a desired holomorphic answer: `D_1` comes from the physical ordinary-source identity, and `K_n^mu` comes from localized physical current/source graphs. Their finite numerical coefficients remain matching data. Current improvements and finite contact choices are subsequently fixed by the prescribed generator/source normalization.

### 3.3 Exact identity and its sign

For mutually separated insertions, take `epsilon(x)` constant on a neighborhood of each insertion. In physical BRST classes the required identity is

$$
\begin{aligned}
&-\int d^4x\,(\partial_\mu\epsilon(x))
\left\langle j_{-,R}^\mu(x)
\mathcal O_{1,R}(x_1)\cdots\mathcal O_{r,R}(x_r)\right\rangle\\
&\quad=\hbar\sum_{i=1}^r
(-1)^{|\mathcal O_1|+\cdots+|\mathcal O_{i-1}|}
\epsilon(x_i)
\left\langle\mathcal O_{1,R}(x_1)\cdots
(D_1\mathcal O_i)_R(x_i)\cdots\mathcal O_{r,R}(x_r)\right\rangle.
\end{aligned}
$$

The sign and factor of `hbar` follow directly from

$$
0=\left\langle Q_-\!\left(\prod_i\mathcal O_i\right)\right\rangle
+\hbar^{-1}\left\langle(Q_-S)\prod_i\mathcal O_i\right\rangle,
$$

with the local test function inserted, the odd Leibniz rule, and the preceding definition of `j_-`. At quantum order the same equation means the fully extended, renormalized Ward identity, including its Jacobian and contact subtractions.

Choosing the test function to be one near one insertion and zero near the others gives the current-flux action

$$
\frac1\hbar\int_{\partial B}d\Sigma_\mu\,
\left\langle j_{-,R}^\mu(x)\mathcal O_R(0)\cdots\right\rangle
=\left\langle (D_1\mathcal O)_R(0)\cdots\right\rangle
$$

on physical classes; the boundary has outward orientation. This is the physical supercharge action in the manuscript's Euclidean convention. Its Lorentzian charge interpretation is the usual current Ward/charge construction, with the same Wick rotation and generator convention; no independent rescaling of `Q_-` is made.

For jet operators an unsmeared local identity can also contain derivatives of delta distributions. Taking the test function constant near the insertion makes their integrals zero. This is why the flux statement is precise without falsely discarding derivative contact terms.

### 3.4 Why standard gauge requires the BRST quotient

The manuscript uses

$$
\Psi_\xi=\int d^4x\,c'_A(\partial^\mu V_\mu^A+iD^A),
\qquad Q_-c'_A=Q_-B'_A=0.
$$

Its free supersymmetry variation vanishes, but its interacting variation does not:

$$
\begin{aligned}
Q_-(\partial^\mu V_\mu^A+iD^A)
&=-(\sigma^\mu)_{-\dot c}\partial_\mu\bar\lambda^{\dot c A}
+(\sigma^\mu)_{-\dot c}(\nabla_\mu\bar\lambda^{\dot c})^A\\
&=g(\sigma^\mu)_{-\dot c}C^A{}_{BC}
V_\mu^B\bar\lambda^{\dot c C},\\
Q_-\Psi_\xi
&=-g\int d^4x\,c'_A(\sigma^\mu)_{-\dot c}C^A{}_{BC}
V_\mu^B\bar\lambda^{\dot c C}.
\end{aligned}
$$

The last minus sign is the odd Leibniz sign from the antighost. With the gauge-fixing term written as `s_BRST Psi_xi`,

$$
Q_-(s_{\rm BRST}\Psi_\xi)=-s_{\rm BRST}(Q_-\Psi_\xi).
$$

If the antifield-shift convention writes that term with the opposite sign, both sides acquire the corresponding common sign. Either way the gauge-fixing breaking is BRST exact. The local identity also has equation-of-motion contacts and, in gauges with a nontrivial multiplier equation, double insertions. They must be retained until the physical quotient and current Ward normalization are imposed. In particular, setting all antifields to zero before computing a composite transformation is not the physical BRST reduction.

### 3.5 Precise physical identification

**Proposition.** Fix an anomaly-free extended physical quantization, its normalized rigid generators, and the relative-BRST hypotheses of Appendix B. Under the local QAP and admissible-current-primitive hypotheses of the preceding lemma, construct the joint current/composite Ward prescription by that lemma. Then the source-linear coefficient `D_1` induces exactly the action of the renormalized physical Noether `Q_-` on `P=H^0(D_0)`. If a local comparison from standard to split gauge includes these sources and preserves the Ward identity, the identification holds in both gauges.

**Proof.** The localized Slavnov–Taylor identity differentiated in the selected rigid ghost and a composite source gives the displayed current-flux identity. The source-linear anomalous master Ward identity identifies its insertion coefficient with the same `D_1`, because both use the same renormalized source map. The flux is the normalized charge action. BRST-exact changes of a representative give `D_1D_0F=-D_0D_1F`; the charge therefore descends to `P`. The `epsilon^2` identity gives its square zero on `P`. A Ward-preserving local gauge-family comparison intertwines the source identities and hence the charge actions. This proves the assertion. It does not identify arbitrary unnormalized source differentials with a charge.

The hypotheses specify actual additional data to compute: current insertion counterterms, mixed current/composite contacts, and the finite normalization conditions. They are not a demand that the desired `Q_n` be supplied as input. They can be constructed from ordinary source/current graphs and the localized Ward identity.

## 4. Composing the BRST reduction with the holomorphic shortcut

The total twisted differential is `hat s^phys=sum_{k>=0}D_k` at `epsilon=1`. A cochain section for that total differential need not take values in `ker D_0`. A subsequent unqualified instruction to take a BRST class would therefore be invalid. The following composition supplies both an actual physical class and an explicit `D_0`-closed representative.

### 4.1 The quantum BRST contraction is computable separately

Choose a classical local relative-BRST strong deformation retraction in each preserved bounded finite-rank sector. Its maps use the existing `iota,pi,h` notation with a `BRST` subscript to distinguish them from the BPS split. The quantum maps satisfy

$$
\begin{gathered}
\pi_{\rm BRST}\iota_{\rm BRST}=1,\qquad
D_0\iota_{\rm BRST}=0,\qquad \pi_{\rm BRST}D_0=0,\\
D_0h_{\rm BRST}+h_{\rm BRST}D_0
=1-\iota_{\rm BRST}\pi_{\rm BRST},\\
h_{\rm BRST}^2=h_{\rm BRST}\iota_{\rm BRST}
=\pi_{\rm BRST}h_{\rm BRST}=0.
\end{gathered}
$$

The inclusion and projection preserve `gh` and `J_L`; the homotopy changes `gh` by `-1` and preserves `J_L`. The target is a chosen free presentation of `P=H^0(D_0)`. Its basis fixes what is meant by a coefficient of the physical charge.

The classical SDR is a constructive input on the local source sector. The quantum extension requires only the ghost-zero coefficient `D_0`, obtainable from the ordinary bulk/source prescription. If the superscript `(0)` denotes its classical maps, the explicit first HPL step is

$$
\begin{aligned}
\iota_{\rm BRST}
&=\left(1+h_{\rm BRST}^{(0)}(D_0-D_0|_{\hbar=0})\right)^{-1}
\iota_{\rm BRST}^{(0)},\\
\pi_{\rm BRST}
&=\pi_{\rm BRST}^{(0)}
\left(1+(D_0-D_0|_{\hbar=0})h_{\rm BRST}^{(0)}\right)^{-1},\\
h_{\rm BRST}
&=h_{\rm BRST}^{(0)}
\left(1+(D_0-D_0|_{\hbar=0})h_{\rm BRST}^{(0)}\right)^{-1}.
\end{aligned}
$$

These are `hbar`-adic series of local finite-jet maps. The transferred differential is zero because it raises ghost number by one whereas the target is concentrated in ghost number zero. This step accounts for quantum BRST/EOM representative corrections before identifying a physical supercharge coefficient.

### 4.2 The second HPL step retains the supercharge

Now perturb by `sum_{k>=1}D_k`. Appendix B gives

$$
D_k:(J_L,\mathrm{gh})\longmapsto
(J_L-k/2,\mathrm{gh}+1-k).
$$

On a bounded sector the following series terminate in the `J_L` direction:

$$
\begin{aligned}
\iota_{{\rm BRST},\infty}
&=\left(1+h_{\rm BRST}\sum_{k\ge1}D_k\right)^{-1}\iota_{\rm BRST},\\
\pi_{{\rm BRST},\infty}
&=\pi_{\rm BRST}\left(1+\sum_{k\ge1}D_k h_{\rm BRST}\right)^{-1},\\
h_{{\rm BRST},\infty}
&=h_{\rm BRST}\left(1+\sum_{k\ge1}D_k h_{\rm BRST}\right)^{-1}.
\end{aligned}
$$

In a transferred differential term with `n` factors `D_{a_j}` and `n-1` homotopies, the ghost shift is

$$
\sum_{j=1}^n(1-a_j)-(n-1)=1-\sum_{j=1}^n a_j.
$$

The target has ghost number zero. Since each `a_j>=1`, only `n=1,a_1=1` survives. Therefore the transferred differential is exactly

$$
Q_\hbar=\pi_{\rm BRST}D_1\iota_{\rm BRST}.
$$

In a fixed physical basis its raw loop coefficients are

$$
Q_n=\sum_{a+b+c=n}
\pi_{\rm BRST}^{(a)}(D_1)^{(b)}\iota_{\rm BRST}^{(c)}.
$$

The superscripts in this equation are loop coefficients. Even taking the `epsilon` coefficient of `s_n` does not include the `a>0` and `c>0` quantum BRST representative corrections. Thus one must not simply call every total-BV `s_n` the physical `Q_n`.

### 4.3 Actual physical operators from a holomorphic section

Use the sibling note's matched quantum cochain section `pi_{infty,hbar}^*` and source transfer `T_{twist,hbar}`. The two physical comparison maps are explicitly

$$
\pi_{{\rm BRST},\infty}\pi_{\infty,\hbar}^*:
\mathcal O_{\rm hol}\longrightarrow P,
\qquad
\mathcal T_{{\rm twist},\hbar}\iota_{{\rm BRST},\infty}:
P\longrightarrow\mathcal O_{\rm hol}.
$$

They obey the exact cochain identities

$$
\begin{aligned}
Q_\hbar\pi_{{\rm BRST},\infty}\pi_{\infty,\hbar}^*
&=\pi_{{\rm BRST},\infty}\pi_{\infty,\hbar}^*\hat s^{\rm hol},\\
\mathcal T_{{\rm twist},\hbar}\iota_{{\rm BRST},\infty}Q_\hbar
&=\hat s^{\rm hol}\mathcal T_{{\rm twist},\hbar}
\iota_{{\rm BRST},\infty}.
\end{aligned}
$$

For a holomorphic cochain `O`, a genuine `D_0`-closed local representative of the resulting physical class is

$$
\iota_{\rm BRST}\pi_{{\rm BRST},\infty}
\pi_{\infty,\hbar}^*\mathcal O.
$$

Its charge action has an **explicit BRST-exact** discrepancy at the representative level:

$$
\begin{aligned}
&D_1\iota_{\rm BRST}\pi_{{\rm BRST},\infty}
\pi_{\infty,\hbar}^*\mathcal O
-\iota_{\rm BRST}\pi_{{\rm BRST},\infty}
\pi_{\infty,\hbar}^*\hat s^{\rm hol}\mathcal O\\
&\quad=D_0h_{\rm BRST}D_1\iota_{\rm BRST}
\pi_{{\rm BRST},\infty}\pi_{\infty,\hbar}^*\mathcal O.
\end{aligned}
$$

Indeed, `(1-iota_BRST pi_BRST)D_1 iota_BRST`
equals `D_0 h_BRST D_1 iota_BRST`, since `D_0D_1 iota_BRST=0`. No `Q_-`-exact term has been misidentified as a gauge-BRST-exact term. The Noether identification from Section 3 turns this into the actual physical charge action, before taking its BPS cohomology.

As a concrete free-field check, keep one component of the existing relation

$$
D_0V_{+\dot a}=\partial_{+\dot a}c,
\quad D_1V_{+\dot a}=-2\bar\lambda_{\dot a},
\quad h_{\rm BRST}(\partial_{+\dot a}c)=V_{+\dot a}.
$$

Although `pi_BRST(partial c)=0`, the correct perturbed projection gives

$$
\pi_{{\rm BRST},\infty}(\partial_{+\dot a}c)
=\pi_{\rm BRST}(\partial_{+\dot a}c-D_1V_{+\dot a})
=2\bar\lambda_{\dot a}.
$$

This recovers the physical gaugino dictionary and shows directly why the unperturbed BRST projection cannot replace the second HPL step.

Finally, if `h_{infty,hbar}^*` is the matched twisted homotopy, the composition on `P` differs from the identity by

$$
\begin{aligned}
&1-\pi_{{\rm BRST},\infty}\pi_{\infty,\hbar}^*
\mathcal T_{{\rm twist},\hbar}\iota_{{\rm BRST},\infty}\\
&\quad=Q_\hbar\pi_{{\rm BRST},\infty}h_{\infty,\hbar}^*
\iota_{{\rm BRST},\infty}
+\pi_{{\rm BRST},\infty}h_{\infty,\hbar}^*
\iota_{{\rm BRST},\infty}Q_\hbar.
\end{aligned}
$$

This follows by multiplying the twisted contraction identity on the left by `pi_BRST,infty` and on the right by `iota_BRST,infty`. It supplies the physical-class remainder for arbitrary original operators. It does not assert that both composite maps are strict inverse maps on all cochains.

## 5. Raw loop coefficients are source-basis dependent

Finite source changes fixing the bulk interaction act by

$$
\widetilde Q_\hbar=(dZ_I)^{-1}Q_\hbar dZ_I.
$$

This remains true with the physical current fixed: the matrix of its action changes when the composite-operator basis changes.

For a concrete physical sector, take an `N=1` vector multiplet and two adjoint chiral multiplets with `W=bar W=0` and both scalar R charges `1/2`. The cubic gauge anomaly vanishes, and the mixed R–gauge anomaly coefficient is

$$
1+2\left(\frac12-1\right)=0.
$$

The flavor-singlet Konishi operator is the already used
`O=bar phi_I hat psi_+^I`. Its tree variation on physical classes is zero. Use the repository's one-loop Konishi class, in a prescription in which the antifield-letter graph bound holds. The two displayed expressions are renormalized physical source labels: when obtained by the shortcut, they denote the composed BRST-reduced images in Section 4, with their quantum representative corrections, rather than unrenormalized BV monomials. On that pair of source labels,

$$
Q_\hbar(\bar\phi_I\hat\psi_+^I)
=\hbar\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}
(\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
$$

Choose finite local source terms implementing

$$
dZ_I(\bar\phi_I\hat\psi_+^I)
=\frac{\bar\phi_I\hat\psi_+^I}{1-\hbar g^2},\qquad
dZ_I\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})
=\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
$$

The inverse is a formal series; no analytic convergence is asserted. The change preserves engineering dimensions, spin, R charge, flavor symmetry, ghost number, locality and the classical limit. It does not increase the number of antifield-type letters. Direct conjugation gives

$$
\begin{aligned}
\widetilde Q_\hbar(\bar\phi_I\hat\psi_+^I)
&=\frac{\hbar}{1-\hbar g^2}
\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})\\
&=\sum_{n\ge1}\hbar^n
\frac{i\sqrt2g^{2n}}{16\pi^2}
\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
\end{aligned}
$$

Every raw coefficient is nonzero when the Konishi image is nonzero. This example uses the previously computed one-loop class; it is a check of source-scheme freedom, not an independent recalculation of that amplitude. The same algebra applies to any nonzero one-loop physical charge matrix element with a truncating source prescription.

Thus the graph bound `s_n O=0 for n>m` is a statement in the specified holomorphic/adapted source prescription. Its scheme-independent consequence concerns the filtered complex and its pages, not vanishing of every raw higher-loop matrix coefficient in every physical source basis. In the two-generator Konishi block the nonzero first-page map already removes the relevant source and target classes; the later raw terms do not produce later-page lifts.

## 6. A higher page is not the same as a raw loop coefficient

For the existing loop expansion `hat s=s+sum hbar^n s_n`, write a candidate lift as `O_0+hbar O_1+hbar^2 O_2+...`. The exact equations through third order are

$$
\begin{aligned}
s\mathcal O_0&=0,\\
s\mathcal O_1+s_1\mathcal O_0&=0,\\
s\mathcal O_2+s_1\mathcal O_1+s_2\mathcal O_0&=0,\\
s\mathcal O_3+s_1\mathcal O_2+s_2\mathcal O_1+s_3\mathcal O_0&=0.
\end{aligned}
$$

Consequently the first three page representatives are

$$
s_1\mathcal O_0,\qquad
s_2\mathcal O_0+s_1\mathcal O_1,\qquad
s_3\mathcal O_0+s_2\mathcal O_1+s_1\mathcal O_2,
$$

after the lower equations have been solved and with the usual quotient by prior pages. For arbitrary `r`, the representative is

$$
\sum_{j=1}^r s_j\mathcal O_{r-j}.
$$

Here is a finite exact counterexample to identifying `d_2` with `s_2`. The four basis elements `x,a` in degree zero and `b,y` in degree one occur **only in this test complex**:

$$
sa=b,\quad sx=sb=sy=0,\qquad
s_1x=b,\quad s_1a=y,\quad s_1b=s_1y=0.
$$

Both `s^2` and `(s+hbar s_1)^2` vanish. Classical cohomology is generated by `[x]` and `[y]`, and `d_1[x]=[b]=0`. But

$$
(s+\hbar s_1)(x-\hbar a)
=\hbar b-\hbar b-\hbar^2y=-\hbar^2y,
$$

so `d_2[x]=-[y]` is nonzero even though **every raw `s_n`, `n>=2`, is zero**. A finite raw loop polynomial alone proves neither spectral-sequence collapse at that loop order nor a bound on the loop order of a particular class's lift. Such a bound needs an additional filtration argument controlling the correction operators as well.

The exact matrix checks and the convention checks are reproducible with

```bash
python stage23/check_ward_algebra.py
```

## References and scope

- Author's source: Appendix B (`prop-twist-cohomology-quantum`), the canonical generator `eq-B-12`, the derivative preceding `eq-ordered-scalar-variation`, and the original Konishi example. [arXiv:2611.24160](https://arxiv.org/abs/2611.24160).
- Christian Rupp and Klaus Sibold, *Supersymmetry Transformation of Quantum Fields II: Supersymmetric Yang–Mills Theory*, [hep-th/0101165](https://arxiv.org/abs/hep-th/0101165), §3, especially equations (3.11)–(3.19). The localized identity, gauge-fixing double insertions, and physical BRST interpretation are the relevant inputs. Their field/current normalization is not copied into the manuscript.
- Christian Rupp, Rainer Scharf and Klaus Sibold, *Supersymmetry Transformation of Quantum Fields*, [hep-th/0101153](https://arxiv.org/abs/hep-th/0101153), §§2.3 and 3.2–3.3. The coefficient of the supersymmetry ghost acts on BRST classes; passing from vertex functionals to quantum-field/current transformations requires localized Ward identities.
- [Stage 22 physical-existence proof](../stage22/physical-quantization-and-ghosts.tex) and [local source realization](../stage22/source-realization-note.tex) specify the distinct bulk and local-source inputs.

This note does not assume that an arbitrary fixed source scheme has the same raw `Q_n` as the holomorphic scheme. It establishes the physical meaning of the coefficient to be compared and gives exact tests of two invalid ways to strengthen the comparison.
