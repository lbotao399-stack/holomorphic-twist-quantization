# Auxiliary-source matching and the physical current coefficient

This note works in the original massless off-shell chiral theory at
zero gauge coupling and at coupling degree \(y^3\bar y\). It supplies
the auxiliary-source comparison needed to interpret the complete local
\(\phi F\) result of Stage 31 on the ordinary physical source
\(\bar\phi_i\psi_+^j\). The source normalization is unchanged:
strict subtraction of every open pole and zero independent finite
source changes, with the already calculated finite bulk restoration.
The current is normalized by the single-current local Ward construction
in [Stage 23, Sections 3.2–3.5](../stage23/physical-ward-identity.md).

The new calculation is a complete original-species census and an exact
288-graph auxiliary contact identity. No auxiliary field is eliminated,
no spinor output is contracted with a selected external state, and no
hatted tensor is discarded. The numerical ordinary two-loop integrals
are the separately reviewed
[complete 18-class calculation](../stage31/chiral_ordinary_complete.md).

## 1. The completed source is not the ordinary physical source

The original classical transformations and auxiliary antibracket are

\[
\begin{aligned}
Q_-\bar\phi_i&=0,&
Q_-\phi^i&=-i\sqrt2\,\psi_-^i,&
Q_-\psi_+^j&=i\sqrt2\,F^j,\\
D_0\bar F^{\ddagger j}
&=-F^j-\frac12\bar y^{jab}\bar\phi_a\bar\phi_b.
\end{aligned}
\tag{1}
\]

Here \(D_0\) is the coefficient independent of the rigid ghost in the
original extended differential; \(D_1\) is its coefficient linear in
the selected rigid ghost, exactly as in Stage 23. Superscripts in
parentheses below denote loop order. Before the rigid ghost is
specialized, the antifield summand in
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\) carries one copy
of that ghost. Thus its linear-ghost variation is

\[
D_1(\bar\phi_i\psi_+^j)
+i\sqrt2\,D_0(\bar\phi_i\bar F^{\ddagger j}).
\tag{2}
\]

At tree level this is the exact cancellation

\[
i\sqrt2\,\bar\phi_i F^j
-i\sqrt2\,\bar\phi_i
\left(F^j+\frac12\bar y^{jab}\bar\phi_a\bar\phi_b\right)
=-\frac{i\sqrt2}{2}\bar y^{jab}
 \bar\phi_i\bar\phi_a\bar\phi_b.
\tag{3}
\]

Consequently, setting a total-source loop coefficient equal to a
physical charge coefficient requires the quantum version of (3).
The absence of gauge fixing at \(g=0\) does not supply that comparison.

## 2. The exact off-shell auxiliary source identity

Use the complete original bare action \(\Sigma_d\), including its
strict, finite restoring and evanescent counterterms. Introduce a
local bosonic test source \(J(x)\) for the following field change:

\[
\bar F_j(x)\longmapsto
\bar F_j(x)+J(x)\bar\phi_i(x).
\tag{4}
\]

The other original variables remain independent. Its Jacobian on
\((\bar F_j,\bar\phi_i)\) is exactly

\[
\begin{pmatrix}1&J\\0&1\end{pmatrix},
\qquad \det\begin{pmatrix}1&J\\0&1\end{pmatrix}=1.
\tag{5}
\]

There is no derivative of \(\bar\phi_i\) with respect to \(\bar F_j\)
and hence no coincident Jacobian term. This statement holds in the full
continued integral, without a Clifford identity.

Differentiate the change of variables once in \(J\). In the original
\(e^{\Sigma_d/\hbar}\) convention, the elementary-source term has the
opposite of the corresponding effective-action derivative after the
Legendre transform. Since the field multiplying the variation is
linear, its expectation is the mean field \(\bar\phi_i\), with no
connected higher moment. The exact one-particle-irreducible identity is

\[
\boxed{
R\!\left[\bar\phi_i
       \frac{\delta_l\Sigma_d}{\delta\bar F_j}\right]
=\bar\phi_i\frac{\delta_l\Gamma}{\delta\bar F_j}.}
\tag{6}
\]

All antifield terms in the derivative of \(\Sigma_d\) remain in (6).
With other insertions present, the same change of variables also
differentiates those insertions with respect to \(\bar F_j\); these
are its explicit contact terms. Equation (6) is the Legendre identity,
not an instruction to replace \(F^j\) by a scalar polynomial.

Strict pole subtraction preserves (6) coefficientwise. In particular,
the pole counterterms of the equation-of-motion source are the
derivatives of the pole action counterterms. This follows by taking
the pole part of the same exact identity after proper subtractions;
no closed-spinor or four-dimensional tensor operation is inserted
between the two sides.

The distinction from a strict prescription for the *classical*
source is its finite bulk-source completion. At two loops it contains

\[
\bar\phi_i
\frac{\delta_l S_{\mathrm{ct,finite}}^{(2)}}{\delta\bar F_j}
\quad\hbox{and}\quad
R^{(1)}\!\left[
\bar\phi_i
\frac{\delta_l S_{\mathrm{ct,finite}}^{(1)}}{\delta\bar F_j}
\right].
\tag{7}
\]

The second expression is zero: the inherited one-loop finite
restoration consists of scalar kinetic and scalar potential terms,
including its specified continued extension, and has no auxiliary
field. The first expression retains the independent spectator
\(\bar\phi_i\). It cannot supply either \(\phi^kF^\ell\) or a
two-fermion output in the original field basis. This argument does
not set the unknown two-loop finite action to zero.

The right side of (6) has the same spectator. Therefore the local
auxiliary equation-of-motion source has exactly zero coefficient
in both of those bilinear output sectors, including the finite
matching (7). The next section independently verifies this conclusion
for all original graphs entering the comparison at the stated degree.

For completeness, the ordinary insertion of
\(\bar\phi_i\bar F^{\ddagger j}\) itself has no loop
one-particle-irreducible correction: its antifield is an external
source, and its only dynamical leg is a bridge in any attached loop.
This fact concerns this insertion; it is not used to assume an
all-order bulk restoring-antifield theorem. There is also no
coincident Batalin–Vilkovisky contraction of its two factors,
because \(\bar\phi_i\) is independent of \(\bar F_j\).
Applying (6) to this unchanged ordinary insertion gives, in the
strict source prescription,

\[
\begin{aligned}
(D_0)^{(1)}(\bar\phi_i\bar F^{\ddagger j})&=0,\\
(D_0)^{(2)}(\bar\phi_i\bar F^{\ddagger j})
&=-\bar\phi_i
\frac{\delta_l S_{\mathrm{ct,finite}}^{(2)}}{\delta\bar F_j}.
\end{aligned}
\tag{7a}
\]

The first equality uses the actual absence of an auxiliary field
in the one-loop finite action, not the absence of its ordinary
loop self-energy. The second retains the unknown finite action
explicitly. Its two stated bilinear coefficients vanish for the
spectator reason already given. Thus the first-order lower-source
comparison also introduces no omitted auxiliary term.

## 3. Complete original graph census and the contact bijection

The two sources to compare are the actual ordinary classical partner
\(i\sqrt2\,\bar\phi_iF^j\) and the completed partner in (3).
The original auxiliary propagator and vertex are

\[
\langle F^j(x)\bar F_a(z)\rangle
=-\delta^j{}_a\delta^{(d)}(x-z),\qquad
\frac12\bar y^{abc}\bar F_a\bar\phi_b\bar\phi_c.
\tag{8}
\]

Their source attachment is consequently

\[
i\sqrt2\,\bar\phi_i(x)\,
[-\delta^j{}_a\delta^{(d)}(x-z)]\,
\frac12\bar y^{abc}\bar\phi_b(z)\bar\phi_c(z)
=-\frac{i\sqrt2}{2}\bar y^{jbc}
 \bar\phi_i(x)\bar\phi_b(x)\bar\phi_c(x).
\tag{9}
\]

The delta distribution is the original auxiliary propagator.
Its contraction preserves every remaining original momentum,
Grassmann sign and open spinor index.

The companion program enumerates all labelled original scalar,
auxiliary and Majorana slots. It uses species compatibility,
connectivity and deletion of each internal edge to test
one-particle irreducibility. No source-graph engine is imported.

| Source | Original bulk vertices | Outputs | Irreducible | Connected reducible | Disconnected |
|---|---|---|---:|---:|---:|
| \(\bar\phi_iF^j\) | Three holomorphic Yukawa, one antiholomorphic Yukawa | \(\phi,F\) | \(0\) | \(432\) | \(198\) |
| \(\bar\phi_iF^j\) | Two holomorphic Yukawa, one holomorphic auxiliary, one antiholomorphic auxiliary | \(\phi,F\) | \(0\) | \(104\) | \(40\) |
| \(\bar\phi_iF^j\) | Three holomorphic Yukawa, one antiholomorphic auxiliary | Two Majorana fields | \(288\) | \(252\) | \(0\) |
| Three antiscalars | All three-holomorphic-vertex pools | \(\phi,F\) | \(0\) | \(60\) | \(12\) |
| Three antiscalars | Three holomorphic Yukawa vertices | Two Majorana fields | \(288\) | \(252\) | \(0\) |

All other species-compatible pools have no additional contribution.
For each of the 288 irreducible graphs in the third row, the source
\(F^j\) is joined to the unique antiholomorphic auxiliary vertex.
Contracting precisely that edge maps the source spectator to the
first antiscalar slot and the two remaining auxiliary-vertex scalar
legs to the other two slots. The program verifies a bijection onto
all 288 irreducible graphs of the fifth row. Every original fermion
slot, its ordering, and both external Majorana indices agree
literally under this map.

The action-expansion coefficient is checked separately. Factoring out
\(i\sqrt2\), the three Yukawa tensors and their fermion propagators,
the uncontracted graph has weight

\[
\frac4{4!}\frac12(-1)=-\frac1{12},
\tag{10}
\]

while the contracted partner has weight

\[
-\frac12\frac1{3!}=-\frac1{12}.
\tag{11}
\]

The four in (10) is the possible position of the one auxiliary
vertex among the four action vertices. Reversing the sign of the
original auxiliary propagator makes (10) unequal to (11); this
is an explicit nonzero control.

All proper one-particle-irreducible cycles in both graph families
have ultraviolet degree \(-1\) or \(-2\). The certificate retains every
cycle and its degree. Their full finite Majorana kernels, including
the hatted external-momentum terms and the full charge matrix, thus
agree by (9); the equality is stronger than a comparison of their
local scalar coefficients.

The program additionally enumerates all 32 relevant pools of
one-integration-loop graphs
with every relevant first-order quadratic or quartic bulk
counterterm and the first equation-of-motion source pole.
All have zero irreducible \(\phi F\) and two-Majorana count.
The already calculated one-loop gaugeless bulk prescription has
no Yukawa or auxiliary cubic restoring term. Hatted derivative
numerators on the retained quadratic counterterms cannot create a
species contraction absent from this census.

Equations (6)–(11) prove that the completed-source and ordinary-source
local \(\phi F\) coefficients agree. They also remove this particular
auxiliary equation-of-motion ambiguity from the two-Majorana
coefficient. A possible two-loop finite **antiscalar-antifield**
restoration is a different term and is treated in the separate
linear-antifield normalization calculation.

## 4. Single-current reconstruction and the coefficient it identifies

The Noether sign is the original localized sign

\[
\int d^4x\,\varepsilon(x)
(Q_-\varphi^\Lambda)
\frac{\delta_l S}{\delta\varphi^\Lambda}
=\int d^4x\,(\partial_\mu\varepsilon)j_-^\mu .
\tag{12}
\]

The odd parameter \(\varepsilon(x)\) is ordered to the left and is
distinct from the dimensional regulator. At zero gauge coupling
there is no gauge-fixing double insertion. Equation-of-motion and
current/composite contact terms are still retained.

The precise construction is the one proved in Stage 23. At the first
unrestored order, locality of the quantum action principle expresses
the current Ward residual as a finite sum of derivatives of
\(\varepsilon\) times local field/source polynomials. The
constant-ghost source identity makes its undifferentiated-parameter
coefficient a null Lagrangian for arbitrary sources. Its finite-jet
divergence primitive, followed by integration by parts of the
remaining parameter derivatives, expresses the residual exactly
as

\[
\mathcal A^{(n)}(\varepsilon,J)
=\int d^4x\,(\partial_\mu\varepsilon)K_n^\mu .
\tag{13}
\]

Here \(\mathcal A^{(n)}\) and \(K_n^\mu\) are the existing residual
and local current primitive of that construction. Adding
\(\hbar^nK_n^\mu\), including its mixed source contacts, to the
current prescription cancels (13) and leaves every constant-ghost
bulk and source identity unchanged. This requires the stated
admissibility of those current contacts. It is a single-current
construction, not simultaneous restoration of arbitrary background
supergravity Ward identities.

For a test function constant near the insertion, all derivative
delta contacts integrate to zero. Its outgoing flux therefore obeys

\[
\frac1\hbar\int_{\partial B}d\Sigma_\mu\,
\left\langle j_{-,R}^\mu(x)
 [\bar\phi_i\psi_+^j]_R(0)\,\cdots\right\rangle
=
\left\langle
 [Q_\hbar(\bar\phi_i\psi_+^j)]_R(0)\,\cdots\right\rangle .
\tag{14}
\]

The elementary-field generator is the original normalized \(Q_-\);
independent source changes remain zero. The current improvement
freedom does not change (14). Numerical coefficients of the
explicit local current operator remain separate data, but the
normalized flux in (14) is fixed by the already calculated source
identity and the construction (13). No current coefficient is
guessed from a desired charge answer.

There is also a necessary kinematic qualification. The original
ordinary-source integrals were evaluated with scalar momentum zero
and fermion momentum \(p\), with \(p^2>0\). Locality applies to the
**combined source Ward operation** after its proper, source and
lower-order subtractions. The input has engineering dimension
\(5/2\); \(Q_-\) raises it by \(1/2\); and
\(\phi^kF^\ell\) has dimension \(1+2=3\). At massless coupling
degree \(y^3\bar y\), its local coefficient consequently has
exactly zero derivative degree. It is momentum independent.
The infrared-safe \((0,p)\) evaluation fixes this coefficient;
it does not determine each ordinary nonlocal kernel at arbitrary
scalar momentum.

The original soft-region estimates are retained in the
[primitive audit, Section 5](../stage31/chiral_primitive_sources.md),
[source-triangle audit, Section 5](../stage31/chiral_source_triangle_sources.md),
[bulk-vertex audit, Section 5](../stage31/chiral_bulk_vertex_sources.md),
and the self-energy calculations
[in Stage 30](../stage30/chiral_two_loop_source.md) and
[Stage 31, Section 4](../stage31/chiral_same_scalar_edge.md).
The primitive and triangle tensors have a common convergence strip
\(0<\operatorname{Re}\epsilon<1/2\). For the quadratically
divergent scalar self-energy the inner tensor is first continued
meromorphically; its reduced outer tensor and cographs are
infrared integrable in the stated strip. No absolute convergence
claim for that unsplit double integral is needed. Artificial
infrared poles of separate scalar-reduction terms are recombined
before a source counterterm is identified.

In particular, neither the unequal exchanged finite hatted
spinor kernels nor the retained momentum ratios are replaced by
the constant local coefficient.

Together with the auxiliary comparison above, this identifies the
following complete local \(\phi^kF^\ell\) contribution to
\(Q_2(\bar\phi_i\psi_+^j)\), in this single-current prescription:

\[
\begin{aligned}
\frac{i\sqrt2\,\phi^kF^\ell}{(16\pi^2)^2}
\sum_{a,b,c,d}\Bigg[
&\frac1{12}\bar y^{abc}y_{\ell ia}y_{bdj}y_{cdk}
+\frac1{27}\bar y^{abc}y_{\ell ad}y_{ibc}y_{djk}\\
&+\frac1{72}\bar y^{abc}y_{\ell ia}y_{bcd}y_{djk}
+\frac1{72}\bar y^{abc}y_{\ell id}y_{abj}y_{cdk}\\
&-\frac1{12}\bar y^{abc}y_{\ell ad}y_{ibd}y_{cjk}
+\frac1{72}\bar y^{abc}y_{\ell id}y_{abd}y_{cjk}\\
&+\frac16\bar y^{abj}y_{\ell ac}y_{icd}y_{bdk}
+\frac1{24}\bar y^{abj}y_{\ell ac}y_{ibd}y_{cdk}\\
&+\frac1{12}\bar y^{abj}y_{\ell ic}y_{acd}y_{bdk}
+\frac1{72}\bar y^{abj}y_{\ell ic}y_{abd}y_{cdk}\\
&+\frac14\bar y^{abc}y_{\ell ad}y_{ibk}y_{cdj}
\Bigg].
\end{aligned}
\tag{15}
\]

The source indices \(i,j\) remain unsummed. The output indices
\(k,\ell\) are summed, and \(F^\ell\) remains an independent
off-shell auxiliary. For one chiral multiplet, (15) is exactly

\[
\boxed{
\frac{137\,i\sqrt2\,\bar y\,y^3}
     {216(16\pi^2)^2}\,\phi F .}
\tag{16}
\]

This identifies one complete output sector of one source. It is
not the full \(Q_2\), and it supplies no \(Q_3\) or covariant
derivative completion. In particular, the full nonlocal continued
kernels in Stage 31 are not identified with a local current
counterterm by (13).

## 5. Exact normalization dependence and remaining work

BMHV regularization alone does not specify raw charge coefficients
on composite labels. For example, in the one-multiplet theory the
independent finite source change

\[
\bar\phi\psi_+
\longmapsto
\bar\phi\psi_+
+\frac{\hbar^2\bar y\,y^3}{(16\pi^2)^2}\phi\psi_+
\tag{17}
\]

changes the local two-loop charge action, with the output labels
fixed, by

\[
\frac{i\sqrt2\,\bar y\,y^3}{(16\pi^2)^2}
\left(\psi_+\psi_-+\phi F\right).
\tag{18}
\]

Thus \(137/216\) becomes \(353/216\) in the \(\phi F\)
coefficient. Equation (17) is excluded by the inherited zero
independent finite-source convention. It is an explicit reason
that a regulator name alone is insufficient; it does not question
the coefficient in the fixed prescription.

The independent linear-antifield audit supports a compatible
gaugeless restoration prescription as follows. A field-only bare
action with the original linear off-shell transformation sources
obeys its exact Legendre source identity. A supersymmetry-preserving
off-shell reference regulator can be normalized to the same
lower-order physical field and coupling data. Their first
renormalized local transition is then field-only, because both
effective actions have the same linear antifield derivative.
This proves existence of compatible field-only restoration in
that normalization. It compares physical local Ward data, not
the full nonlocal hatted BMHV kernels, and imports no amplitude.
It is stronger than a one-ended-graph observation and weaker than
asserting that every finite restoring prescription is identical.

For full \(Q_1,Q_2,Q_3\), the remaining tasks include the other
source output sectors, the complete finite bulk/source
normalization at the required order, the retained evanescent
operator and multiple-source contacts, and the current identities
in the interacting gauge sector. Ordinary derivative families do
not supply the additional covariant-derivative connection
vertices. None of these missing coefficients is assigned zero.

The current construction uses the primary local-identity results of
[Rupp and Sibold, Section 3](https://arxiv.org/abs/hep-th/0101165)
and the locality statement of
[Brennecke and Dütsch](https://arxiv.org/abs/0705.3160), with the
precise admissibility assumptions already stated in Stage 23.
[West's higher-derivative and Pauli–Villars construction](https://doi.org/10.1016/0550-3213(86)90203-8)
is used only for the existence of a supersymmetry-preserving
off-shell reference regulator in the normalization argument.
The explicit contact contraction (9), graph counts, signs and
coefficient (15) are original calculations in the repository's
BMHV prescription.

## Reproduction

    python stage32/physical_current_source_audit.py
    python stage32/physical_current_source_audit.py --check

The certificate records the complete labelled pools, every map in
the 288-graph bijection, every proper cycle, the lower-counterterm
census, the eleven nonzero open-flavour coefficients and the
nonzero finite-source-change control. It does not purport to
calculate the finite current primitive in (13).
