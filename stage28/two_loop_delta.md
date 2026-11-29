# Original two-loop breaking graphs for three field-strength sources

The bare two-loop family

\[
[\Delta_0\otimes\mathfrak f\mathfrak f\mathfrak f]
\quad\longrightarrow\quad \Lambda,V
\]

vanishes in its complete original field-part tensor at order $g^3$.
The cancellation holds at every Schwinger parameter and for arbitrary
four-dimensional external momenta. It uses neither a planar colour
restriction nor an on-shell restriction. The nonzero open hatted
numerator in the nested graph is retained until the outer Gaussian
integration.

This statement concerns one bare graph family. The full $Q_2$ also
contains the direct evanescent-source graphs, proper source forests,
finite restoring insertions and the original antifield sector.

The calculation is in [two_loop_delta.py](two_loop_delta.py), with
[complete output](two_loop_delta.json). The source and gamma matrices
are reconstructed from [the manuscript conventions](../stage25/conventions.py);
no holomorphic answer fixes a coefficient.

## 1. Original source and vertices

The exact linear field-strength source is

\[
\frac{\delta\mathfrak f_{\mathrm{lin}}(q)}{\delta V_\mu(q)}
=-\frac12
\left(
\sigma^\nu_{+\dot+}\sigma^\mu_{+\dot-}
-\sigma^\nu_{+\dot-}\sigma^\mu_{+\dot+}
\right)q_\nu.
\tag{1}
\]

Its vector coefficient is transverse to $q$. The product of any two
such source vectors has zero Euclidean inner product. These are
identities of the original sigma matrices, not restrictions on $q$.

The action vertices are the literal Majorana bilinears

\[
\frac g2 F_{ABC}\Lambda^{AT}C_d\gamma^M V_M^B\Lambda^C
\]

and

\[
\Delta_0
=-\frac{ig}{2}F_{ABC}
(C_d\gamma^M)_{ij}
(\Xi^TC_d\gamma_M)_k
\Lambda_i^A\Lambda_k^B\Lambda_j^C.
\tag{2}
\]

Here $F_{ABC}$ is the repository's invariant tensor
$\operatorname{tr}(t_A[t_B,t_C])$.
Its antisymmetry and the Grassmann signs imply that only the fully
symmetric three-spinor tensor in (2) contributes. The symmetrized
coefficient is exactly

\[
-\frac{ig}{6}F_{ABC}
\left[
(C_d\gamma^M)_{ij}(\Xi^TC_d\gamma_M)_k
+(C_d\gamma^M)_{jk}(\Xi^TC_d\gamma_M)_i
+(C_d\gamma^M)_{ki}(\Xi^TC_d\gamma_M)_j
\right].
\tag{3}
\]

All colour tensors multiply the following zero spinor-momentum tensors;
none is identified with a planar colour factor.

## 2. The complete graph list for this family

The [independent census](two_loop_census.json) finds only three
tadpole-free, one-particle-irreducible species skeletons for
$\Delta_0\otimes\mathfrak f\mathfrak f\mathfrak f\to\Lambda,V$
at this order. All three source factors are linear; both ordinary
vertices are the original gaugino–gluon vertex.

The external vector necessarily belongs to one of the three original
source factors. The external gaugino either belongs to the breaking
vertex, giving 144 labelled attachments, or belongs to either ordinary
vertex, giving 72 attachments each. The spectator source factor supplies
its full coefficient (1) at the external vector momentum. The
remaining two-loop integration depends on the external gaugino
momentum $p$.

This is a species-and-Wick statement. It does not discard a
three-gluon, four-gluon, ghost or nonlinear-source contribution:
the complete census includes them and finds no tadpole-free
one-particle-irreducible attachment in this particular double-insertion
field-output family. Those vertices do occur in the direct-source family.

## 3. Nested breaking bubble

The two nested skeletons first sew the complete tensor (3) through
one ordinary gaugino–gluon vertex. The internal Majorana trace has
the repository normalization $\operatorname{tr}\mathbf1=4$.
For two loop momenta on the fermion lines, the symmetric triple
Clifford product has only its vector part. The vector sandwich and
the trace term combine with the exact factor $d-4$.

After removing its common original vertex, colour and charge-spinor
factors, the transverse Clifford-and-bubble factor used in this
cancellation is

\[
\frac{d-4}{2}\frac{d-2}{d-1}
\frac{e^{\gamma_{\mathrm E}\varepsilon}}{16\pi^2}
\left(\frac{\mu^2}{q^2}\right)^\varepsilon
\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)^2}
     {\Gamma(2-2\varepsilon)}
\left(q^2\gamma_N-q_N\slashed q\right).
\tag{4}
\]

Equation (4) records the spinor and momentum structure needed for
the zero identity. This packet does not certify a separately
normalized nonzero breaking-bubble amplitude.
The transverse source (1) annihilates its $q_N$ term. Its $q^2$
cancels the gauge propagator ending on that source.

The remaining barred-spinor numerator is exactly

\[
\frac{\delta\mathfrak f_{\mathrm{lin}}(q)}{\delta V_N(q)}
\frac{\delta\mathfrak f_{\mathrm{lin}}(p-q)}{\delta V_R(p-q)}
\left(\Xi^T C\,\gamma^N\bar{\slashed q}\,\gamma^R\right)
=0.
\tag{5}
\]

The program checks every original external spinor entry in (5),
with all eight physical momentum components independent.

The remaining hatted term is retained as

\[
\frac{\delta\mathfrak f_{\mathrm{lin}}(q)}{\delta V_N(q)}
\frac{\delta\mathfrak f_{\mathrm{lin}}(p-q)}{\delta V_R(p-q)}
\left(\Xi^T C\,\gamma^N\gamma_5\gamma^R\right)
\hat q^m\Gamma_m.
\tag{6}
\]

The coefficient row in (6) is **nonzero** and is recorded completely.
The remaining denominators and scalar bubble coefficient are even in
the hatted integration momentum, while (6) is odd. Its full outer
integral is therefore zero. No open Clifford tensor was set to zero
at the subgraph stage.

## 4. Primitive five-denominator skeleton

Choose its internal momenta so that the denominators are

\[
k^2(k+q)^2(k+p)^2q^2(p-q)^2.
\tag{7}
\]

Sewing (3) through the two original gaugino–gluon vertices leaves
the symmetric Clifford part of

\[
\slashed k\,
\gamma^N(\slashed k+\slashed q)\,
\gamma^R(\slashed k+\slashed p),
\tag{8}
\]

multiplied by the two original source coefficients
$\delta\mathfrak f_{\mathrm{lin}}(q)/\delta V_N(q)$ and
$\delta\mathfrak f_{\mathrm{lin}}(p-q)/\delta V_R(p-q)$.
Its Clifford ranks are one and five. The exact program computes the
vector part from all fifteen six-gamma trace contractions and checks
it independently against the original full gamma matrices.

For fixed positive Schwinger parameters, both Gaussian means are
scalar multiples of the unrestricted external momentum $p$.
Their three covariances are scalar multiples of the complete
$d$-dimensional metric. The exact program leaves all five scalar
coefficients independent. It evaluates all **308 monomials in each
of the four original vector components**. The resulting polynomial
is identically zero in every external momentum component, every
mean coefficient, every covariance and $d-4$.

The hatted vector components multiply a single hatted loop momentum
with a coefficient containing no further hatted scalar product.
Their Gaussian expectations vanish by oddness.

For the rank-five term, all five barred indices antisymmetrize to
zero. A term with one hatted index is odd. For two hatted indices,
the complete Gaussian covariance is symmetric and annihilates
their antisymmetrization. Terms with three or more hatted indices
vanish already because the three fermion momenta in (8) span only
two independent hatted directions, while both source vectors are
barred. The program checks the complete determinant coefficients
for every possible barred-index choice and one through four
hatted indices. This is a final two-loop Gaussian contraction;
no rank-five tensor is removed inside a one-loop subgraph.

Consequently the entire primitive bare numerator is zero before
any Schwinger-parameter integration. Together with (5) and (6),
this establishes the bare zero of all three skeletons.

## 5. Source subgraph check and the remaining forest boundary

One proper source subtriangle contains the two internal field-strength
sources and the two gaugino–gluon vertices. Its leading cubic loop
numerator vanishes pointwise:

\[
\left(\gamma^\mu
 \frac{\delta\mathfrak f_{\mathrm{lin}}(k)}{\delta V_\mu(k)}\right)
\slashed k
\left(\gamma^\nu
 \frac{\delta\mathfrak f_{\mathrm{lin}}(k)}{\delta V_\nu(k)}\right)
=0.
\tag{9}
\]

Its possible divergent linear Taylor numerator is the sum of the
source gamma matrix multiplying

\[
\sum_{\mu,\nu}\gamma^\nu\gamma^\mu
\frac{\partial}{\partial k_\nu}
\frac{\delta\mathfrak f_{\mathrm{lin}}(k)}{\delta V_\mu(k)}
\tag{10}
\]

on the left and on the right. Both full matrix products vanish
separately in the original conventions. The exact output retains
the nonzero matrix (10) itself and both zero products. This
explicitly tests the source subgraph; it is not inferred merely
from the final bare cancellation.

The certificate additionally checks the proposed shortcut through
the $E_{\mathfrak f}\mathfrak f\to\Lambda$ bubble. Its three possible
integrated spinor rows, including the open hatted external momentum,
vanish in the manuscript conventions. Thus a scalar self-energy
insertion in that one-external-momentum source bubble does not
provide the sought nonzero primitive answer.

The full two-loop Ward coefficient still requires the other direct
source graphs, all source-contact and antifield sectors, and the
one-loop finite restoring insertions. A bare terminal cancellation
cannot generally justify deleting an open evanescent subcounterterm.
The [nested master calculation](two_loop_masters.md) exhibits an
explicit nonzero two-loop counterexample to that deletion. This
packet therefore keeps the forest boundary explicit and claims
neither the complete renormalized $Q_2$ nor the all-order DR answer.

## Reproduction

~~~
python stage28/two_loop_delta.py
~~~

The complete original matrices, the nonzero open-hat row, all four
vector polynomials, the Gaussian identities, every rank-five
component check and the exact proper-source ultraviolet matrix
are stored in the JSON output.
