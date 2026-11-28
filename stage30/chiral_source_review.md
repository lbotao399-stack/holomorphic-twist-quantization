# Independent review of the completed gaugeless source map

Reviewer: root agent, independently of the source graph author. The
mass insertion and derivative formulas also have the separate review
in [q3_derivative_source_review.md](q3_derivative_source_review.md).
These are internal computational reviews.

## 1. The auxiliary companion is necessary

The mixed ordinary source has two outputs with different engineering
dimensions. Its \(\bar\phi\psi\) triangle has two fermion numerators;
its \(F\bar\psi\) triangle has one. The latter has a finite coefficient
of momentum degree minus one. It is therefore a valid ordinary
one-particle-irreducible source output even though it is not a possible
local source counterterm.

Varying the complete two kernels gives

\[
\bar{\slashed k}\bar{\slashed{k+p}}
-\bar{\slashed k}\bar{\slashed p}
=-\bar k^2.
\]

This is an exact Clifford identity for arbitrary barred momentum.
Deleting the second triangle would leave both a bivector and an
additional nonlocal scalar triangle. The submitted calculation
retains the companion, and its literal Wick sign is the one required
by this identity.

The remaining scalar bubble has coefficient \(-1\). The original
\(F\bar F\) bulk antibracket contributes \(-1/2\), while subtraction
of the classical partner contributes \(+3/2\). Thus the full
meromorphic bubble cancels, including its nonlocal finite part.
The remaining hatted triangle has a primitive logarithmic pole
multiplied by \(-\epsilon\), yielding exactly \(-1/2\) after its
simplex integration, in units \(i\sqrt2\bar y y/(16\pi^2)\).

The source and bulk pole counterterms have the opposite same three
coefficients, and cancel separately. The finite bulk potential and
kinetic restoring polynomials contain no \(\bar F\); their bracket
with the displayed auxiliary-antifield source consequently adds
zero. This is a derivative of the original action, not an auxiliary
field equation.

## 2. Open flavour and fermion ordering

For source \(\bar\phi_i\psi_+^j\), the source scalar fixes the
holomorphic Yukawa scalar index to \(i\). Its source fermion fixes
the other vertex's fermion index to \(j\). The pure holomorphic
triangle therefore has the directed product

\[
\sum_m y_{kjm}y_{\ell im}.
\]

The mixed triangle and its auxiliary companion both have
\(\sum_m\bar y^{kjm}y_{\ell im}\). The mass path has
\(\sum_m y_{\ell im}(m_{jm}+\bar m^{jm})\).
None of these assertions requires a trace over \(i,j\).

The pure output product need not be symmetric in \(k,\ell\).
The submitted density correctly retains

\[
\psi_+^\ell\psi_-^k+\phi^kF^\ell
=-\psi_-^k\psi_+^\ell+\phi^kF^\ell.
\]

Indeed its first variation is

\[
Q_0(\psi_+^\ell\psi_-^k)
=i\sqrt2F^\ell\psi_-^k,\qquad
Q_0(\phi^kF^\ell)=-i\sqrt2\psi_-^kF^\ell,
\]

whose sum is zero for every ordered pair \(k,\ell\). A premature
replacement by a symmetric spinor contraction would lose the
antisymmetric flavour part. Only after taking the source trace does
the symmetric Yukawa contraction allow the displayed
\(\psi_a^k\psi^{a\ell}/2\).

In the mixed classical partner, the two contractions leaving the
original spectator antiscalar external have the distinct tensor
\(\bar y^{jmn}y_{\ell mn}\bar\phi_iF^\ell\); they cancel the bulk
bracket. The other four have the mixed triangle's tensor and cancel
its bubble. This separation verifies the open-flavour extension,
rather than deducing it from a traced answer.

## 3. Completeness of the no-derivative local field outputs

For one connected one-loop one-particle-irreducible graph, the number
of edges equals the number of vertices. Every vertex has at least
two internal half-edges; therefore every vertex has exactly two.
This proves the cycle condition used by the source census. It also
excludes a linear superpotential vertex and a free supersymmetry
antifield vertex, each of which has one dynamical endpoint.

The chosen source variation has engineering dimension three. Scalar
outputs consequently have at most three fields and at most mass
degree three. The submitted census includes all original cubic
Yukawa and auxiliary vertices, both types of bilinear mass vertex,
and every original superpotential breaking vertex at these degrees.
It does not discard a species candidate by applying a four-dimensional
fermion identity.

Every surviving scalar-only breaking graph places its explicit
hatted derivative on an external barred scalar. For three scalar
dimensions in total, that leaves negative ultraviolet degree in the
loop integral; it cannot produce the required primitive local
ultraviolet residue. With one fewer scalar dimension, the only
logarithmic angular tensors contain the exactly vanishing odd
constant-spinor word. The remaining one-Yukawa bubble is calculated
separately with its full open output row.

That bubble has an external \(\hat{\slashed p}\) pole. Its source
variation has an external \(\hat p^2\) pole. Neither coefficient
contains an internal dimension trace capable of producing a finite
barred Laplacian term. The pole and the finite continued hatted
remainder are explicitly preserved. This is stronger information
than assigning zero to the four-dimensional scalar output.

The other allowed local dimensions are the two-fermion, scalar-plus-
auxiliary and one-mass-plus-auxiliary outputs. Their coefficients
were calculated directly, including their nonlocal source partners.
The original species census excludes an antichiral auxiliary in these
outputs. The actual antifield completion remains in the tree partner
and bulk antibracket despite having no independent loop with its
antifield external.

## 4. Result and limits

The arguments above support the complete no-derivative local
coefficient with no external hatted tensor, for the stated open
bilinear sources and the stated gaugeless source prescription. The
ordinary open hatted kernels are additional indispensable results,
and are not replaced by that local coefficient inside higher loops.

This review does not extend the result to a nonzero gauge coupling.
The gauge-dependent antifield vertices have two dynamical endpoints;
the one-endpoint exclusion used here would fail for them. Their
ordinary source graphs must actually be evaluated. Other source
polynomials, added mass powers at arbitrary derivative degree and
joint physical-current normalization are also separate calculations.
