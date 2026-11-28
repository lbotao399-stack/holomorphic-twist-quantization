# All original four-scalar words in the one-loop superpotential restoration

The calculation keeps the original off-shell action and propagators of
[the quadratic calculation](chiral_quadratic.md).  It evaluates the full
local four-scalar breaking at one loop in the massless, zero-gauge-coupling
coefficient of arbitrary cubic \(W,\bar W\).  Together with the
quadratic result, this determines the finite bulk restoring action in
that sector.  It does not determine composite-source counterterms or
mixed gauge/superpotential coefficients.

## 1. Result, with the original flavour contractions

Here \(W_{ij}=y_{ijk}\phi^k\) and
\(\bar W^{ij}=\bar y^{ijk}\bar\phi_k\) are the second derivatives
of the superpotentials.  In the following formula, each parenthesized
array is a matrix in the fixed orthonormal flavour basis used by the
original Majorana continuation.  Multiplication uses that fixed identity
pairing.  This is essential: products containing two consecutive
holomorphic matrices arise from the actual same-chirality hatted
propagators and are not covariant physical contractions by themselves.

The finite four-scalar term in the original effective action is

\[
\boxed{
\begin{aligned}
\frac1{16\pi^2}\operatorname{tr}\bigg\{&
\frac{(W_{ij})^4+(\bar W^{ij})^4}{24}\\
&-\frac{(W_{ij})^3(\bar W^{ij})
 +(W_{ij})(\bar W^{ij})^3
 +(W_{ij})^2(\bar W^{ij})^2}{3}\\
&-\frac5{12}
 (W_{ij})(\bar W^{ij})(W_{ij})(\bar W^{ij})
\bigg\}.
\end{aligned}}
\tag{1}
\]

The required finite restoring action is **minus (1)**.  All matrix orders
in (1) remain; for example the last trace is not replaced by the trace
with the two holomorphic matrices adjacent.  No gauge covariance is
inferred for any individual restoring term.  Gauge-dependent completions
belong to the separate mixed-coupling calculation.

## 2. The original Majorana loop

The fermion Gaussian contributes one half of its logarithmic determinant,
with positive sign because the manuscript uses \(e^S\).  Its fourth
variation therefore has coefficient \(-1/8\).  The original action
matrices are \((1+\gamma_5)/2\) for a \(W_{ij}\) vertex and
\(-(1-\gamma_5)/2\) for a \(\bar W^{ij}\) vertex.  Both are
retained as couplings of the full original spinor.

The closed trace uses \(\operatorname{tr}_{\rm spinor}1=4\).
At zero external momentum the complete numerator for each of the
sixteen ordered words is:

| Ordered vertex word | Number of words | Complete spinor numerator |
|---|---:|---|
| Four holomorphic or four antichiral vertices | 2 | \(2(\hat k^2)^2\) |
| Alternating holomorphic and antichiral vertices | 2 | \(2(\bar k^2)^2\) |
| Every other ordering | 12 | \(-2\bar k^2\hat k^2\) |

The twelve words in the last row include all three-plus-one orders and
all nonalternating two-plus-two orders.  Their signs are obtained from
the original antichiral Yukawa minus sign, the four propagator factors,
and the negative Clifford metric.  `chiral_quartic.json` retains each
word individually.

For the rotationally invariant radial integral, the exact angular
factors are

\[
\begin{aligned}
(\bar k^2)^2 &\longmapsto
 \frac{24}{(4-2\epsilon)(6-2\epsilon)}(k^2)^2,\\
\bar k^2\hat k^2 &\longmapsto
 \frac{-8\epsilon}{(4-2\epsilon)(6-2\epsilon)}(k^2)^2,\\
(\hat k^2)^2 &\longmapsto
 \frac{(-2\epsilon)(2-2\epsilon)}
      {(4-2\epsilon)(6-2\epsilon)}(k^2)^2.
\end{aligned}
\tag{2}
\]

The right-hand side factors add with multiplicities \(1,2,1\) to
one.  They follow from the complete fourth-rank rotational tensor, so
their dimension dependence is retained before its Laurent expansion.

Multiplication by \(-1/8\) and the logarithmic pole
\(1/(16\pi^2\epsilon)\) gives these **finite coefficients per
ordered flavour trace**:

\[
\frac1{16\pi^2}
\begin{cases}
 +1/24,&\text{four vertices of the same chirality},\\
 -5/24,&\text{alternating vertices},\\
 -1/12,&\text{all twelve remaining words}.
\end{cases}
\tag{3}
\]

Combining only cyclically identical traces gives (1).  There are four
cyclic copies of each three-plus-one trace, four of the adjacent
two-plus-two trace, and two alternating copies.

## 3. The auxiliary fields remain in the original Gaussian Hessian

The bosonic quadratic fluctuation matrix is written on all four original
fluctuation types \((\phi,\bar\phi,F,\bar F)\).  Its free part and
its scalar-background interaction part are

\[
\begin{pmatrix}
0&-k^2 1&0&0\\
-k^2 1&0&0&0\\
0&0&0&1\\
0&0&1&0
\end{pmatrix},
\qquad
\begin{pmatrix}
0&0&(W_{ij})&0\\
0&0&0&(\bar W^{ij})\\
(W_{ij})&0&0&0\\
0&(\bar W^{ij})&0&0
\end{pmatrix}.
\tag{4}
\]

The covariance is minus the inverse free matrix, so the original scalar
and auxiliary propagators are \(1/k^2\) and \(-1\), respectively.
The bosonic logarithmic determinant has coefficient
\((-1/2)(-1/4)=+1/8\) at fourth order.  Following its four original
edges gives

\[
\frac18\operatorname{tr}
\left[
\begin{pmatrix}
0&-k^{-2}1&0&0\\
-k^{-2}1&0&0&0\\
0&0&0&1\\
0&0&1&0
\end{pmatrix}
\begin{pmatrix}
0&0&(W_{ij})&0\\
0&0&0&(\bar W^{ij})\\
(W_{ij})&0&0&0\\
0&(\bar W^{ij})&0&0
\end{pmatrix}
\right]^4
=\frac{\operatorname{tr}[(W_{ij})(\bar W^{ij})(W_{ij})(\bar W^{ij})]}
       {2(k^2)^2}.
\tag{5}
\]

There is no angular numerator in (5); its denominators use the full
\(k^2\).  Thus no order-\(\epsilon\) angular factor has been
omitted from the auxiliary/scalar contribution.  Its ordinary pole
cancels exactly the two alternating fermion words' ordinary pole.
The other fourteen fermion words have zero pole and the nonzero finite
values (3).

The executable verifies (5) using two noncommuting symmetric flavour
matrices.  It also forms the entire original spinor/flavour Hessian as
one matrix and compares its fourth trace directly with the sum of the
sixteen words.  Auxiliary fields have not been replaced by their field
equations.

## 4. Independent finite-integral check without an auxiliary infrared mass

For one flavour write the second derivatives of the original potentials
as \(m=W''\) and \(\bar m=\bar W''\) solely in this check.  They
are scalar background insertions, not new Lagrangian mass parameters.
The original Majorana determinant and the full bosonic determinant in
(4) leave the exact difference

\[
\frac12\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\log\left[
1-\frac{\hat k^2(m+\bar m)^2}{(k^2+m\bar m)^2}
\right].
\tag{6}
\]

The equality can be checked directly before integration: the determinant
of the original Dirac matrix in a one-hat realization is

\[
\left[(k^2+m\bar m)^2-\hat k^2(m+\bar m)^2\right]^2.
\tag{7}
\]

The normalized hatted trace is fixed by the original
\(\operatorname{tr}1=4\).  Thus (7) checks an algebraic BMHV word;
it does not assign an integer value to the hatted dimension.

Expanding the logarithm, the exact radial integral in its term of
positive integer degree \(r\) is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{(\hat k^2)^r}{(k^2+m\bar m)^{2r}}\\
&\quad=\frac{e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon}{16\pi^2}
 \frac{\prod_{j=0}^{r-1}(j-\epsilon)\,
       \Gamma(r-2+\epsilon)}{\Gamma(2r)}
 (m\bar m)^{2-r-\epsilon}.
\end{aligned}
\tag{8}
\]

The finite coefficients for \(r=1,2\) are respectively
\(m\bar m/(16\pi^2)\) and \(-1/(96\pi^2)\).
For every \(r\ge3\), the gamma function is finite and the explicit
factor \(-\epsilon\) sets the finite coefficient to zero.
Consequently (6) has the exact finite value

\[
\begin{aligned}
\frac1{16\pi^2}\left[
-\frac12m\bar m(m+\bar m)^2+\frac1{24}(m+\bar m)^4
\right]
=\frac1{16\pi^2}\left[
\frac{m^4+\bar m^4}{24}
-\frac{m^3\bar m+m\bar m^3}{3}
-\frac34m^2\bar m^2
\right].
\end{aligned}
\tag{9}
\]

This is precisely the commuting specialization of (1).  In particular,
it is zero at \(\bar m=-m\) and equals
\(-4m^4/(3\cdot16\pi^2)\) at \(\bar m=m\).
These two distinct tests detect the chirality signs.  The integral
calculation shows that (3) is the local BMHV mismatch, rather than a
finite term created by a common auxiliary infrared mass.

For general flavour matrices, the ultraviolet-convergent part of the
difference has vanishing hatted angular factors as the regulator is
removed.  Its only scalar local term of dimension four is therefore
fixed by the complete original fourth-order words (2)--(5).  Their
noncommuting order is never inferred from the one-flavour check.

## 5. Completeness of this bulk coefficient and its boundary

At zero gauge coupling the original off-shell supersymmetry
transformations are linear in the full chiral multiplet.  After pole
subtraction their one-loop local breaking is of renormalizable degree.
In the massless cubic theory the quadratic structures are exactly those
calculated in `chiral_quadratic.md`; the remaining scalar structure has
four scalar fields, as calculated here.

The original one-loop 1PI three-point graph with cubic vertices is a
triangle, with one external field at each vertex.  For an external
\(F\phi\phi\), the \(F\) vertex leaves two internal chiral
scalar legs.  The other two vertices would each have to contain an
internal antichiral scalar and an external chiral scalar; none of the
four original superpotential vertices has those species.  The complete
labelled census gives zero for all six choices of one auxiliary field
and two scalar fields: \(F\phi\phi\), \(F\phi\bar\phi\),
\(F\bar\phi\bar\phi\), and their three conjugates.

For a local Yukawa vertex the two external fermions have the same
chirality.  They must attach to two Yukawa vertices of that chirality;
the scalar propagator joining those two vertices would then have equal
scalar chirality at both ends and is absent.  The third vertex carries
the external scalar and the two internal fermions.  An auxiliary vertex
cannot replace it because the other two Yukawa vertices have no
auxiliary endpoint.  Opposite-chirality external fermions cannot form a
Lorentz scalar cubic local counterterm without an additional derivative.
Such a term exceeds renormalizable dimension.  No mass or vacuum
parameter is introduced to change these counts.

Thus the finite quadratic terms and minus (1) cancel the complete
physical local **pure-superpotential one-loop bulk breaking**, in the
normalization with zero independent homogeneous finite wave-function
and superpotential counterterms.  Evanescent quadratic pole terms are
still those of `chiral_quadratic.md` and must be retained for later loops.

This conclusion concerns the bulk action.  Local composite operators
require additional source and contact renormalization.  General gauge
couplings, mixed gauge/Yukawa terms, superpotential masses and linear
terms are outside the calculated coefficient.  It therefore supplies
new inputs to \(Q_1,Q_2,Q_3\), not the complete requested charges.

## 6. Reproduction

```bash
python stage30/chiral_quartic.py --check
```

The 61 exact checks compare all sixteen original spinor words, their
dimension-dependent angular integrals, the full scalar/auxiliary Hessian,
the full noncommuting-flavour Majorana Hessian, all ordinary pole
cancellations, the independent resummed determinant and gamma-function
moments, and the original auxiliary-vertex triangle census.

The finite-restoration framework is classical; see
[Howe, Parkes and West (1984)](https://doi.org/10.1016/0370-2693(84)91393-5).
The coefficients here are calculated from the explicit continuation and
action above, rather than taken from a different dimensional prescription.
