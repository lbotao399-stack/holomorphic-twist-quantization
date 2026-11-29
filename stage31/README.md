# Stage 31: original nonabelian restoration, primitive chiral integrals, and derivative source forests

This stage continues in the original BMHV dimensional regularization
prescription. The full physical \(Q_1,Q_2,Q_3\) of a general
renormalizable off-shell theory are still incomplete. The results below
are evaluated original graph families and one complete local gauge
compatibility condition. No twisted coefficient is used as an amplitude.

## 1. Nonabelian one-loop gauge compatibility

The [original calculation](nonabelian_gauge_ward.md) includes all four
breaking-insertion families of the order-\(g^3\), antifield-free
\(c\Psi\Psi\) channel at \(W=0\), with

\[
8+4+4+1=17
\]

original Wick graphs. The original finite kinetic, fermion/vector and
gauge-generator counterterms give

\[
\left(\text{complete original local gauge breaking}\right)
+\left(\text{kinetic variation}\right)
+\left(\text{vertex variation}\right)
+\left(\text{gauge-generator variation}\right)=0.
\]

The identity holds for arbitrary original representations, including
reducible complex representations, at nonexceptional barred external
momenta. Both output Majorana indices remain open. The original
continued graph kernels retain every hatted momentum before the local
integration. The proof uses the representation commutators and
antisymmetry of the original structure constants. No finite coefficient
is fitted to the desired zero.

The [matrix replay](nonabelian_gauge_ward_checks.py) checks 286 distinct
open angular words with exact 8-by-8 and 16-by-16 gamma matrices and
112 finite routing identities. The [separate review](nonabelian_gauge_ward_review.md)
derives the action-breaking vertices and graded counterterm signs,
then proves cancellation in the unreduced \(\rho,\rho^T\) algebra.

## 2. Primitive original two-loop chiral source amplitudes

The [primitive source calculation](chiral_primitive_sources.md) and
[exact integral evaluator](chiral_primitive_integrals.py) retain the
ordinary source
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\), its actual
classical partner, and the full off-shell auxiliary fields. The scalar
output momentum is zero; the fermion output momentum obeys \(p^2>0\)
and has unrestricted hatted components.

For the first primitive four-Yukawa flavour tensor,
\(\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}\),
the coefficient of the original \(\phi^k\psi_+^\ell\) source row is

\[
\frac1{(16\pi^2)^2}
\left[
\frac16+
\left(\frac{\zeta(3)}5-\frac25\right)\frac{\hat p^2}{p^2}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
       \frac{(\hat p^2)^2}{(p^2)^2}
\right].
\tag{1}
\]

The independent primitive Schwinger period is exactly \(1/6\).
The reversed assignment, with scalar momentum \(p\) and fermion
momentum zero, has a different complete finite coefficient:

\[
\frac1{(16\pi^2)^2}\left[
\frac16+\left(\frac3{40}-\frac{\zeta(3)}{10}\right)\frac{\hat p^2}{p^2}
+\left(\frac{47}{120}-\frac{3\zeta(3)}{10}\right)
\frac{(\hat p^2)^2}{(p^2)^2}\right].
\]

Subtracting (1) gives exactly

\[
\frac{19-12\zeta(3)}{120(16\pi^2)^2}
\frac{\hat p^2}{p^2}\left(3-\frac{\hat p^2}{p^2}\right).
\]

Thus exchanging the two final fermion indices in the source Ward
vertex must also exchange these momentum assignments. The
[separate exchanged-routing review](chiral_primitive_exchange_review.md)
checks the complete integral and both Gamma quotients independently.

For the second four-Yukawa tensor,
\(\sum_{a,b,c,d}\bar y^{\ell ab}y_{iac}y_{jbd}y_{kcd}\),
the distinct open source row includes
\(\hat{\slashed p}\bar{\slashed p}/p^2\); its scalar coefficient is

\[
\frac1{(16\pi^2)^2}
\left[
\frac{\zeta(3)}{10}-\frac3{40}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
       \frac{\hat p^2}{p^2}
\right].
\tag{2}
\]

Neither row is discarded. Their exact meromorphic kernels and every
cancelled pole are recorded, so the finite four-dimensional local
coefficient is not substituted for a subgraph in a further loop.
The actual classical partner has a distinct complete two-fermion output
matrix. The packet does not equate that matrix to a source/rigid-ghost
tensor or claim a physical \(Q_2\) by subtracting scalar entries.

The primitive auxiliary-vertex class is also calculated. Its original
\(F\)-\(\bar F\) contact propagator is retained. The coefficient
of \(\phi^k\psi_+^\ell\) with flavour tensor
\(\sum_{a,b,c,d}\bar y^{abc}y_{\ell ad}y_{ibk}y_{jcd}\) is

\[
\frac1{(16\pi^2)^2}\left[
\frac14+\left(\frac16-2\zeta(3)\right)\frac{\hat p^2}{p^2}
\right].
\]

These are all three primitive classes in the specified ordinary census:
96+96+32 original contractions. The actual partner adds 96 contractions.
The [independent primitive review](chiral_primitive_review.md) checks
the tensor and integral reductions separately. Nonprimitive classes and
the other source/output sectors remain separate.

The isolated off-shell source-Ward \(\phi F\) outputs are

\[
\frac{i\sqrt2\,\phi^k(0)F^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\left[
\frac16\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
+\frac14\bar y^{abc}y_{\ell ad}y_{ibk}y_{jcd}\right].
\]

Their actual partner and composed lower-source flavour audit is included
in the source packet. The external auxiliary field remains off shell.

The [closed fermion-triangle packet](chiral_triangle_zero_sources.md)
also evaluates two further ordinary topology/flavour classes. Their
192 labelled contractions vanish before loop integration by the full
original Clifford trace. Their actual proper counterterms are separately
evaluated and vanish. The proof retains unrestricted internal and
external hatted momentum; it does not infer a continued zero from a
four-dimensional numerator.

## 3. Every ordinary derivative word in the specified three-loop family

For words of lengths \(r,s\), the
[three-loop calculation](q3_derivative_selfenergy.md) evaluates the
ordinary source

\[
\left(\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
\bar\lambda^A_{\dot a}\right)
\left(\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
\bar\lambda^B_{\dot b}\right)
\]

dressed by two original gauge or matter self-energies. All twelve
ordered placements, the original colour order, both Majorana output
indices, and the full hatted external momentum remain. The total source
momentum is zero. The common coupling/loop factor is
\(g^6/(16\pi^2)^3\).

The exact all-word answer is a finite sum of Gamma functions. It includes
the new contractions of a derivative momentum with either open numerator
index, and of two derivative momenta with both indices. Multiplying the
undifferentiated answer by external momenta would miss these tensors.

For one derivative and two gauge self-energies, the metric and each
single derivative-contraction tensor have pole coefficient

\[
\frac1{36\epsilon^3}+\frac5{216\epsilon^2}
-\frac{17}{1296\epsilon}
\tag{3}
\]

and finite coefficient

\[
-\frac1{36}\log^3\frac{p^2}{\mu^2}
+\frac5{72}\log^2\frac{p^2}{\mu^2}
-\frac{37}{216}\log\frac{p^2}{\mu^2}
+\frac{\zeta(3)}{18}-\frac{49}{7776}.
\tag{4}
\]

The momentum tensor is pole-free and has finite coefficient

\[
\frac13\log^2\frac{p^2}{\mu^2}
-\frac29\log\frac{p^2}{\mu^2}+\frac{11}{27}.
\tag{5}
\]

The [complete coefficient tables](q3_derivative_coefficients.md) have
324 tensor blocks: 72 preceding zero-derivative controls, 120 new
first-derivative blocks and 132 new second-derivative blocks. All
positive epsilon terms remain accessible through the exact Gamma
formula for further sewing.

### Derivative-dependent source counterterms

Two derivatives already create additional superficially divergent
proper source subgraphs. The
[independent forest calculation](q3_derivative_forest_review.md)
exhibits an actual nonzero source-subgraph pole. Thus those source
counterterms cannot be omitted by declaring their numerators zero.

Every proper source-containing cycle in this serial self-energy family
spans all original vertices. Contracting it leaves only
polynomial-weighted massless tadpoles. Every forest containing such a
source counterterm therefore has a zero cograph in dimensional
regularization. The four potentially nonzero bulk forests per placement
remain after those additional zero cographs have been included.

The explicit census checks 6,132 edge subsets and 48 active forest
slots. The Gaussian derivation has 666 direct identities and 147
generating-function checks. The separate review independently derives
the Gamma exponents and all twelve Laurent coefficients of three new
pure-gauge tensor blocks, including their finite terms.

These are ordinary derivative insertions. Connection vertices generated
by expanding \(D_{+\dot a}\) are not included by this family, and are
not assigned its values.

## 4. Remaining complete-charge calculations

| Target | New completed input | Still required for the full physical charge |
|---|---|---|
| \(Q_1\) | Complete stated nonabelian gauge compatibility at \(g^3\) | Remaining interacting supersymmetry and mixed gauge/superpotential identities, complete source/contact normalization, and physical-current matching |
| \(Q_2\) | All three primitive classes in the specified chiral source census, their isolated \(\phi F\) Ward coefficients, and an actual open classical partner | Other chiral and mixed gauge/Yukawa topologies, all prescribed finite insertions and composed lower-source terms, arbitrary derivative sectors, and physical-current matching |
| \(Q_3\) | Every ordinary derivative word in the stated self-energy family | Covariant-derivative connection graphs, arbitrary source momentum, other three-loop topologies, complete restoring/source/contact insertions, and physical-current matching |

The full target keeps the anomaly-free quantum scope and all
renormalizable interactions listed in [Stage 30](../stage30/scope.md).
The present coupling and momentum sectors do not silently include
massive gauge-matter amplitudes, Abelian kinetic mixing or
Fayet-Iliopoulos source blocks.

## Reproduction

```bash
python stage31/run_all.py --check --jobs 2
```

Each lane runs in a fresh interpreter and checks its stored certificate.
A missing file, failed equality, changed certificate or nonzero child
exit makes the runner fail. The reviews are internal AI analytic and
computational reviews. No hosted workflow or external peer review is
claimed. Original assessment tables and weights are unchanged.
