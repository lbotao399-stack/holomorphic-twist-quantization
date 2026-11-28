# Independent review of the one-loop pure-superpotential bulk restoration

Reviewer: the `q3_original_dr` agent, separate from the author of
`chiral_quadratic.py` and `chiral_quartic.py`.

**Conclusion.** The finite quadratic and quartic coefficients are
consistent with the original Majorana and auxiliary-field continuation.
They exhaust the physical local one-loop bulk breaking at zero gauge
coupling in the massless cubic theory, with the original linear off-shell
transformations and the declared zero homogeneous finite normalization.
This statement does not determine composite sources, gauge-coupling
terms, or the physical supercharges.

## 1. Independent Clifford calculation

The review does not use the author's explicit one-hat spinor matrices.
It reduces words in the formal algebra of the barred slash, the hatted
slash, and the original chirality matrix.  Their squares and commutation
relations are

\[
\bar{\slashed k}^{,2}=-\bar k^2,
\qquad \hat{\slashed k}^{,2}=-\hat k^2,
\qquad \{\bar{\slashed k},\hat{\slashed k}\}=0,
\qquad \{\gamma_5,\bar{\slashed k}\}=0,
\qquad [\gamma_5,\hat{\slashed k}]=0.
\]

Every one of the sixteen ordered Yukawa words is reduced separately.
The original normalized trace is four.  The full numerators agree:

\[
2(\hat k^2)^2,\qquad 2(\bar k^2)^2,
\qquad -2\bar k^2\hat k^2
\]

for the two equal-chirality words, the two alternating words, and the
twelve other words, respectively.  The Majorana Gaussian has positive
\(\tfrac12\operatorname{Tr}\log\) in the original \(e^S\)
convention; its fourth-order coefficient is therefore \(-1/8\).
Independent beta-distribution angular moments then reproduce all sixteen
pole and finite coefficients.  No flavour matrices are commuted.

## 2. Original auxiliary Hessian and the resummed determinant

The review follows every closed length-four path in the full
\((\phi,\bar\phi,F,\bar F)\) inverse Hessian times its interaction.
There are four paths, each with two scalar propagators and two auxiliary
propagators.  Their flavour words are cyclic copies of the alternating
word, and their sum gives exactly

\[
\frac{\operatorname{tr}(W''\bar W''W''\bar W'')}{2(k^2)^2}.
\]

This free-word derivation holds for arbitrary noncommuting flavour
matrices; it does not infer the identity from one numerical pair.  Its
pole cancels the complete alternating fermion pole.

For one flavour, Newton's identities applied to the independent formal
Clifford traces reconstruct the normalized original determinant as

\[
(k^2+m\bar m)^2-\hat k^2(m+\bar m)^2.
\]

The full scalar/auxiliary determinant cancels its ordinary
\(\log(k^2+m\bar m)\) term.  The two ultraviolet-divergent terms of
the remaining exact logarithm give

\[
\frac1{16\pi^2}
\left[-\frac12m\bar m(m+\bar m)^2
      +\frac1{24}(m+\bar m)^4\right].
\]

All higher terms have finite radial integrals multiplied by an explicit
vanishing hatted angular factor.  The resummation can first be performed
in an infrared-safe complex-mass domain where the logarithm expansion
converges, then analytically continued.  Its local polynomial agrees
exactly with the sixteen original words.  This establishes independence
from an auxiliary infrared-mass rearrangement, not independence from a
change of the original continuation or finite source/action scheme.

## 3. Missing cubic and antifield structures are excluded

Every one-loop cubic one-particle-irreducible graph is a triangle with
one external leg at each vertex.  An external \(F\) leaves two chiral
scalar legs.  The available original vertices cannot join these into an
auxiliary/scalar/scalar triangle.  The independent auxiliary review
already regenerates its empty original graph census.

For equal-chirality external fermions, the two external-fermion vertices
have equal scalar chirality.  Their connecting scalar propagator is
zero.  For opposite-chirality external fermions, the review evaluates
all eight possible local open numerators: two endpoint orders, two
middle Yukawa chiralities, and both summed barred/hatted sectors.  Every
word is zero before a spinor trace or external-state evaluation.  The
cross-sector angular contraction is zero.  Thus no local Yukawa
restoring vertex was omitted.

The original off-shell transformations of the chiral multiplet are
linear at zero gauge coupling.  Every original matter-antifield vertex
has one dynamical endpoint; its remaining entries are an external
antifield and a constant supersymmetry or translation ghost.  Attaching
a loop through that single endpoint creates a bridge.  Consequently no
loop one-particle-irreducible antifield vertex occurs in this sector.
This argument would fail after eliminating the auxiliary field, which
has not been done.

The remaining local structures are exhausted by renormalizable
dimension and fermion parity: the calculated quadratic terms, the cubic
structures just excluded, and four scalars.  The massless theory has no
dimensionful coupling to support additional scalar tadpoles, scalar mass
terms, or fermion mass terms.  All corresponding massless vacuum
integrals are scaleless.  Same-chirality auxiliary quadratic graphs have
no compatible scalar propagators.  Four-fermion and auxiliary/fermion
vertices exceed dimension four.

These facts support the stated complete **physical local bulk** result.
The original evanescent pole counterterms remain necessary inside later
loops.  The conclusion neither sets the regulated breaking to zero at
finite epsilon nor replaces the composite-operator Ward calculation.

## 4. Verification

```bash
python stage30/q3_chiral_review.py --check
```

The independent certificate passes 72 checks, including all sixteen
formal Clifford words, all eight local open Yukawa words, every original
auxiliary-Hessian cycle, the independent determinant reconstruction, and
the complete finite resummation comparison.  This is an internal review,
not external peer review.
