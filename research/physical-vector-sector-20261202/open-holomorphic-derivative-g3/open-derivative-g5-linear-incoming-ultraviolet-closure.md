# Vanishing UV sectors of the ordinary incoming field projection

The source is
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
This note isolates the linear incoming gluino-antifield,
two-gluino, vector-antifield and shifted-antighost packets at
order five. The nonlinear rigid-plus sewing is treated separately
below. Pure-vector source, outgoing, action and counterterm
diagrams are not included here.

Let `p` be the coupling power at the source, `q` the number
of additional quartic vertices, and `r` the number of
additional cubics. The [vertex replay](check-open-derivative-g5-linear-incoming-all-uv.py)
counts every derivative, including hatted derivatives, and adds
one numerator degree for each internal Majorana propagator.
The pure curvature source has `3-p` explicit derivatives;
the source with one gluino antifield has `2-p`. Let `N`
be the number of internal propagators. For the effective five-leg
linear diagrams the guaranteed deficit from `2N-4` is:

| Incoming packet | Deficit from logarithmic degree |
| --- | ---: |
| Explicit minus gluino antifield in the source | 1 |
| Rigid curvature, each of the two spins | 1 |
| Two gluinos | 1 |
| Vector antifield | 2 |
| Shifted antighost | 1 |

The gauge gluino-antifield packets have no viable cycle. The
source starts on a vector line and has only vector exterior
legs plus the inert antifield. The quadratic mixing and the
inserted gauge-antifield vertex cannot be reached along a
source-anchored vector cycle. The replay checks 5,358 candidate
ordered words against the rank bound and excludes another
8,904 candidate words by this species obstruction.

Use generic Euclidean exterior momenta with no vanishing
nonempty subset sum. All non-source vertices apart from the
quadratic mixing have at least one exterior leg along a
one-particle-irreducible cycle. The repeated denominator that
can occur at the mixing is softened by its explicit momentum
and the adjacent Majorana numerator, giving two vanishing
powers of the soft loop momentum. Thus no infrared pole
supplies a missing finite term. The UV poles and UV-generated
explicit evanescent finite terms of the listed linear packets
are separately zero; this does not remove their barred finite
amplitudes.

## Nonlinear rigid-plus Euler sewing

The relevant unsown loop has one inert gluino-antifield color
and three vectors; the rigid curvature vertex has no loop
momentum. For effective exterior count `m`,
`m = p + 1 + 2q + r`, `N = 2 + q + r`, and the maximum
rank is `3-p+r`. Thus the nonlinear rigid loops with
`m = 4` are at most logarithmic. At this threshold their
UV residue is momentum independent before the tree sewing.

The exact barred spinor coefficient of the rigid-plus vertex
is proportional to the weight-zero self-dual curvature
component; that of the rigid-minus vertex is proportional to
the weight-minus-one component. The replay checks these
claims by decomposing the actual Majorana tensors in the
three self-dual spin components, without fixing any vector
polarizations. The highest left weight of the source is
five-halves. Combined with the rigid-plus vertex it is still
five-halves, but the three remaining vectors can supply at
most three-halves. Neither pole nor UV-generated hatted
finite term can survive in this rigid-plus packet. With the
rigid-minus vertex the total weight is three-halves, so the
same argument does not eliminate it.

The [receipt](g5-linear-incoming-all-uv.json) records the
word counts and exact curvature decomposition. These are
statements about the poles and explicit hatted slots. They
do not establish the finite physical Ward sum.
